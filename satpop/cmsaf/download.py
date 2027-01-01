"""Production downloader for SARAH-3 and CLARA-A3: Data Store -> monthly box files.

    python3 -m satpop.cmsaf.download --dataset sarah3 --year 2020 [--freq daily monthly]
    python3 -m satpop.cmsaf.download --dataset clara3 --task 1 --print-task
    options: --vars SIS CAL, --months 7, --overwrite, --dry-run, --const

One output file per variable and month (daily, 30min) or year (monthly):
  nc/<freq>/<CODE>/<YYYY>/<ds>_<freq>_<CODE>_<YYYYMM>.nc
  nc/monthly/<CODE>/<ds>_monthly_<CODE>_<YYYY>.nc
  done/<freq>/<CODE>/<YYYY>/<file stem>.done      JSON: product ids, md5, missing dates

For each product: search -> download the zip -> check the md5 of the catalogue ->
take the NetCDF file out -> check date and grid -> cut the box -> delete. Nothing is
computed: every layer is kept with its packed integers, scale factors and names; only
latitude is turned north -> south. Dates without a product stay _FillValue and are listed.

A month is downloaded once it ended at least SETTLE_DAYS ago. If a product of the last
RECENT_DAYS is missing, the file is written without done marker, and tried again next time.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import shutil
import sys
import time
import zipfile
from calendar import monthrange
from dataclasses import dataclass

import netCDF4
import numpy as np

from satpop import __version__, paths
from satpop.cmsaf import physics
from satpop.cmsaf.catalog import COLLECTIONS, Collection
from satpop.datastore import AccessDenied, DataStore, DataStoreError
from satpop.domain import lat_indices, lon_indices

FREQS = ("daily", "monthly", "30min")
SETTLE_DAYS = 10
RECENT_DAYS = 60
SLOTS = 48
HALFHOURLY = ("SIS", "SID", "CAL")      # default at 30 min: the others can be derived
# SGE tasks: 1 = 2020, ... 8 = 2027, 9 = 2019 backwards to the first year, then 2028, 2029, ...
# Fixed numbers: a list built from today's date moved by one at New Year 2027, in a running job.
FIRST_TASK_YEAR, LAST_TASK_YEAR = 2020, 2027
COMPLEVEL = 4


# ---------------------------------------------------------------------------- units
@dataclass(frozen=True)
class Unit:
    """One output file."""
    coll: Collection
    freq: str
    code: str
    year: int
    month: int | None           # None: monthly means, one file per year
    dates: tuple                # date of each product
    complete: bool = True       # False: the year is not over (monthly means)

    @property
    def stem(self):
        m = "" if self.month is None else f"{self.month:02d}"
        return f"{self.coll.key}_{self.freq}_{self.code}_{self.year}{m}"

    def path(self, root):
        d = [root, "nc", self.freq, self.code] + ([] if self.month is None else [str(self.year)])
        return os.path.join(*d, self.stem + ".nc")

    def done_path(self, root):
        return os.path.join(root, "done", self.freq, self.code, str(self.year), self.stem + ".done")

    def is_done(self, root):
        return os.path.exists(self.done_path(root)) and os.path.exists(self.path(root))

    def bounds(self, day):
        if self.freq == "monthly":
            return day, day + dt.timedelta(days=monthrange(day.year, day.month)[1])
        return day, day + dt.timedelta(days=1)


def month_end(y, m):
    return dt.date(y, m, monthrange(y, m)[1])


def units(coll: Collection, year: int, freqs=("daily", "monthly"), codes=None, months=None,
          today=None) -> list:
    """Output files of `year` that can be made now (months that ended >= SETTLE_DAYS ago)."""
    limit = (today or dt.date.today()) - dt.timedelta(days=SETTLE_DAYS)
    out = []
    for freq in freqs:
        for code in coll.codes(freq):
            if code not in (codes or (HALFHOURLY if freq == "30min" else coll.codes(freq))):
                continue
            last = coll.last.get(code, dt.date.max)
            ok = [m for m in range(1, 13) if dt.date(year, m, 1) >= coll.first
                  and dt.date(year, m, 1) <= last and month_end(year, m) <= limit]
            if freq == "monthly":
                if ok:
                    over = dt.date(year, 12, 31) <= limit or last < limit
                    out.append(Unit(coll, freq, code, year, None,
                                    tuple(dt.date(year, m, 1) for m in ok), over))
                continue
            for m in ok:
                if months and m not in months:
                    continue
                days = tuple(d for i in range(monthrange(year, m)[1])
                             if (d := dt.date(year, m, i + 1)) <= last)
                out.append(Unit(coll, freq, code, year, m, days))
    return out


def task_years(coll: Collection, last_year=None) -> list:
    """Year of each SGE task (task 1 first). The number of a year never changes."""
    last_year = last_year or dt.date.today().year
    return [*range(FIRST_TASK_YEAR, LAST_TASK_YEAR + 1),
            *range(FIRST_TASK_YEAR - 1, coll.first.year - 1, -1),
            *range(LAST_TASK_YEAR + 1, last_year + 1)]


# ------------------------------------------------------------------ one month / year
class ContentError(RuntimeError):
    """A product that is not what its name and the other products say."""


def _raw(ds):
    ds.set_auto_maskandscale(False)
    return ds


def _coord(ds, *names):
    return next(n for n in names if n in ds.variables)


def _layers(ds):
    return [n for n, v in ds.variables.items() if v.dimensions == ("time", "lat", "lon")]


def _fill(v):
    f = getattr(v, "_FillValue", None)
    return f if f is not None else netCDF4.default_fillvals[v.dtype.str[1:]]


class Writer:
    """The output file of one unit; created from the first product, filled product by product."""

    def __init__(self, unit: Unit, tmp: str):
        self.u, self.tmp, self.ds = unit, tmp, None
        self.per = SLOTS if unit.freq == "30min" else 1
        self.empty = {}                             # date -> share of missing cells, main layer

    def _create(self, src):
        os.makedirs(os.path.dirname(self.tmp), exist_ok=True)
        self.lat0, self.lon0 = (np.asarray(src[n][:], float) for n in ("lat", "lon"))
        ila, (ilo, lon) = lat_indices(self.lat0), lon_indices(self.lon0)
        if np.any(np.abs(np.diff(ila)) != 1) or np.any(np.diff(ilo) != 1):
            raise ContentError("the box is not one block of the source grid")
        self.sy = slice(int(ila.min()), int(ila.max()) + 1)
        self.sx = slice(int(ilo.min()), int(ilo.max()) + 1)
        self.flip = ila[0] > ila[-1]
        self.layers = _layers(src)
        if not self.layers:
            raise ContentError("no (time, lat, lon) variable")
        main = self.u.coll.main.get(self.u.code, self.u.code)
        self.main = next((n for n in self.layers if n.upper() == main.upper()), None)
        if self.main is None:
            raise ContentError(f"main variable {main} not found in {self.layers}")
        self.packing = {n: self._pack(src[n]) for n in self.layers}
        ny, nx = ila.size, ilo.size
        o = self.ds = netCDF4.Dataset(self.tmp, "w", format="NETCDF4")
        n = len(self.u.dates) * self.per
        for d, k in (("time", n), ("lat", ny), ("lon", nx), ("bnds", 2)):
            o.createDimension(d, k)
        units, cal = src["time"].units, "standard"
        num = lambda x: float(netCDF4.date2num(dt.datetime(x.year, x.month, x.day), units, cal))
        self.num, self.tunits, self.cal = num, units, cal
        t = o.createVariable("time", "f8", ("time",))
        t.setncatts({"units": units, "calendar": cal, "standard_name": "time", "axis": "T"})
        if self.per > 1:
            t.long_name = "nominal slot time; Europe is scanned about 9 minutes later"
            step = (netCDF4.date2num(dt.datetime(2000, 1, 2), units, cal)
                    - netCDF4.date2num(dt.datetime(2000, 1, 1), units, cal)) / self.per
            t[:] = np.concatenate([num(d) + step * np.arange(self.per) for d in self.u.dates])
        else:
            t.long_name, t.bounds = "start of the averaging period", "time_bnds"
            t[:] = [num(d) for d in self.u.dates]
            b = o.createVariable("time_bnds", "f8", ("time", "bnds"))
            b.setncatts({"units": units, "calendar": cal})
            b[:] = [[num(x) for x in self.u.bounds(d)] for d in self.u.dates]
        for name, vals, un, ax in (("lat", self.lat0[ila], "degrees_north", "Y"),
                                   ("lon", lon, "degrees_east", "X")):
            v = o.createVariable(name, "f8", (name,))
            v.setncatts({"units": un, "axis": ax,
                         "standard_name": "latitude" if name == "lat" else "longitude"})
            v[:] = np.round(vals, 6)
        for n in self.layers:
            s = src[n]
            v = o.createVariable(n, s.dtype, ("time", "lat", "lon"), zlib=True, shuffle=True,
                                 complevel=COMPLEVEL, chunksizes=(1, ny, nx), fill_value=_fill(s))
            v.set_var_chunk_cache(size=1 << 20, nelems=1)
            v.setncatts({k: s.getncattr(k) for k in s.ncattrs() if k != "_FillValue"})
        r = o.createVariable("record_status", "i1", ("time",), fill_value=np.int8(-1))
        if "record_status" in src.variables:
            r.setncatts({k: src["record_status"].getncattr(k)
                         for k in src["record_status"].ncattrs() if k != "_FillValue"})
        _raw(o)

    @staticmethod
    def _pack(v):
        # integer width left out: some empty SARAH DAL days are int32, the others int16
        return ("int" if v.dtype.kind in "iu" else v.dtype.str,
                *(float(getattr(v, k, d)) for k, d in
                  (("scale_factor", 1), ("add_offset", 0))), str(_fill(v)))

    def add(self, path, day):
        with netCDF4.Dataset(path) as src:
            _raw(src)
            if self.ds is None:
                self._create(src)
            for n, ref in (("lat", self.lat0), ("lon", self.lon0)):
                a = np.asarray(src[n][:], float)
                if a.shape != ref.shape or not np.allclose(a, ref, atol=1e-4):
                    raise ContentError(f"{n} differs from the other products")
            if _layers(src) != self.layers:
                raise ContentError(f"layers differ: {sorted(set(_layers(src)) ^ set(self.layers))}")
            for n in self.layers:
                if self._pack(src[n]) != self.packing[n]:
                    raise ContentError(f"packing of {n} differs: {self._pack(src[n])}, "
                                       f"before {self.packing[n]}")
            t = netCDF4.num2date(np.asarray(src["time"][:], float), src["time"].units, "standard",
                                 only_use_cftime_datetimes=False)
            t0 = dt.datetime(day.year, day.month, day.day)
            sec = np.array([(x - t0).total_seconds() for x in t])
            slot = np.rint(sec / (86400 / self.per)).astype(int)
            if np.any(np.abs(sec - slot * 86400 / self.per) > 60) or np.any(slot < 0) \
                    or np.any(slot >= self.per) or np.unique(slot).size != slot.size:
                raise ContentError(f"time {t[0]} .. {t[-1]} does not fit {day}")
            i0 = self.u.dates.index(day) * self.per
            miss = tot = 0
            for n in self.layers:
                v, f = src[n], _fill(src[n])
                block = v[:, self.sy, self.sx]
                block = block[:, ::-1] if self.flip else block
                to = self.ds[n].dtype
                if block.dtype != to:
                    lim = np.iinfo(to)
                    if block.min() < lim.min or block.max() > lim.max:
                        raise ContentError(f"{n}: {block.dtype} values do not fit in {to}")
                    block = block.astype(to)
                for a, s in zip(block, slot):
                    self.ds[n][i0 + s] = a
                    if n == self.main:
                        miss += int(np.count_nonzero(np.isnan(a) if np.isnan(f) else a == f))
                        tot += a.size
            if "record_status" in src.variables:
                self.ds["record_status"][i0 + slot] = np.asarray(src["record_status"][:]).astype("i1")
            self.empty[str(day)] = round(miss / tot, 4)

    def finish(self, attrs):
        c = self.u.coll
        self.ds.setncatts({
            "Conventions": "CF-1.8", "title": f"{c.title} {self.u.freq} {self.u.code}, box bigeu",
            "source": f"EUMETSAT CM SAF {c.title}, doi:{c.doi}, Data Store collection {c.cid}",
            "license": "CC BY 4.0", "copyright": f"copyright ({self.u.year}) EUMETSAT",
            "processing": "box cut from the original files; packed values unchanged; "
                          "latitude north to south; dates without a product are _FillValue",
            "software": f"satpop {__version__}", **attrs})
        self.ds.close()

    def abort(self):
        if self.ds is not None and self.ds.isopen():
            self.ds.close()
        if os.path.exists(self.tmp):
            os.remove(self.tmp)


def fetch_nc(store, coll, prod, work):
    """Download the zip, check it, return the path of its NetCDF file in `work`."""
    z, nc = os.path.join(work, "product.zip"), os.path.join(work, "product.nc")
    for attempt in (1, 2):
        n, _, md5 = store.download(coll, prod.pid, z, whole=True)
        if prod.md5 is None or md5 == prod.md5:
            break
        if attempt == 2:
            raise DataStoreError(f"{prod.pid}: md5 {md5}, catalogue {prod.md5}")
    with zipfile.ZipFile(z) as f, f.open(prod.pid + ".nc") as a, open(nc, "wb") as b:
        shutil.copyfileobj(a, b, 1 << 20)           # reading to the end checks the CRC
    os.remove(z)
    return nc, n


def select(products, unit: Unit) -> dict:
    """date -> product of this unit (exactly one per date)."""
    step, out = unit.coll.step(unit.code, unit.freq), {}
    for p in products:
        i = p.id
        if (i.code, i.step) == (unit.code, step) and i.date in unit.dates:
            if i.date in out:
                raise DataStoreError(f"two products for {unit.code} {i.date}: {out[i.date].pid}, {p.pid}")
            out[i.date] = p
    return out


def run_unit(store, unit: Unit, root, work, log=print, today=None) -> bool:
    """Make one file. True if finished (done marker written)."""
    t0, today = time.time(), today or dt.date.today()
    found = select(store.search(unit.coll, unit.dates[0], unit.dates[-1], type=unit.code), unit)
    missing = [d for d in unit.dates if d not in found]
    if not found:
        raise DataStoreError(f"{unit.stem}: no product in the catalogue")
    path = unit.path(root)
    # a name of its own: two jobs on the same file then cannot damage each other's work
    part = f"{path}.{os.environ.get('JOB_ID', 'pid')}.{os.environ.get('SGE_TASK_ID', '0')}.{os.getpid()}.part"
    w, nbytes = Writer(unit, part), 0
    try:
        for d in sorted(found):
            nc, n = fetch_nc(store, unit.coll, found[d], work)
            nbytes += n
            try:
                w.add(nc, d)
            except ContentError as e:
                raise ContentError(f"{found[d].pid}: {e}") from None
            os.remove(nc)
        w.finish({"product_ids": " ".join(found[d].pid for d in sorted(found)),
                  "satellite": " ".join(sorted({p.satellite for p in found.values()})),
                  "record": " ".join(sorted({"CDR" if d <= unit.coll.cdr_end else "ICDR" for d in found})),
                  "missing_dates": " ".join(map(str, missing)) or "none"})
    except BaseException:
        w.abort()
        raise
    os.replace(part, path)
    recent = [d for d in missing if (today - unit.bounds(d)[1]).days < RECENT_DAYS]
    done = unit.complete and not recent
    if done:
        dp = unit.done_path(root)
        os.makedirs(os.path.dirname(dp), exist_ok=True)
        with open(dp + ".part", "w") as f:
            json.dump({"file": os.path.basename(path), "created": f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}",
                       "software": __version__, "missing_dates": [str(d) for d in missing],
                       "missing_share": w.empty, "seconds": round(time.time() - t0),
                       "products": {str(d): {"id": p.pid, "md5": p.md5, "updated": p.updated}
                                    for d, p in sorted(found.items())}}, f, indent=1)
        os.replace(dp + ".part", dp)
    s = max(time.time() - t0, 1e-3)
    log(f"{unit.stem}: {len(found)} products, {nbytes / 1e6:.0f} MB, {s:.0f} s, "
        f"{nbytes / 1e6 / s:.1f} MB/s, file {os.path.getsize(path) / 1e6:.0f} MB"
        + (f"; WARNING no product for {' '.join(map(str, missing))}" if missing else "")
        + ("" if done else "; NOT FINAL (no done marker)"))
    return done


def write_const(coll, root, log=print):
    """Viewing zenith angle of Meteosat at 0 deg on the box (SARAH-3)."""
    path = os.path.join(root, "nc", "const", f"{coll.key}_const_vza.nc")
    if os.path.exists(path):
        return log(f"{path} exists")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    g = coll.spacing
    lat = np.arange(-65 + g / 2, 65, g)
    lat, lon = lat[lat_indices(lat)], lat[lon_indices(lat)[0]]
    with netCDF4.Dataset(path + ".part", "w") as ds:
        for n, a, u in (("lat", lat, "degrees_north"), ("lon", lon, "degrees_east")):
            ds.createDimension(n, a.size)
            v = ds.createVariable(n, "f8", (n,))
            v.units, v[:] = u, np.round(a, 6)
        v = ds.createVariable("vza", "f4", ("lat", "lon"), zlib=True)
        v.setncatts({"units": "degree", "standard_name": "platform_zenith_angle",
                     "long_name": "viewing zenith angle of a geostationary satellite at 0 degrees east",
                     "comment": "computed, spherical Earth; the satellites were not always exactly at 0"})
        v[:] = physics.view_zenith(lat[:, None], lon[None, :])
    os.replace(path + ".part", path)
    log(f"{path} written")


def run(store, todo, root, work, overwrite=False, log=print, today=None) -> list:
    """Make all units; a failing one is reported and the run goes on. Returns the failures."""
    failed = []
    os.makedirs(work, exist_ok=True)
    try:
        for u in todo:
            if u.is_done(root) and not overwrite:
                log(f"{u.stem}: done")
                continue
            try:
                run_unit(store, u, root, work, log, today)
            except AccessDenied as e:
                log(f"{u.stem}: FAILED {e}")
                log("access refused (key, token or licence): stopping")
                failed.append(u.stem)
                break
            except (DataStoreError, ContentError, OSError, KeyError, zipfile.BadZipFile,
                    RuntimeError, ValueError) as e:
                log(f"{u.stem}: FAILED {type(e).__name__}: {e}")
                failed.append(u.stem)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return failed


def main(argv=None, store=None, today=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--dataset", required=True, choices=sorted(COLLECTIONS))
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--year", type=int)
    g.add_argument("--task", type=int, help="SGE task: 1 = 2020 ... 8 = 2027, 9 = 2019 and backwards")
    ap.add_argument("--freq", nargs="+", choices=FREQS, default=["daily", "monthly"])
    ap.add_argument("--vars", nargs="+")
    ap.add_argument("--months", nargs="+", type=int)
    ap.add_argument("--root", help="archive (default: senorge2's, see paths.py)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--print-task", action="store_true")
    ap.add_argument("--const", action="store_true", help="write the viewing angle (SARAH-3) and stop")
    a = ap.parse_args(argv)
    coll = COLLECTIONS[a.dataset]
    root = a.root or paths.archive(coll.key)
    work = paths.scratch("satpop_dl", f"{coll.key}.{os.environ.get('JOB_ID', 'pid%d' % os.getpid())}"
                                      f".{os.environ.get('SGE_TASK_ID', '0')}")
    if paths.is_tmp(root) or paths.is_tmp(work):
        ap.error("never /tmp: choose folders on Lustre")
    if a.const:
        if coll.key != "sarah3":
            ap.error("--const is for sarah3")
        write_const(coll, root)
        return 0
    year = a.year
    if a.task:
        ys = task_years(coll, (today or dt.date.today()).year)
        if not 1 <= a.task <= len(ys):
            ap.error(f"task 1..{len(ys)}")
        year = ys[a.task - 1]
    if year is None:
        ap.error("--year or --task")
    bad = set(a.vars or ()) - {c for f in a.freq for c in coll.codes(f)}
    if bad:
        ap.error(f"{coll.key} has no {' '.join(a.freq)} {' '.join(sorted(bad))}")
    todo = units(coll, year, a.freq, a.vars, a.months, today)
    if a.print_task:
        print(f"{coll.key} {year} {' '.join(a.freq)}: {len(todo)} files")
        return 0
    if a.dry_run:
        for u in todo:
            print(f"{'done' if u.is_done(root) else 'todo'} {u.path(root)} ({len(u.dates)} products)")
        return 0
    failed = run(store or DataStore(), todo, root, work, a.overwrite, lambda s: print(s, flush=True), today)
    print(f"{coll.key} {year}: {len(todo) - len(failed)} of {len(todo)} files without failure"
          + (f"; FAILED: {' '.join(failed)}" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
