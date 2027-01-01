"""Daily files (calendar day, definition 0000) in the ERA5 / NORA3 format.

    python3 -m satpop.cmsaf.daily --dataset sarah3 --year 2020
    python3 -m satpop.cmsaf.daily --dataset sarah3 --year 2020 --check

  <archive>/daily/0000/sfc/YYYY/<ds>_daily_0000_sfc_YYYYMM.nc

One file per month with all variables of products.py; float32, zlib 4, BitRound,
_FillValue 9.96921e36; time = D 00 UTC, time_bnds = D .. D+1. EVERY day of the month is
in the file: days or cells without data are missing values (ERA5 leaves such days out).
A month is made when all its original files are finished (done markers).

File format after gradpop/post/daily.py (commit 22479fc); satpop has its own copy.
"""
from __future__ import annotations

import argparse
import datetime as dt
import os
import socket
import sys
import time
from calendar import monthrange

import netCDF4
import numpy as np

from satpop import __version__, paths
from satpop.cmsaf.catalog import COLLECTIONS
from satpop.cmsaf.download import Unit, task_years, units
from satpop.cmsaf.products import VARIABLES

FILL = np.float32(9.96921e36)
TIME = {"units": "hours since 1900-01-01 00:00:00", "calendar": "proleptic_gregorian"}


class NotReady(RuntimeError):
    """Original files are missing or not finished."""


def bitround(a, bits):
    """Keep `bits` mantissa bits of float32 (round to nearest); NaN stays NaN."""
    a = np.asarray(a, np.float32)
    drop = 23 - bits
    if drop <= 0:
        return a
    i = a.view(np.uint32).astype(np.uint64) + (1 << (drop - 1))
    out = (i & (0xFFFFFFFF ^ ((1 << drop) - 1))).astype(np.uint32).view(np.float32)
    return np.where(np.isfinite(a), out, a).astype(np.float32)


def num(d):
    return float(netCDF4.date2num(dt.datetime(d.year, d.month, d.day), TIME["units"], TIME["calendar"]))


def part_name(path):
    return f"{path}.{os.environ.get('JOB_ID', 'pid')}.{os.environ.get('SGE_TASK_ID', '0')}.{os.getpid()}.part"


def daily_path(root, ds, year, month):
    return os.path.join(root, "daily", "0000", "sfc", str(year), f"{ds}_daily_0000_sfc_{year}{month:02d}.nc")


def sources(coll, root, freq, year, month, codes, today=None) -> dict:
    """code -> Unit of the original file; None if the series has ended before."""
    out = {}
    for code in codes:
        if code in coll.last and dt.date(year, month or 1, 1) > coll.last[code]:
            out[code] = None
            continue
        us = [u for u in units(coll, year, [freq], [code], today=today) if u.month == month]
        ok = us and (us[0].is_done(root) or (not us[0].complete and os.path.exists(us[0].path(root))))
        if not ok:
            raise NotReady(f"{coll.key} {freq} {code} {year}{'' if month is None else f'-{month:02d}'} not finished")
        out[code] = us[0]
    return out


def read(ds, layer, k, factor):
    """Layer at time k, float32, NaN = missing, in product units."""
    a = ds[layer][k]
    a = np.ma.filled(a.astype(np.float32), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, np.float32)
    return a * np.float32(factor)


def create(path, lat, lon, times, bounds, time_name, variables, attrs_of, global_attrs):
    """Output file with the common axes; attrs_of(var) -> attributes."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    o = netCDF4.Dataset(path, "w", format="NETCDF4")
    for d, n in (("time", len(times)), ("bnds", 2), ("latitude", lat.size), ("longitude", lon.size)):
        o.createDimension(d, n)
    t = o.createVariable("time", "f8", ("time",))
    t.setncatts({**TIME, "standard_name": "time", "axis": "T", "long_name": time_name, "bounds": "time_bnds"})
    t[:] = [num(x) for x in times]
    b = o.createVariable("time_bnds", "f8", ("time", "bnds"))
    b.setncatts(TIME)
    b[:] = [[num(x) for x in p] for p in bounds]
    for n, v, u, ax in (("latitude", lat, "degrees_north", "Y"), ("longitude", lon, "degrees_east", "X")):
        c = o.createVariable(n, "f8", (n,))
        c.setncatts({"standard_name": n, "long_name": n, "units": u, "axis": ax})
        c[:] = v
    for v in variables:
        c = o.createVariable(v.name, "f4", ("time", "latitude", "longitude"), zlib=True, complevel=4, shuffle=True,
                             chunksizes=(1, lat.size, lon.size), fill_value=FILL)
        c.set_var_chunk_cache(size=1 << 20, nelems=1)
        a = {"units": v.units, **attrs_of(v), "precision_kept_mantissa_bits": v.bits}
        if v.standard_name:
            a["standard_name"] = v.standard_name
        if v.comment:
            a["comment"] = v.comment
        c.setncatts(a)
    o.setncatts({"Conventions": "CF-1.8", **global_attrs, "software": f"satpop {__version__}",
                 "history": f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ} created on {socket.gethostname()}"})
    return o


def source_attrs(coll):
    return {"source": f"EUMETSAT CM SAF {coll.title}, doi:{coll.doi}", "license": "CC BY 4.0",
            "domain": "bigeu (85-30N, 30W-65E), native grid"
                      + ("; the data end at 65N" if coll.key == "sarah3" else "")}


def build_month(coll, root, year, month, overwrite=False, log=print, today=None) -> bool:
    path = daily_path(root, coll.key, year, month)
    if os.path.exists(path) and not overwrite:
        return False
    vs = [v for v in VARIABLES[coll.key] if v.daily]
    src = sources(coll, root, "daily", year, month, dict.fromkeys(v.code for v in vs), today)
    days = [dt.date(year, month, d + 1) for d in range(monthrange(year, month)[1])]
    opened, t0, part = {}, time.time(), part_name(path)
    o = None
    try:
        for c, u in src.items():
            if u is not None:
                opened[c] = netCDF4.Dataset(u.path(root))
        first = next(iter(opened.values()))
        lat, lon = np.asarray(first["lat"][:]), np.asarray(first["lon"][:])
        records = sorted({d.record for d in opened.values()})
        o = create(part, lat, lon, days, [(d, d + dt.timedelta(1)) for d in days],
                   "day label D at 00 UTC; the aggregation window is given by time_bnds", vs,
                   lambda v: {"long_name": ("Daily total " if v.factor >= 86400 or v.units == "h" else "Daily mean ") + v.long_name,
                              "cell_methods": "time: sum" if v.factor >= 86400 or v.units == "h" else "time: mean",
                              "cmsaf_variable": f"{v.code} {v.layer}"},
                   {"title": f"{coll.title} daily surface fields, day definition 0000",
                    "day_definition": "0000: (D 00 UTC, D+1 00 UTC]", **source_attrs(coll),
                    "record": " ".join(records),
                    "satellite": " ".join(sorted({d.satellite for d in opened.values()})),
                    "missing_values": "every day of the month is present; days or cells without data are _FillValue"
                                      + "".join(f"; no {c} after {coll.last[c]}" for c, u in src.items() if u is None)})
        for v in vs:
            ds = opened.get(v.code)
            if ds is None:
                continue
            if ds[v.layer].shape[0] != len(days):
                # the last month of an ended series may be shorter
                if v.code not in coll.last:
                    raise RuntimeError(f"{ds.filepath()}: {ds[v.layer].shape[0]} days, expected {len(days)}")
            for k in range(ds[v.layer].shape[0]):
                o[v.name][k] = np.ma.masked_invalid(bitround(read(ds, v.layer, k, v.factor), v.bits))
        o.close()
        os.replace(part, path)
    finally:
        for d in opened.values():
            d.close()
        if o is not None and o.isopen():
            o.close()
        if os.path.exists(part):
            os.remove(part)
    log(f"{os.path.basename(path)}: {len(vs)} variables, {len(days)} days, {time.time() - t0:.0f} s, "
        f"{os.path.getsize(path) / 1e6:.0f} MB")
    return True


def check_month(coll, root, year, month, today=None) -> list:
    """Axes, variables, and one random day of every variable against the original files."""
    path, probs = daily_path(root, coll.key, year, month), []
    if not os.path.exists(path):
        return [f"MISSING {path}"]
    vs = [v for v in VARIABLES[coll.key] if v.daily]
    src = sources(coll, root, "daily", year, month, dict.fromkeys(v.code for v in vs), today)
    n, name = monthrange(year, month)[1], os.path.basename(path)
    rng = np.random.default_rng(year * 100 + month)
    with netCDF4.Dataset(path) as ds:
        t = netCDF4.num2date(ds["time"][:], ds["time"].units, ds["time"].calendar)
        if [(x.year, x.month, x.day, x.hour) for x in t] != [(year, month, d + 1, 0) for d in range(n)]:
            probs.append(f"{name}: time axis")
        for v in vs:
            if v.name not in ds.variables:
                probs.append(f"{name}: no {v.name}")
                continue
            k = int(rng.integers(n))
            a = read(ds, v.name, k, 1)
            if src[v.code] is None:
                if np.isfinite(a).any():
                    probs.append(f"{name}: {v.name} has values after the end of {v.code}")
                continue
            with netCDF4.Dataset(src[v.code].path(root)) as s:
                b = read(s, v.layer, k, v.factor)
            if not np.allclose(a, b, rtol=2.0 ** -v.bits, atol=1e-6, equal_nan=True):
                probs.append(f"{name}: {v.name} day {k + 1} differs from the original file")
    return probs


# ------------------------------------------------------------------------- command line
def months_ready(coll, year, today=None):
    """Months that can exist now (settled)."""
    return sorted({u.month for u in units(coll, year, ["daily"], today=today)})


def parser(doc):
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True, choices=sorted(COLLECTIONS))
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--year", type=int)
    g.add_argument("--task", type=int, help="SGE task, numbered as the download")
    ap.add_argument("--root", help="archive (default: senorge2's)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--check", action="store_true")
    return ap


def setup(ap, argv, today):
    a = ap.parse_args(argv)
    coll = COLLECTIONS[a.dataset]
    root = a.root or paths.archive(coll.key)
    if paths.is_tmp(root):
        ap.error("never /tmp")
    ys = task_years(coll, (today or dt.date.today()).year)
    if a.task and not 1 <= a.task <= len(ys):
        ap.error(f"task 1..{len(ys)}")
    return a, coll, root, a.year or ys[a.task - 1]


def main(argv=None, today=None):
    a, coll, root, year = setup(parser(__doc__), argv, today)
    probs, n = [], 0
    for m in months_ready(coll, year, today):
        try:
            if a.check:
                probs += check_month(coll, root, year, m, today)
            else:
                n += build_month(coll, root, year, m, a.overwrite, lambda s: print(s, flush=True), today)
        except (NotReady, RuntimeError, OSError, KeyError, IndexError) as e:
            probs.append(f"{year}-{m:02d}: {type(e).__name__}: {e}")
    for p in probs:
        print("  PROBLEM " + p)
    print(f"{'CHECK' if a.check else 'daily'} {coll.key} {year}: "
          + (f"{len(probs)} PROBLEMS" if probs else "OK") + ("" if a.check else f", {n} files written"))
    return 1 if probs else 0


if __name__ == "__main__":
    sys.exit(main())
