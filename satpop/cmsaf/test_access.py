"""Step 0 for SARAH-3 and CLARA-A3: access from PPI, file contents, 30-min -> daily.

    python3 -m satpop.cmsaf.test_access --search-only    # no account needed
    python3 -m satpop.cmsaf.test_access                  # ~ 1 GB, needs credentials
    python3 -m satpop.cmsaf.test_access --no-30min       # ~ 0.3 GB

Writes only to <scratch>/cmsaf_test (Lustre): the files and report.txt. Answers:
  A  is the Data Store reachable, how many products per collection;
  B  one daily file of every variable (2020-07-01), SISdm on other dates and every
     CLARA monthly variable: contents, grid, packing, time stamps, box, missing
     values by region, speed, and what the catalogue md5 and size refer to;
  C  do the 48 half-hourly SIS fields give the daily mean, plain and gap-weighted;
     does DNI = SID / cos(SZA), and at which minutes after the slot time;
     does counting DNI >= 120 W m-2 give the sunshine duration.
"""
from __future__ import annotations

import argparse
import datetime as dt
import os
import sys

import netCDF4
import numpy as np

from satpop import paths
from satpop.cmsaf import physics as P
from satpop.cmsaf.catalog import CLARA3, COLLECTIONS, SARAH3, parse_id
from satpop.datastore import AccessDenied, DataStore, DataStoreError
from satpop.domain import lat_indices, lon_indices

DAY = dt.date(2020, 7, 1)
# start of the record, winter, last day of a month (PUM: snow mask bug), first ICDR day, recent
SIS_DAYS = (dt.date(1983, 7, 1), dt.date(2020, 1, 31), dt.date(2021, 1, 1), dt.date(2026, 12, 1))
# name: (south, north, west, east)
REGIONS = {
    "box": (30, 85, -30, 65), "Norway S of 65N": (57.5, 65, 4, 13),
    "Norway N of 65N": (65, 71.5, 11, 31), "E edge 55-65E": (30, 65, 55, 65),
    "NE corner >55N >45E": (55, 65, 45, 65), "Arctic N of 75N": (75, 85, -30, 65),
}
MAIN = {**SARAH3.main, **CLARA3.main}
OFFSETS = tuple(range(-15, 31, 3))         # minutes after the nominal slot


def find_coord(ds, *names):
    return next(n for n in names if n in ds.variables)


def field_names(ds) -> list:
    """Variables on (…, lat, lon)."""
    la, lo = find_coord(ds, "lat", "latitude"), find_coord(ds, "lon", "longitude")
    return [n for n, v in ds.variables.items() if v.dimensions[-2:] == (la, lo)]


def main_field(ds, code):
    names = field_names(ds)
    code = MAIN.get(code, code)
    return next((n for n in names if n.upper() == code.upper()), names[0])


def clear_field(ds):
    """Clear-sky layer: SISC in SARAH-3, SISCLS in CLARA-A3."""
    return next((n for n in field_names(ds) if n.upper() in ("SISC", "SISCLS", "SIS_CLS")), None)


def values(v, idx) -> np.ndarray:
    a = v[idx]
    a = np.ma.filled(a.astype(np.float32), np.nan) if np.ma.isMaskedArray(a) else np.asarray(a, np.float32)
    return a


def describe(path, code, out):
    """Header-like listing plus grid, times and missing share per region of the main field."""
    with netCDF4.Dataset(path) as ds:
        out("    dims: " + ", ".join(f"{n}={len(d)}" for n, d in ds.dimensions.items()))
        for n, v in ds.variables.items():
            at = {k: v.getncattr(k) for k in v.ncattrs()}
            keep = ("units", "scale_factor", "add_offset", "_FillValue", "cell_methods", "long_name")
            out(f"    {v.dtype} {n}{v.dimensions} " + "; ".join(f"{k}={at[k]}" for k in keep if k in at))
        la = np.asarray(ds[find_coord(ds, "lat", "latitude")][:], float)
        lo = np.asarray(ds[find_coord(ds, "lon", "longitude")][:], float)
        ila, (ilo, lon) = lat_indices(la), lon_indices(lo)
        lat = la[ila]
        out(f"    grid: lat {la[0]:.4f}..{la[-1]:.4f}, lon {lo[0]:.4f}..{lo[-1]:.4f}; box {lat.size} x "
            f"{lon.size}: lat {lat[0]:.4f}..{lat[-1]:.4f}, lon {lon[0]:.4f}..{lon[-1]:.4f}")
        if "time" in ds.variables:
            t = ds["time"]
            tt = netCDF4.num2date(np.atleast_1d(t[:]), t.units, getattr(t, "calendar", "standard"))
            out(f"    time: {len(tt)} values, {tt[0]} .. {tt[-1]}; bounds: {getattr(t, 'bounds', 'none')}")
            b = getattr(t, "bounds", None)
            if b in ds.variables:
                bb = netCDF4.num2date(np.asarray(ds[b][0]).ravel(), t.units,
                                      getattr(t, "calendar", "standard"))
                out(f"    first bounds: {bb[0]} .. {bb[-1]}")
        name = main_field(ds, code)
        v = ds[name]
        lead = tuple(s // 2 for s in v.shape[:-2])          # middle time / layer
        a = values(v, lead + (slice(int(ila.min()), int(ila.max()) + 1),
                              slice(int(ilo.min()), int(ilo.max()) + 1)))
        a = a[ila - ila.min()]
        ok = np.isfinite(a)
        rng = f"{np.nanmin(a):g} .. {np.nanmax(a):g}, mean {np.nanmean(a):g}" if ok.any() else "no values"
        out(f"    {name}: {rng}")
        for r, (s, n, w, e) in REGIONS.items():
            j, i = (lat >= s) & (lat <= n), (lon >= w) & (lon <= e)
            part = ok[np.ix_(j, i)]
            txt = f"{100 * (1 - part.mean()):5.1f} % missing" if part.size else "outside the grid"
            out(f"      {r:22s} {txt}")


def read_sub(path, code, stride, which=main_field):
    """(times in hours of the day, lat, lon, field[time, lat, lon]) of the box, every `stride` cells."""
    with netCDF4.Dataset(path) as ds:
        la = np.asarray(ds[find_coord(ds, "lat", "latitude")][:], float)
        lo = np.asarray(ds[find_coord(ds, "lon", "longitude")][:], float)
        ila, (ilo, lon) = lat_indices(la), lon_indices(lo)
        name = which(ds, code) if which is main_field else which(ds)
        if name is None:
            return None
        v, t = ds[name], ds["time"]
        tt = netCDF4.num2date(np.atleast_1d(t[:]), t.units, getattr(t, "calendar", "standard"))
        hours = np.array([x.hour + x.minute / 60 + x.second / 3600 for x in tt])
        f = np.stack([values(v, k)[np.ix_(ila[::stride], ilo[::stride])] for k in range(len(tt))])
        return hours, la[ila[::stride]], lon[::stride], f


def _stats(a, b, out, label, unit):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 10:
        out(f"    {label}: too few common points ({int(ok.sum())})")
        return None
    d = a[ok] - b[ok]
    out(f"    {label}: bias {d.mean():+.3f}, MAD {np.abs(d).mean():.3f}, "
        f"max {np.abs(d).max():.2f} {unit} (n={int(ok.sum())}, mean {b[ok].mean():.2f})")
    return float(d.mean()), float(np.abs(d).mean())


def compare_30min(files, day, out, stride=10):
    """Section C. files: dict with SISin, CALin, SIDin, DNIin, SISdm, SDUds -> path."""
    res = {}
    h, lat, lon, sis = read_sub(files["SISin"], "SIS", stride)
    out(f"  slots: {h.size}, first {h[0]:.3f} h, last {h[-1]:.3f} h; every {stride}th cell of the box")
    _, _, _, sisd = read_sub(files["SISdm"], "SIS", stride)
    nmiss = np.isnan(sis).sum(axis=0)
    out(f"  slots missing per cell: median {np.median(nmiss):.0f}, max {nmiss.max()}")
    night = P.cos_sza(lat[None, :, None], lon[None, None, :], day.timetuple().tm_yday,
                      h[:, None, None]) <= 0
    full = np.where(np.isnan(sis) & night, 0.0, sis)              # missing at night counts as 0
    res["plain"] = _stats(full.mean(axis=0), sisd[0], out, "plain mean of the slots - SISdm", "W m-2")
    _, _, _, cal = read_sub(files["CALin"], "CAL", stride)
    cls_d = read_sub(files["SISdm"], "SIS", stride, which=clear_field)
    if cls_d is None:
        out("    no clear-sky layer in SISdm: gap-weighted test skipped")
    else:
        cls = sis / P.clear_sky_index(cal)
        both = np.isfinite(cls)
        num = np.where(both, sis, 0).sum(axis=0)
        den = np.where(both, cls, 0).sum(axis=0)
        est = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan) * cls_d[3][0]
        res["weighted"] = _stats(est, sisd[0], out, "clear-sky weighted mean - SISdm", "W m-2")
    del cal
    _, _, _, sid = read_sub(files["SIDin"], "SID", stride)
    _, _, _, dni = read_sub(files["DNIin"], "DNI", stride)
    best = None
    for m in OFFSETS:
        mu = P.cos_sza(lat[None, :, None], lon[None, None, :], day.timetuple().tm_yday,
                       h[:, None, None] + m / 60)
        use = (mu > 0.2) & (sid > 50) & np.isfinite(dni)
        if use.sum() < 10:
            break
        mad = float(np.abs(sid[use] / mu[use] - dni[use]).mean())
        if best is None or mad < best[1]:
            best = (m, mad, float(dni[use].mean()))
    if best:
        out(f"    SID / cos(SZA) - DNI: best at {best[0]:+d} min after the file's slot time, "
            f"MAD {best[1]:.2f} of {best[2]:.0f} W m-2 (sun > 11.5 deg)")
    res["dni_offset"] = best
    _, _, _, sdu = read_sub(files["SDUds"], "SDU", stride)
    count = np.where(dni >= 120, 0.5, 0.0).sum(axis=0)
    count[np.isnan(sdu[0])] = np.nan
    res["sdu"] = _stats(count, sdu[0], out, "0.5 h x slots with DNI >= 120 - SDUds", "h")
    return res


def main(argv=None, store=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--out", default=None, help="folder (default <scratch>/cmsaf_test)")
    ap.add_argument("--search-only", action="store_true")
    ap.add_argument("--no-30min", action="store_true")
    ap.add_argument("--keep", action="store_true", help="keep the downloaded NetCDF files")
    a = ap.parse_args(argv)
    outdir = a.out or paths.scratch("cmsaf_test")
    if paths.is_tmp(outdir):
        ap.error("never /tmp: choose a folder on Lustre")
    os.makedirs(outdir, exist_ok=True)
    store = store or DataStore()
    failed = []
    with open(os.path.join(outdir, "report.txt"), "w") as rep:
        def out(s=""):
            print(s, flush=True)
            rep.write(s + "\n")
            rep.flush()

        def get(coll, code, freq, day, check_zip=False):
            """Download (once) and return the path; None and a note if it fails."""
            try:
                p = store.find(coll, code, freq, day)
                path = os.path.join(outdir, p.pid + ".nc")
                if os.path.exists(path):
                    return path
                n, s, md5 = store.download(coll, p.pid, path)
                out(f"  {p.pid}: {n / 1e6:.2f} MB in {s:.1f} s = {n / 1e6 / max(s, 1e-3):.1f} MB/s; "
                    f"catalogue size {p.size_kb:g}, satellite {p.satellite}, md5 "
                    f"{'= .nc' if md5 == p.md5 else 'differs from .nc'}")
                if check_zip:
                    z = path[:-3] + ".zip"
                    nz, _, mz = store.download(coll, p.pid, z, whole=True)
                    os.remove(z)
                    out(f"    whole product (zip): {nz / 1e6:.2f} MB, md5 "
                        f"{'= catalogue' if mz == p.md5 else 'differs from the catalogue'}")
                return path
            except AccessDenied:
                raise                               # the same for every product: stop
            except (DataStoreError, OSError) as e:
                failed.append(f"{coll.key} {code} {freq} {day}")
                out(f"  FAILED {coll.key} {code} {freq} {day}: {e}")
                return None

        def show(coll, code, freq, day, **kw):
            path = get(coll, code, freq, day, **kw)
            if path:
                try:
                    describe(path, code, out)
                except Exception as e:          # report and go on with the other files
                    failed.append(os.path.basename(path))
                    out(f"    FAILED to describe: {e!r}")
            return path

        out(f"CM SAF access test, {dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M} UTC, {outdir}")
        out("\nA. Catalogue")
        try:
            for c in COLLECTIONS.values():
                total, newest = store.search_page(c, 0, 1, sort="start,time,0")
                out(f"  {c.key} {c.cid}: {total} products, newest {newest[0].pid if newest else '-'}")
        except DataStoreError as e:
            failed.append("catalogue")
            out(f"  FAILED: {e}")
        if not a.search_only and not failed:
            try:
                out("\nB1. SARAH-3 daily files")
                first = True
                for code in SARAH3.daily:
                    show(SARAH3, code, "daily", DAY, check_zip=first)
                    first = False
                for d in SIS_DAYS:
                    show(SARAH3, "SIS", "daily", d)
                out("\nB2. CLARA-A3 daily files")
                for code in CLARA3.daily:
                    show(CLARA3, code, "daily", DAY)
                show(CLARA3, "SIS", "daily", dt.date(2020, 12, 21))      # polar night
                out("\nB3. CLARA-A3 monthly-only variables")
                for code in CLARA3.monthly:
                    if code not in CLARA3.daily:
                        show(CLARA3, code, "monthly", DAY)
                if not a.no_30min:
                    out("\nC. SARAH-3: from 30-min to daily")
                    files = {f"{c}in": show(SARAH3, c, "30min", DAY) for c in ("SIS", "CAL", "SID", "DNI")}
                    files["SISdm"] = get(SARAH3, "SIS", "daily", DAY)
                    files["SDUds"] = get(SARAH3, "SDU", "daily", DAY)
                    if all(files.values()):
                        try:
                            compare_30min(files, DAY, out)
                        except Exception as e:
                            failed.append("30-min comparison")
                            out(f"  FAILED: {e!r}")
            except AccessDenied as e:
                failed.append("access")
                out(f"  FAILED: {e}")
                out("  Access refused: the other downloads are not tried.")
            if not a.keep:
                for f in os.listdir(outdir):
                    try:
                        if f.endswith(".nc"):
                            parse_id(f[:-3])        # only files of this test
                            os.remove(os.path.join(outdir, f))
                    except ValueError:
                        pass
        out("\n" + ("FAILED: " + "; ".join(failed) if failed else "all steps done"))
        rc = 1 if failed else 0
        out(f"exit code {rc}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
