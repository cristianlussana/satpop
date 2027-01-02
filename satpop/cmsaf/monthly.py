"""Monthly files from the daily files, with the rules of climagg.

    python3 -m satpop.cmsaf.monthly --dataset sarah3 --year 2020
    python3 -m satpop.cmsaf.monthly --dataset sarah3 --year 2020 --check

  <archive>/monthly/sfc/<ds>_monthly_sfc_YYYY.nc       time = 1st of each month 00 UTC

Calendar months (day definition 0000). Rules in products.py; per grid cell a value needs
at most climagg.MAX_MISSING_DAYS (3) missing days. --check recomputes a random month and
compares with CM SAF's own monthly means. Needs climagg (anemoi environment).
"""
from __future__ import annotations

import datetime as dt
import os
import sys
import time
from calendar import monthrange

import netCDF4
import numpy as np

from satpop.cmsaf import daily as D
from satpop.cmsaf.products import VARIABLES, is_total

BLOCK = 100_000


def need_climagg():
    try:
        import climagg
    except ImportError:
        raise SystemExit("ERROR: climagg not found: source ~/etc/profile_anemoi.sh") from None
    return climagg


def monthly_path(root, ds, year):
    return os.path.join(root, "monthly", "sfc", f"{ds}_monthly_sfc_{year}.nc")


def month_value(v, daily, ndays):
    """Monthly value from the daily values (days, lat, lon)."""
    ca = need_climagg()
    m = ca.compute(ca.mean_variable(v.name, v.units, v.long_name), {v.name: daily}, block=BLOCK)
    return m * np.float32(ndays) if v.monthly == "total" else m


def native_value(ds, v, month, ndays):
    """CM SAF monthly value, in the units of the product. Radiation is a mean flux there:
    x days for the total. Sunshine duration (SDU, product type "ms") is already a total."""
    k = month - 1                                       # one file per year; first year starts in January
    if k >= ds[v.layer].shape[0]:
        return None
    return D.read(ds, v.layer, k, v.factor * (ndays if v.units == "J m-2" else 1))


def compute(coll, root, year, month, v, native, daily_ds):
    n = monthrange(year, month)[1]
    if v.monthly == "native":
        return None if native[v.code] is None else native_value(native[v.code], v, month, n)
    a = np.stack([D.read(daily_ds, v.name, k, 1) for k in range(n)])
    return month_value(v, a, n)


def _native(coll, root, year, vs, today):
    src = D.sources(coll, root, "monthly", year, None, dict.fromkeys(v.code for v in vs), today)
    return {c: None if u is None else netCDF4.Dataset(u.path(root)) for c, u in src.items()}


def attrs(v):
    what = "total" if is_total(v) else "mean"
    rule = {"mean": "mean of the daily values", "total": "mean of the daily values x number of days of the month",
            "native": "CM SAF monthly mean" + (" x length of the month" if is_total(v) else "")}[v.monthly]
    return {"long_name": f"Monthly {what} {v.long_name}", "cell_methods": "time: sum" if is_total(v) else "time: mean",
            "monthly_rule": rule, "day_definition": "0000: (D 00 UTC, D+1 00 UTC]",
            "cmsaf_variable": f"{v.code} {v.layer}"}


def build_year(coll, root, year, overwrite=False, log=print, today=None) -> int:
    ca, path = need_climagg(), monthly_path(root, coll.key, year)
    months = D.months_ready(coll, year, today)
    if not months:
        return 0
    if os.path.exists(path) and not overwrite:
        with netCDF4.Dataset(path) as ds:
            if ds.dimensions["time"].size >= len(months):
                return 0
    for m in months:
        if not os.path.exists(D.daily_path(root, coll.key, year, m)):
            raise D.NotReady(f"daily file {year}-{m:02d} missing")
    vs, t0, part, o = VARIABLES[coll.key], time.time(), D.part_name(path), None
    native = _native(coll, root, year, [v for v in vs if v.monthly == "native"], today)
    try:
        with netCDF4.Dataset(D.daily_path(root, coll.key, year, months[0])) as ds:
            lat, lon = np.asarray(ds["latitude"][:]), np.asarray(ds["longitude"][:])
        first = [dt.date(year, m, 1) for m in months]
        o = D.create(part, lat, lon, first, [(d, d + dt.timedelta(monthrange(d.year, d.month)[1])) for d in first],
                     "first day of the month 00 UTC", vs, attrs,
                     {"title": f"{coll.title} monthly surface fields", **D.source_attrs(coll),
                      "missing_days": f"per grid cell, a value needs at most {ca.MAX_MISSING_DAYS} missing days "
                                      "(not for variables whose monthly_rule is the CM SAF monthly mean)",
                      "climagg_version": ca.__version__})
        for i, m in enumerate(months):
            with netCDF4.Dataset(D.daily_path(root, coll.key, year, m)) as ds:
                for v in vs:
                    a = compute(coll, root, year, m, v, native, ds)
                    if a is not None:
                        o[v.name][i] = np.ma.masked_invalid(D.bitround(a, v.bits))
        o.close()
        os.replace(part, path)
    finally:
        for d in native.values():
            if d is not None:
                d.close()
        if o is not None and o.isopen():
            o.close()
        if os.path.exists(part):
            os.remove(part)
    log(f"{os.path.basename(path)}: {len(vs)} variables, {len(months)} months, {time.time() - t0:.0f} s, "
        f"{os.path.getsize(path) / 1e6:.0f} MB")
    return 1


def check_year(coll, root, year, log=print, today=None) -> list:
    months, path, probs = D.months_ready(coll, year, today), monthly_path(root, coll.key, year), []
    if not months:
        return []
    if not os.path.exists(path):
        return [f"MISSING {path}"]
    vs, name = VARIABLES[coll.key], os.path.basename(path)
    native = _native(coll, root, year, vs, today)
    try:
        with netCDF4.Dataset(path) as ds:
            t = netCDF4.num2date(ds["time"][:], ds["time"].units, ds["time"].calendar)
            if [(x.year, x.month, x.day) for x in t] != [(year, m, 1) for m in months]:
                return [f"{name}: time axis"]
            i = int(np.random.default_rng(year).integers(len(months)))
            m, n = months[i], monthrange(year, months[i])[1]
            with netCDF4.Dataset(D.daily_path(root, coll.key, year, m)) as dds:
                for v in vs:
                    a, b = D.read(ds, v.name, i, 1), compute(coll, root, year, m, v, native, dds)
                    b = np.full_like(a, np.nan) if b is None else b
                    if not np.allclose(a, b, rtol=2.0 ** -v.bits, atol=1e-6, equal_nan=True):
                        probs.append(f"{name}: {v.name} {year}-{m:02d} differs when recomputed")
            for v in vs:                                        # against CM SAF, all months
                if v.monthly == "native" or native[v.code] is None:
                    continue
                if v.layer not in native[v.code].variables:
                    log(f"  {v.name}: no {v.layer} in the CM SAF monthly file, not compared")
                    continue
                d, ref, only_ours, only_theirs, size = [], [], 0, 0, 0
                for i, m in enumerate(months):
                    b = native_value(native[v.code], v, m, monthrange(year, m)[1])
                    if b is None:
                        continue
                    a = D.read(ds, v.name, i, 1)
                    fa, fb = np.isfinite(a), np.isfinite(b)
                    only_ours += int((fa & ~fb).sum())
                    only_theirs += int((fb & ~fa).sum())
                    size += a.size
                    ok = fa & fb
                    if ok.any():
                        d.append(float(np.mean(np.abs(a[ok] - b[ok]))))
                        ref.append(float(np.mean(np.abs(b[ok]))))
                if not d:
                    log(f"  {v.name}: no common cells with the CM SAF monthly means")
                    continue
                rel = np.mean(d) / max(np.mean(ref), 1e-12)
                log(f"  {v.name}: mean abs. difference from CM SAF monthly means {100 * rel:.2f} %; "
                    f"cells only here {100 * only_ours / size:.1f} %, only CM SAF {100 * only_theirs / size:.1f} %")
                if rel > 0.05 and v.code in ("SIS", "SID", "SDU", "CFC", "OLR"):
                    probs.append(f"{name}: {v.name} differs {100 * rel:.1f} % from the CM SAF monthly means")
    finally:
        for d in native.values():
            if d is not None:
                d.close()
    return probs


def main(argv=None, today=None):
    a, coll, root, year = D.setup(D.parser(__doc__), argv, today)
    need_climagg()
    say = lambda s: print(s, flush=True)
    n, probs = 0, []
    try:
        if a.check:
            probs = check_year(coll, root, year, say, today)
        else:
            n = build_year(coll, root, year, a.overwrite, say, today)
    except (RuntimeError, OSError, KeyError, IndexError) as e:
        probs = [f"{type(e).__name__}: {e}"]
    for p in probs:
        print("  PROBLEM " + p)
    print(f"{'CHECK' if a.check else 'monthly'} {coll.key} {year}: "
          + (f"{len(probs)} PROBLEMS" if probs else "OK") + ("" if a.check else f", {n} files written"))
    return 1 if probs else 0


if __name__ == "__main__":
    sys.exit(main())
