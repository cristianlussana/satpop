"""What is in the archive: done, missing, dates without data; resubmit lines.

    python3 -m satpop.cmsaf.check --dataset sarah3 [--freq daily monthly] [--year 2020] [--deep]

The share of missing cells of each date is compared with the usual share of the variable;
a date that is much emptier than the others is listed. --deep also reads every finished
file completely (time axis, grid, all data: finds damaged files); slow, so use --year.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys

import netCDF4
import numpy as np

from satpop import paths
from satpop.cmsaf.catalog import COLLECTIONS
from satpop.cmsaf.download import FREQS, SLOTS, task_years, units

EMPTIER = 0.25                  # list a date whose missing share exceeds the median by this


def ranges(numbers) -> str:
    """'2-4 7' for 2 3 4 7."""
    out, ns = [], sorted(numbers)
    for n in ns:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return " ".join(str(a) if a == b else f"{a}-{b}" for a, b in out)


def deep(u, root):
    probs = []
    with netCDF4.Dataset(u.path(root)) as ds:
        per = SLOTS if u.freq == "30min" else 1
        t = netCDF4.num2date(ds["time"][::per], ds["time"].units, "standard")
        if [(x.year, x.month, x.day) for x in t] != [(d.year, d.month, d.day) for d in u.dates]:
            probs.append("time axis")
        lat, lon = ds["lat"][:], ds["lon"][:]
        n = round(1 / u.coll.spacing)
        north = min(65 if u.coll.key == "sarah3" else 85, 85)
        if (lat.size, lon.size) != ((north - 30) * n, 95 * n) or lat[0] < lat[-1]:
            probs.append(f"grid {lat.size} x {lon.size}")
        ds.set_auto_maskandscale(False)
        for n, v in ds.variables.items():
            if v.ndim == 3:
                try:
                    for k in range(v.shape[0]):
                        v[k]
                except (RuntimeError, OSError) as e:
                    probs.append(f"{n} cannot be read at time {k}: {e}")
    return probs


def main(argv=None, today=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--dataset", required=True, choices=sorted(COLLECTIONS))
    ap.add_argument("--freq", nargs="+", choices=FREQS, default=["daily", "monthly"])
    ap.add_argument("--root")
    ap.add_argument("--year", type=int, nargs="+", help="only these years")
    ap.add_argument("--deep", action="store_true")
    a = ap.parse_args(argv)
    coll, today = COLLECTIONS[a.dataset], today or dt.date.today()
    root = a.root or paths.archive(coll.key)
    tasks, todo, bad, nodata = task_years(coll, today.year), [], [], []
    shares, ndone, ntot, none, secs, size, nyears = {}, 0, 0, [], 0, 0, 0
    for i, y in enumerate(tasks, 1):
        if a.year and y not in a.year:
            continue
        us = [u for u in units(coll, y, a.freq, today=today)]
        fin = [u for u in us if u.is_done(root)]
        # the monthly means of the running year never get a done marker
        need = [u for u in us if u.complete]
        ndone, ntot = ndone + sum(u.complete for u in fin), ntot + len(need)
        left = [u for u in need if u not in fin]
        if left:
            todo.append(i)
            if len(left) == len(need):
                none.append(y)
            else:
                print(f"{y} (task {i}): {len(need) - len(left)} of {len(need)} files done; missing "
                      + " ".join(u.stem for u in left[:5]) + (" ..." if len(left) > 5 else ""))
        nyears += bool(us) and not left
        for u in fin:
            with open(u.done_path(root)) as f:
                m = json.load(f)
            secs, size = secs + m.get("seconds", 0), size + os.path.getsize(u.path(root))
            nodata += [f"{u.freq} {u.code} {d}" for d in m["missing_dates"]]
            for d, s in m["missing_share"].items():
                # the usual share depends on the season for CLARA: compare within a calendar month
                shares.setdefault((u.freq, u.code, d[5:7]), []).append((d, s))
            if a.deep:
                try:
                    p = deep(u, root)
                except (OSError, KeyError, RuntimeError) as e:
                    p = [repr(e)]
                bad += [f"{u.path(root)}: {x}" for x in p]
    emptier = []
    for (f, c, _), v in shares.items():
        med = float(np.median([s for _, s in v]))
        emptier += [f"{f} {c} {d}: {100 * s:.0f} % missing (usual {100 * med:.0f} %)"
                    for d, s in v if s > med + EMPTIER]
    if none:
        print(f"nothing done yet: {ranges(none)}")
    print(f"{coll.key} {' '.join(a.freq)}: {ndone} of {ntot} files done; {nyears} complete years; "
          f"{size / 1e9:.1f} GB; {secs / 3600:.1f} h of download time")
    for title, lst in (("dates without a product", nodata), ("dates with much less data", emptier),
                       ("damaged files", bad)):
        print(f"{title}: {len(lst)}")
        for x in sorted(lst)[:200]:
            print("  " + x)
    if todo:
        print("resubmit:")
        extra = "" if set(a.freq) == {"daily", "monthly"} else f",FREQ={a.freq[0]}"
        for r in ranges(todo).split():
            print(f"  qsub -t {r} -v DATASET={coll.key}{extra} sge/run_cmsaf.sh")
    return 1 if todo or bad else 0


if __name__ == "__main__":
    sys.exit(main())
