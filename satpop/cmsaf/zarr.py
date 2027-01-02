"""Zarr (anemoi) stores of the SARAH-3 and CLARA-A3 files, for the WeatherGenerator.

    python3 -m satpop.cmsaf.zarr sarah3 list
    python3 -m satpop.cmsaf.zarr sarah3 stats [--dry-run]       # when all decades are built
    python3 -m satpop.cmsaf.zarr sarah3 wg 0000 | wg monthly
    (used by the job script) recipe | paths | loaded | check | count   <0000|monthly> <period>

Built with sge/submit_cmsaf_zarr.sh in the anemoi environment. Under <archive>/zarr:

  daily/0000/<ds>-<grid>-bigeu-daily-0000-<Y0>-<Y1>-v1.zarr     one store per decade, Zarr v3
  monthly/<ds>-<grid>-bigeu-monthly-<first>-<last>-v1.zarr      daily axis with data on the 1st,
                                                                Zarr v2 as built by anemoi
As the ERA5 / NORA3 stores (after gradpop/post/zarr.py and monthly_zarr.py, 38de42e), but:
  - missing values are NaN (allow_nans). The WeatherGenerator replaces missing input by its
    mask value and leaves missing targets out of the loss;
  - statistics use the values that exist. `count` reads a finished daily store completely,
    writes the number of values of each variable (decade_count) and compares anemoi's
    statistics; `stats` needs these counts to combine the decades;
  - days without any data are in the store (all NaN), they are not "missing dates";
  - constants: z and lsm of ERA5, interpolated (coarse at 0.05 deg), and for SARAH-3 vza, the
    viewing zenith angle of Meteosat.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from satpop import paths
from satpop.cmsaf import daily as D
from satpop.cmsaf import monthly as M
from satpop.cmsaf import physics
from satpop.cmsaf.catalog import COLLECTIONS
from satpop.cmsaf.products import VARIABLES

LAST_MONTH = "2026-11"                    # last month in the stores: move on when the archive grows
STATS_END = dt.date(2025, 12, 31)
DECADE_FIRST = 1981                       # decades 1981-1990, ...; the first store starts earlier or later
GRID = {"sarah3": "0p05", "clara3": "0p25"}
CONSTANTS = {"sarah3": ("z", "lsm", "vza"), "clara3": ("z", "lsm")}
FORCINGS = ("cos_julian_day", "sin_julian_day", "cos_latitude", "sin_latitude", "cos_longitude", "sin_longitude")
COMPRESSOR = {"name": "blosc", "configuration": {"cname": "zstd", "clevel": 3, "shuffle": "bitshuffle"}}
SHARD = 10
STATS = ("mean", "stdev", "minimum", "maximum")
ERA5_CONST = "/lustre/storeB/project/metkl/senorge2/archive/era5/original_bigeu/nc/const"


def last_month():
    y, m = (os.environ.get("SATPOP_ZARR_LAST") or LAST_MONTH).split("-")      # variable: tests
    return dt.date(int(y), int(m), 1)


@dataclass(frozen=True)
class Store:
    ds: str
    root: str            # archive of the dataset
    kind: str            # "0000" or "monthly"
    label: str
    start: dt.date
    end: dt.date         # daily: last day; monthly: 1st of the last month

    @property
    def zroot(self):
        return Path(self.root) / "zarr"

    @property
    def name(self):
        what = "monthly" if self.kind == "monthly" else f"daily-{self.kind}"
        return f"{self.ds}-{GRID[self.ds]}-bigeu-{what}-{self.label}-v1"

    @property
    def folder(self):
        return "monthly" if self.kind == "monthly" else f"daily/{self.kind}"

    @property
    def path(self):
        return self.zroot / self.folder / f"{self.name}.zarr"

    @property
    def build(self):
        return self.zroot / "build" / self.folder / f"{self.name}.zarr"

    @property
    def recipe(self):
        return self.zroot / "recipes" / f"{self.name}.yaml"

    @property
    def stats_end(self):
        return min(self.end, STATS_END if self.kind != "monthly" else STATS_END.replace(day=1))

    def days(self):
        return [self.start + dt.timedelta(k) for k in range((self.end - self.start).days + 1)]

    def data_days(self):
        return [d for d in self.days() if self.kind != "monthly" or d.day == 1]

    def nc(self, d):
        return (M.monthly_path(self.root, self.ds, d.year) if self.kind == "monthly"
                else D.daily_path(self.root, self.ds, d.year, d.month))

    def variables(self):
        return [v.name for v in VARIABLES[self.ds] if v.daily or self.kind == "monthly"]

    @property
    def done(self):
        return (self.path / "zarr.json").exists() or (self.path / ".zattrs").exists()


def stores(ds, root, kind) -> list:
    first, last = COLLECTIONS[ds].first, last_month()
    if kind == "monthly":
        return [Store(ds, root, kind, f"{first:%Y%m}-{last:%Y%m}", first, last)]
    end = (last + dt.timedelta(32)).replace(day=1) - dt.timedelta(1)
    out = []
    for i, y in enumerate(range(DECADE_FIRST, end.year + 1, 10)):
        a = first if i == 0 else dt.date(y, 1, 1)
        out.append(Store(ds, root, kind, f"{a.year}-{y + 9}", a, min(dt.date(y + 9, 12, 31), end)))
    return out


def find(ds, root, kind, period) -> Store:
    for s in stores(ds, root, kind):
        if kind == "monthly" or period in (s.label, s.label[:4]):
            return s
    sys.exit(f"{ds}: no store {kind} {period}")


# ------------------------------------------------------------------------- constants
def bilinear(a, lat, lon, tlat, tlon):
    """Field a(lat, lon) at the target points; lat and lon regular, targets inside."""
    def weights(x, t):
        if x[0] > x[-1]:
            i, w = weights(x[::-1], t)
            return x.size - 2 - i, 1 - w
        i = np.clip(np.searchsorted(x, t, side="right") - 1, 0, x.size - 2)
        w = (t - x[i]) / (x[i + 1] - x[i])
        if np.any(w < -1e-6) or np.any(w > 1 + 1e-6):
            raise ValueError("target points outside the source grid")
        return i, w
    (i, wi), (j, wj) = weights(np.asarray(lat, float), tlat), weights(np.asarray(lon, float), tlon)
    wi = wi[:, None]
    return ((1 - wi) * ((1 - wj) * a[np.ix_(i, j)] + wj * a[np.ix_(i, j + 1)])
            + wi * ((1 - wj) * a[np.ix_(i + 1, j)] + wj * a[np.ix_(i + 1, j + 1)]))


def invariant_file(s: Store) -> Path:
    """z, lsm (and vza) on the grid of the dataset, with a time axis of one date."""
    import netCDF4
    out = s.zroot / "aux" / f"{s.ds}_invariant_for_anemoi.nc"
    if out.exists():
        return out
    with netCDF4.Dataset(s.nc(s.start)) as ds:
        lat, lon = np.asarray(ds["latitude"][:]), np.asarray(ds["longitude"][:])
    const = os.environ.get("SATPOP_ERA5_CONST") or ERA5_CONST
    fields = {}
    for n, unit in (("z", "m2 s-2"), ("lsm", "1")):
        with netCDF4.Dataset(f"{const}/era5_const_{n}.nc") as ds:
            a = np.ma.filled(ds[n][:].astype("f8"), np.nan)
            a = a.reshape(a.shape[-2:])
            fields[n] = (bilinear(a, ds["latitude"][:], ds["longitude"][:], lat, lon), unit,
                         "ERA5, bilinear interpolation from 0.25 deg")
    if "vza" in CONSTANTS[s.ds]:
        fields["vza"] = (physics.view_zenith(lat[:, None], lon[None, :]), "degree",
                         "viewing zenith angle of a satellite at 0 degrees east")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = D.part_name(str(out))
    with netCDF4.Dataset(tmp, "w") as o:
        for d, v in (("time", [D.num(s.start)]), ("latitude", lat), ("longitude", lon)):
            o.createDimension(d, len(v))
            c = o.createVariable(d, "f8", (d,))
            c.setncatts({**D.TIME, "standard_name": "time"} if d == "time" else
                        {"standard_name": d, "units": "degrees_north" if d == "latitude" else "degrees_east"})
            c[:] = v
        for n, (a, unit, text) in fields.items():
            if not np.isfinite(a).all():
                raise ValueError(f"constant {n} has missing values")
            c = o.createVariable(n, "f4", ("time", "latitude", "longitude"), zlib=True)
            c.setncatts({"units": unit, "comment": text})
            c[0] = a
    os.replace(tmp, out)
    return out


# ---------------------------------------------------------------------------- recipe
def recipe_text(s: Store, invariant: Path) -> str:
    coll, monthly = COLLECTIONS[s.ds], s.kind == "monthly"
    if monthly:
        nc = f"{s.root}/monthly/sfc/{s.ds}_monthly_sfc_" + "{date:strftime(%Y)}.nc"
        missing = "  missing:\n" + "\n".join(f"    - {d}T00:00:00" for d in s.days() if d.day != 1) + "\n"
        what = ("Monthly fields. Daily time axis with data on the 1st of each month 00 UTC; all other days "
                "are missing on purpose.")
    else:
        nc = (f"{s.root}/daily/{s.kind}/sfc/" + "{date:strftime(%Y)}/" + f"{s.ds}_daily_{s.kind}_sfc_"
              + "{date:strftime(%Y%m)}.nc")
        missing, what = "", "Daily values of the calendar day (definition 0000)."
    return f"""# Anemoi recipe written by satpop.cmsaf.zarr. Do not edit: regenerate.
description: |
  EUMETSAT CM SAF {coll.title} (doi:{coll.doi}), box bigeu, native grid {coll.spacing} deg.
  {what} {s.start} to {s.end}.
  Missing values are NaN. Constant fields {", ".join(CONSTANTS[s.ds])}; forcings computed by anemoi.

name: {s.name}

dates:
  start: {s.start}T00:00:00
  end: {s.end}T00:00:00
  frequency: 24h
{missing}
build:
  group_by: {"monthly" if monthly else 4}
  allow_nans: true

output:
  chunking: {{dates: 1}}
  compressors: {json.dumps([COMPRESSOR])}

statistics:
  start: {s.start}T00:00:00
  end: {s.stats_end}T00:00:00

input:
  join:
    - netcdf:
        path: {nc}
    - repeated_dates:
        mode: constant
        date: {COLLECTIONS[s.ds].first}T00:00:00
        source:
          netcdf:
            path: {invariant}
    - forcings:
        template: ${{input.join.0.netcdf}}
        param: [{", ".join(FORCINGS)}]
"""


def cmd_recipe(s, a):
    absent = sorted({p for d in s.data_days() if not os.path.exists(p := s.nc(d))})
    if absent:
        sys.exit(f"{s.name}: {len(absent)} input files missing, first {absent[0]}")
    inv = invariant_file(stores(s.ds, s.root, "0000")[0])
    s.recipe.parent.mkdir(parents=True, exist_ok=True)
    s.recipe.write_text(recipe_text(s, inv))
    print(s.recipe)


def cmd_paths(s, a):
    print(f"NAME={s.name}\nRECIPE={s.recipe}\nBUILD={s.build}\nFINAL={s.path}\n"
          f"TMPFINAL={s.path.parent / '.tmp' / s.path.name}\nROOT={s.zroot}\nSHARD={SHARD}")


def cmd_loaded(s, a):
    """Are all chunks of the dates with data written? (before finalise)"""
    meta = json.loads((s.build / "data" / ".zarray").read_text())
    shape, chunks = meta["shape"], meta["chunks"]
    need = int(np.prod([-(-x // c) for x, c in zip(shape[1:], chunks[1:])]))
    count = np.zeros(shape[0], dtype=int)
    for f in (s.build / "data").iterdir():
        p = f.name.split(".")
        if len(p) == len(shape) and all(x.isdigit() for x in p):
            count[int(p[0])] += 1
    want = set(s.data_days())
    bad = [d for d, c in zip(s.days(), count) if (c < need if d in want else c > 0)]
    print(f"{s.build}: {len(want)} dates x {need} chunks; not as expected: {len(bad)} "
          + " ".join(map(str, bad[:10])))
    ok = not bad and len(count) == len(s.days())
    print(f"LOADED {s.name}: {'OK' if ok else 'NO'}")
    return 0 if ok else 1


# ----------------------------------------------------------------------------- check
def cmd_check(s, a):
    """Dates, variables and a few dates of values against the NetCDF files."""
    import netCDF4
    from anemoi.datasets import open_dataset
    path = Path(a.path) if a.path else s.path
    ds, probs = open_dataset(str(path)), []
    dates = list(ds.dates.astype("datetime64[D]").astype(object))
    if dates != s.days():
        probs.append(f"dates {dates[0]}..{dates[-1]} ({len(dates)})")
    want = set(s.data_days())
    if {dates[i] for i in ds.missing} != {d for d in s.days() if d not in want}:
        probs.append(f"{len(ds.missing)} missing dates, expected {len(s.days()) - len(want)}")
    expect = {*s.variables(), *CONSTANTS[s.ds], *FORCINGS}
    if set(ds.variables) != expect:
        probs.append(f"variables differ: {sorted(set(ds.variables) ^ expect)}")
    tv = ds.typed_variables
    probs += [f"{n} is not constant in time" for n in CONSTANTS[s.ds] if n in tv and not tv[n].is_constant_in_time]
    probs += [f"{n} is not a computed forcing" for n in FORCINGS if n in tv and not tv[n].is_computed_forcing]
    for k in STATS:
        bad = [n for n, x in zip(ds.variables, ds.statistics[k]) if not np.isfinite(x)]
        if bad:
            probs.append(f"statistics {k} not finite: {bad}")
    rng, days = np.random.default_rng(0), sorted(want)
    picks = sorted({0, len(days) - 1, *rng.integers(0, len(days), 4).tolist()})
    for i in picks:
        d = days[i]
        row = ds[dates.index(d)][:, 0, :]
        k = d.month - 1 if s.kind == "monthly" else d.day - 1      # files start in January / on day 1
        with netCDF4.Dataset(s.nc(d)) as nc:
            for v in s.variables():
                ref = np.ma.filled(nc[v][k].astype("f4"), np.nan).ravel()
                if not np.array_equal(row[ds.variables.index(v)], ref, equal_nan=True):
                    probs.append(f"{d} {v}: values differ from {s.nc(d)}")
        for v in (*CONSTANTS[s.ds], *FORCINGS):
            if not np.isfinite(row[ds.variables.index(v)]).all():
                probs.append(f"{d} {v}: missing values")
    print(f"{path}: {len(ds.variables)} variables, {len(want)} dates with data, {ds.shape[-1]} points; "
          f"{len(picks)} dates compared")
    print(f"CHECK {s.name}: " + (f"{len(probs)} PROBLEMS" if probs else "OK"))
    for p in probs[:50]:
        print("  " + p)
    return 1 if probs else 0


# ------------------------------------------------------------------------ statistics
def cmd_count(s, a):
    """Read all dates of the statistics period; write decade_count; compare mean and stdev."""
    import zarr
    g = zarr.open_group(str(a.path or s.path), mode="r+")
    data, n = g["data"], (s.stats_end - s.start).days + 1
    nv = data.shape[1]
    cnt, tot, sq = np.zeros(nv, np.int64), np.zeros(nv), np.zeros(nv)
    lo, hi = np.full(nv, np.inf), np.full(nv, -np.inf)
    ref = np.asarray(g["decade_mean"][:] if "decade_mean" in g else g["mean"][:], float)   # shift: accuracy
    for i in range(n):                                  # one date at a time: memory
        x = np.asarray(data[i:i + 1], np.float64) - ref[None, :, None, None]
        ok = np.isfinite(x)
        cnt += ok.sum(axis=(0, 2, 3))
        x0 = np.where(ok, x, 0)
        tot += x0.sum(axis=(0, 2, 3))
        sq += (x0 ** 2).sum(axis=(0, 2, 3))
        lo = np.minimum(lo, np.where(ok, x, np.inf).min(axis=(0, 2, 3)))
        hi = np.maximum(hi, np.where(ok, x, -np.inf).max(axis=(0, 2, 3)))
    probs, names = [], list(g.attrs["variables"])
    if (cnt == 0).any():
        probs.append(f"no value at all: {[v for v, c in zip(names, cnt) if c == 0]}")
    c = np.maximum(cnt, 1)
    sd = np.sqrt(np.maximum(sq / c - (tot / c) ** 2, 0))
    pre = "decade_" if "decade_mean" in g else ""
    own = {k: np.asarray(g[pre + k][:], float) for k in STATS}
    scale = np.maximum(own["stdev"], 1e-6 * np.maximum(np.abs(own["mean"]), 1e-12))
    for k, x in (("mean", ref + tot / c), ("stdev", sd), ("minimum", ref + lo), ("maximum", ref + hi)):
        bad = np.abs(x - own[k]) > 1e-3 * scale + 1e-6 * np.abs(own[k])
        probs += [f"{v}: {k} {own[k][i]:.6g} in the store, {x[i]:.6g} recomputed"
                  for i, v in enumerate(names) if bad[i] and cnt[i]]
    if not probs:
        if "decade_count" in g:
            g["decade_count"][:] = cnt
        else:
            g.create_array("decade_count", data=cnt)
    full = n * data.shape[2] * data.shape[3]
    print("  values present: " + ", ".join(f"{v} {100 * x / full:.1f} %" for v, x in zip(names, cnt)
                                            if v not in FORCINGS and v not in CONSTANTS[s.ds]))
    print(f"COUNT {s.name}: " + (f"{len(probs)} PROBLEMS" if probs else "OK"))
    for p in probs:
        print("  " + p)
    return 1 if probs else 0


def combine(parts):
    """Combine (statistics, counts) of disjoint periods; counts differ between variables."""
    n = np.array([c for _, c in parts], float)
    mean, sd = (np.array([p[k] for p, _ in parts]) for k in ("mean", "stdev"))
    N = n.sum(axis=0)
    m = (n * mean).sum(axis=0) / N
    return {"mean": m, "stdev": np.sqrt((n * (sd ** 2 + (mean - m) ** 2)).sum(axis=0) / N),
            "minimum": np.min([p["minimum"] for p, _ in parts], axis=0),
            "maximum": np.max([p["maximum"] for p, _ in parts], axis=0)}


def cmd_stats(ds, root, a):
    """Statistics of the whole record, written into every daily store (own ones: decade_*)."""
    import zarr
    ss = stores(ds, root, "0000")
    absent = [s.name for s in ss if not s.done]
    if absent:
        sys.exit(f"not built yet: {' '.join(absent)}")
    parts, names = [], None
    for s in ss:
        g = zarr.open_group(str(s.path), mode="r")
        if "decade_count" not in g:
            sys.exit(f"{s.name}: no decade_count (run count)")
        pre = "decade_" if "decade_mean" in g else ""
        parts.append(({k: np.asarray(g[pre + k][:], float) for k in STATS}, np.asarray(g["decade_count"][:])))
        if names not in (None, list(g.attrs["variables"])):
            sys.exit(f"{s.name}: variables differ")
        names = list(g.attrs["variables"])
    tot = combine(parts)
    print(f"{ds}: statistics {ss[0].start}..{ss[-1].stats_end} from {len(ss)} stores")
    for v, m, sd in zip(names, tot["mean"], tot["stdev"]):
        print(f"   {v:16s} mean {m: .4g}  stdev {sd:.4g}")
    if a.dry_run:
        return 0
    for s, (own, _) in zip(ss, parts):
        g = zarr.open_group(str(s.path), mode="r+")
        if "decade_mean" not in g:
            for k in STATS:
                g.create_array(f"decade_{k}", data=own[k])
            g.attrs.update(decade_statistics_start_date=f"{s.start}T00:00:00",
                           decade_statistics_end_date=f"{s.stats_end}T00:00:00")
        for k in STATS:
            g[k][:] = tot[k]
        g.attrs.update(statistics_start_date=f"{ss[0].start}T00:00:00",
                       statistics_end_date=f"{ss[-1].stats_end}T00:00:00",
                       statistics_comment=f"combined from the {len(ss)} daily stores {ss[0].label} to "
                                          f"{ss[-1].label}, weighted with the number of values; the "
                                          "store's own statistics are in decade_*")
        print(f"   written into {s.path}")
    return 0


# --------------------------------------------------------------------- list, WG, main
def cmd_list(ds, root, a):
    for kind in ("0000", "monthly"):
        for s in stores(ds, root, kind):
            state, extra = ("done" if s.done else "building" if s.build.exists() else "missing"), ""
            if s.done and kind != "monthly":
                import zarr
                g = zarr.open_group(str(s.path), mode="r")
                extra = (f"counted {'yes' if 'decade_count' in g else 'NO'}, statistics "
                         f"{g.attrs['statistics_start_date'][:10]}..{g.attrs['statistics_end_date'][:10]}")
            print(f"{kind:7s} {s.label}  {s.start}..{s.end}  {state:8s} {extra}  {s.path}")


def cmd_wg(ds, root, a):
    ss = [s for s in stores(ds, root, a.kind) if s.done or a.all]
    if not ss:
        sys.exit("no store built yet (--all to list them anyway)")
    ps = [str(Path(a.dir) / s.path.name) if a.dir else str(s.path) for s in ss]
    data = (f"    dataset : {ps[0]}" if len(ps) == 1
            else "    dataset :\n      concat :\n" + "\n".join(f"        - {p}" for p in ps))
    geo = ", ".join(f"'{x}'" for x in (*CONSTANTS[ds], "cos_latitude", "sin_latitude", "cos_longitude",
                                        "sin_longitude", "cos_julian_day", "sin_julian_day"))
    if a.kind == "monthly":
        s = ss[0]
        print(f"""# Monthly stream: daily axis, data on the 1st of each month. In training_config use
#   time_window_len = time_window_step = forecast.time_step = 24:00:00, num_steps 0, offset 0,
#   data_loading.drop_samples_with_missing: "all_sources"
#   start_date: {s.start - dt.timedelta(1)}T00:00, end_date: {s.end + dt.timedelta(2)}T00:00
#   samples_per_mini_epoch <= {len(s.data_days())} (number of months).""")
    name = {"sarah3": "SARAH3", "clara3": "CLARA3"}[ds]
    print(f"""{name}_bigeu_{'monthly' if a.kind == 'monthly' else 'daily_' + a.kind} :
  type : anemoi
  anemoi_config :
{data}
  frequency : 24:00:00
  geoinfo_channels : [{geo}]""")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset", choices=sorted(COLLECTIONS))
    ap.add_argument("--root", help="archive (default: senorge2's)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    one = {"recipe": cmd_recipe, "paths": cmd_paths, "loaded": cmd_loaded, "check": cmd_check, "count": cmd_count}
    for c in one:
        q = sub.add_parser(c)
        q.add_argument("kind", choices=("0000", "monthly"))
        q.add_argument("period", nargs="?", default="")
        q.add_argument("--path")
    sub.add_parser("list")
    sub.add_parser("stats").add_argument("--dry-run", action="store_true")
    q = sub.add_parser("wg")
    q.add_argument("kind", choices=("0000", "monthly"))
    q.add_argument("--all", action="store_true")
    q.add_argument("--dir")
    a = ap.parse_args(argv)
    root = a.root or paths.archive(a.dataset)
    if a.cmd in one:
        return one[a.cmd](find(a.dataset, root, a.kind, a.period), a) or 0
    return {"list": cmd_list, "stats": cmd_stats, "wg": cmd_wg}[a.cmd](a.dataset, root, a) or 0


if __name__ == "__main__":
    sys.exit(main())
