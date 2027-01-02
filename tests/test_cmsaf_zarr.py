"""Zarr stores: layout, constants, statistics; and a real build with the job script (anemoi venv)."""
import datetime as dt
import os
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np
import pytest

from satpop.cmsaf import daily as D
from satpop.cmsaf import monthly as M
from satpop.cmsaf import physics
from satpop.cmsaf import zarr as Z
from satpop.cmsaf.products import VARIABLES

REPO = Path(__file__).resolve().parents[1]
NY, NX = 6, 8
LAT, LON = 64.875 - 0.25 * np.arange(NY), 4.125 + 0.25 * np.arange(NX)


def test_stores():
    s = Z.stores("sarah3", "/a", "0000")
    assert [x.label for x in s] == ["1983-1990", "1991-2000", "2001-2010", "2011-2020", "2021-2030"]
    assert s[0].start == dt.date(1983, 1, 1) and s[-1].end == dt.date(2026, 11, 30)
    assert s[-1].stats_end == dt.date(2025, 12, 31) and s[1].stats_end == dt.date(2000, 12, 31)
    assert sum(len(x.days()) for x in s) == (dt.date(2026, 11, 30) - dt.date(1983, 1, 1)).days + 1
    assert Z.stores("clara3", "/a", "0000")[0].label == "1979-1990"
    m, = Z.stores("sarah3", "/a", "monthly")
    assert m.name == "sarah3-0p05-bigeu-monthly-198301-202611-v1" and len(m.data_days()) == 527


def test_bilinear():
    lat, lon = np.arange(85, 29.9, -0.25), np.arange(-30, 65.1, 0.25)
    f = 3 * lat[:, None] - 2 * lon[None, :] + 0.1 * lat[:, None] * lon[None, :]
    a, b = np.array([84.875, 60.01, 30.0]), np.array([-30.0, 10.3, 64.875])
    np.testing.assert_allclose(Z.bilinear(f, lat, lon, a, b), 3 * a[:, None] - 2 * b + 0.1 * a[:, None] * b)
    with pytest.raises(ValueError):
        Z.bilinear(f, lat, lon, np.array([85.2]), b)


def test_combine_with_different_counts():
    rng = np.random.default_rng(1)
    x = [rng.normal(i, 1 + i, (500 * (i + 1), 2)) for i in range(3)]
    for a in x:
        a[rng.random(a.shape) < 0.3] = np.nan
    x[1][:400, 1] = np.nan
    part = lambda a: ({"mean": np.nanmean(a, 0), "stdev": np.nanstd(a, 0), "minimum": np.nanmin(a, 0),
                       "maximum": np.nanmax(a, 0)}, np.isfinite(a).sum(0))
    got, want = Z.combine([part(a) for a in x]), part(np.concatenate(x))[0]
    for k in Z.STATS:
        np.testing.assert_allclose(got[k], want[k])


# ------------------------------------------------------------------------- real build
def value(name, d):
    a = (sum(map(ord, name)) % 50 + np.arange(NY * NX).reshape(NY, NX) + 10 * np.sin(d.toordinal())).astype("f4")
    a[:, -1] = np.nan                                                  # never seen
    if d == dt.date(1983, 2, 3):
        a[:] = np.nan                                                  # a day without data
    return a


def write_files(root, ds, last):
    """Daily and monthly product files from the first month of the dataset to `last`."""
    d0, ms = dt.date(1983, 1, 1), []
    while d0 <= last:
        ms.append(d0)
        d0 = (d0 + dt.timedelta(32)).replace(day=1)
    vs = VARIABLES[ds]
    for m in ms:
        days = [m + dt.timedelta(k) for k in range(((m + dt.timedelta(32)).replace(day=1) - m).days)]
        o = D.create(D.daily_path(root, ds, m.year, m.month), LAT, LON, days,
                     [(d, d + dt.timedelta(1)) for d in days], "t", [v for v in vs if v.daily], lambda v: {}, {})
        for v in vs:
            if v.daily:
                for k, d in enumerate(days):
                    o[v.name][k] = np.ma.masked_invalid(value(v.name, d))
        o.close()
    for y in sorted({m.year for m in ms}):
        mm = [m for m in ms if m.year == y]
        o = D.create(M.monthly_path(root, ds, y), LAT, LON, mm, [(d, d) for d in mm], "t", vs, lambda v: {}, {})
        for v in vs:
            for k, d in enumerate(mm):
                o[v.name][k] = np.ma.masked_invalid(value(v.name, d))
        o.close()


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """Two small 'decades' and the monthly store, built with the job script, step by step."""
    pytest.importorskip("anemoi.datasets")
    tmp = tmp_path_factory.mktemp("zarr")
    root, const = str(tmp / "arc"), tmp / "const"
    const.mkdir()
    write_files(root, "sarah3", dt.date(1983, 4, 1))
    lat, lon = np.arange(85, 29.9, -0.25), np.arange(-30, 65.1, 0.25)
    for n in ("z", "lsm"):
        with netCDF4.Dataset(const / f"era5_const_{n}.nc", "w") as ds:
            for d, v in (("latitude", lat), ("longitude", lon)):
                ds.createDimension(d, v.size)
                ds.createVariable(d, "f8", (d,))[:] = v
            ds.createVariable(n, "f4", ("latitude", "longitude"))[:] = lat[:, None] * (100 if n == "z" else 0.01)
    (tmp / "profile").write_text("")
    env = {**os.environ, "SATPOP_ZARR_LAST": "1983-04", "SATPOP_ERA5_CONST": str(const), "SATPOP_REPO": str(REPO),
           "SATPOP_ANEMOI_PROFILE": str(tmp / "profile"), "SATPOP_ZARR_ARGS": f"--root {root}",
           "PATH": f"{Path(sys.executable).parent}:{os.environ['PATH']}"}

    def step(*args, task="1"):
        r = subprocess.run(["bash", str(REPO / "sge/run_cmsaf_zarr.sh"), *args], env={**env, "SGE_TASK_ID": task})
        logs = sorted((Path(root) / "zarr/logs").glob("*.log"), key=os.path.getmtime)
        assert r.returncode == 0, logs[-1].read_text()[-4000:] if logs else "no log"

    for kind, period in (("0000", "1983"), ("monthly", "")):
        step("init", "sarah3", kind, period, "2")
        for t in "12":
            step("load", "sarah3", kind, period, "2", task=t)
        step("final", "sarah3", kind, period)
    os.environ["SATPOP_ZARR_LAST"] = "1983-04"
    yield root
    del os.environ["SATPOP_ZARR_LAST"]


def test_daily_store(built, capsys):
    import zarr
    from anemoi.datasets import open_dataset
    s, = Z.stores("sarah3", built, "0000")
    assert s.done and not s.build.exists()
    ds = open_dataset(str(s.path))
    assert ds.shape == (120, 12 + 3 + 6, 1, NY * NX) and not ds.missing
    i = ds.variables.index
    np.testing.assert_array_equal(ds[40][i("dni"), 0], value("dni", dt.date(1983, 2, 10)).ravel())
    assert np.isnan(ds[33][i("ssrd")]).all()                           # the day without data is there
    np.testing.assert_allclose(ds[0][i("z"), 0].reshape(NY, NX)[:, 0], LAT * 100, rtol=1e-5)
    np.testing.assert_allclose(ds[0][i("vza"), 0].reshape(NY, NX),
                               physics.view_zenith(LAT[:, None], LON[None, :]), rtol=1e-5)
    all_ = np.stack([value("cal", s.start + dt.timedelta(k)) for k in range(120)])
    assert ds.statistics["mean"][i("cal")] == pytest.approx(np.nanmean(all_), rel=1e-5)
    g = zarr.open_group(str(s.path), mode="r")
    n = dict(zip(g.attrs["variables"], g["decade_count"][:]))
    assert n["cal"] == np.isfinite(all_).sum() and n["z"] == 120 * NY * NX
    assert Z.main(["sarah3", "--root", built, "stats"]) == 0
    assert Z.main(["sarah3", "--root", built, "stats"]) == 0           # can be repeated
    assert open_dataset(str(s.path)).statistics["mean"][i("cal")] == pytest.approx(np.nanmean(all_), rel=1e-5)
    capsys.readouterr()
    Z.main(["sarah3", "--root", built, "list"])
    Z.main(["sarah3", "--root", built, "wg", "0000"])
    out = capsys.readouterr().out
    assert "counted yes" in out and "SARAH3_bigeu_daily_0000" in out and "'vza'" in out


def test_monthly_store(built):
    from anemoi.datasets import open_dataset
    s, = Z.stores("sarah3", built, "monthly")
    ds = open_dataset(str(s.path))
    assert s.done and len(ds.dates) == 91 and len(ds.missing) == 91 - 4
    np.testing.assert_array_equal(ds[59][ds.variables.index("sdu"), 0], value("sdu", dt.date(1983, 3, 1)).ravel())


def test_check_and_count_find_damage(built, capsys):
    import zarr
    s, = Z.stores("sarah3", built, "0000")
    g = zarr.open_group(str(s.path), mode="r+")
    k = list(g.attrs["variables"]).index("dal")
    keep = g["data"][0]
    bad = keep.copy()
    bad[k] = bad[k] + 1000
    g["data"][0] = bad
    try:
        assert Z.main(["sarah3", "--root", built, "check", "0000", "1983"]) == 1
        assert Z.main(["sarah3", "--root", built, "count", "0000", "1983"]) == 1
        assert "dal: values differ" in capsys.readouterr().out
    finally:
        g["data"][0] = keep
    assert Z.main(["sarah3", "--root", built, "check", "0000", "1983"]) == 0


def test_recipe_needs_all_files(built, monkeypatch):
    monkeypatch.setenv("SATPOP_ZARR_LAST", "1983-05")
    with pytest.raises(SystemExit, match="input files missing"):
        Z.main(["sarah3", "--root", built, "recipe", "0000", "1983"])
