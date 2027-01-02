"""Daily and monthly products from a small synthetic archive."""
import datetime as dt
import os

import netCDF4
import numpy as np
import pytest

from satpop.cmsaf import daily as D
from satpop.cmsaf import monthly as M
from satpop.cmsaf.catalog import CLARA3, SARAH3
from satpop.cmsaf.download import units
from satpop.cmsaf.products import VARIABLES, is_total

TODAY = dt.date(2021, 4, 15)                    # January .. March 2021 are settled
NY, NX = 4, 5
LAT, LON = 64.5 - np.arange(NY), 4.5 + np.arange(NX)


def val(layer, day):
    """Native value: different per layer, cell and day; within the range of all layers."""
    return (20 + sum(map(ord, layer)) % 7 + np.arange(NY * NX).reshape(NY, NX) + (day.day % 5)).astype("f4")


def write_unit(root, u, gaps=()):
    """Original file of a unit with its done marker. gaps: (date, row or None) set to missing."""
    layers = sorted({v.layer for v in VARIABLES[u.coll.key] if v.code == u.code})
    p = u.path(root)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with netCDF4.Dataset(p, "w") as ds:
        for n, k in (("time", len(u.dates)), ("lat", NY), ("lon", NX)):
            ds.createDimension(n, k)
        ds.createVariable("lat", "f8", ("lat",))[:] = LAT
        ds.createVariable("lon", "f8", ("lon",))[:] = LON
        ds.record, ds.satellite = "ICDR", "MSG"
        for name in layers:
            # CM SAF monthly files hold means, but the sum for sunshine duration
            stat = np.sum if u.code in u.coll.sums else np.mean
            a = np.stack([stat([val(name, d + dt.timedelta(i)) for i in range((u.bounds(d)[1] - d).days)], axis=0)
                          if u.freq == "monthly" else val(name, d) for d in u.dates])
            if u.freq == "daily":
                for d, row in gaps:
                    if d in u.dates:
                        a[u.dates.index(d), slice(None) if row is None else row] = np.nan
            v = ds.createVariable(name, "i4", ("time", "lat", "lon"), fill_value=-999)
            v.scale_factor = 0.001
            v[:] = np.ma.masked_invalid(a)
    if u.complete:
        os.makedirs(os.path.dirname(u.done_path(root)), exist_ok=True)
        open(u.done_path(root), "w").write("{}")


@pytest.fixture
def arc(tmp_path, monkeypatch):
    monkeypatch.setattr(D.paths, "is_tmp", lambda p: False)

    def make(coll, year=2021, gaps=(), today=TODAY, **k):
        for u in units(coll, year, ["daily", "monthly"], today=today, **k):
            write_unit(str(tmp_path), u, gaps)
        return str(tmp_path)
    return make


def run(mod, root, ds, *extra, year=2021, today=TODAY):
    return mod.main(["--dataset", ds, "--year", str(year), "--root", root, *extra], today)


def get(path, name, i):
    with netCDF4.Dataset(path) as ds:
        return np.ma.filled(ds[name][i].astype("f4"), np.nan)


def test_variable_list():
    for ds, vs in VARIABLES.items():
        coll = {"sarah3": SARAH3, "clara3": CLARA3}[ds]
        assert len({v.name for v in vs}) == len(vs)
        for v in vs:
            assert v.code in coll.monthly and (v.code in coll.daily) == v.daily
            assert v.monthly in ("mean", "total", "native") and (v.daily or v.monthly == "native")
            assert (v.units == "J m-2") == (v.factor == 86400) and (not is_total(v) or v.units in ("J m-2", "h"))
    assert {v.code for v in VARIABLES["sarah3"]} == set(SARAH3.daily)
    assert {v.code for v in VARIABLES["clara3"]} == set(CLARA3.monthly) - {"SRB"}       # SRB = SNS + SNL


def test_bitround():
    a = np.array([1.2345678, -3e7, 0, np.nan, 1e-9], "f4")
    b = D.bitround(a, 12)
    assert np.isnan(b[3]) and b[2] == 0
    assert np.all(np.abs(b[[0, 1, 4]] / a[[0, 1, 4]] - 1) <= 2.0 ** -13)


def test_daily_values_axis_and_gaps(arc, capsys):
    gap, part = dt.date(2021, 2, 10), dt.date(2021, 2, 11)
    root = arc(SARAH3, gaps=[(gap, None), (part, 0)])
    assert run(D, root, "sarah3") == 0
    p = D.daily_path(root, "sarah3", 2021, 2)
    with netCDF4.Dataset(p) as ds:
        assert ds["ssrd"].dimensions == ("time", "latitude", "longitude") and ds["ssrd"].shape == (28, NY, NX)
        t = netCDF4.num2date(ds["time_bnds"][:], ds["time"].units, ds["time"].calendar)
        assert (t[0, 0].day, t[0, 0].hour, t[0, 1].day) == (1, 0, 2)
        assert ds["ssrd"].units == "J m-2" and ds["ssrd"].cell_methods == "time: sum"
        assert ds["sdu"].long_name == "Daily total sunshine duration" and ds["cal"].cell_methods == "time: mean"
    np.testing.assert_allclose(get(p, "ssrd", 0), val("SIS", dt.date(2021, 2, 1)) * 86400, rtol=2e-4)
    np.testing.assert_allclose(get(p, "ssrdc", 27), val("SISC", dt.date(2021, 2, 28)) * 86400, rtol=2e-4)
    assert np.isnan(get(p, "ssrd", 9)).all()                         # the day is there, without data
    a = get(p, "ssrd", 10)
    assert np.isnan(a[0]).all() and np.isfinite(a[1:]).all()
    assert run(D, root, "sarah3", "--check") == 0
    assert "CHECK sarah3 2021: OK" in capsys.readouterr().out
    assert run(D, root, "sarah3") == 0 and "0 files written" in capsys.readouterr().out


def test_unfinished_download_is_refused(arc, capsys):
    root = arc(SARAH3)
    u = [u for u in units(SARAH3, 2021, ["daily"], ["CAL"], today=TODAY) if u.month == 2][0]
    os.remove(u.done_path(root))
    assert run(D, root, "sarah3") == 1
    assert "CAL 2021-02 not finished" in capsys.readouterr().out
    assert not os.path.exists(D.daily_path(root, "sarah3", 2021, 2)) and os.path.exists(D.daily_path(root, "sarah3", 2021, 3))


def test_check_finds_a_wrong_day(arc, capsys):
    root = arc(SARAH3)
    run(D, root, "sarah3")
    with netCDF4.Dataset(D.daily_path(root, "sarah3", 2021, 3), "a") as ds:
        ds["dni"][:] = ds["dni"][:] * 1.01
    assert run(D, root, "sarah3", "--check") == 1 and "dni day" in capsys.readouterr().out


def test_monthly_rules(arc, capsys):
    pytest.importorskip("climagg")
    days = [dt.date(2021, 3, d) for d in range(1, 6)]
    # row 0: 3 missing days, row 1: 4 missing days
    root = arc(SARAH3, gaps=[(d, 0) for d in days[:3]] + [(d, 1) for d in days[:4]])
    assert run(D, root, "sarah3") == 0 and run(M, root, "sarah3") == 0
    p = M.monthly_path(root, "sarah3", 2021)
    march = [dt.date(2021, 3, d) for d in range(1, 32)]
    for name, layer, f in (("ssrd", "SIS", 86400 * 31), ("sdu", "SDU", 31), ("cal", "CAL", 1), ("dni", "DNI", 1)):
        a = get(p, name, 2)
        full = np.mean([val(layer, d) for d in march], axis=0) * f
        gap3 = np.mean([val(layer, d) for d in march[3:]], axis=0) * f
        np.testing.assert_allclose(a[2:], full[2:], rtol=3e-4)
        np.testing.assert_allclose(a[0], gap3[0], rtol=3e-4)               # scaled to the whole month
        assert np.isnan(a[1]).all()                                        # 4 missing days: no value
    with netCDF4.Dataset(p) as ds:
        assert ds.dimensions["time"].size == 3 and ds["ssrd"].monthly_rule.startswith("mean of the daily")
        assert ds["ssrd"].long_name.startswith("Monthly total") and ds["cal"].long_name.startswith("Monthly mean")
    capsys.readouterr()
    assert run(M, root, "sarah3", "--check") == 0
    out = capsys.readouterr().out
    assert "ssrd: mean abs. difference" in out and "sdu: mean abs. difference" in out and "CHECK sarah3 2021: OK" in out


def test_monthly_clara_native_and_ended_series(arc):
    pytest.importorskip("climagg")
    gaps = [(dt.date(2021, 1, d), None) for d in range(1, 20)]
    root = arc(CLARA3, gaps=gaps)
    assert run(D, root, "clara3") == 0 and run(M, root, "clara3") == 0 and run(M, root, "clara3", "--check") == 0
    p = M.monthly_path(root, "clara3", 2021)
    jan = np.mean([val("SDL", dt.date(2021, 1, d)) for d in range(1, 32)], axis=0)
    np.testing.assert_allclose(get(p, "strd", 0), jan * 86400 * 31, rtol=3e-4)
    assert np.isfinite(get(p, "cth", 0)).all()                      # CM SAF monthly mean, despite 19 gaps
    assert np.isnan(get(p, "tcc", 0)).all()                         # 19 missing days
    np.testing.assert_allclose(get(p, "tcc", 1), np.mean([val("cfc", dt.date(2021, 2, d)) for d in range(1, 29)], axis=0) / 100, rtol=3e-4)
    d = D.daily_path(root, "clara3", 2021, 1)
    with netCDF4.Dataset(d) as ds:
        assert "strd" not in ds.variables and "albedo" not in ds.variables and ds["ctp"].units == "Pa"


def test_after_the_end_of_lwp(arc):
    pytest.importorskip("climagg")
    today = dt.date(2026, 3, 20)
    root = arc(CLARA3, year=2026, today=today)
    for mod in (D, M):
        assert run(mod, root, "clara3", year=2026, today=today) == 0
        assert run(mod, root, "clara3", "--check", year=2026, today=today) == 0
    assert np.isnan(get(D.daily_path(root, "clara3", 2026, 2), "tclw", 0)).all()
    assert np.isnan(get(M.monthly_path(root, "clara3", 2026), "tciw", 1)).all()
    assert np.isfinite(get(M.monthly_path(root, "clara3", 2026), "tcc", 1)).all()


def test_monthly_grows_with_the_year(arc, capsys):
    pytest.importorskip("climagg")
    root = arc(SARAH3, today=dt.date(2021, 3, 15))
    for mod in (D, M):
        assert run(mod, root, "sarah3", today=dt.date(2021, 3, 15)) == 0
    assert netCDF4.Dataset(M.monthly_path(root, "sarah3", 2021)).dimensions["time"].size == 2
    arc(SARAH3)
    for mod in (D, M):
        assert run(mod, root, "sarah3") == 0
    assert netCDF4.Dataset(M.monthly_path(root, "sarah3", 2021)).dimensions["time"].size == 3
