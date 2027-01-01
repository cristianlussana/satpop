"""Downloader and archive check, against the fake Data Store of test_cmsaf_access."""
import dataclasses
import datetime as dt
import json
import threading
from http.server import ThreadingHTTPServer

import netCDF4
import numpy as np
import pytest

from satpop.cmsaf import check as CK
from satpop.cmsaf import download as DL
from satpop.cmsaf.catalog import CLARA3, COLLECTIONS, SARAH3
from satpop.datastore import DataStore

from test_cmsaf_access import Fake, _write

TODAY = dt.date(2021, 6, 1)
FEB = [dt.date(2021, 2, d) for d in range(1, 29)]
N = 130


def field(day, slot=0):
    """A different value in every cell, day and slot; the first columns of the box missing."""
    a = np.arange(N * N, dtype=float).reshape(N, N) % 200 + day.day + slot / 10
    a[:, 35:40] = np.nan
    return a


def make(tmp, code, day, slots=1, times=None, **kw):
    p = tmp / "x.nc"
    f = np.stack([field(day, s) for s in range(slots)])
    _write(str(p), code, day, times if times is not None else np.arange(slots) * 24 / slots, f,
           f + 1 if slots == 1 else None, **kw)
    return p.read_bytes()


def pid(code, step, day):
    return f"{code}{step}{day:%Y%m%d}0000042310001I1MA"


@pytest.fixture
def env(tmp_path, monkeypatch):
    Fake.log, Fake.state, Fake.files = [], {"refused": True}, {}
    monkeypatch.setitem(COLLECTIONS, "sarah3", dataclasses.replace(SARAH3, spacing=1.0))
    monkeypatch.setattr(DL.paths, "is_tmp", lambda p: False)
    monkeypatch.setenv("SATPOP_SCRATCH", str(tmp_path / "scratch"))
    srv = ThreadingHTTPServer(("127.0.0.1", 0), Fake)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    store = DataStore(api=f"http://127.0.0.1:{srv.server_port}", credentials=("k", "s"),
                      sleep=lambda s: None)
    root = tmp_path / "arc"

    def go(*args, today=TODAY):
        return DL.main(["--dataset", "sarah3", "--root", str(root), *map(str, args)], store, today)

    go.root, go.tmp, go.store = root, tmp_path, store
    yield go
    srv.shutdown()
    srv.server_close()


SIS_FEB = ("--year", 2021, "--freq", "daily", "--vars", "SIS", "--months", 2)
OUT = "nc/daily/SIS/2021/sarah3_daily_SIS_202102.nc"
DONE = "done/daily/SIS/2021/sarah3_daily_SIS_202102.done"


def fill_feb(env, skip=()):
    for d in FEB:
        if d not in skip:
            Fake.files[pid("SIS", "dm", d)] = make(env.tmp, "SIS", d)


def test_month_values_and_gap(env, capsys):
    gap = FEB[9]
    fill_feb(env, skip=[gap])
    assert env(*SIS_FEB) == 0
    assert "WARNING no product for 2021-02-10" in capsys.readouterr().out
    with netCDF4.Dataset(env.root / OUT) as ds:
        assert ds["SIS"].dtype == np.int16 and ds["SIS"].scale_factor == 0.1     # still packed
        assert ds["SIS"].shape == (28, 35, 95)
        lat, lon = ds["lat"][:], ds["lon"][:]
        assert (lat[0], lat[-1], lon[0], lon[-1]) == (64.5, 30.5, -29.5, 64.5)
        t = netCDF4.num2date(ds["time_bnds"][:], ds["time"].units)
        assert [x.day for x in t[:, 0]] == list(range(1, 29)) and t[-1, 1].month == 3
        for i, d in enumerate(FEB):
            if d == gap:
                assert ds["SIS"][i].mask.all() and ds["record_status"][i] is np.ma.masked
                continue
            want = field(d)[95:, 35:][::-1]
            np.testing.assert_allclose(ds["SIS"][i].filled(np.nan), want, atol=1e-4)
            np.testing.assert_allclose(ds["SISC"][i].filled(np.nan), want + 1, atol=1e-4)
        assert ds.missing_dates == "2021-02-10" and ds.record == "ICDR" and ds.satellite == "MSG"
    m = json.loads((env.root / DONE).read_text())
    assert m["missing_dates"] == ["2021-02-10"] and len(m["products"]) == 27
    assert m["missing_share"]["2021-02-01"] == pytest.approx(5 / 95, abs=1e-3)
    assert not list(env.root.rglob("*.part"))


def test_scratch_is_emptied_and_done_is_skipped(env):
    fill_feb(env)
    assert env(*SIS_FEB) == 0
    assert not [p for p in (env.tmp / "scratch").rglob("*") if p.is_file()]
    n = len(Fake.log)
    assert env(*SIS_FEB) == 0 and len(Fake.log) == n                  # nothing downloaded
    assert env(*SIS_FEB, "--overwrite") == 0 and len(Fake.log) > n


def test_recent_gap_is_not_final(env, capsys):
    fill_feb(env, skip=[FEB[-1]])
    assert env(*SIS_FEB, today=dt.date(2021, 3, 20)) == 0
    assert "NOT FINAL" in capsys.readouterr().out
    assert (env.root / OUT).exists() and not (env.root / DONE).exists()
    Fake.files[pid("SIS", "dm", FEB[-1])] = make(env.tmp, "SIS", FEB[-1])
    assert env(*SIS_FEB, today=dt.date(2021, 3, 21)) == 0 and (env.root / DONE).exists()


@pytest.mark.parametrize("kw, text", [
    (dict(scale=0.05), "packing of SIS differs"), (dict(step=0.5), "lat differs"),
    (dict(times=[24.0]), "does not fit")])
def test_odd_product_fails_the_month(env, capsys, kw, text):
    fill_feb(env)
    Fake.files[pid("SIS", "dm", FEB[4])] = make(env.tmp, "SIS", FEB[4], **kw)
    assert env(*SIS_FEB) == 1
    out = capsys.readouterr().out
    assert text in out and pid("SIS", "dm", FEB[4]) in out
    assert not list(env.root.rglob("*.nc")) and not list(env.root.rglob("*.part"))


def test_one_failure_does_not_stop_the_others(env, capsys):
    fill_feb(env)
    assert env("--year", 2021, "--freq", "daily", "--vars", "SIS", "CAL", "--months", 2) == 1
    out = capsys.readouterr().out
    assert "sarah3_daily_CAL_202102: FAILED" in out and "1 of 2 files" in out
    assert (env.root / DONE).exists()


def test_bad_md5(env, monkeypatch):
    fill_feb(env)
    find = env.store.search
    monkeypatch.setattr(env.store, "search", lambda *a, **k: [
        dataclasses.replace(p, md5="0" * 32) for p in find(*a, **k)])
    assert env(*SIS_FEB) == 1 and not list(env.root.rglob("*.nc"))


def test_refused_access_stops(env, capsys):
    fill_feb(env)
    Fake.state["deny"] = True
    assert env("--year", 2021, "--freq", "daily", "--vars", "SIS", "--months", 2, 3) == 1
    out = capsys.readouterr().out
    assert "licence" in out and "202103" not in out.split("licence")[0]


def test_30min(env):
    for d in FEB:
        n = 48 if d.day != 3 else 40                                   # a day with 8 slots less
        Fake.files[pid("SIS", "in", d)] = make(env.tmp, "SIS", d, slots=n, times=np.arange(n) / 2)
    assert env("--year", 2021, "--freq", "30min", "--vars", "SIS", "--months", 2) == 0
    with netCDF4.Dataset(env.root / "nc/30min/SIS/2021/sarah3_30min_SIS_202102.nc") as ds:
        assert ds["SIS"].shape[0] == 28 * 48 and "time_bnds" not in ds.variables
        t = netCDF4.num2date(ds["time"][:], ds["time"].units)
        assert (t[49].day, t[49].hour, t[49].minute) == (2, 0, 30)
        np.testing.assert_allclose(ds["SIS"][48 + 5].filled(np.nan), field(FEB[1], 5)[95:, 35:][::-1], atol=1e-4)
        assert ds["SIS"][2 * 48 + 40:3 * 48].mask.all() and not ds["SIS"][2 * 48 + 39].mask.all()


def test_monthly_running_year(env):
    for m in range(1, 5):
        d = dt.date(2021, m, 1)
        Fake.files[pid("SIS", "mm", d)] = make(env.tmp, "SIS", d)
    assert env("--year", 2021, "--freq", "monthly", "--vars", "SIS") == 0
    with netCDF4.Dataset(env.root / "nc/monthly/SIS/sarah3_monthly_SIS_2021.nc") as ds:
        assert ds["SIS"].shape[0] == 4                                 # May ended < 10 days ago
        b = netCDF4.num2date(ds["time_bnds"][1], ds["time"].units)
        assert (b[0].month, b[1].month, b[1].day) == (2, 3, 1)
    assert not list(env.root.rglob("*.done"))


def test_units():
    days = lambda c, y, **k: DL.units(c, y, **k)
    lwp = [u for u in days(CLARA3, 2025, codes=["LWP"], today=dt.date(2026, 12, 30))]
    assert [u.month for u in lwp] == [1, 2, 3, 4, 5, None] and lwp[-1].complete
    assert not days(CLARA3, 2026, codes=["LWP"], today=dt.date(2026, 12, 30))
    assert {u.code for u in days(SARAH3, 2020, freqs=["30min"])} == {"SIS", "SID", "CAL"}
    nov = days(SARAH3, 2026, freqs=["daily"], codes=["SIS"], today=dt.date(2026, 12, 9))
    assert nov[-1].month == 10                                        # November is not settled yet


def test_task_numbers_never_change():
    for c, n, first in ((SARAH3, 45, 1983), (CLARA3, 49, 1979)):
        a, b, d = (DL.task_years(c, y) for y in (2026, 2027, 2029))
        assert a == b == d[:n] and len(b) == n and b[-1] == first and d[n:] == [2028, 2029]
        assert b[:2] == [2020, 2021] and b[7:9] == [2027, 2019]
        assert sorted(d) == list(range(first, 2030))


@pytest.mark.parametrize("first", [True, False])
def test_empty_int32_day(env, first):
    """SARAH DAL: days without data are int32, the others int16."""
    fill_feb(env)
    d = FEB[0] if first else FEB[7]
    f = env.tmp / "w.nc"
    _write(str(f), "SIS", d, [0], np.full((1, N, N), np.nan), np.full((1, N, N), np.nan), dtype="i4")
    Fake.files[pid("SIS", "dm", d)] = f.read_bytes()
    assert env(*SIS_FEB) == 0
    with netCDF4.Dataset(env.root / OUT) as ds:
        assert ds["SIS"][d.day - 1].mask.all()
        np.testing.assert_allclose(ds["SIS"][12].filled(np.nan), field(FEB[12])[95:, 35:][::-1], atol=1e-4)


def test_int32_values_that_do_not_fit(env, capsys):
    fill_feb(env)
    f = env.tmp / "w.nc"
    _write(str(f), "SIS", FEB[7], [0], np.full((1, N, N), 90000.0), None, dtype="i4")
    Fake.files[pid("SIS", "dm", FEB[7])] = f.read_bytes()
    with netCDF4.Dataset(f, "a") as ds:                                # same layers as the others
        v = ds.createVariable("SISC", "i2", ("time", "lat", "lon"), fill_value=-999)
        v.scale_factor = 0.1
    Fake.files[pid("SIS", "dm", FEB[7])] = f.read_bytes()
    assert env(*SIS_FEB) == 1 and "do not fit in int16" in capsys.readouterr().out


def test_deep_check_finds_damaged_data(env, capsys):
    fill_feb(env)
    assert env(*SIS_FEB) == 0
    p = env.root / OUT
    b = bytearray(p.read_bytes())
    i = len(b) // 2
    b[i:i + 400] = bytes(400)
    p.write_bytes(b)
    CK.main(["--dataset", "sarah3", "--freq", "daily", "--year", "2021", "--root", str(env.root), "--deep"], TODAY)
    assert "cannot be read" in capsys.readouterr().out


def test_check(env, capsys):
    fill_feb(env, skip=[FEB[9]])
    a = np.full((1, N, N), np.nan)
    a[0, 60, 60] = 1
    _write(str(env.tmp / "e.nc"), "SIS", FEB[20], [0], a, a)
    Fake.files[pid("SIS", "dm", FEB[20])] = (env.tmp / "e.nc").read_bytes()
    assert env(*SIS_FEB) == 0
    capsys.readouterr()
    assert CK.main(["--dataset", "sarah3", "--freq", "daily", "--root", str(env.root), "--deep"], TODAY) == 1
    out = capsys.readouterr().out
    assert "2021 (task 2): 1 of 28 files done; missing" in out and "nothing done yet: 1983-2020" in out          # 7 variables x 4 settled months
    assert "daily SIS 2021-02-10" in out and "daily SIS 2021-02-21: 100 % missing (usual 5 %)" in out
    assert "damaged files: 0" in out
    assert "qsub -t 9-45 -v DATASET=sarah3,FREQ=daily sge/run_cmsaf.sh" in out         # 1983-2019
    assert "qsub -t 1-2 -v DATASET=sarah3,FREQ=daily sge/run_cmsaf.sh" in out
    capsys.readouterr()
    CK.main(["--dataset", "sarah3", "--freq", "daily", "--year", "2021", "--root", str(env.root)], TODAY)
    out = capsys.readouterr().out
    assert "nothing done yet" not in out and "qsub -t 2 -v" in out
    assert CK.ranges([7, 2, 3, 4]) == "2-4 7" and CK.ranges([]) == ""


def test_const(env):
    assert env("--const") == 0
    with netCDF4.Dataset(env.root / "nc/const/sarah3_const_vza.nc") as ds:
        assert ds["vza"].shape == (35, 95) and ds["lat"][0] > ds["lat"][-1]
        assert float(ds["vza"][:].max()) > 80


def test_never_tmp():
    with pytest.raises(SystemExit):
        DL.main(["--dataset", "sarah3", "--year", "2020", "--root", "/tmp/x"])
