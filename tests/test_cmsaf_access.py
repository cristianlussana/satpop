"""SARAH-3 / CLARA-A3 access: a local fake Data Store and synthetic files (no network)."""
import datetime as dt
import hashlib
import io
import json
import os
import threading
import urllib.parse
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import netCDF4
import numpy as np
import pytest

from satpop.cmsaf import physics as P
from satpop.cmsaf import test_access as TA
from satpop.cmsaf.catalog import CLARA3, SARAH3, parse_id
from satpop.datastore import DataStore, DataStoreError, read_credentials

SCAN = 9                       # minutes between slot time and observation in the synthetic data


def _write(path, code, day, times, data, clear=None, step=1.0, scale=0.1, dtype="i2"):
    n = data.shape[-1]
    lat = (np.arange(data.shape[-2]) + 0.5) * step - data.shape[-2] * step / 2
    lon = (np.arange(n) + 0.5) * step - n * step / 2
    with netCDF4.Dataset(path, "w") as ds:
        for d, k in (("time", len(times)), ("lat", lat.size), ("lon", lon.size), ("bnds", 2)):
            ds.createDimension(d, k)
        t = ds.createVariable("time", "f8", ("time",))
        t.units, t.bounds = "hours since 1983-01-01 00:00:00", "time_bnds"
        h0 = (dt.datetime(day.year, day.month, day.day) - dt.datetime(1983, 1, 1)).total_seconds() / 3600
        t[:] = h0 + np.asarray(times)
        ds.createVariable("time_bnds", "f8", ("time", "bnds"))[:] = [[h0, h0 + 24]] * len(times)
        ds.createVariable("lat", "f4", ("lat",))[:] = lat
        ds.createVariable("lon", "f4", ("lon",))[:] = lon
        for name, a in ((code, data), (code + "C", clear)):
            if a is not None:
                v = ds.createVariable(name, dtype, ("time", "lat", "lon"), fill_value=-999, zlib=True)
                v.scale_factor = scale
                v[:] = np.ma.masked_invalid(a).filled(-999 * scale)


@pytest.fixture(scope="module")
def sarah_day(tmp_path_factory):
    """One synthetic SARAH day on a 1 deg grid that obeys the ATBD relations."""
    d, day, n = tmp_path_factory.mktemp("sarah"), TA.DAY, 130
    c = (np.arange(n) + 0.5) - n / 2
    h = np.arange(48) / 2
    mu = np.clip(P.cos_sza(c[None, :, None], c[None, None, :], day.timetuple().tm_yday,
                           h[:, None, None] + SCAN / 60), 0, None)
    cal = 0.35 + 0.3 * np.sin(c / 9)[None, :, None] * np.cos(c / 7)[None, None, :] * np.ones((48, 1, 1))
    cls = 1000 * mu
    sis = cls * P.clear_sky_index(cal)
    dni = np.where((mu > 0) & (cal < 0.6), 800 * (1 - cal / 0.6), 0)
    sid = dni * mu
    f = {}
    for code, a, s in (("SIS", sis, .1), ("CAL", cal, .0005), ("SID", sid, .1), ("DNI", dni, .1)):
        f[code + "in"] = str(d / f"{code}in.nc")
        _write(f[code + "in"], code, day, h, a, scale=s)
    f["SISdm"], f["SDUds"] = str(d / "SISdm.nc"), str(d / "SDUds.nc")
    _write(f["SISdm"], "SIS", day, [0], sis.mean(0)[None], cls.mean(0)[None])
    _write(f["SDUds"], "SDU", day, [0], (0.5 * (dni >= 120)).sum(0)[None], scale=0.01)
    return f


def test_ids():
    p = parse_id("SISdm202007010000004231000101MA")
    assert (p.code, p.step, p.date) == ("SIS", "dm", dt.date(2020, 7, 1))
    assert parse_id("SDUds2026122800000042310001I1MA").step == "ds"
    assert parse_id("SALpm20200630000000319AVPOS01GL").step == "pm"
    with pytest.raises(ValueError):
        parse_id("EOPMetadata")
    assert (SARAH3.step("SDU", "daily"), SARAH3.step("SDU", "monthly"), SARAH3.step("SIS", "monthly")) \
        == ("ds", "ms", "mm")
    with pytest.raises(KeyError):
        SARAH3.step("SDU", "30min")
    with pytest.raises(KeyError):
        CLARA3.step("SDL", "daily")


def test_physics():
    np.testing.assert_allclose(P.clear_sky_index([-0.5, 0.0, 0.5, 0.8, 1.2]), [1.2, 1, 0.5, 0.2, 0.05],
                               atol=1e-3)
    assert np.isnan(P.clear_sky_index([np.nan])).all()
    # noon at the equinox: zenith angle = latitude
    assert np.degrees(np.arccos(P.cos_sza(60.0, 0.0, 80, 12.12))) == pytest.approx(60, abs=0.7)
    assert P.view_zenith(0, 0) == pytest.approx(0, abs=1e-6)
    assert P.view_zenith(59.9, 10.75) == pytest.approx(68.6, abs=0.1)


def test_rebuild_from_30min(sarah_day):
    lines = []
    r = TA.compare_30min(sarah_day, TA.DAY, lines.append, stride=3)
    assert abs(r["plain"][0]) < 0.1 and r["plain"][1] < 0.1
    assert r["weighted"][1] < 0.6                       # packing noise at low sun
    assert r["dni_offset"][0] == SCAN
    assert r["sdu"][1] < 0.02


def test_gaps_need_the_weighting(sarah_day, tmp_path):
    f = dict(sarah_day, SISin=str(tmp_path / "SISin.nc"))
    with netCDF4.Dataset(sarah_day["SISin"]) as ds:
        a = np.ma.filled(ds["SIS"][:].astype("f4"), np.nan)
    a[20:26] = np.nan                                   # three hours around noon lost
    _write(f["SISin"], "SIS", TA.DAY, np.arange(48) / 2, a)
    r = TA.compare_30min(f, TA.DAY, lambda s: None, stride=3)
    assert r["plain"] is None or r["plain"][1] > 5 * r["weighted"][1]
    assert r["weighted"][1] < 1.0


def zipped(pid, nc):
    """A Data Store product: zip of the NetCDF file and two XML files (always the same bytes)."""
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w") as z:
        for name, data in (("manifest.xml", b"<m/>"), (pid + ".nc", nc), ("EOPMetadata.xml", b"<e/>")):
            z.writestr(zipfile.ZipInfo(name), data)
    return b.getvalue()


class Fake(BaseHTTPRequestHandler):
    """Search (paged), token, download; the first download is refused once with 503."""
    files, log, state = {}, [], {}

    def log_message(self, *a):
        pass

    def _send(self, body, code=200, **h):
        self.send_response(code)
        for k, v in h.items():
            self.send_header(k.replace("_", "-"), v)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_POST(self):
        self.log.append(("token", self.headers["Authorization"]))
        self._send(json.dumps({"access_token": "tok", "expires_in": 3600}).encode())

    def do_GET(self):
        u = urllib.parse.urlsplit(self.path)
        q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        if u.path.endswith("/os"):
            ids = [p for p in sorted(self.files) if ("AVPOS" in p) == (q["pi"] == CLARA3.cid)
                   and q.get("type", p[:3]) == p[:3]]
            i, c = int(q["si"]), min(int(q["c"]), 4)
            feats = [{"id": p, "properties": {
                "identifier": p, "updated": "x", "productInformation": {"size": 1},
                "extraInformation": {"md5": hashlib.md5(zipped(p, self.files[p])).hexdigest()},
                "acquisitionInformation": [{"platform": {"platformShortName": "MSG"}}]}}
                for p in ids[i:i + c]]
            total = self.state.get("total", len(ids))
            return self._send(json.dumps({"totalResults": total, "features": feats}).encode())
        self.log.append(("download", u.path))
        # as the real server: a key + secret token is refused by version 2
        if self.headers["Authorization"] != "Bearer tok" or "/download/1.0.0/" not in u.path \
                or self.state.get("deny"):
            return self._send(b"token refused", 401)
        if not self.state.get("refused"):
            self.state["refused"] = True
            return self._send(b"", 503, Retry_After="7")
        pid = urllib.parse.unquote(u.path.split("/products/")[1].split("/")[0])
        self._send(self.files[pid] if "name" in q else zipped(pid, self.files[pid]))


@pytest.fixture
def server(sarah_day):
    Fake.log, Fake.state, Fake.files = [], {}, {}
    data = {k: open(p, "rb").read() for k, p in sarah_day.items()}
    for c in SARAH3.daily:
        for d in (TA.DAY, *TA.SIS_DAYS, TA.DAY - dt.timedelta(1)):
            Fake.files[f"{c}{SARAH3.step(c, 'daily')}{d:%Y%m%d}0000004231000101MA"] = \
                data["SDUds" if c == "SDU" else "SISdm"]
    for c in SARAH3.halfhourly:
        if c + "in" in data:
            Fake.files[f"{c}in{TA.DAY:%Y%m%d}0000004231000101MA"] = data[c + "in"]
    for c in CLARA3.monthly:
        Fake.files[f"{c}mm{TA.DAY:%Y%m%d}000000319AVPOS01GL"] = data["SISdm"]
    for c in CLARA3.daily:
        for d in (TA.DAY, dt.date(2020, 12, 21)):
            Fake.files[f"{c}dm{d:%Y%m%d}000000319AVPOS01GL"] = data["SISdm"]
    srv = ThreadingHTTPServer(("127.0.0.1", 0), Fake)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    waits = []
    ds = DataStore(api=f"http://127.0.0.1:{srv.server_port}", credentials=("k", "s"), sleep=waits.append)
    ds.waits = waits
    yield ds
    srv.shutdown()
    srv.server_close()


def test_search_pages_and_drops_neighbours(server):
    got = server.search(SARAH3, TA.DAY, TA.DAY)
    assert len(got) == 7 + 4 and all(p.id.date == TA.DAY for p in got)
    assert got[0].satellite == "MSG" and got[0].size_kb == 1
    assert Fake.log == []                                # search needs no token
    with pytest.raises(DataStoreError, match="0 products"):
        server.find(SARAH3, "SIS", "monthly", TA.DAY)
    Fake.state["total"] = 20000
    with pytest.raises(DataStoreError, match="shorter period"):
        server.search(SARAH3, TA.DAY, TA.DAY)


def test_download_retries_and_md5(server, tmp_path):
    p = server.find(SARAH3, "SIS", "daily", TA.DAY)
    dest = tmp_path / "x.nc"
    n, _, md5 = server.download(SARAH3, p.pid, dest)
    assert md5 != p.md5 and dest.stat().st_size == n        # the md5 is that of the zip and server.waits == [7.0]
    assert not os.path.exists(str(dest) + ".part") and [k for k, _ in Fake.log].count("token") == 1


def test_whole_run_report(server, tmp_path, monkeypatch):
    monkeypatch.setattr(TA.paths, "is_tmp", lambda p: False)
    out = tmp_path / "o"
    assert TA.main(["--out", str(out)], store=server) == 0
    rep = (out / "report.txt").read_text()
    assert "all steps done" in rep and "best at +9 min" in rep and "md5 = catalogue" in rep and "clear-sky weighted mean" in rep
    assert "outside the grid" in rep and "exit code 0" in rep
    assert sorted(os.listdir(out)) == ["report.txt"]     # files removed
    assert "Bearer" not in rep and "tok" not in rep.split()


def test_missing_product_is_reported(server, tmp_path, monkeypatch):
    monkeypatch.setattr(TA.paths, "is_tmp", lambda p: False)
    for k in [k for k in Fake.files if k.startswith("DAL")]:
        del Fake.files[k]
    assert TA.main(["--out", str(tmp_path / "o"), "--no-30min"], store=server) == 1
    assert "FAILED sarah3 DAL daily" in (tmp_path / "o" / "report.txt").read_text()


def test_access_refused_stops_at_once(server, tmp_path, monkeypatch):
    monkeypatch.setattr(TA.paths, "is_tmp", lambda p: False)
    Fake.state["deny"] = True
    assert TA.main(["--out", str(tmp_path / "o")], store=server) == 1
    rep = (tmp_path / "o" / "report.txt").read_text()
    assert rep.count("HTTP 401") == 1 and "token refused" in rep and "not tried" in rep
    # one product, tried again once with a new token
    assert [k for k, _ in Fake.log] == ["token", "download", "token", "download"]


def test_never_tmp():
    with pytest.raises(SystemExit):
        TA.main(["--out", "/tmp/x", "--search-only"], store=object())


def test_credentials(tmp_path, monkeypatch):
    monkeypatch.delenv("EUMDAC_KEY", raising=False)
    f = tmp_path / "c"
    with pytest.raises(DataStoreError, match="not found"):
        read_credentials(f)
    f.write_text("abc,def\n")
    f.chmod(0o644)
    with pytest.raises(DataStoreError, match="chmod 600"):
        read_credentials(f)
    f.chmod(0o600)
    assert read_credentials(f) == ("abc", "def")
