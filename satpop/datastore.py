"""EUMETSAT Data Store: search (open) and download (token), standard library only.

The official client `eumdac` 4 needs Python >= 3.11; this small module runs in the
PPI module Python 3.10. Endpoints as in eumdac 4.0.0 (endpoints.ini).

API versions: eumdac 4 uses a consumer key and secret with version 1 of the API, and an
OAuth2 login with the EUMETSAT user account with version 2 (eumdac.token: AccessToken ->
v1_urls, OAuth2Token -> v2). EUMETSAT switches version 1 off at the end of January 2027.
Whether version 2 also takes a key + secret token is not settled: the 401 answers of the
first test on PPI came before the data licence was accepted. SATPOP_DOWNLOAD_API=2.0.0
selects version 2, to test it. The search is open and needs no token.

Credentials: ~/.eumdac/credentials, one line `key,secret`, mode 600 (the format of
`eumdac set-credentials`); or the environment variables EUMDAC_KEY / EUMDAC_SECRET.
Keys: https://api.eumetsat.int/api-key/ . They are never printed or logged.
"""
from __future__ import annotations

import base64
import hashlib
import json
import os
import stat
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

from .cmsaf.catalog import Collection, parse_id

API = "https://api.eumetsat.int"
SEARCH_VERSION = "2.0.0"
DOWNLOAD_VERSION = os.environ.get("SATPOP_DOWNLOAD_API") or "1.0.0"      # see above
USER_AGENT = "satpop (MET Norway)"
MAX_RESULTS = 10000            # the API pages no further than this
RETRY = (429, 500, 502, 503, 504)


class DataStoreError(RuntimeError):
    pass


class AccessDenied(DataStoreError):
    """HTTP 401 / 403: the key, the token or a licence. Trying other products is useless."""


class _Redirect(urllib.request.HTTPRedirectHandler):
    """Follow redirects, but send the token only to the host it was meant for."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None:
            old, to = urllib.parse.urlsplit(req.full_url), urllib.parse.urlsplit(newurl)
            if (old.scheme, old.netloc) != (to.scheme, to.netloc):
                new.remove_header("Authorization")
        return new


_opener = urllib.request.build_opener(_Redirect)


@dataclass(frozen=True)
class Product:
    pid: str
    size_kb: float | None
    md5: str | None
    updated: str
    satellite: str

    @property
    def id(self):
        return parse_id(self.pid)


def read_credentials(path=None) -> tuple:
    key, sec = os.environ.get("EUMDAC_KEY"), os.environ.get("EUMDAC_SECRET")
    if key and sec:
        return key, sec
    path = path or os.path.expanduser("~/.eumdac/credentials")
    try:
        mode = os.stat(path).st_mode
        with open(path) as f:
            parts = f.read().strip().split(",")
    except FileNotFoundError:
        raise DataStoreError(f"no credentials: {path} not found (see the README)") from None
    if mode & (stat.S_IRWXG | stat.S_IRWXO):
        raise DataStoreError(f"{path} is readable by others: chmod 600 {path}")
    if len(parts) != 2 or not all(p.strip() for p in parts):
        raise DataStoreError(f"{path}: expected one line 'key,secret'")
    return parts[0].strip(), parts[1].strip()


def _features_to_products(page: dict) -> list:
    out = []
    for f in page.get("features", []):
        p = f.get("properties", {})
        size = (p.get("productInformation") or {}).get("size")
        acq = p.get("acquisitionInformation") or [{}]
        acq = acq[0] if isinstance(acq, list) else acq
        out.append(Product(
            pid=f.get("id") or p["identifier"],
            size_kb=float(size) if size is not None else None,
            md5=(p.get("extraInformation") or {}).get("md5"),
            updated=str(p.get("updated", "")),
            satellite=str((acq.get("platform") or {}).get("platformShortName", "")),
        ))
    return out


class DataStore:
    def __init__(self, api=API, credentials=None, retries=5, backoff=10.0, timeout=300,
                 sleep=time.sleep):
        self.api = api.rstrip("/")
        self._cred = credentials
        self.retries, self.backoff, self.timeout, self._sleep = retries, backoff, timeout, sleep
        self._token, self._expires = None, 0.0

    # ------------------------------------------------------------------ requests
    def _open(self, make_request, what):
        """Open with retries on 429 / 5xx / network errors. 401 renews the token once."""
        last, renewed = None, False
        for attempt in range(1, self.retries + 1):
            try:
                return _opener.open(make_request(), timeout=self.timeout)
            except urllib.error.HTTPError as e:
                last = f"HTTP {e.code} {e.reason}"
                try:
                    body = " ".join(e.read(400).decode("utf-8", "replace").split())
                except OSError:
                    body = ""
                e.close()
                if e.code == 401 and self._token and not renewed:
                    self._token, renewed = None, True
                    continue
                if e.code in (401, 403):
                    raise AccessDenied(f"{what}: {last}" + (f" ({body})" if body else "")) from None
                if e.code not in RETRY:
                    raise DataStoreError(f"{what}: {last}") from None
                wait = e.headers.get("Retry-After", "")
                wait = float(wait) if wait.isdigit() else self.backoff * attempt
            except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
                last, wait = repr(e), self.backoff * attempt
            if attempt < self.retries:
                self._sleep(wait)
        raise DataStoreError(f"{what}: giving up after {self.retries} attempts ({last})")

    def _json(self, make_request, what):
        with self._open(make_request, what) as r:
            return json.loads(r.read().decode("utf-8"))

    def token(self) -> str:
        if self._token is None or time.time() > self._expires - 120:
            key, sec = self._cred or read_credentials()
            basic = base64.b64encode(f"{key}:{sec}".encode()).decode()
            self._token = None
            d = self._json(lambda: urllib.request.Request(
                f"{self.api}/token",
                data=urllib.parse.urlencode({"grant_type": "client_credentials"}).encode(),
                headers={"Authorization": f"Basic {basic}", "User-Agent": USER_AGENT}), "token")
            self._token, self._expires = d["access_token"], time.time() + float(d["expires_in"])
        return self._token

    # -------------------------------------------------------------------- search
    def search_page(self, coll: Collection, start=0, count=100, **query):
        q = {"format": "json", "pi": coll.cid, "si": start, "c": count, **query}
        url = f"{self.api}/data/search-products/{SEARCH_VERSION}/os?{urllib.parse.urlencode(q)}"
        page = self._json(lambda: urllib.request.Request(
            url, headers={"User-Agent": USER_AGENT}), f"search {coll.key}")
        total = page.get("totalResults", (page.get("properties") or {}).get("totalResults"))
        if total is None:
            raise DataStoreError(f"search {coll.key}: no totalResults in the answer "
                                 f"(keys {sorted(page)})")
        return int(total), _features_to_products(page)

    def search(self, coll: Collection, first, last, **query) -> list:
        """All products whose own date lies in first..last (dates, inclusive).

        The API also returns products that only touch the interval (the day before,
        the month before): these are dropped, by the date in the identifier.
        """
        query = {"dtstart": f"{first:%Y-%m-%d}T00:00:00Z", "dtend": f"{last:%Y-%m-%d}T23:59:59Z",
                 **query}
        found, start = {}, 0
        while True:
            total, page = self.search_page(coll, start, **query)
            if total > MAX_RESULTS:
                raise DataStoreError(f"{total} results; at most {MAX_RESULTS} can be paged: "
                                     "search a shorter period")
            found.update({p.pid: p for p in page})
            start += len(page)
            if start >= total:
                break
            if not page:
                raise DataStoreError(f"search {coll.key}: empty page at {start} of {total}")
        return sorted((p for p in found.values() if first <= p.id.date <= last),
                      key=lambda p: p.pid)

    def find(self, coll: Collection, code: str, freq: str, day) -> Product:
        """The one product `code` at `freq` (daily / monthly / 30min) for `day`."""
        step = coll.step(code, freq)
        hits = [p for p in self.search(coll, day, day, type=code)
                if (p.id.code, p.id.step) == (code, step)]
        if len(hits) != 1:
            raise DataStoreError(f"{coll.key} {code}{step} {day}: {len(hits)} products found")
        return hits[0]

    # ------------------------------------------------------------------ download
    def product_url(self, coll: Collection, pid: str, entry=None) -> str:
        q = urllib.parse.quote
        u = (f"{self.api}/data/download/{DOWNLOAD_VERSION}/collections/{q(coll.cid, safe='')}"
             f"/products/{q(pid, safe='')}")
        return u if entry is None else f"{u}/entry?{urllib.parse.urlencode({'name': entry})}"

    def download(self, coll: Collection, pid: str, dest, whole=False):
        """Fetch <pid>.nc (or, whole=True, the zip) to dest. Returns (bytes, seconds, md5)."""
        url = self.product_url(coll, pid, None if whole else f"{pid}.nc")
        tmp, last = str(dest) + ".part", None
        for attempt in range(1, self.retries + 1):
            t0, n, h = time.time(), 0, hashlib.md5()
            try:
                with self._open(lambda: urllib.request.Request(url, headers={
                        "Authorization": f"Bearer {self.token()}", "User-Agent": USER_AGENT}),
                        f"download {pid}") as r, open(tmp, "wb") as f:
                    want = r.headers.get("Content-Length")
                    while buf := r.read(1 << 20):
                        f.write(buf)
                        h.update(buf)
                        n += len(buf)
                if want is not None and n != int(want):
                    raise ConnectionError(f"{n} of {want} bytes")
                os.replace(tmp, dest)
                return n, time.time() - t0, h.hexdigest()
            except (ConnectionError, TimeoutError, urllib.error.URLError) as e:
                last = repr(e)
            finally:
                if os.path.exists(tmp):
                    os.remove(tmp)
            if attempt < self.retries:
                self._sleep(self.backoff * attempt)
        raise DataStoreError(f"download {pid}: giving up after {self.retries} attempts ({last})")
