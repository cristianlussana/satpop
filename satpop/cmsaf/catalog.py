"""SARAH-3 and CLARA-A3: collections, product codes, product identifiers.

Facts read from the Data Store catalogue on 30 Dec 2026 (see the design doc
claude/sarah3_bigeu_download_design.md).
"""
from __future__ import annotations

import datetime as dt
import re
from dataclasses import dataclass, field

# <CODE><step><YYYYMMDD><rest>, e.g. SISdm202007010000004231000101MA (CDR),
# SDUds2026122800000042310001I1MA (ICDR), SISdm20200701000000319AVPOS01GL
_ID = re.compile(r"^(?P<code>[A-Z]{3})(?P<step>dm|ds|mm|ms|in|pm|mh)(?P<date>\d{8})\w+$")

STEP_NAMES = {"dm": "daily", "ds": "daily", "mm": "monthly", "ms": "monthly",
              "in": "30min", "pm": "pentad", "mh": "monthly histogram"}


@dataclass(frozen=True)
class Collection:
    key: str
    cid: str
    title: str
    doi: str
    first: dt.date
    cdr_end: dt.date           # later days are ICDR
    spacing: float             # degrees
    daily: tuple               # codes with a daily product
    monthly: tuple
    sums: tuple = ()           # codes whose daily/monthly product is a sum (ds, ms)
    halfhourly: tuple = ()
    last: dict = field(default_factory=dict)      # code -> last day, if the series has ended
    main: dict = field(default_factory=dict)      # code -> main NetCDF variable, if not the code

    def codes(self, freq: str) -> tuple:
        return {"daily": self.daily, "monthly": self.monthly, "30min": self.halfhourly}[freq]

    def step(self, code: str, freq: str) -> str:
        """Two-letter averaging code of `code` at freq daily / monthly / 30min."""
        if code not in self.codes(freq):
            raise KeyError(f"{self.key} has no {freq} {code}")
        if freq == "30min":
            return "in"
        return freq[0] + ("s" if code in self.sums else "m")


SARAH3 = Collection(
    "sarah3", "EO:EUM:DAT:0863", "SARAH-3", "10.5676/EUM_SAF_CM/SARAH/V003",
    dt.date(1983, 1, 1), dt.date(2020, 12, 31), 0.05,
    daily=("SIS", "SID", "DNI", "SDU", "CAL", "PAR", "DAL"),
    monthly=("SIS", "SID", "DNI", "SDU", "CAL", "PAR", "DAL"),
    sums=("SDU",),
    halfhourly=("SIS", "SID", "DNI", "CAL", "PAR", "DAL"),
)

CLARA3 = Collection(
    "clara3", "EO:EUM:DAT:0874", "CLARA-A3", "10.5676/EUM_SAF_CM/CLARA_AVHRR/V003",
    dt.date(1979, 1, 1), dt.date(2020, 12, 31), 0.25,
    daily=("SIS", "CFC", "CPH", "CTO", "LWP", "IWP", "OLR", "RSF"),
    monthly=("SIS", "SDL", "SNS", "SNL", "SRB", "SAL",
             "CFC", "CPH", "CTO", "LWP", "IWP", "OLR", "RSF"),
    last={"LWP": dt.date(2025, 5, 31), "IWP": dt.date(2025, 5, 31)},   # catalogue, 30 Dec 2026
    main={"CTO": "cth", "OLR": "LW_flux", "RSF": "SW_flux", "SAL": "black_sky_albedo_all_mean"},
)

COLLECTIONS = {c.key: c for c in (SARAH3, CLARA3)}


@dataclass(frozen=True)
class ProductId:
    pid: str
    code: str
    step: str
    date: dt.date


def parse_id(pid: str) -> ProductId:
    m = _ID.match(pid)
    if not m:
        raise ValueError(f"unexpected product identifier {pid!r}")
    return ProductId(pid, m["code"], m["step"], dt.datetime.strptime(m["date"], "%Y%m%d").date())
