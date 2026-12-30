"""Relations between the SARAH-3 variables (ATBD SARAH-3, issue 3.5) and the sun's position."""
from __future__ import annotations

import numpy as np


def clear_sky_index(cal):
    """k(CAL), so that SIS = k x clear-sky SIS (ATBD section 3.10).

    The ATBD text gives no formula for 1.0 < CAL < 1.1; the quadratic is continued there
    (it equals 0.0667 at 1.0 and 0.05 at 1.1).
    """
    cal = np.asarray(cal, dtype=np.float32)
    k = 1.0 - cal
    k = np.where(cal > 0.8, 2.0667 - 3.6667 * cal + 1.6667 * cal ** 2, k)
    k = np.where(cal > 1.1, 0.05, k)
    k = np.where(cal < -0.2, 1.2, k)
    return np.where(np.isfinite(cal), k, np.nan).astype(np.float32)


def cos_sza(lat, lon, doy, hour_utc):
    """Cosine of the solar zenith angle (Spencer 1971 declination and equation of time)."""
    g = 2 * np.pi * (doy - 1 + (hour_utc - 12) / 24) / 365.0
    dec = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g)
           + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    eot = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                    - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))      # minutes
    ha = np.radians(15.0 * (hour_utc + eot / 60.0 - 12.0) + np.asarray(lon))
    la = np.radians(np.asarray(lat))
    return np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha)


def view_zenith(lat, lon, sat_lon=0.0):
    """Viewing zenith angle (degrees) of a geostationary satellite, spherical Earth."""
    re, rs = 6378.137, 42164.0
    c = np.cos(np.radians(lat)) * np.cos(np.radians(np.asarray(lon) - sat_lon))
    d = np.sqrt(rs ** 2 + re ** 2 - 2 * rs * re * c)
    return np.degrees(np.arccos(np.clip((rs * c - re) / d, -1, 1)))
