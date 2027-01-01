"""Variables of the daily and monthly products: names, units and rules.

ERA5 / NORA3 names and units where the quantity is the same. Daily values are the
CM SAF daily values of the calendar day (UTC) = day definition 0000; nothing else can be
made from the daily files. Amounts that add up (radiation energy, sunshine) are totals,
everything else is a mean (decided 30 Dec 2026).

Monthly values (climagg rule, per grid cell: at most 3 missing days):
  mean    mean of the daily values
  total   mean of the daily values x number of days of the month (= the sum if no day is
          missing; a plain sum would count a missing day as zero)
  native  the CM SAF monthly mean (products without daily files, and cloud-top and phase
          values, which do not exist on cloud-free days: the 3-day rule would remove them)
"""
from __future__ import annotations

from dataclasses import dataclass

DAY = 86400.0


@dataclass(frozen=True)
class Var:
    name: str
    code: str            # CM SAF product
    layer: str           # variable in the product files
    units: str
    long_name: str       # without "Daily ..."
    monthly: str         # mean, total, native
    factor: float = 1.0  # native value x factor = daily value in `units`
    bits: int = 12       # mantissa bits kept (as NORA3: 14 temperature, 16 pressure, 12 others)
    standard_name: str = ""
    comment: str = ""
    daily: bool = True   # False: only monthly files exist


_SW = "surface_downwelling_shortwave_flux_in_air"
_DAYTIME = "retrieved in daylight only; mean over cloudy and cloud-free observations"
_CLOUD = "mean over cloudy observations; missing where no cloud was observed"

SARAH = (
    Var("ssrd", "SIS", "SIS", "J m-2", "surface downwelling shortwave radiation", "total", DAY),
    Var("ssrdc", "SIS", "SISC", "J m-2", "surface downwelling shortwave radiation, clear sky", "total", DAY),
    Var("fdir", "SID", "SID", "J m-2", "direct shortwave radiation at the surface (horizontal plane)", "total", DAY),
    Var("cdir", "SID", "SIDC", "J m-2", "direct shortwave radiation at the surface (horizontal plane), clear sky",
        "total", DAY),
    Var("dni", "DNI", "DNI", "W m-2", "direct normal irradiance", "mean",
        standard_name="surface_direct_along_beam_shortwave_flux_in_air"),
    Var("dnic", "DNI", "DNIC", "W m-2", "direct normal irradiance, clear sky", "mean"),
    Var("sdu", "SDU", "SDU", "h", "sunshine duration", "total"),
    Var("cal", "CAL", "CAL", "1", "effective cloud albedo", "mean"),
    Var("ppfd", "PAR", "PAR", "umol m-2 s-1", "photosynthetically active radiation (photon flux density)", "mean",
        comment="not ERA5 par, which is an energy in J m-2"),
    Var("ppfdc", "PAR", "PARC", "umol m-2 s-1", "photosynthetically active radiation (photon flux density), clear sky",
        "mean"),
    Var("dal", "DAL", "DAL", "klx", "daylight illuminance", "mean"),
    Var("dalc", "DAL", "DALC", "klx", "daylight illuminance, clear sky", "mean"),
)

CLARA = (
    Var("ssrd", "SIS", "SIS", "J m-2", "surface downwelling shortwave radiation", "total", DAY),
    Var("ssrdc", "SIS", "SISCLS", "J m-2", "surface downwelling shortwave radiation, clear sky", "total", DAY),
    Var("tcc", "CFC", "cfc", "1", "total cloud cover", "mean", 0.01, standard_name="cloud_area_fraction"),
    Var("lcc", "CFC", "cfc_low", "1", "low cloud cover", "mean", 0.01,
        comment="cloud-top classes of CLARA-A3, not the layers of ERA5"),
    Var("mcc", "CFC", "cfc_middle", "1", "medium cloud cover", "mean", 0.01,
        comment="cloud-top classes of CLARA-A3, not the layers of ERA5"),
    Var("hcc", "CFC", "cfc_high", "1", "high cloud cover", "mean", 0.01,
        comment="cloud-top classes of CLARA-A3, not the layers of ERA5"),
    Var("cph", "CPH", "cph", "1", "fraction of clouds that are liquid", "native", 0.01, comment=_CLOUD),
    Var("cth", "CTO", "cth", "m", "cloud top height", "native", comment=_CLOUD),
    Var("ctp", "CTO", "ctp", "Pa", "cloud top pressure", "native", 100.0, 16,
        standard_name="air_pressure_at_cloud_top", comment=_CLOUD),
    Var("ctt", "CTO", "ctt", "K", "cloud top temperature", "native", 1.0, 14,
        standard_name="air_temperature_at_cloud_top", comment=_CLOUD),
    Var("tclw", "LWP", "lwp_allsky", "kg m-2", "total column cloud liquid water", "mean", comment=_DAYTIME),
    Var("tciw", "IWP", "iwp_allsky", "kg m-2", "total column cloud ice water", "mean", comment=_DAYTIME),
    Var("olr", "OLR", "LW_flux", "W m-2", "outgoing longwave radiation at the top of the atmosphere", "mean",
        standard_name="toa_outgoing_longwave_flux"),
    Var("rsf", "RSF", "SW_flux", "W m-2", "reflected shortwave radiation at the top of the atmosphere", "mean",
        standard_name="toa_outgoing_shortwave_flux"),
    # monthly files only; the native value is a monthly mean flux: x DAY x days = total
    Var("strd", "SDL", "SDL", "J m-2", "surface downwelling longwave radiation", "native", DAY, daily=False),
    Var("ssr", "SNS", "SNS", "J m-2", "surface net shortwave radiation (downward positive)", "native", DAY, daily=False),
    Var("str", "SNL", "SNL", "J m-2", "surface net longwave radiation (downward positive)", "native", DAY, daily=False),
    Var("albedo", "SAL", "blue_sky_albedo_all_mean", "1", "surface albedo (blue sky, with and without snow)", "native",
        0.01, standard_name="surface_albedo", daily=False),
)

VARIABLES = {"sarah3": SARAH, "clara3": CLARA}


def is_total(v: Var) -> bool:
    """Monthly value = amount over the month."""
    return v.monthly == "total" or v.units == "J m-2"
