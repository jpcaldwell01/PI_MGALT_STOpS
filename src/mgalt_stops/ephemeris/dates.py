"""Conversion between calendar dates and Julian dates."""
import math
from datetime import datetime, timedelta

_JULIAN_DAY_OF_ORDINAL_0 = 1721425      # at noon


def to_jd(date: datetime) -> float:
    """Julian date of a (UTC) calendar date."""
    noon = date.toordinal() + _JULIAN_DAY_OF_ORDINAL_0
    return noon + (date.hour - 12) / 24 + date.minute / 1440 + date.second / 86400 + date.microsecond / 86400000000


def from_jd(jd: float) -> datetime:
    """Calendar date of a Julian date, rounded down to a microsecond."""
    day = math.floor(jd + 0.5)
    fraction = jd + 0.5 - day
    return datetime.fromordinal(day - _JULIAN_DAY_OF_ORDINAL_0) + timedelta(microseconds=int(fraction * 86400e6))
