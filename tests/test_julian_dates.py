"""Calendar and Julian dates. The numbers come from the julian package 0.14, which the project used before."""

from datetime import datetime, timedelta

import adapter
import pytest

DATES = [
    (datetime(1970, 1, 1), 2440587.5),
    (datetime(2000, 1, 1, 12), 2451545.0),
    (datetime(2020, 11, 1), 2459154.5),
    (datetime(2024, 2, 29, 18, 30, 15), 2460370.2710069446),
    (datetime(2030, 12, 31, 18), 2462867.25),
]


@pytest.mark.parametrize("date, jd", DATES)
def test_to_julian_date(date, jd):
    assert adapter.to_jd(date) == jd


@pytest.mark.parametrize("date, jd", DATES)
def test_from_julian_date(date, jd):
    assert abs(adapter.from_jd(jd) - date) < timedelta(milliseconds=1)
