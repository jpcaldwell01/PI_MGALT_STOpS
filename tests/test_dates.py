"""Date repair and cluster pruning."""

import adapter
import numpy as np
import pytest


@pytest.mark.parametrize("name", ["indirect_2", "indirect_5", "direct_2", "direct_5"])
def test_fixed_dates_are_consistent_and_leave_other_genes_alone(mission, name):
    m = mission(name)
    x = m.low + np.random.rand(len(m.low)) * (m.high - m.low)
    y = adapter.fix_dates(m, x)
    departures = [m.departure_index(leg) for leg in range(m.legs)]
    for leg in range(1, m.legs):
        assert y[departures[leg]] == y[departures[leg - 1]] + y[m.tof_index(leg - 1)]
    others = np.setdiff1d(np.arange(len(x)), departures[1:])
    np.testing.assert_array_equal(y[others], x[others])


@pytest.mark.parametrize("name", ["indirect_1", "direct_1"])
def test_single_transfer_past_the_ephemeris_is_shortened(mission, name):
    m = mission(name)
    last = adapter.ephemeris_dates(m)[1]
    x = (m.low + m.high) / 2
    x[0] = last - 700
    y = adapter.fix_dates(m, x)
    assert y[0] + y[m.tof_index(0)] == pytest.approx(last, abs=1e-6)


def test_direct_single_transfer_keeps_a_time_of_flight_inside_its_limits(mission):
    m = mission("direct_1")
    x = (m.low + m.high) / 2
    for days in (m.low[m.tof_index(0)], m.high[m.tof_index(0)] - 1, m.high[m.tof_index(0)]):
        x[m.tof_index(0)] = days
        np.testing.assert_array_equal(adapter.fix_dates(m, x), x)


def test_ephemeris_covers_a_mission_over_one_new_year():
    span = [2459200.0, 2459400.0]  # Dec 2020 to Jul 2021
    _, _, jd = adapter.planet_table(["Earth", "Mars"], span)
    assert jd[0] <= span[0] and jd[-1] >= span[1]


def test_stored_ephemeris_has_no_gaps():
    """Every body has a sample every 6 hours from 1970 to 2030, also from one yearly file to the next."""
    for body in ("Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto"):
        _, _, jd = adapter.planet_table([body], [2440588.0, 2462867.0])
        assert (jd[0], jd[-1]) == (2440587.5, 2462867.25)
        np.testing.assert_allclose(np.diff(jd), 0.25, rtol=0, atol=1e-6)


def test_cluster_pruning_shrinks_the_limits_to_the_dense_region(mission):
    m = mission("indirect_2")
    centre = np.array([m.low[0] + 300, 800.0, 1500.0])
    dense = centre + np.random.uniform(-4, 4, (300, 3))
    stray = np.column_stack([np.random.uniform(m.low[i], m.high[i], 20) for i in (0, 10, 18)])
    picks = np.vstack([dense, stray])
    dates = np.column_stack([picks, picks[:, 0] + picks[:, 1]])  # [departure, tof 1, tof 2, flyby date]
    low, high = adapter.prune_clusters(m, dates)
    np.testing.assert_allclose(low, dense.min(axis=0), atol=8)
    np.testing.assert_allclose(high, dense.max(axis=0), atol=8)
    assert (low <= dense.min(axis=0)).all() and (high >= dense.max(axis=0)).all()


def test_cluster_pruning_keeps_the_limits_without_a_cluster(mission):
    m = mission("indirect_2")
    picks = np.column_stack([np.random.uniform(m.low[i], m.high[i], 60) for i in (0, 10, 18)])
    low, high = adapter.prune_clusters(m, np.column_stack([picks, picks[:, 0] + picks[:, 1]]))
    np.testing.assert_array_equal(low, m.low[[0, 10, 18]])
    np.testing.assert_array_equal(high, m.high[[0, 10, 18]])


def test_new_members_respect_pruned_limits(mission):
    m = adapter.set_algorithms(mission("indirect_2"), GA={"Npop": 30}, MBH={"N1_Outer": 30})
    adapter.set_pruned_limits(m, 0, m.low[0] + 100, m.low[0] + 110)
    for name in ("GA", "MBH"):
        start = adapter.generate_population(m, name)[:, 0]
        assert start.min() >= m.low[0] + 100 and start.max() <= m.low[0] + 110
