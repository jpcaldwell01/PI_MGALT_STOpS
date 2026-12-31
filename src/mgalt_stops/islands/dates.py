"""Repair of the dates of a member after its variables have been changed."""

from mgalt_stops.solvers.setup import DIRECT


def repair_dates(problem, member):
    """Let each leg depart when the last one arrives, inside the planet data. Changes ``member``."""
    layout, jd = problem.space.layout, problem.setup.ephemeris.jd
    first, last = jd[0], jd[-1]
    if member[0] < first:
        member[0] = member[0] + (first - member[0])
    if layout.legs == 1:
        _repair_single_leg(problem, member, last)
        return member

    chain_departures(layout, member)
    overshoot = last - (member[layout.departure(layout.legs - 1)] + member[-1])
    if overshoot < 0:
        for leg in range(layout.legs):
            member[layout.departure(leg)] = member[layout.departure(leg)] + overshoot
    return member


def chain_departures(layout, member):
    """Set the departure date of every leg after the first."""
    for leg in range(1, layout.legs):
        member[layout.departure(leg)] = member[layout.departure(leg - 1)] + member[layout.time_of_flight(leg - 1)]


def _repair_single_leg(problem, member, last):
    """Known issues: with the indirect solver, a late arrival sets the time of flight to the
    negative overshoot; with the direct solver, the upper limit subtracts the margin."""
    mission = problem.mission
    if mission.solver == DIRECT:
        days, (less, more) = mission.times_of_flight[0], mission.time_margins[0]
        member[-1] = max(member[-1], days - less)
        member[-1] = min(member[-1], days - more)
    elif member[0] + member[-1] > last:
        member[-1] = last - (member[0] + member[-1])
