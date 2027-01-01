"""Repair of a member after its variables have been changed."""

import numpy as np


def repair_member(problem, member):
    """A copy inside the limits, with switches of 0 or 1 and matching dates."""
    member = np.clip(member, *problem.space.limits)
    round_switches(problem.space, member)
    return repair_dates(problem, member)


def repair_members(problem, members):
    """``repair_member`` for every row at once. Also limits the flyby controls to the unit circle.

    Fast enough for the many candidates that a model compares. The solver limits the controls too, in small
    steps, so the member that comes back from it can differ a little.
    """
    layout, jd = problem.space.layout, problem.setup.ephemeris.jd
    members = np.clip(members, *problem.space.limits)
    switches = problem.space.switches
    if switches.any():
        members[:, switches] = np.round(members[:, switches])
    for leg in range(layout.legs - 1):
        controls = members[:, layout.controls(leg)]
        members[:, layout.controls(leg)] = controls / np.maximum(1, np.linalg.norm(controls, axis=1, keepdims=True))

    members[:, 0] = np.maximum(members[:, 0], jd[0])
    if layout.legs == 1:
        members[:, -1] = np.minimum(members[:, -1], jd[-1] - members[:, 0])
        return members
    departures = [layout.departure(leg) for leg in range(layout.legs)]
    flights = members[:, [layout.time_of_flight(leg) for leg in range(layout.legs)]]
    members[:, departures[1:]] = members[:, :1] + np.cumsum(flights[:, :-1], axis=1)
    overshoot = np.minimum(0, jd[-1] - (members[:, departures[-1]] + members[:, -1]))
    members[:, departures] += overshoot[:, None]
    return members


def round_switches(space, member):
    """Make each switch 0 or 1. Changes ``member``."""
    member[space.switches] = np.round(member[space.switches])


def repair_dates(problem, member):
    """Let each leg depart when the last one arrives, inside the planet data. Changes ``member``.

    A flight that arrives after the data ends becomes shorter if it is the only leg, and departs
    earlier otherwise.
    """
    layout, jd = problem.space.layout, problem.setup.ephemeris.jd
    first, last = jd[0], jd[-1]
    if member[0] < first:
        member[0] = member[0] + (first - member[0])
    if layout.legs == 1:
        if member[0] + member[-1] > last:
            member[-1] = last - member[0]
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
