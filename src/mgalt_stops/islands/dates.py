"""Repair of the dates of a member after its variables have been changed."""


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
