"""The numbers of the page, in the units that it shows. The page itself only draws them and interpolates in between."""

import math

import numpy as np

from mgalt_stops import __version__
from mgalt_stops.colors import leg_color
from mgalt_stops.ephemeris.constants import AU, BODIES, SECONDS_PER_DAY, SUN_MU, TU_DAYS
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.flight import PER_REVOLUTION, SPEED_UNIT, describe_flight
from mgalt_stops.numerics.vectors import cross
from mgalt_stops.optimizer import RunResult
from mgalt_stops.solvers.cost import angle_gap, flight_time_slope, scaled_gaps
from mgalt_stops.solvers.eom import SMALLEST_COSTATE
from mgalt_stops.solvers.evaluation import with_trajectory
from mgalt_stops.solvers.setup import FORWARD_ONLY, INDIRECT, MU, SEGMENTED, TU

POINTS = 3600  # of all arcs together, so that the file stays small
FEWEST, MOST = 120, 600  # of an arc
ORBIT_POINTS = 240
PLANET_STEPS = 120  # places of a planet in one of its years
UNIX_EPOCH = 2440587.5  # Julian date
ACCELERATION = 1e6  # mm/s^2 in 1 km/s^2


def describe_run(result: RunResult, seed: int | None = None) -> dict:
    """Everything that the page shows, ready for JSON."""
    problem, mission = result.problem, result.problem.mission
    choices = result.choices if len(result.choices) > 1 else [result.best]
    return {
        "title": " → ".join(mission.bodies),
        "bodies": list(mission.bodies),
        "solver": mission.solver,
        "steering": "segments" if mission.solver in SEGMENTED else "costates",
        "limited": mission.solver == INDIRECT,  # the costates, to -1 to 1
        "forward_only": mission.solver in FORWARD_ONLY,
        "au": AU,
        "sun_mu": SUN_MU,
        "time_unit": TU_DAYS,
        "colors": [leg_color(leg) for leg in range(mission.legs)],
        "facts": _facts(result, seed),
        "flights": [_flight(problem, choice, POINTS // len(choices)) for choice in choices],
    }


def _facts(result, seed):
    """What the run was asked for, as pairs of words."""
    mission, thrust = result.problem.mission, result.problem.mission.thrust
    follows = result.problem.setup.flow_follows_thrust
    engine = f"{thrust.full_thrust:.3g} N at most" + (" at 1 AU, on solar power" if thrust.method == "equation" else "")
    flow = f"{thrust.full_mass_flow * SECONDS_PER_DAY:.3g} kg per day"
    facts = [
        ("Goal", "least propellant" if mission.goal == "propellant" else "arcs that meet"),
        ("Solver", mission.solver),
        ("Launch window", " to ".join(f"{day.day} {day:%b %Y}" for day in (mission.window_start, mission.window_end))),
        ("Mass at launch", f"{thrust.mass:,.0f} kg"),
        ("Engine", engine),
        ("Specific impulse", f"{thrust.isp:,.0f} s"),
        ("Mass flow", flow + (" at full thrust, less with less thrust" if follows else " whenever it runs")),
        ("Trajectories tried", f"{result.evaluations:,}"),
        *([("Seed", str(seed))] if seed is not None else []),
        ("Written by", f"PI-MGALT-STOpS {__version__}"),
    ]
    return [list(fact) for fact in facts]


def _flight(problem, evaluation, most):
    """One trajectory with about ``most`` points. Without ``legs`` if it could not be integrated."""
    if evaluation.dates is None:
        return {"closed": False, "verdict": "The best member of the search could not be integrated.", "legs": []}
    evaluation, points = _sampled(problem, evaluation, most)
    flight, setup = describe_flight(problem, evaluation, points, ORBIT_POINTS), problem.setup
    launch, arrival = flight.dates[0], flight.dates[-1]
    legs = [
        {
            "start": _tidy(leg.departure - launch, 8),
            "end": _tidy(leg.arrival - launch, 8),
            "wanted": float(setup.times_of_flight[i]),
            "masses": [_tidy(leg.forward.start[4], 8), _tidy(leg.arrival_mass, 8)],
            "arcs": [
                _arc(problem, leg, arc, track, launch) for arc, track in zip(leg.arcs, flight.tracks[i], strict=True)
            ],
            "match": _match(problem, evaluation, i, flight.gaps[i]),
        }
        for i, leg in enumerate(evaluation.legs)
    ]
    tracks = [track for leg in flight.tracks for track in leg]
    return {
        "closed": flight.closed,
        "verdict": _verdict(problem, evaluation, flight),
        "cost": _tidy(evaluation.cost),
        "gap_cost": _tidy(problem.gap_costs([evaluation])[0]),
        "launch": round((launch - UNIX_EPOCH) * 86400e3),  # [ms], as JavaScript counts
        "days": _tidy(arrival - launch, 8),
        "propellant": _tidy(evaluation.propellant),
        "views": [_tidy(view) for view in flight.views],
        "strongest": _tidy(max(np.max(track.thrust) for track in tracks)),
        "legs": legs,
        "encounters": [
            {
                "body": encounter.body,
                "kind": encounter.kind,
                "day": _tidy(encounter.date - launch, 8),
                "position": _tidy(encounter.position, 7),
            }
            for encounter in flight.encounters
        ],
        "planets": _planets(problem, flight),
        "flybys": [_flyby(problem, evaluation, i, flyby) for i, flyby in enumerate(flight.flybys)],
    }


def _sampled(problem, evaluation, most):
    """The trajectory with as many points as the page needs, and their number for each arc."""
    solver, setup = problem.mission.solver, problem.setup
    if not evaluation.legs:
        evaluation = with_trajectory(solver, setup, evaluation)
    arcs = [arc for leg in evaluation.legs for arc in leg.arcs]
    turns = max(np.ptp(arc.states[:, -4]) / 360 for arc in arcs)
    points = max(min(max(most // len(arcs), FEWEST), MOST), math.ceil(turns * PER_REVOLUTION))
    samples = points
    if solver in SEGMENTED:
        samples = max(2, -(-points // len(arcs[0].thrust)))
    return with_trajectory(solver, setup, evaluation, samples), points


def _verdict(problem, evaluation, flight):
    """Whether this is a flight, in words."""
    bodies = problem.mission.bodies
    if flight.closed:
        what = "The flight ends at its target" if problem.mission.solver in FORWARD_ONLY else "The arcs meet"
        return f"{what} within the tolerances."
    if problem.gap_costs([evaluation])[0] <= 1:
        return "It burns more than the whole spacecraft weighs."
    worst = int(np.argmax(evaluation.leg_costs))
    gap = flight.gaps[worst]
    size = f"{_words(gap.distance * AU)} km and {_words(gap.speed * 1000)} m/s"
    if problem.mission.solver in FORWARD_ONLY:
        return f"The spacecraft misses {bodies[1]} by {size}."
    return f"Between {bodies[worst]} and {bodies[worst + 1]} the two arcs miss each other by {size}."


def _words(number):
    return f"{number:,.0f}" if number >= 10 else f"{number:.2g}"


# ---- The path and its equations ------------------------------------------------------------------ #


def _arc(problem, leg, arc, track, launch):
    """An arc by columns: where the spacecraft is, and every term of the equations of motion in docs/model.md."""
    setup, backward = problem.setup, arc is leg.backward
    days = (leg.arrival if backward else leg.departure) + (arc.times - backward * arc.times[0]) * TU_DAYS
    order = slice(None, None, -1 if backward else 1)

    def along(column):  # the points of a track are points of its arc, so nothing is between them
        return np.interp(track.dates, days[order], column[order])

    u, v = (along(arc.states[:, i]) for i in (-3, -2))  # [DU/TU]
    radius, mass, share = track.radius, track.mass, track.thrust / setup.thrust if setup.thrust else track.thrust
    push = track.thrust / mass * 1000  # [mm/s^2]
    phi = np.radians(np.nan_to_num(track.angle))
    unit = SPEED_UNIT**2 / AU * ACCELERATION  # DU/TU^2 in mm/s^2, for what is a product of two speeds
    pull = SUN_MU / (radius * AU) ** 2 * ACCELERATION
    turning, mixing, out, ahead = v**2 / radius * unit, -u * v / radius * unit, push * np.sin(phi), push * np.cos(phi)
    columns = {
        "day": _tidy(track.dates - launch, 9),
        "x": _tidy(track.positions[:, 0], 7),
        "y": _tidy(track.positions[:, 1], 7),
        "radius": _tidy(radius, 7),
        "speed": _tidy(track.speed),
        "outward": _tidy(u * SPEED_UNIT),
        "onward": _tidy(v * SPEED_UNIT),
        "mass": _tidy(mass, 7),
        "thrust": _tidy(track.thrust),
        "available": _tidy(track.available),
        "angle": _tidy(track.angle),
        "push_x": _tidy(track.direction[:, 0]),
        "push_y": _tidy(track.direction[:, 1]),
        "turning": _tidy(turning),
        "pull": _tidy(-pull),
        "push_out": _tidy(out),
        "outward_rate": _tidy(turning - pull + out),
        "mixing": _tidy(mixing),
        "push_ahead": _tidy(ahead),
        "onward_rate": _tidy(mixing + ahead),
        "weaker": _tidy(pull / np.where(push > 0, push, np.nan)),  # the engine than the Sun
        "angle_rate": _tidy(np.degrees(v / radius) / TU_DAYS),  # [deg per day]
        "flow": _tidy(setup.mass_flow * SECONDS_PER_DAY * (share if setup.flow_follows_thrust else track.thrust > 0)),
    }
    if problem.mission.solver not in SEGMENTED:
        columns |= _costates(problem, [along(arc.states[:, i]) for i in range(3)], radius, u, v)
    return columns


def _costates(problem, costates, radius, u, v):
    """The costates as the equations use them, and the terms of their changes for each TU."""
    if problem.mission.solver == INDIRECT:  # see ``eom.indirect_rates``
        costates = [np.where(c == 0, SMALLEST_COSTATE, np.clip(c, -1, 1)) for c in costates]
    first, second, third = costates
    terms = {
        "first_third": -third,
        "first_second": v / radius * second,
        "second_first": -2 * v * first / radius,
        "second_second": u * second / radius,
        "third_first": v**2 * first / radius**2,
        "third_second": -u * v * second / radius**2,
        "third_pull": -2 * MU * first / radius**3,
    }
    for name in ("first", "second", "third"):
        terms[f"{name}_rate"] = sum(term for key, term in terms.items() if key.startswith(name + "_"))
    return {name: _tidy(c) for name, c in {"first": first, "second": second, "third": third, **terms}.items()}


def _planets(problem, flight):
    """Orbits, and the places of the planets during the flight at equal steps of time."""
    planets, ephemeris, (launch, *_, arrival) = {}, problem.setup.ephemeris, flight.dates
    for i, encounter in enumerate(flight.encounters):
        if encounter.body in planets:
            continue
        steps = max(2, math.ceil((arrival - launch) / BODIES[encounter.body].period * PLANET_STEPS))
        places = np.array([body_state(ephemeris, date, i)[0][:2] for date in np.linspace(launch, arrival, steps + 1)])
        planets[encounter.body] = {
            "orbit": _tidy(encounter.orbit, 5),
            "x": _tidy(places[:, 0] / AU, 5),
            "y": _tidy(places[:, 1] / AU, 5),
        }
    return planets


# ---- Where the arcs meet ------------------------------------------------------------------------- #


def _match(problem, evaluation, leg, gap):
    """The gaps of a leg, in the order of the cost: distance, angle, outward and onward speed, and flight time."""
    setup, ahead, back = problem.setup, evaluation.forward_end[leg], evaluation.backward_end[leg]
    gaps = back[:4] - ahead[:4]
    gaps[1] = angle_gap(gaps[1])
    units = np.array([AU, 1, SPEED_UNIT * 1000, SPEED_UNIT * 1000])  # km, deg, m/s, m/s
    late = float(np.diff(evaluation.dates[leg])[0] - setup.times_of_flight[leg])
    return {
        "ends": _tidy(gap.ends, 10),
        "angle": _tidy(ahead[1] % 360, 10),
        "radius": _tidy(ahead[0] * AU, 10),  # [km]
        "speeds": _tidy(np.array([ahead[2:4], back[2:4]]) * SPEED_UNIT, 9),  # outward and onward [km/s]
        "distance": _tidy(gap.distance * AU),
        "speed": _tidy(gap.speed * 1000),
        "gaps": _tidy(gaps * units),
        "tolerances": _tidy(setup.tolerances * units),
        "weights": _tidy(setup.weights),
        "costs": _tidy(scaled_gaps(setup, gaps) ** 2),
        "cost": _tidy(evaluation.leg_costs[leg]),
        "late": _tidy(late),  # [days]
        "late_tolerance": _tidy(setup.time_tolerance * TU / SECONDS_PER_DAY),
        "late_weight": setup.time_weight,
        "late_cost": _tidy((late * flight_time_slope(setup)) ** 2),
    }


# ---- Flybys -------------------------------------------------------------------------------------- #


def _flyby(problem, evaluation, leg, flyby):
    """A flyby, with what ``solvers.flyby.gravity_assist`` needs to repeat it at another distance.

    Vectors have x away from the Sun, y the way the planet moves, and z to the north.
    """
    setup, body, encounter = problem.setup, leg + 1, flyby.encounter
    planet = evaluation.legs[leg].arrival_planet
    position, velocity = planet[:3], planet[3:]
    outward = np.array([*position[:2], 0]) / np.linalg.norm(position[:2])
    onward = np.array([-outward[1], outward[0], 0])
    frame = np.array([outward, onward, [0, 0, 1]])
    before = flyby.v_infinity * (flyby.incoming[0] * outward + flyby.incoming[1] * onward)
    left = cross(cross(position, velocity), before)
    if len(setup.genes.side) and evaluation.member[setup.genes.side[leg]] == 1:
        left = -left
    length = np.linalg.norm(left)
    return {
        "body": encounter.body,
        "number": encounter.number,
        "mu": float(setup.body_mu[body]),
        "planet_radius": BODIES[encounter.body].radius,
        "lowest": float(setup.min_flyby_radius[body]),
        "sphere": float(setup.soi_radius[body]),
        "periapsis": _tidy(flyby.periapsis, 9),
        "turn": _tidy(flyby.turn),
        "v_infinity": _tidy(flyby.v_infinity, 9),
        "before": _tidy(frame @ before, 9),  # relative to the planet
        "left": _tidy(frame @ (left / length if length else left), 9),  # the way it turns, length 1
        "planet": _tidy(frame @ velocity, 9),
        "speed_before": _tidy(flyby.speed_before),
        "speed_after": _tidy(flyby.speed_after),
        "clockwise": bool(len(setup.genes.side) and evaluation.member[setup.genes.side[leg]] == 1),
    }


def _tidy(values, digits=6):
    """Numbers with so many digits as plain Python values, and None for those that do not exist."""
    values = np.asarray(values, dtype=float)
    if values.ndim:
        return [_tidy(value, digits) for value in values] if values.ndim > 1 else [_digits(v, digits) for v in values]
    return _digits(values, digits)


def _digits(value, digits):
    if not math.isfinite(value):
        return None
    value = float(f"{value:.{digits}g}")
    return int(value) if value.is_integer() and abs(value) < 1e15 else value
