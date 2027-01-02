"""Text summary of a run."""

import math

import numpy as np

from mgalt_stops.ephemeris.constants import AU, BODIES, SECONDS_PER_DAY
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import SPEED_UNIT, describe_flight
from mgalt_stops.optimizer import RunResult
from mgalt_stops.problem import Problem
from mgalt_stops.solvers.result import Evaluation
from mgalt_stops.solvers.setup import SEGMENTED

AT_LIMIT = 0.01  # share of the range next to a limit where a value counts as at the limit
MUCH_PROPELLANT = 0.9  # share of the mass at launch
LOW_MASS = 1  # [kg], a trajectory that burns almost everything has not converged


def format_report(result: RunResult) -> str:
    """What a run has found, as text: the search, the best trajectory, the choices if there are any, and the inputs."""
    mission = result.problem.mission
    parts = _optimization(result), _advice(result), _trajectory(result), _choices(result), _inputs(mission)
    return "\n\n".join("\n".join(part) for part in parts if part)


def _title(text):
    return [text, "-" * len(text)]


def _date(jd):
    return from_jd(jd).strftime("%d/%m/%Y %H:%M:%S")


def _on(switch):
    return "yes" if switch else "no"


def _optimization(result):
    mission, best = result.problem.mission, result.best
    lines = [
        *_title("Optimization Complete"),
        f"Solver Used:         {mission.solver}",
        f"Total Run Time:      {result.seconds / 60:.2f} minutes ({result.seconds / 3600:.2f} hours)",
        f"Parallel:            {_on(mission.parallel)}",
        f"Constraint Pruning:  {_on(mission.constraint_pruning)}",
        f"Cluster Pruning:     {_on(mission.cluster_pruning)}",
        *_clusters(result.problem),
        f"Leg Tracking:        {_on(mission.best_leg_tracking)}",
        f"Total Evaluations:   {result.evaluations}",
        f"Best Total Cost: {best.cost:.2f}" if best.cost >= 0.01 else f"Best Total Cost: {best.cost:.2g}",
        f"  {'Closed' if result.problem.is_closed(best) else 'NOT CLOSED'} within the tolerances",
        *_largest_gap(result),
    ]
    if mission.goal == "propellant":
        closed = "closed, least propellant" if result.choices else "NOT CLOSED within the tolerances, lowest cost"
        lines.append(f"  Goal Propellant: {closed}")
    if mission.legs > 1:
        lines += [
            f"  Cost from {start} to {end}: {cost:.6f}"
            for start, end, cost in zip(mission.bodies, mission.bodies[1:], best.leg_costs, strict=False)
        ]
    return lines


def gap_size(problem: Problem, evaluation: Evaluation, leg: int) -> tuple[float, float]:
    """How far the arcs of a leg miss each other [km, m/s]."""
    gap = describe_flight(problem, evaluation, points=2, orbit_points=2).gaps[leg]
    distance = gap.distance
    if not problem.mission.cost.angle_weight:  # any place on the orbit of the planet will do
        distance = abs(evaluation.forward_end[leg, 0] - evaluation.backward_end[leg, 0])
    return float(distance * AU), float(gap.speed * 1000)


def _largest_gap(result):
    """The gap of the leg where it costs most."""
    problem, best = result.problem, result.best
    if best.dates is None:
        return []
    leg = int(np.argmax(best.leg_costs))
    distance, speed = gap_size(problem, best, leg)
    where = " to ".join(problem.mission.bodies[leg : leg + 2])
    return [f"  Largest gap: {_short(distance)} km and {_short(speed)} m/s, from {where}"]


def _short(number):
    return f"{number:,.0f}" if number >= 10 else f"{number:.2g}"


def advice(result: RunResult) -> list[str]:
    """What to change if the trajectory is not closed: limits of the mission that it has run into."""
    problem, best = result.problem, result.best
    if best.dates is None or problem.is_closed(best):
        return []
    if too_weak := _engine_too_weak(problem):
        return [too_weak]  # what the search has run into does not matter then, and can point the wrong way
    hints = [f"{place} Allow {other} ones." for place, other in _limits_reached(problem, best.member)]
    if best.propellant > MUCH_PROPELLANT:
        hints.append(f"It burns {100 * best.propellant:.0f} percent of the mass. Try a higher isp or less thrust.")
    if _always_at_full_thrust(problem, best.member):
        hints.append("The engine runs at full thrust all the time. Try more thrust, or a lighter spacecraft.")
    return [*hints, "Search again with another seed, or longer, with more migrations or larger islands."]


def possible_improvements(result: RunResult) -> list[str]:
    """Limits of the mission that a closed trajectory has run into. Beyond them one may burn less propellant."""
    problem, best = result.problem, result.best
    if problem.mission.goal != "propellant" or not result.choices:
        return []
    limits = _limits_reached(problem, best.member)
    return [f"{place} If you allow {other} ones, it may burn less." for place, other in limits]


def _advice(result):
    hints, better = advice(result), possible_improvements(result)
    title = _title("What Could Help" if hints else "What Could Burn Less")
    return [*title, *(f"- {hint}" for hint in hints or better)] if hints or better else []


def speed_changes(problem: Problem) -> tuple[float, float]:
    """What the engine and the launch vehicle can do in the longest flight time, and what a flight from the first to the
    last planet needs without flybys: a Hohmann transfer between circular orbits [km/s]."""
    mission, setup, space = problem.mission, problem.setup, problem.space
    seconds = SECONDS_PER_DAY * sum(space.high[space.layout.time_of_flight(leg)] for leg in range(mission.legs))
    burned = setup.mass_flow * seconds / setup.mass
    can = math.inf if burned >= 1 else -setup.thrust / setup.mass_flow / 1000 * math.log(1 - burned)
    year = BODIES["Earth"].period
    start, end = ((BODIES[body].period / year) ** (2 / 3) for body in (mission.bodies[0], mission.bodies[-1]))
    middle = (start + end) / 2
    leave = abs(math.sqrt(2 / start - 1 / middle) - math.sqrt(1 / start))
    arrive = abs(math.sqrt(1 / end) - math.sqrt(2 / end - 1 / middle))
    return can + float(np.hypot(*setup.launch_dv)), (leave + arrive) * SPEED_UNIT


def _engine_too_weak(problem):
    """A hint if the mission is out of reach whatever the search does. Flybys can save much, so only without them."""
    mission = problem.mission
    if mission.legs > 1 or problem.setup.solar_power:
        return None
    can, need = speed_changes(problem)
    if can >= need:
        return None
    start, end = mission.bodies
    return (
        f"The engine is too weak. At full thrust all the time, the speed changes by {can:.1f} km/s in the longest "
        f"flight that is allowed, and a flight from {start} to {end} needs about {need:.1f} km/s. "
        "Allow longer flights, or try more thrust or a lighter spacecraft."
    )


def _limits_reached(problem, member):
    """What a trajectory has run into, and which values lie beyond it: 'shorter', 'longer', 'earlier' or 'later'."""
    mission, space = problem.mission, problem.space
    limits = []
    for leg in range(mission.legs):
        gene = space.layout.time_of_flight(leg)
        if at := _limit_reached(member, space, gene):
            way = f"The flight from {mission.bodies[leg]} to {mission.bodies[leg + 1]}"
            limits.append((f"{way} takes the {at}est time that is allowed, {member[gene]:.0f} days.", f"{at}er"))
    if at := _limit_reached(member, space, 0):
        day, other = ("first", "earlier") if at == "short" else ("last", "later")
        limits.append((f"It leaves at the {day} days of the launch window.", other))
    return limits


def _limit_reached(member, space, gene):
    """'short' or 'long' if a date or a flight time lies at its lower or upper limit."""
    low, high = space.low[gene], space.high[gene]
    if high == low:
        return None
    place = (member[gene] - low) / (high - low)
    return "short" if place < AT_LIMIT else "long" if place > 1 - AT_LIMIT else None


def _always_at_full_thrust(problem, member):
    mission, layout = problem.mission, problem.space.layout
    if mission.solver not in SEGMENTED:
        return True  # these engines never stop
    genes = np.concatenate([np.arange(layout.size)[layout.steering_genes(leg)][::2] for leg in range(mission.legs)])
    return np.mean(member[genes] >= 0.95 * problem.space.high[genes]) >= 0.9


def _clusters(problem):
    mission, space = problem.mission, problem.space
    if not mission.cluster_pruning:
        return []
    if problem.clusters_found is None:
        return ["  Did not run: it needs a DE island and at least one migration."]
    if not problem.clusters_found:
        return ["  Found no clusters, so it has not limited the dates. This is usual in short runs."]
    low, high = space.pruned_low, space.pruned_high
    lines = [
        "  It limited the last rounds of the search to these dates:",
        f"  Departure from {mission.bodies[0]}: {_date(low[0])} to {_date(high[0])}",
    ]
    for leg in range(mission.legs):
        gene = space.layout.time_of_flight(leg)
        lines.append(
            f"  Time of flight from {mission.bodies[leg]} to {mission.bodies[leg + 1]}: "
            f"{low[gene]:.2f} to {high[gene]:.2f} days"
        )
    return lines


def _trajectory(result):
    mission, legs = result.problem.mission, result.best.legs
    lines = _title("Trajectory (dates as DD/MM/YYYY)")
    if not legs:
        return [*lines, "The best member could not be integrated."]
    if not result.problem.is_closed(result.best):
        lines.append("NOT A FLIGHT: its arcs do not meet, so do not use these numbers.")
    layout, member = result.problem.space.layout, result.best.member
    lines.append(f"Departure from {mission.bodies[0]}: {_date(legs[0].departure)}")
    flybys = describe_flight(result.problem, result.best, points=2, orbit_points=2).flybys
    for number, (leg, body) in enumerate(zip(legs, mission.bodies[1:], strict=True), 1):
        end_mass = leg.arrival_mass
        lines += [
            f"{'Arrival at' if number == len(legs) else 'Flyby of'} {body}: {_date(leg.arrival)}",
            f"  Time of Flight:    {leg.arrival - leg.departure:.2f} days",
            f"  Mass at Start:     {leg.forward.start[4]:.2f} kg",
            f"  Mass at End:       {end_mass:.2f} kg",
        ]
        if layout.sides and number < len(legs):
            lines.append(
                f"  Around the Planet: {'clockwise' if member[layout.side(number - 1)] else 'counterclockwise'}"
            )
        if number < len(legs):
            flyby = flybys[number - 1]
            lines += [
                f"  Periapsis Height:  {flyby.height:.0f} km, allowed from {flyby.lowest:.0f} km",
                f"  V Infinity:        {flyby.v_infinity:.3f} km/s, turned by {flyby.turn:.2f} deg",
                f"  Heliocentric Speed: {flyby.speed_before:.3f} km/s before, {flyby.speed_after:.3f} km/s after",
            ]
        if end_mass <= LOW_MASS:
            lines.append(
                f"  WARNING: almost no mass is left. The trajectory to {body} has most likely not converged. "
                "Try other engine options."
            )
    days = sum(leg.arrival - leg.departure for leg in legs)
    burned = mission.thrust.mass - legs[-1].arrival_mass
    return [
        *lines,
        f"Total Flight Time: {days:.2f} days ({days / 365.25:.2f} years)",
        f"Propellant Mass Fraction: {burned / mission.thrust.mass * 100:.2f} percent",
    ]


def _choices(result):
    """Other closed trajectories, which trade propellant for flight time."""
    if len(result.choices) < 2:
        return []
    bodies = result.problem.mission.bodies
    lines = _title("Choices between propellant and flight time")
    lines.append("  ".join(["Propellant", "    Flight Time", *(f"{body:10}" for body in bodies)]).rstrip())
    for choice in result.choices:
        dates = [choice.dates[0, 0], *choice.dates[:, 1]]
        lines.append(
            "  ".join(
                [
                    f"{100 * choice.propellant:8.2f} %",
                    f"{choice.flight_time:10.1f} days",
                    *(f"{from_jd(date):%d/%m/%Y}" for date in dates),
                ]
            )
        )
    return lines


def _inputs(mission):
    thrust = mission.thrust
    newton = "{:.4f} to {:.4f}".format(*thrust.thrust) if thrust.method == "variable" else f"{thrust.full_thrust:.4f}"
    name = "solar electric" if thrust.method == "equation" else thrust.method
    at = " at 1 AU" if thrust.method == "equation" else ""
    lines = [*_title("Inputs"), f"Launch Window: {mission.window_start:%d/%m/%Y} to {mission.window_end:%d/%m/%Y}"]
    for leg, (days, (less, more)) in enumerate(zip(mission.times_of_flight, mission.time_margins, strict=True)):
        lines.append(
            f"Time of Flight from {mission.bodies[leg]} to {mission.bodies[leg + 1]}: "
            f"{days:.0f} days (-{less:.0f} +{more:.0f})"
        )
    engines = f"Engines: {name} thrust, {newton} N{at}, Isp {thrust.isp:.0f} s, {thrust.full_mass_flow:.4e} kg/s{at}"
    return [*lines, engines]
