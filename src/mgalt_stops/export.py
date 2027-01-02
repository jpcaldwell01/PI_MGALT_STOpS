"""The result of a run as JSON, for scripts and other programs. It has the numbers of the report, without rounding."""

import json
from pathlib import Path

from mgalt_stops import __version__
from mgalt_stops.ephemeris.dates import from_jd
from mgalt_stops.flight import describe_flight
from mgalt_stops.optimizer import RunResult
from mgalt_stops.report import advice, gap_size, possible_improvements


def save_json(result: RunResult, file: str | Path, seed: int | None = None):
    """Write ``result_as_dict`` to a file."""
    Path(file).write_text(json.dumps(result_as_dict(result, seed), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def result_as_dict(result: RunResult, seed: int | None = None) -> dict:
    """The mission and its best trajectory in plain types. The names of the values end in their units.

    Only a closed trajectory can be flown. For others, ``what_could_help`` has hints. If the best trajectory could not
    even be calculated, its values are None or empty.
    """
    problem, best = result.problem, result.best
    mission = problem.mission
    solved = best.dates is not None
    return {
        "version": __version__,
        "seed": seed,
        "mission": {
            "bodies": list(mission.bodies),
            "window_start": mission.window_start.isoformat(),
            "window_end": mission.window_end.isoformat(),
            "times_of_flight_days": [float(days) for days in mission.times_of_flight],
            "time_margins_days": [[float(days) for days in margins] for margins in mission.time_margins],
            "launch_mass_kg": float(mission.thrust.mass),
            "solver": mission.solver,
            "goal": mission.goal,
        },
        "closed": solved and problem.is_closed(best),
        "cost": float(best.cost),
        "what_could_help": advice(result),
        "what_could_burn_less": possible_improvements(result),
        "propellant_percent": 100 * float(best.propellant) if solved else None,
        "propellant_kg": float(best.propellant) * float(mission.thrust.mass) if solved else None,
        "flight_time_days": float(best.flight_time) if solved else None,
        "legs": _legs(problem, best) if solved else [],
        "flybys": _flybys(problem, best) if solved else [],
        "choices": [
            {
                "propellant_percent": 100 * float(choice.propellant),
                "flight_time_days": float(choice.flight_time),
                "dates": [_date(choice.dates[0, 0]), *(_date(day) for day in choice.dates[:, 1])],
            }
            for choice in result.choices
        ],
        "evaluations": int(result.evaluations),
        "seconds": float(result.seconds),
    }


def _legs(problem, best):
    bodies, legs = problem.mission.bodies, []
    for number, leg in enumerate(best.legs):
        distance, speed = gap_size(problem, best, number)
        legs.append(
            {
                "from": bodies[number],
                "to": bodies[number + 1],
                "departure": _date(leg.departure),
                "arrival": _date(leg.arrival),
                "days": float(leg.arrival - leg.departure),
                "mass_at_start_kg": float(leg.forward.start[4]),
                "mass_at_end_kg": float(leg.arrival_mass),
                "gap_km": distance,
                "gap_m_per_s": speed,
            }
        )
    return legs


def _flybys(problem, best):
    return [
        {
            "body": flyby.encounter.body,
            "date": _date(flyby.encounter.date),
            "periapsis_height_km": float(flyby.height),
            "lowest_allowed_height_km": float(flyby.lowest),
            "v_infinity_km_per_s": float(flyby.v_infinity),
            "turn_deg": float(flyby.turn),
            "speed_before_km_per_s": float(flyby.speed_before),
            "speed_after_km_per_s": float(flyby.speed_after),
        }
        for flyby in describe_flight(problem, best, points=2, orbit_points=2).flybys
    ]


def _date(jd):
    return from_jd(jd).isoformat(timespec="seconds")
