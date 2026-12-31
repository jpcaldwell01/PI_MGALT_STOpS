"""Inputs for run_originals.m: a few trajectories, paths past a planet and distances from the Sun."""

import json
import sys

import numpy as np

from mgalt_stops.ephemeris.constants import AU, BODIES, SUN_MU, TU_DAYS
from mgalt_stops.ephemeris.state import body_state
from mgalt_stops.ephemeris.tables import load_ephemeris

SEGMENTS = 6
CONSTANT = {"thrust_method": "constant", "thrust": 2.26, "mdot_method": "constant", "mdot": 3.84e-5}
VARIABLE = {**CONSTANT, "thrust_method": "variable", "thrust": [0, 2.26]}
SOLAR = {
    "thrust_method": "equation",
    "thrust": "SolarSail_thrust",
    "mdot_method": "equation",
    "mdot": "SolarSail_mdot",
}
SOLAR_CONSTANT_FLOW = {**SOLAR, "mdot_method": "constant", "mdot": 6.787e-5}
LT_COST = {"tolR": 0.01, "tolTheta": 0.1, "tolU": 0.01, "tolV": 0.01, "R": 1, "Theta": 1, "U": 1, "V": 1, "tt": 1}


def trajectory(solver, engine, member, wanted_days, ends_on_orbit=False, **launch):
    member = [float(gene) for gene in member]
    dates = [member[0], member[0] + member[-1]]
    ephemeris = load_ephemeris(("Earth", "Mars"), *dates)
    states = [[body_state(ephemeris, jd, body) for body in (0, 1)] for jd in dates]
    thrust = {**engine, "m0": 5000, "Isp": 3000, "Nseg": SEGMENTS, "tt_end": wanted_days, **launch}
    return {
        "member": member,
        "OPT": {
            "solver": solver,
            "thrust": thrust,
            "cost": {**LT_COST, "Theta": 0 if ends_on_orbit else 1},
            "weighting": {"W_tof_conv": 3.5},
        },
        "BOD": {
            "bodies": ["Earth", "Mars"],
            "JD": dates,
            "R": [[list(position) for position, _ in at_date] for at_date in states],
            "V": [[list(velocity) for _, velocity in at_date] for at_date in states],
        },
    }


def trajectories():
    indirect, direct = "LT_IN_FSM_2D", "LT_DIR_FSM_2D"
    on_off = np.column_stack(([1, 0, 1, 1, 0, 1], [10, 200, 350, 45, 90, 170])).ravel()
    thrust = np.column_stack(([2.0, 0, 1.1, 0.3, 2.26, 0.7], [10, 200, 350, 45, 90, 170])).ravel()
    return [
        trajectory(indirect, CONSTANT, [2459600.3, 0.3, -0.8, 0.2, 480.7], 450),
        trajectory(indirect, CONSTANT, [2459500.8, -0.9, -0.1, -0.7, 300], 330, launch_dV_rad=0.3, launch_dV_tan=0.9),
        trajectory(indirect, SOLAR, [2459700.1, -0.1, -0.9, -0.9, 390], 400),
        trajectory(indirect, SOLAR_CONSTANT_FLOW, [2459550.0, 0.1, -0.8, -0.7, 350], 400),
        trajectory(indirect, CONSTANT, [2459600.3, -0.3, -0.8, 0.2, 410], 450, ends_on_orbit=True),
        trajectory(direct, CONSTANT, [2459650.2, *on_off, 500], 450),
        trajectory(direct, VARIABLE, [2459580.6, *thrust, 420], 450, launch_dV_tan=1.2),
        trajectory(direct, SOLAR, [2459800.4, *on_off, 360], 300),
        trajectory(direct, VARIABLE, [2459580.6, *thrust, 420], 450, ends_on_orbit=True),
        # Results of short optimizations, which pass close to Mars
        trajectory(indirect, {**CONSTANT, "thrust": 0.5, "mdot": 8.5e-6}, [2459579.4, -0.37, -0.78, -0.98, 600], 450),
        trajectory(
            direct,
            VARIABLE,
            [2459674.7, 1.2755, 99.3, 1.6, 360, 0.636, 356.8, 0.888, 359.8, 1.003, 252.3, 0.0005, 0, 527.3],
            450,
        ),
    ]


def crossing(center, radius, points):
    points = np.array(points, dtype=float)
    velocity = np.column_stack((0.5 + 0.1 * np.arange(len(points)), 0.8 - 0.2 * np.arange(len(points))))
    return {"center": center, "radius": radius, "position": points.tolist(), "velocity": velocity.tolist()}


def crossings():
    """Paths of straight pieces past a circle."""
    return [
        crossing([1.5, 0.1], 0.1, [[1.2, 0.0], [1.35, 0.02], [1.52, 0.08], [1.7, 0.2]]),  # enters, then leaves
        crossing([1.5, 0.1], 0.1, [[1.2, 0.0], [1.3, 0.3], [1.5, 0.4]]),  # passes by
        crossing([1.5, 0.1], 0.1, [[1.8, 0.05], [1.2, 0.12]]),  # crosses in one step, towards -x
        crossing([1.5, 0.1], 0.1, [[1.2, 0.05], [1.8, 0.12]]),  # crosses in one step, towards +x
        crossing([1.5, 0.1], 0.1, [[1.48, -0.3], [1.48, 0.06]]),  # straight up
    ]


if __name__ == "__main__":
    json.dump(
        {
            "constants": {"AU": AU, "TU": TU_DAYS, "Sun_mu": SUN_MU, "Mars_per": BODIES["Mars"].period},
            "soi_radius": BODIES["Mars"].soi_radius,
            "soi_factor": 40,
            "isp": 3000,
            "radii": [0.3, 0.4, 0.5, 0.65, 0.7, 1.0, 1.3, 1.52, 2.5, 5.2],
            "trajectories": trajectories(),
            "crossings": crossings(),
        },
        sys.stdout,
        indent=1,
    )
