"""Makes the figures of docs/model.md in docs/images/model. They show real flights, calculated by the package.

python tools/make_model_figures.py
"""

from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Arc, Circle

from mgalt_stops.colors import ALARM, FAINT, INK, SOFT, SUN, leg_color
from mgalt_stops.ephemeris.constants import AU, BODIES, SUN_MU
from mgalt_stops.flight import describe_flight
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.plotting.flybys import hyperbola
from mgalt_stops.plotting.style import HALO, styled
from mgalt_stops.solvers.engine import power_share
from mgalt_stops.solvers.flyby import gravity_assist

FOLDER = Path(__file__).parents[1] / "docs" / "images" / "model"
SEED = 1
REPEATABLE = {"svg.fonttype": "path", "svg.hashsalt": "model"}  # the same file every time, on every computer
STAGES = (("DE", 1), ("PSO", 15), ("LM", None))  # of the first round, for the figure of the arcs. None: its last step


def main():
    """Make all figures from a run with the indirect solver and one with the direct solver."""
    stages = {}

    def keep(progress):
        if progress.migration == 0 and progress.best_trajectory and progress.algorithm in dict(STAGES):
            step = dict(STAGES)[progress.algorithm]
            if step in (None, progress.step):
                stages[progress.algorithm] = progress.best_trajectory()

    indirect = optimize(get_mission("demo_short"), seed=SEED, on_progress=keep)
    direct_mission = get_mission("MGALT_STOpS_T2_DIR_SHORT")
    direct_mission.goal = "propellant"
    direct = optimize(direct_mission, seed=SEED)

    flight, direct_flight = (describe_flight(result.problem, result.best) for result in (indirect, direct))
    save("state", draw_state(flight))
    save("steering", draw_steering(direct_flight, flight))
    save("solar_power", draw_solar_power())
    save("flyby", draw_flyby(indirect.problem.setup))
    save("arcs", draw_arcs(indirect.problem, [stages[name] for name, _ in STAGES]))


def save(name, figure):
    """Write a figure as SVG, without the date."""
    FOLDER.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(REPEATABLE):
        figure.savefig(FOLDER / f"{name}.svg", metadata={"Date": None})
    plt.close(figure)


def arrow(axes, start, vector, color, text="", shift=(0, 0), width=1.8):
    """An arrow with its name next to the tip."""
    start, vector = np.asarray(start, dtype=float), np.asarray(vector, dtype=float)
    style = {"arrowstyle": "-|>", "color": color, "linewidth": width, "shrinkA": 0, "shrinkB": 0, "mutation_scale": 13}
    axes.annotate("", start + vector, start, arrowprops=style, zorder=5)
    if text:
        axes.annotate(
            text, start + vector, shift, textcoords="offset points", ha="center", va="center", color=color, size=12,
            path_effects=HALO, zorder=7,
        )  # fmt: skip


def bare(axes):
    """Only the drawing, with the same scale in both directions."""
    axes.set_aspect("equal")
    axes.axis("off")


@styled
def draw_state(flight):
    """Where the numbers of the state are, at one point of the first leg."""
    figure, axes = plt.subplots(figsize=(7.2, 4.6), layout="constrained")
    bare(axes)
    track = flight.tracks[0][0]
    at = int(0.28 * len(track.dates))
    place, radius = track.positions[at], track.radius[at]
    outward = place / radius
    forward = np.array([-outward[1], outward[0]])
    # Turned, so that all angles are easy to see
    shown = np.radians(42)
    turn = np.array([[np.cos(shown), -np.sin(shown)], [np.sin(shown), np.cos(shown)]]) @ np.array([outward, forward])
    path, place = track.positions @ turn.T, turn @ place
    outward, forward = turn @ outward, turn @ forward
    near = slice(max(at - 90, 0), at + 75)
    axes.plot(*path[near].T, color=leg_color(0), linewidth=2.4, zorder=2)

    axes.plot(0, 0, "o", color=SUN, markersize=17, zorder=3)
    axes.annotate("Sun", (0, 0), (0, -17), textcoords="offset points", ha="center", color=SOFT)
    axes.plot([0, 1.15], [0, 0], color=FAINT, linewidth=1)
    axes.plot(*np.array([[0, 0], place]).T, color=INK, linewidth=1.2)
    axes.annotate("$r$", place / 2, (-12, 7), textcoords="offset points", size=13)
    angle = np.degrees(np.arctan2(place[1], place[0]))
    axes.add_patch(Arc((0, 0), 0.62, 0.62, theta1=0, theta2=angle, color=INK, linewidth=1.2))
    half = np.radians(angle / 2)
    axes.annotate(r"$\theta$", (0.37 * np.cos(half), 0.37 * np.sin(half)), ha="center", va="center", size=13)

    axes.plot(*np.array([place - 0.3 * forward, place + 0.75 * forward]).T, color=SOFT, linewidth=1, dashes=(4, 3))
    axes.annotate(
        "local horizontal", place + 0.75 * forward, (-5, -2), textcoords="offset points", ha="right", color=SOFT
    )
    arrow(axes, place, 0.52 * forward, leg_color(0), "$v$", (9, 9))
    arrow(axes, place, 0.25 * outward, leg_color(0), "$u$", (9, 4))
    shown = np.radians(38)  # as an example. The engine may point anywhere
    thrust = np.cos(shown) * forward + np.sin(shown) * outward
    arrow(axes, place, 0.5 * thrust, leg_color(3), "$T$", (8, 5))
    level = np.degrees(np.arctan2(forward[1], forward[0]))
    axes.add_patch(Arc(place, 0.46, 0.46, theta1=level - 38, theta2=level, color=leg_color(3), linewidth=1.3))
    middle = np.cos(shown / 2) * forward + np.sin(shown / 2) * outward
    axes.annotate(
        r"$\phi$", place + 0.285 * middle, ha="center", va="center", size=13, color=leg_color(3), path_effects=HALO
    )
    axes.plot(*place, "o", color=INK, markersize=7, zorder=6)
    axes.annotate("$m$", place, (9, -12), textcoords="offset points", size=13, path_effects=HALO)
    return figure


@styled
def draw_steering(direct, indirect):
    """The angle of the thrust in time, for both kinds of solvers."""
    figure, panels = plt.subplots(1, 2, figsize=(8.4, 3), layout="constrained")
    titles = "Direct: constant in each segment", "Indirect: follows from the costates"
    for axes, flight, title in zip(panels, (direct, indirect), titles, strict=True):
        start = flight.tracks[0][0].dates[0]
        for leg, tracks in enumerate(flight.tracks):
            for track in tracks:
                angle = track.angle.copy()
                angle[1:][np.abs(np.diff(angle)) > 180] = np.nan  # from 180 to -180 deg is no change
                angle[1:][np.diff(track.segment) != 0] = np.nan
                axes.plot(track.dates - start, angle, color=leg_color(leg), linewidth=2.2)
        axes.set(title=title, xlabel="Days since the launch")
    panels[0].set_ylabel(r"Angle of the thrust $\phi$ [deg]")
    panels[1].set(ylim=(-185, 185), yticks=range(-180, 181, 90))
    return figure


@styled
def draw_solar_power():
    """The power of the solar cells against the distance from the Sun."""
    figure, axes = plt.subplots(figsize=(6.4, 3.1), layout="constrained")
    radius = np.linspace(0.3, 5.5, 500)
    axes.plot(radius, [power_share(r) for r in radius], color=leg_color(0), linewidth=2.2)
    axes.plot(radius[radius > 0.6], radius[radius > 0.6] ** -2.0, color=SOFT, linewidth=1, dashes=(4, 3))
    axes.annotate("only $1/r^2$", (0.72, 0.72**-2), (8, 0), textcoords="offset points", color=SOFT)
    for name, distance in (("Venus", 0.723), ("Earth", 1.0), ("Mars", 1.524), ("Jupiter", 5.203)):
        share = power_share(distance)
        axes.plot(distance, share, "o", color=INK, markersize=5, zorder=4)
        axes.annotate(
            f"{name}: {100 * share:.0f} %", (distance, share), (6, 7),
            textcoords="offset points", ha="right" if name == "Jupiter" else "left", path_effects=HALO,
        )  # fmt: skip
    axes.set(xlabel="Distance from the Sun $r$ [DU]", ylabel="$P / P_0$", xlim=(0, 5.6), ylim=(0, 2.3))
    return figure


@styled
def draw_flyby(setup, v_infinity=8.0):
    """A flyby of the Earth, as low as allowed and with this speed [km/s]: the path near it, and the velocities."""
    speed = np.sqrt(SUN_MU / AU)
    position, velocity = np.array([AU, 0, 0]), np.array([0, speed, 0])
    v_in = velocity + [v_infinity, 0, 0]  # away from the Sun faster than the planet
    v_out, periapsis = gravity_assist(setup, 0, position, velocity, v_in, 0.0, False)
    before, after, planet = (v_in - velocity)[:2], (v_out - velocity)[:2], velocity[:2]
    eccentricity = 1 + periapsis * v_infinity**2 / setup.body_mu[0]
    shape = SimpleNamespace(incoming=before / v_infinity, outgoing=after / v_infinity, eccentricity=eccentricity)

    figure, (near, sums) = plt.subplots(1, 2, figsize=(7.6, 4.6), layout="constrained", width_ratios=(1, 0.62))
    size = 4.2
    path = hyperbola(shape, 1.5 * size)
    half, center = len(path) // 2, periapsis * (1 + 1 / (eccentricity - 1)) / periapsis
    nearest = path[half]
    for direction, backwards in ((shape.incoming, 1), (shape.outgoing, -1)):  # the straight lines far from the planet
        line = center * nearest + np.array([-2.0, 0.9])[:, None] * size * direction * backwards
        near.plot(*line.T, color=SOFT, linewidth=1, dashes=(4, 3), zorder=1)
    near.add_patch(Circle((0, 0), BODIES["Earth"].radius / periapsis, color=FAINT, zorder=3))
    near.plot(*path[: half + 1].T, color=leg_color(0), linewidth=2.4, zorder=2)
    near.plot(*path[half:].T, color=leg_color(1), linewidth=2.4, zorder=2)
    near.plot(*np.array([[0, 0], nearest]).T, color=INK, linewidth=1.4, zorder=4)
    near.annotate("$r_p$", nearest / 2, (9, 7), textcoords="offset points", ha="center", va="center", size=12, zorder=5)
    turn = np.degrees(np.arctan2(after[1], after[0]))
    near.add_patch(Arc(center * nearest, 3, 3, theta1=0, theta2=turn, color=INK, linewidth=1.3))
    middle = np.radians(turn / 2)
    place = center * nearest + 1.9 * np.array([np.cos(middle), np.sin(middle)])
    near.annotate(r"$\delta$", place, ha="center", va="center", size=13)
    bare(near)
    near.set(xlim=(-size, size), ylim=(-size, size))
    near.set_title("Seen from the planet")

    sums.add_patch(Circle(planet, v_infinity, fill=False, color=FAINT, linewidth=1, linestyle=(0, (4, 3))))
    arrow(sums, (0, 0), planet, SOFT)
    sums.annotate(r"$\mathbf{v}_{planet}$", planet / 2, (-20, 0), textcoords="offset points", ha="center", size=12)
    for i, (vector, name, beside, share) in enumerate(((before, "in", (20, 0), 0.55), (after, "out", (14, 11), 0.67))):
        arrow(sums, planet, vector, leg_color(i), rf"$\mathbf{{v}}_{{\infty,{name}}}$", beside)
        arrow(sums, (0, 0), planet + vector, leg_color(i), width=1)
        sums.annotate(
            rf"$\mathbf{{v}}_{{{name}}}$", share * (planet + vector), (13, -4), textcoords="offset points", ha="center",
            size=12, color=leg_color(i), path_effects=HALO,
        )  # fmt: skip
    bare(sums)
    sums.set(xlim=(-9, 13), ylim=(-1, 39.5))
    sums.set_title("Around the Sun")
    speeds = np.linalg.norm(v_in), np.linalg.norm(v_out)
    height = periapsis - BODIES["Earth"].radius
    print(f"The flyby at {height:.0f} km turns by {turn:.1f} deg, from {speeds[0]:.1f} to {speeds[1]:.1f} km/s")
    return figure


@styled
def draw_arcs(problem, evaluations):
    """Three members of the same run, from a bad one to a closed flight."""
    figure, panels = plt.subplots(1, 3, figsize=(9, 3.5), layout="constrained")
    for axes, evaluation in zip(panels, evaluations, strict=True):
        flight = describe_flight(problem, evaluation)
        bare(axes)
        for encounter in flight.encounters:
            axes.plot(*encounter.orbit.T, color=FAINT, linewidth=0.8, zorder=1)
        for leg, (forward, backward) in enumerate(flight.tracks):
            axes.plot(*forward.positions.T, color=leg_color(leg), linewidth=2, zorder=2)
            axes.plot(*backward.positions.T, color=leg_color(leg), linewidth=2, dashes=(3, 1.3), zorder=2)
            ends = flight.gaps[leg].ends
            if not flight.closed:
                axes.plot(*ends.T, color=ALARM, linewidth=1.4, zorder=4)
            axes.plot(*ends.T, "o", color=ALARM if not flight.closed else INK, markersize=4, zorder=5)
        for encounter in flight.encounters:
            axes.plot(*encounter.position, "o", color="white", markeredgecolor=INK, markersize=6, zorder=6)
        axes.plot(0, 0, "o", color=SUN, markersize=6, zorder=3)
        cost = f"{evaluation.cost:.2g}" if evaluation.cost < 1 else f"{float(f'{evaluation.cost:.2g}'):,.0f}"
        axes.set_title(f"Cost {cost}{': closed' if flight.closed else ''}")
    return figure


if __name__ == "__main__":
    main()
