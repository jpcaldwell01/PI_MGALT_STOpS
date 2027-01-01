"""Make the trained network of the generative island, src/mgalt_stops/learning/data/legs.npz.

    python tools/train_generator.py FOLDER              # one or two hours on a Raspberry Pi 5
    python tools/train_generator.py FOLDER --missions 200 400 --steps 2000 --output test.npz     # a quick try

It makes up random missions, searches them with the code of the LM island, and trains the network with the legs of
every trajectory that closes. That happens in two rounds. In the first one the searches start from random members. In
the second one they start from what the network of the first round proposes, which closes several times as many.

The missions have one to four legs between Mercury, Venus, Earth, Mars, Jupiter and Saturn, at any date from 1970 to
2030, with flight times from a third to three times that of a Hohmann transfer and engines from very weak to strong.
Most of them cannot be flown, which takes a short search to find out. The flyby missions that come with the package are
left out, so that they can test the network.

The results of each 20 missions are kept in FOLDER. If the script is stopped, it goes on from there.
"""

import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # one process per core is enough

import numpy as np  # noqa: E402

from mgalt_stops.config import Mission  # noqa: E402
from mgalt_stops.ephemeris.constants import BODIES  # noqa: E402
from mgalt_stops.ephemeris.tables import FIRST_JD, LAST_JD  # noqa: E402
from mgalt_stops.islands.generative import TRAINED  # noqa: E402
from mgalt_stops.islands.island import IslandRun  # noqa: E402
from mgalt_stops.islands.lm import Searches  # noqa: E402
from mgalt_stops.islands.population import random_members  # noqa: E402
from mgalt_stops.islands.repair import repair_members  # noqa: E402
from mgalt_stops.islands.sharing import empty_offers  # noqa: E402
from mgalt_stops.learning.experience import Experience  # noqa: E402
from mgalt_stops.learning.flow import Flow  # noqa: E402
from mgalt_stops.learning.legs import CHOICES, CIRCUMSTANCES, leg_examples, steer  # noqa: E402
from mgalt_stops.missions import MISSIONS  # noqa: E402
from mgalt_stops.options import IslandOptions, LMOptions, ThrustOptions  # noqa: E402
from mgalt_stops.problem import build_problem, evaluate_all  # noqa: E402

# How often each planet is the first one, and any other one
FIRST = {"Mercury": 0.05, "Venus": 0.2, "Earth": 0.5, "Mars": 0.2, "Jupiter": 0.05}
NEXT = {"Mercury": 0.08, "Venus": 0.22, "Earth": 0.22, "Mars": 0.25, "Jupiter": 0.18, "Saturn": 0.05}
LEGS = (1, 1, 2, 2, 2, 3, 3, 4)
FLIGHT_TIMES = (0.35, 3.2)  # of Hohmann's. Each range is even on a logarithmic scale
OUTER_FLIGHT_TIMES = (0.4, 1.8)  # to or from Jupiter and Saturn
ACCELERATION = (6e-5, 1.2e-3)  # at launch [m/s^2]. That of Yam's spacecraft is 1.1e-4
EXHAUST_SPEED = (25e3, 115e3)  # [m/s]
MOST_BURNED = 0.8  # share of the mass at launch
LONGEST_MISSION = 6500  # [days]
MASS = 1e4  # [kg]. Only its ratio to the thrust matters

SEARCHES, FIRST_STEPS, MORE_STEPS = 20, 40, 120  # the second number only for missions that close
MOST_MEMBERS = 60  # of one mission, so that easy missions do not fill the data
MISSIONS_PER_FILE = 20
HELD_OUT = {mission.bodies for mission in MISSIONS.values() if mission.legs > 1}


def random_mission(rng) -> Mission:
    """A mission like those that people fly, or try to. Most of them cannot be flown."""
    while True:
        bodies = [_pick(rng, FIRST)]
        for _ in range(rng.choice(LEGS)):
            bodies.append(_pick(rng, {body: chance for body, chance in NEXT.items() if body != bodies[-1]}))
        pairs = list(zip(bodies, bodies[1:], strict=False))
        days = np.array([_hohmann(*pair) * _between(rng, _flight_times(pair)) for pair in pairs])
        margins = days * rng.uniform(0.05, 0.35, len(days))
        acceleration, exhaust_speed = _between(rng, ACCELERATION), _between(rng, EXHAUST_SPEED)
        longest, window = np.sum(days + margins), rng.uniform(60, 800)
        burned = acceleration * np.sum(days) * 86400 / exhaust_speed
        if tuple(bodies) in HELD_OUT or burned > MOST_BURNED or longest > LONGEST_MISSION:
            continue
        # The planet tables are read in whole years
        start = datetime(1970, 1, 2) + timedelta(days=rng.uniform(0, LAST_JD - FIRST_JD - 367 - window - longest))
        thrust = float(acceleration * MASS)
        return Mission(
            bodies=tuple(bodies),
            window_start=start,
            window_end=start + timedelta(days=window),
            times_of_flight=days.tolist(),
            time_margins=[(margin, margin) for margin in margins.tolist()],
            thrust=ThrustOptions(
                mass=MASS,
                thrust=thrust,
                mass_flow=thrust / float(exhaust_speed),
                isp=3000,  # not used
                launch_dv_tangential=float(rng.choice([0, 0.2, rng.uniform(0, 2)])),
            ),
            islands=IslandOptions(0, ["LM"]),
            lm=LMOptions(SEARCHES, FIRST_STEPS, hops=0),
            parallel=False,
            cluster_pruning=False,
            best_leg_tracking=False,
        )


def _pick(rng, chances):
    """A random body, with the ``chances`` of each."""
    return str(rng.choice(list(chances), p=np.array(list(chances.values())) / sum(chances.values())))


def _between(rng, limits):
    """A random number between two limits, even on a logarithmic scale."""
    return np.exp(rng.uniform(*np.log(limits)))


def _distance(body):
    """Mean distance from the Sun [AU], by Kepler's third law."""
    return (BODIES[body].period / 365.25) ** (2 / 3)


def _hohmann(first, second):
    """Time of Hohmann's transfer [days]."""
    return 365.25 / 2 * ((_distance(first) + _distance(second)) / 2) ** 1.5


def _flight_times(pair):
    """Shortest and longest flight time between two planets, as a share of that of Hohmann's transfer."""
    return OUTER_FLIGHT_TIMES if max(map(_distance, pair)) > 2 else FLIGHT_TIMES


class _TrainingSearches(Searches):
    """Searches that start from the proposals of a network, if there is one."""

    def __init__(self, run, options, flow):
        self.flow = flow
        super().__init__(run, options)

    def candidates(self, searches):
        """Random members, or those that the network steers."""
        if self.flow is None:
            return super().candidates(searches)
        problem, rng = self.problem, self.run.rng
        members = random_members(problem, rng, searches * self.options.candidates)
        return repair_members(problem, steer(problem, rng, members, self.flow.draw))


def closed_members(problem, rng, flow):
    """Different members of a mission that close."""
    run = IslandRun(problem, rng, empty_offers(problem.mission.islands), 0, 0, lambda progress: None)
    problem.experience = Experience(problem.space.layout.size)
    searches = _TrainingSearches(run, problem.mission.lm, flow)
    for steps in (FIRST_STEPS, MORE_STEPS):
        for _ in range(steps):
            searches.step()
        _, ends, costs = problem.experience.descents()
        closed = ends[costs < 1]
        if len(closed) == 0 or len(closed) >= MOST_MEMBERS:
            break
    return closed[:MOST_MEMBERS]


def make_file(arguments):
    """Search some random missions, and save the legs of what closes."""
    path, number, network = arguments
    if path.exists():
        return
    flow = Flow.load(network, CIRCUMSTANCES, CHOICES) if network else None
    rng = np.random.default_rng([2027, network is not None, number])
    circumstances, choices, legs = [np.empty((0, CIRCUMSTANCES))], [np.empty((0, CHOICES))], []
    for _ in range(MISSIONS_PER_FILE):
        problem = build_problem(random_mission(rng))
        closed = closed_members(problem, rng, flow)
        legs.append((problem.mission.legs, len(closed)))
        if len(closed):
            for kept, new in zip(
                (circumstances, choices), leg_examples(problem, evaluate_all(problem, closed)), strict=True
            ):
                kept.append(new)
    unfinished = path.with_suffix(".unfinished.npz")
    np.savez_compressed(
        unfinished,
        circumstances=np.vstack(circumstances).astype(np.float32),
        choices=np.vstack(choices).astype(np.float32),
        legs=np.array(legs),  # and closed members, of each mission
    )
    unfinished.replace(path)


def read(folder):
    """All examples in a folder."""
    files = [np.load(path) for path in sorted(folder.glob("missions-?????.npz"))]
    circumstances, choices = (np.vstack([file[name] for file in files]) for name in ("circumstances", "choices"))
    legs = np.vstack([file["legs"] for file in files])
    print(f"{folder}: {len(legs)} missions, {np.sum(legs[:, 1] > 0)} with closed trajectories, {len(choices)} legs")
    return circumstances.astype(float), choices.astype(float)


def main():
    """Make random missions in two rounds, train a network after each, and save the last one."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--missions", nargs=2, type=int, default=(3000, 6000), help="in the first and second round")
    parser.add_argument("--hidden", nargs="+", type=int, default=(128, 128, 128), help="values in each hidden layer")
    parser.add_argument("--steps", type=int, default=40000, help="of the training")
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--output", type=Path, default=TRAINED)
    arguments = parser.parse_args()

    network, examples = None, []
    for round_number, missions in enumerate(arguments.missions, 1):
        folder = arguments.folder / f"round-{round_number}"
        folder.mkdir(parents=True, exist_ok=True)
        work = [(folder / f"missions-{i:05d}.npz", i, network) for i in range(missions // MISSIONS_PER_FILE)]
        with ProcessPoolExecutor(arguments.jobs) as pool:
            for done, _ in enumerate(pool.map(make_file, work), 1):
                if done % 20 == 0:
                    print(f"round {round_number}: {done * MISSIONS_PER_FILE} of {missions} missions", flush=True)
        examples.append(read(folder))
        circumstances, choices = (np.vstack(parts) for parts in zip(*examples, strict=True))
        if len(choices) == 0:
            parser.error("no mission has closed, so there is nothing to learn from: use more --missions")
        flow = Flow(CIRCUMSTANCES, CHOICES, arguments.hidden, np.random.default_rng(1))
        error = flow.fit(circumstances, choices, arguments.steps, np.random.default_rng(2))
        network = arguments.folder / f"network-{round_number}.npz"
        flow.save(network, legs=len(choices), missions=sum(arguments.missions[:round_number]), error=error)
        print(f"{network}: {len(choices)} legs, error {error:.4f}", flush=True)
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    arguments.output.write_bytes(network.read_bytes())


if __name__ == "__main__":
    main()
