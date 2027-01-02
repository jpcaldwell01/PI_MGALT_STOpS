# PI-MGALT-STOpS

**Spacecraft Trajectory Optimization Suite for low-thrust missions with gravity assists.**

> [!WARNING]
> **This is the beta of version 2.0, on the branch `v2`.** It is mostly new code, and its results differ from those of
> version 1.3 and of the 2023 thesis, also for the same mission and seed: [what has changed](CHANGELOG.md). Nobody
> outside the project has reviewed it yet, so check a result before you rely on it. The code that belongs to the thesis
> is [version 1.3](https://github.com/jpcaldwell01/PI_MGALT_STOpS/tree/v1.3).

You name the planets, a launch window and a spacecraft with an electric engine. The program looks for a flight that
connects the planets: when to leave, where to push at every moment, and how to pass each planet on the way. Several
search algorithms, called islands, work on the same mission and share their best solutions.

![A flight from Earth to Jupiter with a flyby of Mars](docs/images/summary.png)

*The short demo: Earth to Jupiter with a flyby of Mars. This is the page `summary` that every run can write.*

It is made for first studies of a mission: the model is two-dimensional, see
[what the model leaves out](#what-the-model-leaves-out). It began as a series of master's theses at California
Polytechnic State University, San Luis Obispo, see [history and credits](#history-and-credits).

- [First run](#first-run)
- [How to read the result](#how-to-read-the-result)
- [Included missions](#included-missions)
- [Your own mission](#your-own-mission)
- [With an AI assistant](#with-an-ai-assistant)
- [What you can choose](#what-you-can-choose)
- [Explore a flight](#explore-a-flight)
- [Plots and monitoring](#plots-and-monitoring)
- [How well it is checked](#how-well-it-is-checked)
- [What the model leaves out](#what-the-model-leaves-out)
- [How the code is organized](#how-the-code-is-organized)
- [For developers](#for-developers)
- [History and credits](#history-and-credits)

More depth: a [map of the code](docs/repository_map.md), [options and solvers](docs/options.md),
[islands](docs/islands.md), [the model and its equations](docs/model.md),
[benchmarks](benchmarks/standard/README.md), [changes since version 1.3](CHANGELOG.md).

## First run

You need [Python](https://www.python.org/downloads/) 3.11 to 3.15 and [Git](https://git-scm.com/downloads). The
download is about 120 MB, most of it planet data and the thesis. Everything together takes about 900 MB on the disk.

Linux, macOS and Raspberry Pi:

```bash
git clone --depth 1 --branch v2 https://github.com/jpcaldwell01/PI_MGALT_STOpS.git
cd PI_MGALT_STOpS
python3 -m venv .venv
source .venv/bin/activate
pip install .
mgalt-stops run demo_short --seed 1
```

Windows, in the Command Prompt:

```bat
git clone --depth 1 --branch v2 https://github.com/jpcaldwell01/PI_MGALT_STOpS.git
cd PI_MGALT_STOpS
py -m venv .venv
.venv\Scripts\activate
pip install .
mgalt-stops run demo_short --seed 1
```

**The first run takes about a minute longer**, because it compiles the solver for your computer. So does the first
run with another kind of solver. Later runs start at once. On a Raspberry Pi 5 the installation took 34 seconds, the
first run with all plots 90 seconds and the second one 13 seconds, of which the search takes 5.

At the end the plots open in windows. On a computer without a display, write them to a folder instead with
`--save-plots plots`.

The program is tested on Linux, on a Raspberry Pi 5 with a 64-bit system, and on Windows 11. It has not been
tested on macOS.

`mgalt-stops list` shows all missions and `mgalt-stops run --help` all options of a run.

## How to read the result

After a run you get a report like this one, here shortened:

```text
Total Evaluations:   40041
Best Total Cost: 4.9e-08
  Closed within the tolerances
  Largest gap: 72 km and 0.0023 m/s, from Mars to Jupiter

Departure from Earth: 21/10/2021 00:58:04
Flyby of Mars: 20/12/2023 23:30:09
  Periapsis Height:  266080 km, allowed from 299 km
  V Infinity:        6.256 km/s, turned by 0.46 deg
  Heliocentric Speed: 25.427 km/s before, 25.476 km/s after
Arrival at Jupiter: 20/09/2027 13:17:31
Total Flight Time: 2160.51 days (5.92 years)
Propellant Mass Fraction: 35.84 percent
```

**Cost.** Each leg is flown from both ends: forward from one planet and backward from the next, to a point in the middle.
At a real flight both arcs meet there. The cost measures by how much they miss each other. It is 0 for a perfect match.
It is **not** propellant or money. (The `LT` solvers fly forward only and compare the end with the target planet.)

**Closed.** The trajectory is closed if its gaps cost at most 1 together. Then no gap is larger than its tolerance:

| Solvers | distance from the Sun | angle around the Sun | speed, outward and along the orbit |
| --- | ---: | ---: | ---: |
| `MGALT_...`, with flybys | 0.001 DU (150,000 km) | 0.05 deg | 0.001 DU/TU (0.03 km/s) each |
| `LT_...`, single leg | 0.01 DU (1.5 million km) | 0.1 deg | 0.01 DU/TU (0.3 km/s) each |

1 DU is the mean distance of the Earth from the Sun, and 1 DU/TU its speed, see [the units](docs/model.md).

If the report says **NOT CLOSED**, the trajectory jumps in the middle and no spacecraft can fly it. The report then lists
what could help: another `--seed`, a longer search, a wider launch window or flight time, or a lighter spacecraft. The thesis of version 1.3 calls
costs below 10,000 valid, which is a much weaker test.

**Propellant.** The propellant mass fraction is the share of the mass at launch that the engine burns. By default the
search does not care about it: all closed trajectories are equally good. Ask for it with `--goal propellant`:

```bash
mgalt-stops run MGALT_STOpS_T2_DIR_SHORT --seed 1 --goal propellant
```

For seed 1 this lowers the propellant from 37.0 to 19.5 percent. The report then also has a table of **choices**,
closed trajectories that trade propellant for flight time:

```text
Propellant      Flight Time  Earth       Mars        Jupiter
   19.51 %      2233.5 days  18/10/2021  28/03/2024  29/11/2027
   19.58 %      2188.7 days  14/11/2021  22/03/2024  12/11/2027
```

**Seeds.** The search uses random numbers, so every run finds another trajectory. The same seed repeats a run, with any
number of threads. Run several seeds before you believe that a trajectory is the best one.

## Included missions

| Mission | Planets | Solver | Closes | Time |
| --- | --- | --- | --- | ---: |
| `demo_short` | Earth, Mars, Jupiter | indirect | 28 of 30 | 3.8 s |
| `demo_long` | the same | indirect | 8 of 8 | 132 s |
| `custom` | Earth, Mars | indirect | 30 of 30 | 3.0 s |
| `MGALT_STOpS_T2_DIR_SHORT` | Earth, Mars, Jupiter | direct | 30 of 30 | 4.5 s |
| `MGALT_STOpS_T2_DIR_LONG` | the same | direct | 8 of 8 | 61 s |
| `LT_STOpS_DIR_SHORT` | Earth, Mars | direct, forward only | 30 of 30 | 3.3 s |
| `LT_STOpS_DIR_SOLAR` | the same, solar power | direct, forward only | 30 of 30 | 3.4 s |
| `LT_STOpS_IN_SHORT` | Earth, Mars | indirect, forward only | only just, see below | 2.5 s |
| `EVMVEJ_IN` | Earth, Venus, Mars, Venus, Earth, Jupiter | indirect | **no**, see below | 163 s |

"Closes" counts runs with different seeds, and the time is the median of one run without compiling. Measured on a laptop
with an Intel i7-11800H (8 cores), Windows 11 and 4 threads. A Raspberry Pi 5 needs 5 to 7 seconds for `demo_short`.

`MGALT_STOpS_T2_IN_SHORT` is `demo_short` on a single core, and `MGALT_STOpS_T2_IN_LONG` is `demo_long`. `T2` is Test
Case 2 of the thesis, section 7.1. `tiny` only checks an installation, its result is useless on purpose.

Two missions have limits that no search can overcome:

- `LT_STOpS_IN_SHORT` needs more time than it may take. Its best flight ends at the limit of 700 days. The arcs just
  meet, with gaps that cost 0.96, but the cost also counts the difference from the wanted 600 days and stays at 1.21. If
  the flight may take 750 days, it takes 724 and the cost is 0.38.
- `EVMVEJ_IN` has a spacecraft of 20,000 kg, which is too heavy for its engine and its flight times. A gap of 3 AU is
  left on the last leg. With a mass of 6,000 kg it closes, see below. With 20,000 kg every
  leg needs more time than it may take, and the whole flight about twice as much.

To change an included mission, make a copy in Python. This is `EVMVEJ_IN` with 6,000 kg. It takes
6 minutes on a Raspberry Pi 5, and the flight burns 85 percent of the mass, so the engine is still not a good choice:

```python
from dataclasses import replace

from mgalt_stops.cli import report
from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize

mission = get_mission("EVMVEJ_IN")
mission = replace(mission, thrust=replace(mission.thrust, mass=6000))
report(optimize(mission, seed=1))
```

## Your own mission

Write a file to start from, and run it:

```bash
mgalt-stops new my_mission.py
mgalt-stops run my_mission.py --seed 1
```

The file has a mission that works, with a comment for every value: a spacecraft of 3,000 kg with an engine of 0.4 N goes
to Mars in 2028. Open it in any text editor and change the planets, the launch window, the flight times and the
spacecraft. All options of `run` work with it too. This asks for a flight that saves propellant:

```bash
mgalt-stops run my_mission.py --seed 1 --goal propellant --save-plots plots
```

It takes about 8 seconds on a Raspberry Pi 5 and finds a flight of 599 days that burns 17.3 percent of the mass. It
leaves on 22 June 2028 and arrives on 11 February 2030.

If you make a mistake, the program names the line and says what is wrong. If no flight closes, the report says how far
the best one is off and what could help. This is the same spacecraft with an engine of 0.05 N:

```text
  NOT CLOSED within the tolerances
  Largest gap: 82,685,376 km and 6,149 m/s, from Earth to Mars

What Could Help
---------------
- The engine is too weak. At full thrust all the time, the speed changes by 0.9 km/s in the longest flight that is
  allowed, and a flight from Earth to Mars needs about 5.6 km/s. Allow longer flights, or try more thrust or a lighter
  spacecraft.
```

### In Python

`optimize` runs a mission from your own program:

```python
from mgalt_stops.cli import report
from mgalt_stops.missions import load_mission
from mgalt_stops.optimizer import optimize

mission = load_mission("my_mission.py")  # or make a Mission here
result = optimize(mission, seed=1)
report(result, save_plots="plots")
```

`result.best` has the numbers: `result.best.propellant`, `result.best.flight_time`, `result.best.dates`, and
`result.best.legs` with every point of the path. `result.choices` has the other trajectories of the table.

Wrong options raise an error with an explanation when the mission is created.

### Missions after 2030

The package knows where the planets are from 1970 to 2030. For every other date from 1850 to 2149, it downloads a file of
JPL by itself, the first time a mission needs it: 33 MB, kept for all later runs. You only set the dates:

```text
window_start=datetime(2040, 1, 1),
window_end=datetime(2042, 1, 1),
```

If the computer will have no internet when you run a mission, fetch the file before:

```bash
mgalt-stops planet-data
```

[Planet positions](docs/options.md#planet-positions) explains how to copy the file to another computer, and how to use a
newer or longer one of JPL.

Three more examples are in [examples](examples): [another mission](examples/own_mission.py), a
[run that reports its progress](examples/live_progress.py) to your own function, and a
[comparison of the learning islands](examples/learning_islands.py).

## With an AI assistant

An AI that can run programs on your computer, such as Claude Code, can plan flights with you. Start it in the folder of
the repository and say what you want:

> Plan a flight to Mars in 2028 for a spacecraft of 3,000 kg that burns little propellant.

It finds its instructions by itself: a [skill](.claude/skills/plan-trajectory/SKILL.md) for Claude Code, and
[AGENTS.md](AGENTS.md) for other assistants that read this file. They tell it how to check whether the engine is strong
enough, how to write and run the mission, what to change if no flight closes, and what the result does not prove. You
keep an ordinary mission file, which you can change and run without an AI.

An AI can make mistakes. Look at the line `Closed within the tolerances` in the report yourself.

For your own programs, `--json` saves the result as numbers:

```bash
mgalt-stops run my_mission.py --seed 1 --json result.json
```

It has the dates, masses and gaps of every leg, the flybys, the other choices, and `closed`. Only if that is `true` the
trajectory connects.

## What you can choose

Everything is an option of `Mission`. [docs/options.md](docs/options.md) explains them all.

| You want | Choose |
| --- | --- |
| a flight with coast arcs or an engine that can be throttled | `solver=DIRECT`, or `LT_DIRECT` for a single leg |
| smooth steering with few variables, the engine always on | `solver=INDIRECT`, or `LT_INDIRECT` |
| to save propellant | `goal="propellant"`, with a direct solver |
| an engine on solar power | `method="equation"`, as in `THRUST["Rauwolf-solar"]` |
| flybys on both sides of a planet | `both_flyby_sides=True`. It gains speed towards the inner planets too |
| fewer useless thrust angles with a direct solver | `constraint_pruning=True` |
| a search that narrows the dates by itself | `cluster_pruning=True`, the default |
| many different trajectories to choose from | the island `GENERATIVE`, see below |

**Islands.** The included missions use the first three islands of the table and LM. [docs/islands.md](docs/islands.md)
explains each of them and shows the measurements.

| Island | Idea | Good for |
| --- | --- | --- |
| `DE` differential evolution | steps are differences between members | exploring. The strongest of the classic islands on test functions |
| `GA` genetic algorithm | good members have children | the original set. Weak when it is alone |
| `PSO` particle swarm | members fly towards the best places known | quick progress with few variables |
| `MBH` monotonic basin hopping | random steps around flights that nearly close | the original set of the thesis, single legs |
| `LM` Levenberg-Marquardt | follows the derivatives of every gap | closing trajectories. It should be in every set |
| `SURROGATE` | LM, and a model chooses where to start | long runs |
| `GENERATIVE` | LM, and a neural network proposes where to start | many different closed trajectories |

To add GENERATIVE, which we recommend when you have a few seconds more and want a choice of flights:

```python
from dataclasses import replace

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import IslandOptions
from mgalt_stops.presets import GENERATIVE

mission = replace(
    get_mission("demo_short"),
    islands=IslandOptions(migrations=2, algorithms=["DE", "GA", "PSO", "LM", "GENERATIVE"]),
    generative=GENERATIVE["20_40"],
)
print(optimize(mission, seed=1).best.cost)
```

## Explore a flight

```bash
mgalt-stops run demo_short --seed 1 --view flight.html
```

[![A flight from Earth to Jupiter in the browser](docs/images/viewer.png)](docs/images/viewer.png)

This opens the finished flight in the browser. Play it, or drag the bar at the bottom, and everything follows:

- the spacecraft, the planets and the direction of the thrust,
- distance, speed, mass and thrust in time,
- the equations of motion, each term with its number at this moment,
- each flyby, where you can [move the closest approach](docs/images/viewer_flyby.png) and see how the turn changes,
- the gaps where the arcs of a leg meet, with their part of the cost.

Space plays, the arrow keys move by a day, and with Shift by 30. Ctrl and the mouse wheel zoom. The page is a single
file that needs no internet, so you can send it to somebody who does not have this program. In Python,
`mgalt_stops.viewer.write_viewer(result, "flight.html")` writes it.

## Plots and monitoring

```bash
mgalt-stops run demo_short --seed 1 --save-plots plots --live-page run.html
```

Without `--save-plots` the plots open in windows at the end. With it they go to a folder, as PNG or with
`--plot-format pdf` or `svg`:

| File | Shows |
| --- | --- |
| `summary` | the most important things on one page |
| `trajectory` | the path around the Sun, where the engine is on and where it pushes, dates, and gaps if it is not closed |
| `time_history` | thrust, its angle, mass, distance from the Sun and speed ([example](docs/images/time_history.png)) |
| `flybys` | height, turn and speed at each flyby |
| `convergence`, `leg_costs` | how each island came to its result |
| `propellant` | propellant against flight time of all closed trajectories ([example](docs/images/propellant.png)) |

**While it runs**, one line in the terminal shows the round, the island, the best cost so far and about how long it still
takes. If the output goes to a file, there is a line for each step instead. `--progress log` does the same by hand.

`--live-page run.html` also writes a [page for the browser](docs/images/live_page.png), which shows the best trajectory so
far and loads itself again until the run ends. To watch a run on another computer, start
`python -m http.server --bind 127.0.0.1` there in the folder of the page, connect with
`ssh -L 8000:127.0.0.1:8000 NAME_OF_THE_COMPUTER`, and open `http://127.0.0.1:8000/run.html`.

## How well it is checked

Published problems with known answers, each with its source in
[benchmarks/standard/README.md](benchmarks/standard/README.md):

| What | Compared with | Result |
| --- | --- | --- |
| Integrator, 25 problems of the DETEST collection | SciPy's DOP853 | as accurate, in about a sixtieth of the time |
| 80 fastest transfers between circular orbits | Quarta 2024 | all 4 published decimals agree |
| Largest orbit that can be reached in a given time | Bryson and Ho | 1.54228, the published value |
| Three planar problems with an engine, final mass | best known solutions of ESA's TOPS | 0.6914, 0.6139 and 0.7056, published 0.6903, 0.6139 and 0.7064 |
| Pioneer 10 at Jupiter, speed afterwards | Van Allen 2003 | 22.12 km/s, published 22.4 |
| The islands as plain optimizers | 24 functions of COCO/BBOB, SciPy | DE reaches as many targets as SciPy's or more |

Test Case 2 of the thesis is a flight from Earth to Jupiter with a flyby of Mars. Other programs solved it too. With the
goal `propellant`, twelve runs out of twelve end at 19.5 percent of propellant, and the published solution of GALLOP has
19.9 percent. That is **not** a comparison on equal terms: the launch speed behind the published number is not known, and
the model here is planar. It shows that the results are in the right region, not that they are better.

To repeat the first ones: `python benchmarks/standard/run.py quick --only propagators transfers flybys`.

## What the model leaves out

- **The third dimension.** All flights lie in the plane of the ecliptic.
- **Everything but the Sun between the planets.** A flyby changes the velocity in an instant, where the planet is
  (patched conics). There are no other planets, moons, solar pressure or relativity on the way.
- **The ends of the mission.** A flight starts at a planet with the planet's velocity, plus what the launch vehicle
  adds, and ends at a planet with the same velocity. There is no escape from Earth and no orbit around the target.
- **Dates before 1850 or after 2149**, unless you give it a [file of JPL](docs/options.md#planet-positions).
- **A proof.** The search finds good trajectories, not provably the best. Propellant ends in the local optimum next to
  where it started.
- **Coast arcs with the indirect solvers.** Their engine never stops. With a constant mass flow only a shorter flight
  burns less.

Check a promising flight with a tool that has the full dynamics before you rely on it. The equations are in
[docs/model.md](docs/model.md).

## How the code is organized

[![Map of the repository](docs/images/map/program.svg)](docs/repository_map.md)

This is the top level of a map of the whole repository, drawn like a block diagram. Open it in the browser to go inside
the blue blocks, down to the single steps of each algorithm, with their equations, their section in the thesis and the
functions that do the work:

```bash
mgalt-stops map
```

It only explains the code and runs nothing. [On GitHub](docs/repository_map.md) you find the same drawings without the
clicking. Both are made from the code itself after every push, so they stay up to date.

## For developers

```bash
pip install -e ".[test,lint]"
python -m pytest -m "not slow"    # 3 to 5 minutes on a Raspberry Pi 5
python -m pytest -m slow
ruff check .
ruff format --check .
```

| Folder | Holds |
| --- | --- |
| [src/mgalt_stops](src/mgalt_stops) | the package. `options.py`, `presets.py` and `missions.py` are the best place to start, then `optimizer.py` |
| [src/mgalt_stops/solvers](src/mgalt_stops/solvers) | from the variables of a flight to its cost |
| [src/mgalt_stops/islands](src/mgalt_stops/islands) | the search algorithms, sharing and pruning |
| [src/mgalt_stops/learning](src/mgalt_stops/learning) | the models behind SURROGATE and GENERATIVE |
| [src/mgalt_stops/numerics](src/mgalt_stops/numerics), [ephemeris](src/mgalt_stops/ephemeris) | integrator and compiled helpers, positions of the planets |
| [src/mgalt_stops/plotting](src/mgalt_stops/plotting), [monitoring](src/mgalt_stops/monitoring) | figures, live line and live page |
| [tests](tests), [benchmarks](benchmarks), [tools](tools) | checks, comparisons, and scripts that made the data of the package |

Ideas, questions and bugs are welcome as an
[issue](https://github.com/jpcaldwell01/PI_MGALT_STOpS/issues). Name the mission, the seed and your system. For a pull
request:

- Run the commands above. GitHub runs them too.
- Add a test with every fix. If a result changes on purpose, say why, with a source. Do not widen a tolerance to make a
  test pass.
- If you add a file, move one or rename a function, place it on the map in `tools/repository_map/content.py`. New files
  appear there by themselves, but not in the right place.
- Functions marked `@compiled` must stay within what [Numba](https://numba.pydata.org) supports.

## History and credits

STOpS has grown through four master's theses in Aerospace Engineering at California Polytechnic State University, San Luis
Obispo:

| Version | Author | Added |
| --- | --- | --- |
| STOpS, 2015 | Timothy J. Fitzgerald | the suite: gravity assists, and islands with GA, DE and PSO. [Thesis](https://digitalcommons.calpoly.edu/theses/1503/) |
| Low-Thrust STOpS, 2017 | Shane P. Sheehan | low-thrust flights between two planets. [Thesis](https://digitalcommons.calpoly.edu/theses/1901/) |
| MGALT-STOpS, 2020 | Michael Griffith (Griff) Malloy | low thrust together with gravity assists, and MBH. [Thesis](https://digitalcommons.calpoly.edu/theses/2247/) |
| PI-MGALT-STOpS, 2023 | J. P. Caldwell | the change from MATLAB to Python, and three ways to search faster: Thruster Angle Pruning, Cluster Pruning and Best Leg Tracking. The thesis is the [PDF in this repository](Performance%20Improvements%20for%20the%20Multiple%20Gravity%20Assist%20Low%20Thrust%20Spacecraft%20Trajectory%20Optimization%20Suite%20(PI-MGALT-STOpS).pdf) |

Their full titles:

- Fitzgerald: *Spacecraft Trajectory Optimization Suite (STOpS): Optimization of Multiple Gravity Assist Spacecraft
  Trajectories Using Modern Optimization Techniques*
- Sheehan: *Spacecraft Trajectory Optimization Suite (STOPS): Optimization of Low-Thrust Interplanetary Spacecraft
  Trajectories Using Modern Optimization Techniques*
- Malloy: *Spacecraft Trajectory Optimization Suite (STOpS): Design and Optimization of Multiple Gravity-Assist
  Low-Thrust (MGALT) Trajectories Using Modern Optimization Techniques*
- Caldwell: *Performance Improvements for the Multiple Gravity Assist Low Thrust Spacecraft Trajectory Optimization Suite
  (PI-MGALT-STOpS)*

To cite this program, cite the thesis of the version you build on, and give the address of this repository and the
commit you used (`git rev-parse HEAD`). Results since version 1.3 differ from those in the thesis, see the
[changelog](CHANGELOG.md).

Questions about version 1.3 reach its author on Discord as "Jypsee#2339", and those about version 1.2 "HuntrTrakr#8835".
