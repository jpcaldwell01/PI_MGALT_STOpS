# Changelog

## 2.0.0 beta

On the branch `v2`. The branch `main` and the tag `v1.3` hold version 1.3.

Everything since version 1.3, the version of the thesis by Caldwell (2023).

**Results differ from version 1.3, also with the same seed.** Corrections of the physics change the cost and the path of
the same flight. Corrections of the algorithms, and another order of random numbers, change what the search finds. The
costs, dates and propellant in the thesis come from the old physics. Do not compare them with new ones number by number.

### Physics: these change the result of the same flight

- Planet tables: the Sun is in the center now. Before, it was the center of mass of the solar system, which put planets
  up to 1.46 million km and 16 m/s off.
- Flybys: the velocity relative to the planet is turned. Before, its sign was lost and the wrong velocity was turned, and
  flybys could turn further than the gravity of the planet can.
- Flybys with the indirect solver: the velocity change before a flyby uses the mass at the planet. Before, it was the one
  in the middle of the leg, which is higher.
- Flybys: the largest distance is the whole radius of the sphere of influence. Costs of flights with flybys change by
  -19 to +15 percent. Neptune and Pluto have corrected radii.
- Direct solver, last leg after a flyby: every segment after the match point burns propellant if its own engine is on.
  Before, the first of them decided for all. Where that matters, costs rise by 0.1 to 0.7 percent.
- Indirect solver, single legs and legs between two flybys: every leg uses its own costates and mass. Missions with one
  flyby were not affected.
- Angles at the match point are compared the short way around: 359 and 1 degree differ by 2 degrees, not by 358.
- Indirect solver: angles use the exact pi. Before, it was 3.14159, which moved the end of a flight by up to 2,300 km.
- Indirect solver: a tighter tolerance of the integration. Costs were off by up to 0.03 percent.
- Cost of the flight time: it counts the whole flight of a leg. Before, one of the two arcs was missing. Included
  missions of version 1.3 did not use this part of the cost.
- Planet motion between two days of the tables uses the third coordinate too. Positions change by a few km.
- A flight that turns around and circles the Sun backward keeps its direction. Only light spacecraft with strong engines
  get there.
- Missions that end in the year after their start use the planet tables of both years.
- A flight that runs out of mass gets the highest cost, instead of going on without mass.

### Search: these change what a run finds

- LM takes the place of MBH in the included missions. They close in 178 of 180 short runs instead of 83. For the old set
  use `islands=ISLANDS["2M-all"]`.
- PSO: bees share the best position that they have found. Before, they shared where they were at the moment.
- PSO: the share of its velocity that a bee keeps falls from 0.9 to 0.4 in each round. `final_own_confidence=None` keeps
  it constant, as before.
- PSO: costs are no longer cut to whole numbers.
- PSO with the direct solver: the first members have dates that fit together.
- GA: every member can become a parent. Before, the best one never did.
- DE: the members that new ones start from are drawn evenly.
- DE: each survivor keeps its own leg costs, not those of another member.
- GA: children no longer lose 0.0005 of every variable to rounding.
- MBH: the search around basins works. Parts of it had not been moved from MATLAB, and with the direct solver no member
  could pass the test that starts it. The test also compares the angles of both arcs now.
- Single legs: the search varies the flight time. Before, every changed member of the direct solver got the shortest one.
- Best Leg Tracking: remembered legs go to the right place of a member and bring their dates with them.
- Islands only share members that they have evaluated, and take in each of them once.
- A failed integration no longer ends a run.
- Serial and parallel runs give the same result.

### Other corrections

- The report shows the right arrival date, and says whether a trajectory is closed.
- Impossible missions raise an error with an explanation before the run. Before, a negative mass was accepted, for example.
- The result is the best trajectory of all rounds, not only of the last one.
- Cluster Pruning with large populations needs about 25 MB instead of 6 to 24 GB.
- Plots: no thrust angle where the engine is off, costates within their limits, and any number of legs.
- The direct solver can switch engines with a constant thrust on and off.
- The program starts on computers without a display.

### Speed

- The solvers are compiled with Numba and run in threads. `demo_short` with seed 1 took 700 seconds and then 4.9 on a
  Raspberry Pi 5. The first run on a computer needs about a minute more, because it compiles.

### New

- **Your own mission from the command line**: `mgalt-stops new my_mission.py` writes a file to change, and
  `mgalt-stops run my_mission.py` runs it. If nothing closes, the report says what could help.
- **A page to explore a flight** in the browser: `run ... --view flight.html`.
- **Figures in [the model](docs/model.md)** that show the equations on real flights.
- **A map of the repository**: `mgalt-stops map` shows the code as a block diagram to click through, with equations. CI
  makes it again after every push.
- **For AI assistants**: a skill and `AGENTS.md` explain how to plan a flight with this program, and `--json FILE` saves
  the result as numbers.
- **Goal `propellant`**: closed flights that burn as little as possible, and a list of choices between propellant and time.
- **Three islands**: LM follows the derivatives of the gaps, SURROGATE learns where to start, and GENERATIVE proposes
  flights with a neural network that comes with the package. See [docs/islands.md](docs/islands.md).
- **Solvers for a single leg**, `LT_IN_FSM_2D` and `LT_DIR_FSM_2D`, from the MATLAB version of Low-Thrust STOpS.
- **Engines on solar power**, and a mass flow that follows the thrust.
- **Flybys on both sides** of a planet, `both_flyby_sides=True`.
- **Missions from 1850 to 2149**: outside 1970 to 2030, the program downloads the planet positions from JPL once. You can
  also name your own file of JPL. See [docs/options.md](docs/options.md#planet-positions).
- The remaining methods of GA, DE and of sharing between islands that Appendix A of the thesis describes, and MBH for the
  single-leg solvers.
- **Plots**: new figures, a summary on one page, and files as PNG, PDF or SVG.
- **Monitoring**: a line in the terminal with the time left, a live page for the browser, and your own function.
- **Seeds** that repeat a run exactly.
- Presets `LM`, `SURROGATE`, `GENERATIVE`, `THRUST["Yam-GALLOP-throttled"]` and `THRUST["Rauwolf-solar"]`, and the missions
  `tiny`, `LT_STOpS_IN_SHORT`, `LT_STOpS_DIR_SHORT` and `LT_STOpS_DIR_SOLAR`.
- Tests, benchmarks with published problems, and examples.

### Different to use

- The program is a package: `pip install .`, then `mgalt-stops run demo_short`. Before, you edited and started a script.
- Options have types and longer names, and are checked. [docs/options.md](docs/options.md#names-in-the-thesis-and-in-version-13)
  lists old and new ones.
- It needs Python 3.11 to 3.15 and Numba. The packages `julian`, `IPython` and `joblib` are no longer needed, and `jplephem` is new.
- Forced revolutions around the Sun raise an error. Version 1.3 printed a warning and ignored them.

### Removed

- The MATLAB files. All of their solvers and islands are in Python now. They remain in the history of the repository.
- The scripts `PI_MGALT_STOpS.py` and `PI_MGALT_STOpS_Demo.py`.

### Presets that differ from the thesis

Checked against the PDF. All other presets for Test Case 2 have the values of Tables 7.1 to 7.5.

| Preset | Here | Thesis |
| --- | --- | --- |
| islands of the missions | DE, GA, PSO, LM | GA, DE, PSO, MBH |
| `MBH["10000_800"]`, feasibility | 75, 10, 2.2, 1.3 | 20, 5, 2.25, 1.00 (Table 7.5) |
| `MBH["10000_800"]`, random change | 0.13, 0.09, 0.06, 0.03 | 0.09, 0.06, 0.03, 0.01 (Table 7.5) |
| PSO, share of the velocity | falls from 0.9 to 0.4 | 0.9 (Table 7.4). Table A.3 says that it falls |
| `THRUST["Yam-GALLOP"]`, speed from the launch vehicle | 0 km/s | 0.2 km/s (section 7.1) |
| launch window, indirect | 1 Nov 2020 to 1 Dec 2022 | 6 Nov 2020 to 6 Nov 2022 |
| launch window of `MGALT_STOpS_T2_DIR_LONG` | 1 Aug 2021 to 1 Mar 2022 | 16 Sep 2021 to 16 Jan 2022 |

All but the islands and the PSO value were already like this in version 1.3.

## 1.3

The version of the thesis by J. P. Caldwell, 2023: moved from MATLAB to Python 3, with Thruster Angle Pruning, Cluster
Pruning and Best Leg Tracking.

## 1.2 and before

MATLAB versions by Griff Malloy (MGALT-STOpS, 2020), Shane Sheehan (Low-Thrust STOpS, 2017) and Tim Fitzgerald
(STOpS, 2015).
