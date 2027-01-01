# Options and solvers

Everything that you choose is an option of a `Mission`. The comments in
[config.py](../src/mgalt_stops/config.py) and [options.py](../src/mgalt_stops/options.py) explain every single one.
This page says what the important ones are for.

`mgalt_stops.presets` has tested values. Take one and change what you need:

```python
from dataclasses import replace

from mgalt_stops.presets import THRUST

engine = replace(THRUST["Yam-GALLOP"], mass=15000)
```

## Solvers

A solver turns the variables of a flight into a trajectory and its cost. Import the names from
`mgalt_stops.solvers.setup`.

| Name | In the code and the theses | Legs | Steering |
| --- | --- | --- | --- |
| `INDIRECT` | `MGALT_IN_FBSM_2D` | any number, with flybys | 3 costates at each end of a leg, the engine is always on |
| `DIRECT` | `MGALT_DIR_FBSM_2D` | any number, with flybys | thrust and its angle in every segment |
| `LT_INDIRECT` | `LT_IN_FSM_2D` | one | 3 costates at the start, the engine is always on |
| `LT_DIRECT` | `LT_DIR_FSM_2D` | one | thrust and its angle in every segment |

**Direct or indirect?** The indirect solvers have few variables: 6 for each leg, and the steering is smooth. But the
engine never stops, so a flight burns as much as its time and the mass flow say. The direct solvers have 2 variables for
each segment, 60 for a leg by default. Their engine can stop or be throttled, so they can save propellant. Choose a
direct solver when propellant matters.

**Forward-backward or forward only?** The `MGALT` solvers fly each leg from both ends to a point in the middle. That is
needed for flybys, and it is easier to close. The `LT` solvers fly a single leg from the start to the target. They come
from Low-Thrust STOpS and have wider tolerances by default.

## Spacecraft and engine

`ThrustOptions`, with the thrust of all engines together:

| `method` | The engine | `thrust` |
| --- | --- | --- |
| `"constant"` | has one thrust. Direct solvers switch it on or off in each segment | one number [N] |
| `"variable"` | can be throttled, for the direct solvers only | `(lowest, highest)` [N] |
| `"equation"` | runs on solar cells, so it gets weaker away from the Sun. Direct solvers switch it on or off | `None`. It follows from `power` [W] at 1 AU and `isp` [s] |

| `mass_flow_method` | Propellant |
| --- | --- |
| `"constant"` | `mass_flow` [kg/s] whenever the engine is on, **even at low thrust** |
| `"equation"` | follows from the thrust and `isp`, so less thrust burns less |

`launch_dv_radial` and `launch_dv_tangential` are what the launch vehicle adds to the velocity of the planet [km/s],
outward and along the orbit.

`THRUST` has the engines of the included missions. Those named after Yam are from the test case of the thesis. Where the
values of `"Rauwolf"` come from is not known, and they do not agree with each other: its thrust and mass flow do not
belong to its specific impulse. Do not use it for a real mission.

## Goal

`goal="cost"`, the default, looks for a flight whose arcs meet as closely as possible. That answers *can it be done*.
All closed flights are equally good to it.

`goal="propellant"` prefers closed flights, and among them those that burn least. After the islands, a second stage
improves the 10 best of them one by one. It takes longer: for `MGALT_STOpS_T2_DIR_SHORT` 29 seconds instead of 6, on a
Raspberry Pi 5. `result.choices` then has up to 5 flights that trade propellant for time. Flights at the edge of the
tolerances would seem to burn less than they really need, so those with small gaps come first.

| With seed 1 | `goal="cost"` | `goal="propellant"` |
| --- | ---: | ---: |
| `MGALT_STOpS_T2_DIR_SHORT` | 37.0 % | 19.5 % |
| `LT_STOpS_DIR_SHORT` | 22.6 % | 14.4 % |

It needs something to save: an engine that can stop or be throttled, or flight times with margins. With an indirect
solver and a constant engine only a shorter flight burns less.

## Flybys

Every flyby has three variables of its own: how close the spacecraft passes, and two that say how the engine has changed
its velocity until then.

`both_flyby_sides=True` adds a fourth one, the side on which it passes. Without it the spacecraft always goes around the
planet in the direction in which planets go around the Sun. Then it gains speed if it is on its way outward, and loses
speed on its way inward. That is right for a flight to Jupiter. Switch it on if a leg goes inward and you need speed
there, or outward and you want to slow down. It makes the search larger, so leave it off otherwise.

## Pruning and leg tracking

These are the three improvements of Caldwell's thesis.

| Option | What it does | When |
| --- | --- | --- |
| `constraint_pruning` | *Thruster Angle Pruning*, chapter 4. On the way to an outer planet the engine may only push between 45 degrees inward and 75 degrees outward, counted from the local horizontal, and in the opposite directions on the way to an inner planet | direct solvers. It does nothing for the indirect ones |
| `cluster_pruning` | *Cluster Pruning*, chapter 5. After the second round it looks for groups among the members of DE, and limits all dates to where they have gathered | long runs and wide launch windows. It needs a DE island and at least one migration. Small populations often have no group, and then nothing changes: the report says so |
| `best_leg_tracking` | *Best Leg Tracking*, section 6.3. The islands reuse the 100 best legs that any of them has found | two legs or more |

Pruning can also cut off the best flight. If a run ends at the edge of what it may use, or you have time to spare, try
it without.

## Cost

`CostOptions` has a tolerance and a weight for each gap, see [the equation](model.md#the-cost). Change the tolerances if
you need a closer match. `time_weight` lets the difference from the wanted flight time count too. It is 0 for the
solvers with flybys and 1 for the single-leg ones.

## Planet positions

All dates from the earliest launch to the latest arrival that the window and the margins allow need planet data, always for
whole calendar years. The option `ephemeris` says where it comes from:

| `ephemeris` | Planet positions from | Years |
| --- | --- | --- |
| `"auto"` (default) | the tables if they cover the mission, otherwise DE440s | 1850 to 2149 |
| `"JPL_Horizons"` | only the tables in the package, so never from the internet | 1970 to 2030 |
| `"jplEphem"` | your own file of JPL, `ephemeris_file` | those of the file |

### The download

DE440s is an ephemeris that JPL published in 2021. The first mission that needs it downloads it from
[JPL](https://ssd.jpl.nasa.gov/planets/eph_export.html), 33 MB, and checks that the file is complete and the right one.
Nothing about your mission is sent. Later runs use the saved file, which is in

- `%LOCALAPPDATA%\mgalt-stops` on Windows,
- `~/Library/Caches/mgalt-stops` on a Mac,
- `~/.cache/mgalt-stops` on Linux,
- or the folder in the environment variable `MGALT_STOPS_DATA`, if you set it.

`mgalt-stops planet-data` downloads the file without a mission, and prints where it is. For a computer without internet, run
this on another one and copy `de440s.bsp` to the same folder there.

### Other files of JPL

You can use other planetary ephemerides of JPL in the format `.bsp`, for example the newer DE442 (120 MB), which covers 1550
to 2649. They are at <https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/>. Download one and name it in the mission:

```python
from dataclasses import replace
from datetime import datetime

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize

mission = replace(
    get_mission("custom"),
    window_start=datetime(2035, 1, 1),
    window_end=datetime(2037, 1, 1),
    ephemeris="jplEphem",
    ephemeris_file="PlanetData/de432s.bsp",
)
print(optimize(mission, seed=1).best.cost)
```

The file in this example, DE432s, is in the repository and covers 1950 to 2049. DE441 covers thousands of years, but this
program can only use the part of it after July 1969.

The choice hardly matters: in 2030, the tables and DE440s agree to 1 km for the planets up to Mars, 310 km for Jupiter and
Saturn, 1,010 km for Uranus and Neptune, and 5,800 km for Pluto.

## Running

| Option | Meaning |
| --- | --- |
| `seed` of `optimize`, or `--seed` | repeats a run exactly, with any number of threads |
| `parallel`, `workers`, or `--parallel`, `--serial`, `--workers` | how many cores a run uses |
| `on_progress` of `optimize` | your own function, called after every step, see [live_progress.py](../examples/live_progress.py) |

## Names in the thesis and in version 1.3

Appendix A of the thesis explains the options of the four classic islands. They have longer names now:

| Island | Thesis and version 1.3 | Now |
| --- | --- | --- |
| all | `Npop`, `Ngen` | `population`, `generations` |
| DE | `pc`, `F`, `F_method` | `crossover_probability`, `scale`, `scale_method` |
| DE | `sel_method`, `surv_method`, `T` | `base_method`, `survival_method`, `tournament_size` |
| GA | `pc`, `pm`, `elite` | `crossover_probability`, `mutation_probability`, `elite` |
| GA | `gen_method`, `T`, `N_keep`, `threshold` | `generation_method`, `tournament_size`, `keep`, `threshold` |
| GA | `mate_method`, `cross_points`, `OB` | `mating_method`, `cross_points`, `out_of_bounds` |
| PSO | `tspan`, `vmax`, `K` | `steps`, `max_velocity`, `informants` |
| PSO | `cl`, `cmax` | `own_confidence`, `others_confidence` |
| MBH | `N1_Outer`, `N1_Inner` | `global_members`, `global_tries` |
| MBH | `N2_Outer`, `N2_Inner`, `maxclst` | `local_members`, `local_tries`, `max_clusters` |
| MBH | `feas_tol`, `per_feas`, `per_rand` | `feasibility_tolerance`, `feasibility_percent`, `perturbation_percent` |
| islands | `Nmig`, `isl_list`, `isl_conn` | `migrations`, `algorithms`, `connections` |
| islands | `sel_pol`, `sel_opt` | `selection_method`, `share` |
| islands | `rep_pol`, `rep_opt` | `replacement_method`, `receive` |
