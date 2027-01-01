# Reference values

These files hold what the code returned **before** the refactoring (solver code of commit `537bdaf`).
They protect the results of the thesis code. Never regenerate them to make a test pass.

| File | Content |
|---|---|
| `trajectories.json` | 57 member vectors for both solvers and 1, 2 and 5 transfers, with the complete mission, the costs, the states at both ends of each half leg, the masses and the dates |
| `helpers.json` | Inputs and outputs of the deterministic helpers |
| `good_members.json` | Low-cost members used as input: the best member of a `demo_short` run, and results of short random searches |
| `generate_reference.py` | The script that made the first two. It only works on that commit and the tests do not need it |
| `generate_fixed.py`, `patches/` | How the values after bug fixes were made, see below |

## Two values per trajectory

`value` is what the code returned. `tight` is the result of the same equations with DOP853 at rtol 3e-14 and
atol 1e-14 (converged to 4e-10 or better, see `tight_uncertainty`). Their difference is the integration error of the
original code. Relative error of the cost:

| Members | Smallest | Median | Largest |
|---|---|---|---|
| indirect, 1 transfer | 1.2e-5 | 5.0e-5 | 1.6e-4 |
| indirect, 2 transfers | 5.6e-7 | 1.2e-5 | 2.9e-4 |
| indirect, 5 transfers | 1.1e-7 | 2.6e-6 | 2.9e-5 |
| direct, 1 transfer | 1.6e-8 | 2.9e-7 | 9.5e-6 |
| direct, 2 transfers | 1.0e-8 | 1.4e-7 | 6.9e-7 |
| direct, 5 transfers | 4.2e-9 | 4.9e-8 | 1.5e-7 |

The indirect solver passes rtol=1e-8 to `solve_ivp` but leaves atol at SciPy's default of 1e-6, which decides the
accuracy because the states are of order 1. A new integrator may therefore return anything between `value` and
`tight`, plus 1e-6 relative. `tests/compare.py` holds that rule.

## Known bugs in the stored values

The original code has bugs that change costs. `known_bugs` lists the ones each member is exposed to:

| Tag | Bug | Effect of fixing it on the cost |
|---|---|---|
| `orbit3d_z` | `orbit3D.py` uses the velocity Vx as the position z | 2e-8 to 5e-5 relative |
| `indirect_single_costates` | the indirect solver reads the arrival costates of a single transfer from genes 4, 3, 2 | large |
| `indirect_middle_legs` | the indirect solver gives middle legs the costates of the outer legs, and the mass of the first leg | 0.6 to 7 percent |
| `direct_last_leg_mass` | the direct solver uses one segment's on/off switch for the whole last leg when it computes the arrival mass | 0.1 percent with on/off thrust, 0.7 percent with a segment of 0 N |

Members without tags (`clean_*`) were chosen so that no bug known at the time affects them. They must keep passing when
those bugs are fixed, to 1e-6 plus the integration error.

## Values after bug fixes

The original values are never changed. When a bug is fixed, the members it affects get a second set of values, stored
beside `baseline` under the name of the fix. It comes from commit `537bdaf` plus only the patches named below, integrated
as described above, never from the new code. The tests use the last set that a member has (`VARIANTS` in
`tests/reference_data.py`), so a fix cannot move a member without a second set.

| Name | Patches | Members |
|---|---|---|
| `orbit3d_fixed` | 1 | stored for all; differs for the members tagged `orbit3d_z` |
| `last_leg_mass_fixed` | 1, 2 | `direct_2_onoff-switching`, `direct_2-good_0`, `direct_2-clean_good` |
| `costates_fixed` | 1, 2, 3 | those tagged `indirect_single_costates` or `indirect_middle_legs`, and `indirect_5-clean_*` |
| `angle_wrapped` | 1, 2, 3, 4 | the 21 members with a leg whose angles differ by more than 180 degrees |
| `soi_radius_fixed` | 1 to 5 | the 37 members with a flyby above the lowest radius |
| `sun_centred` | 1 to 6 | all 57 |
| `flyby_vector` | 1 to 7 | the 39 members with a flyby |
| `arrival_mass` | 1 to 8 | the 19 members of `indirect_2` and `indirect_5` |
| `feasible_angle` | 1 to 9 | none; two cases of `is_feasible` in `helpers.json` |
| `exact_pi` | 1 to 10 | the 28 members of the indirect solver; four cases of `state_derivative` in `helpers.json` |

The tag `direct_last_leg_mass` is missing on two members. The bug also acts with variable thrust: a segment of exactly 0 N
burns nothing, and both have one after the last match point. So `direct_2-clean_good` was not free of bugs: its cost moves
by 0.7 percent.

The costs of `indirect_5-clean_*` only move by 1e-7 to 4e-7, as planned: their middle legs have the costates of the outer
legs and controls of 1e-5, so only the mass in the velocity change before a flyby is left of the bug. That moves some start
states and small leg costs by more than the tests allow, hence their second set.

`angle_wrapped` is a decision of the author, not a bug found in the code: 359 and 1 degrees are 2 degrees apart. It changes
`cost` and `leg_costs` only, by up to 75 percent, also for `clean_*` members. One case of `match_cost` in `helpers.json` has
a second set too, made with patch 4.

`helpers.json` holds the corrected orbital period of Pluto as `pluto_period_fixed`. The original had the radius of the Sun
there.

The largest radius of a flyby is that of the sphere of influence. The original stored radii, called them diameters and
halved them, and gave Neptune the value of Pluto and Pluto that of Mercury. With patch 5, costs move by up to 19 percent,
in both directions, because a member now flies by at another altitude. Members without a flyby, and two whose flyby is at
the lowest radius (`indirect_2-good_0`, `indirect_2-clean_good`), are identical. `helpers.json` has second sets for
`gravity_assist` and for the two constants, which were entered by hand.

`sun_centred`: the vectors of Horizons start at the barycentre of the solar system, but the solvers have the Sun in the
centre. Patch 6 subtracts the Sun, read from `PlanetData/de432s.bsp` with jplephem 2.17. All members move, by -37 to
+51 percent for most of them. Members with a low cost were optimized for the wrong positions and are now poor: the cost
of `direct_1-good_0` grows from 400 to 18,000. In `helpers.json`, all planet positions have second values.

`flyby_vector`: the original flyby lost the sign of the velocity towards or away from the Sun, and calculated the bend
from the difference of two speeds instead of the speed relative to the planet. Patch 7 turns the relative velocity by the
angle of the hyperbola. The 18 members with a single leg are bit-identical. Costs move by up to -54 and +38 percent, and
7 times for `direct_2-good_0` and `direct_2-clean_good`, which were optimized for the wrong flyby.

`arrival_mass`: the original indirect solver calculated the velocity change before a flyby with the mass at the match
point. Patch 8 uses the mass at the planet, as the direct solver always did. The other 38 members are bit-identical.
Costs move by -8 to +15 percent, and `indirect_2-good_0` and `indirect_2-clean_good`, optimized for the old mass, by 2.6
times.

`feasible_angle`: for monotonic basin hopping, the original compared the angles of both arcs by their sign only. With
patch 9 the distance along the orbit has to be within the tolerance too, the short way around the circle. The solvers do
not use it, so all members are bit-identical. The two cases labelled "angle ignored", 40 degrees apart, are not feasible
now.

`exact_pi`: the original turned angles into degrees with 3.14159 in the indirect solver. That moved the end of a flight by
up to 2,300 km. Costs move by at most 8e-5 relative, and the 29 members of the direct solver are bit-identical.
In `helpers.json`, the 4 cases of `state_derivative` for this solver have a second set, whose angular velocity was
calculated by hand.
