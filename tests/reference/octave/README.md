# Results of the original MATLAB files

`results.json` holds what twelve files of the MATLAB version returned in Octave 9.4, for a few inputs. They have since
been ported to Python and removed. `git show 846da24:matlab/<file>` shows them.

    mkdir originals; for f in $(git ls-tree --name-only 846da24 matlab/); do git show 846da24:$f > originals/$(basename $f); done
    python make_inputs.py > inputs.json
    octave-cli run_originals.m originals inputs.json > outputs.json

`run_originals.m` contains stand-ins for seven small functions whose MATLAB files are lost, because they became Python
before the project was put under version control. The integration tolerance was set to 1e-12. The original one was 1e-6.

The originals have errors, and the tests expect the corrected results in these cases:

| File | Error | Inputs that show it |
|---|---|---|
| `LT_FSM_costFun.m` | takes 359 and 1 deg as 358 deg apart | trajectories with `end_state` and `target` more than 180 deg apart |
| `SOIIntersectLocation.m` | misses paths with constant x | crossing 4 |
| | returns where a path leaves the circle, not where it enters, if it does both in one step towards +x | crossing 3 |
| `SOIIntersectCheck.m` | takes the tangential velocity for an angle | the velocity in `crossing` of trajectory 10 |
| `SolarSail_thrust.m` | the thrust is negative closer than 0.42 AU to the Sun, and falls on the way there from 0.65 AU | `radii` below 0.65 |
| `MGALT_conditionsFinal.m` | takes the closest point of the integrated orbit instead of the wanted angle | trajectories 4 and 8: `target` is up to 0.05 deg off |
