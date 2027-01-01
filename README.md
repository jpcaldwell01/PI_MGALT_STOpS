MGALT-STOpS 1.3
===============

MGALT-STOpS is a software suite which allows for optimization of low-thrust spacecraft trajectories between multiple planets.
The Spacecraft Trajectory Optimization Suite (STOpS) uses Multiple Gravity-Assist Low-Thrust (MGALT) trajectories paired with the island model paradigm to accomplish this goal. 
The island model of the included missions utilizes four different search algorithms: a Genetic Algorithm, Differential Evolution, Particle Swarm Optimization, and Levenberg-Marquardt with hops between basins.
Monotonic Basin Hopping, which version 1.3 used in place of the last one, is still available.
Each island runs either a direct or indirect optimization method to solve for the most optimal trajectory between multiple planets.


## Installing and running

Needs Python 3.11 to 3.15.

    pip install .
    mgalt-stops list
    mgalt-stops run demo_short --seed 1

`mgalt-stops run --help` shows the options, such as `--serial`, `--workers 4` and `--save-plots FOLDER`.
`python -m mgalt_stops` does the same. The short demo does not always find a good trajectory.

`examples/own_mission.py` shows how to define a mission of your own.

| Solver | Legs | Steering |
|---|---|---|
| `MGALT_IN_FBSM_2D` | any number, with flybys | costates, the engine is always on |
| `MGALT_DIR_FBSM_2D` | any number, with flybys | thrust and angle of each segment |
| `LT_IN_FSM_2D` | one | costates, the engine is always on |
| `LT_DIR_FSM_2D` | one | thrust and angle of each segment |

The missions `LT_STOpS_IN_SHORT` and `LT_STOpS_DIR_SHORT` use the last two, and `LT_STOpS_DIR_SOLAR` an engine
that runs on solar power. The comments in `src/mgalt_stops/options.py` explain all options.

`Mission(..., ephemeris="jplEphem", ephemeris_file="PlanetData/de432s.bsp")` reads planet positions from an
ephemeris file of JPL instead of the tables in the package. This needs `pip install ".[jplephem]"`.


## Framework

All of the files were originally built and tested with MATLAB 2019b [MATLAB](https://www.mathworks.com/products/matlab.html).
Version 1.3 has been converted to Python 3.

## This Version

This version ported the MATLAB suite to Python 3.
This version also included various pruning features, allowing users to reduce their search space reliably without risk of pruning away good solutions.

## More Information

This code was inherited/developed/updated by Caldwell to support his thesis, "Performance Improvements for the Multiple Gravity Assist Low Thrust Spacecraft Trajectory Optimization Suite (PI-MGALT-STOpS)"; a requirement for a MS in Aerospace Engineering at California Polytechnic State University, San Luis Obispo.

The development of MGALT-STOpS was a continuation of prior work on STOpS by Shane P. Sheehan and Timothy J. Fitzgerald.
The supporting thesis for PI-MGALT-STOpS, MGALT-STOpS, Low-Thrust STOpS, and STOpS can be found below:
* ["Performance Improvements for the Multiple Gravity Assist Low Thrust Spacecraft Trajectory Optimization Suite (PI-MGALT-STOpS)"](Publication Pending, pdf located in repository) by Caldwell (2023)
* ["Spacecraft Trajectory Optimization Suite (STOpS): Design and Optimization of Multiple Gravity-Assist Low-Thrust (MGALT) Trajectories Using Modern Optimization Techniques"](https://digitalcommons.calpoly.edu/theses/2247/) by MALLOY (2020)
* ["Spacecraft Trajectory Optimization Suite (STOPS): Optimization of Low-Thrust Interplanetary Spacecraft Trajectories Using Modern Optimization Techniques"](https://digitalcommons.calpoly.edu/theses/1901/) by SHEEHAN (2017)
* ["Spacecraft Trajectory Optimization Suite (STOpS): Optimization of Multiple Gravity Assist Spacecraft Trajectories Using Modern Optimization Techniques"](https://digitalcommons.calpoly.edu/theses/1503/) by FITZGERALD (2015)

The MGALT-STOpS Version 1.2 author can be contacted on Discord at "HuntrTrakr#8835" if there are any questions.
The MGALT-STOpS Version 1.3 author can be contacted on Discord at "Jypsee#2339" if there are any questions.

