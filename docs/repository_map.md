# Map of the repository

<!-- Made by tools/repository_map. Do not change this file: CI writes it again after every push. -->

Every drawing shows one part of the code. Blue blocks have a drawing of their own, grey ones lead to another part, and those with lines at the sides are data. It is nicer to click through: `mgalt-stops map` opens the same map in the browser, with the equations and every function.

- [PI-MGALT-STOpS](#pi-mgalt-stops)
  - [Mission](#mission)
  - [Planet positions](#planet-positions)
  - [Problem](#problem)
  - [Islands](#islands)
    - [DE: differential evolution](#de-differential-evolution)
    - [GA: genetic algorithm](#ga-genetic-algorithm)
    - [PSO: particle swarm](#pso-particle-swarm)
    - [MBH: monotonic basin hopping](#mbh-monotonic-basin-hopping)
    - [LM: Levenberg-Marquardt](#lm-levenberg-marquardt)
    - [SURROGATE: learn where to start](#surrogate-learn-where-to-start)
    - [GENERATIVE: propose whole flights](#generative-propose-whole-flights)
    - [Learning](#learning)
  - [Trajectory solver](#trajectory-solver)
    - [One arc](#one-arc)
    - [Flyby](#flyby)
  - [Numerical tools](#numerical-tools)
  - [Least propellant](#least-propellant)
  - [Live progress](#live-progress)
  - [Report and plots](#report-and-plots)
    - [Plots](#plots)

## PI-MGALT-STOpS

How a mission becomes a trajectory. The islands search, the solver tells them what every guess is worth, and the best flight goes to the report and the plots.

![PI-MGALT-STOpS](images/map/program.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Command line | Where a run begins. It reads the options, finds the mission, starts the search and shows the result. | [cli.py](../src/mgalt_stops/cli.py), [__main__.py](../src/mgalt_stops/__main__.py), [__init__.py](../src/mgalt_stops/__init__.py), [pages/__init__.py](../src/mgalt_stops/pages/__init__.py) |
| [Mission](#mission) | Everything that a user chooses. | [config.py](../src/mgalt_stops/config.py) |
| [Planet positions](#planet-positions) | Where each planet is on any day. | [ephemeris/state.py](../src/mgalt_stops/ephemeris/state.py) |
| [Problem](#problem) | The mission in the numbers that the search and the solver need. | [problem.py](../src/mgalt_stops/problem.py) |
| [Islands](#islands) | The search. Several algorithms take turns and share their best members. Chapter 3 of the thesis. | [optimizer.py](../src/mgalt_stops/optimizer.py) |
| [Trajectory solver](#trajectory-solver) | Turns a list of numbers into a flight, and says how far its arcs miss each other. Chapter 2 of the thesis. | [solvers/evaluation.py](../src/mgalt_stops/solvers/evaluation.py) |
| [Least propellant](#least-propellant) | Only with the goal 'propellant'. It changes the best flights until they burn as little as possible. | [propellant.py](../src/mgalt_stops/propellant.py) |
| Best flight | The result in units that people read. | [flight.py](../src/mgalt_stops/flight.py) |
| [Report and plots](#report-and-plots) | What you see after a run. | [report.py](../src/mgalt_stops/report.py) |
| [Live progress](#live-progress) | How far a run is, in the terminal and on a page in the browser. | [progress.py](../src/mgalt_stops/progress.py) |
| [Numerical tools](#numerical-tools) | Integration, clusters and compiled code. Nothing in here knows about spacecraft. | [numerics/__init__.py](../src/mgalt_stops/numerics/__init__.py) |
| Tests | They check every part, and CI runs them on every push. | [tests](../tests) |
| Benchmarks | Standard test problems for the propagators, the islands and the whole suite. | [benchmarks](../benchmarks) |
| Documentation | Options, islands, and the model with its equations. | [docs](../docs) |
| Examples | Short programs to start from. | [examples](../examples) |
| Tools | They make the files that come with the package: planet tables, the trained network, images and this map. | [tools](../tools) |
| CI | What GitHub does on every push. | [.github/workflows](../.github/workflows) |
| viewer | An interactive page of a finished run, for the browser: the flight in motion, its equations, flybys and gaps. | [viewer/__init__.py](../src/mgalt_stops/viewer/__init__.py) |
| data | The numbers of the page, in the units that it shows. | [viewer/data.py](../src/mgalt_stops/viewer/data.py) |
| page | Writes the page and opens it. | [viewer/page.py](../src/mgalt_stops/viewer/page.py) |

## Mission

What the user chooses: planets, dates, spacecraft, solver, and how to search.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Mission](images/map/mission.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Starter file | A commented mission to change. 'mgalt-stops new my_mission.py' writes a copy. | [starter.py](../src/mgalt_stops/starter.py) |
| Included missions | Nine missions, most of them from the thesis. | [missions.py](../src/mgalt_stops/missions.py) |
| Presets | Small and large searches, engines and island sets. | [presets.py](../src/mgalt_stops/presets.py) |
| Options | One class for each group of options. Each checks its own values. | [options.py](../src/mgalt_stops/options.py) |
| Mission | All choices together. It checks whether they fit each other. | [Mission](../src/mgalt_stops/config.py#L36) |

## Planet positions

Tables hold a position every six hours. Between two of them, a planet moves on its orbit around the Sun.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Planet positions](images/map/planets.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Tables 1970 to 2030 | Made from JPL Horizons. They come with the package. | [load_ephemeris](../src/mgalt_stops/ephemeris/tables.py#L43) |
| Download of DE440s | For all other years from 1850 to 2149. Once, 33 MB, from JPL. | [ephemeris/download.py](../src/mgalt_stops/ephemeris/download.py) |
| Read a file of JPL | Also for a file of your own. | [ephemeris/spk.py](../src/mgalt_stops/ephemeris/spk.py) |
| Samples | Every 6 hours, seen from the Sun. | [Ephemeris](../src/mgalt_stops/ephemeris/tables.py#L24) |
| State at any date | From the closest sample to the exact time. | [ephemeris/state.py](../src/mgalt_stops/ephemeris/state.py) |
| Two-body motion | Only the gravity of the Sun. | [ephemeris/two_body.py](../src/mgalt_stops/ephemeris/two_body.py) |
| Dates | Calendar dates and Julian dates. | [ephemeris/dates.py](../src/mgalt_stops/ephemeris/dates.py) |
| Constants | Units, the Sun, and the size and gravity of the planets. | [ephemeris/constants.py](../src/mgalt_stops/ephemeris/constants.py), [ephemeris/__init__.py](../src/mgalt_stops/ephemeris/__init__.py) |

## Problem

A mission as numbers. Each flight becomes one list of numbers, a member, and every number gets its limits.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Problem](images/map/problem.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Order of variables | Which number of a member means what. Eqs. 2.10 to 2.13 of the thesis. | [solvers/layout.py](../src/mgalt_stops/solvers/layout.py) |
| Limits | From the launch window, the flight times and the engine. Thruster Angle Pruning happens here. Chapter 4 of the thesis. | [search_space.py](../src/mgalt_stops/search_space.py) |
| Input of the solver | Plain numbers and arrays, which compiled code can read. | [solvers/setup.py](../src/mgalt_stops/solvers/setup.py), [solver_setup](../src/mgalt_stops/problem.py#L92) |
| Problem | What all islands share during a run. | [Problem](../src/mgalt_stops/problem.py#L26), [build_problem](../src/mgalt_stops/problem.py#L77) |
| What is better? | The cost, or the propellant of a closed flight. | [Problem.scores](../src/mgalt_stops/problem.py#L50), [Problem.is_closed](../src/mgalt_stops/problem.py#L41) |

## Islands

The island model. In each round every island of the mission takes its turn, and then they exchange their best members. Another round begins with what they have received.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Islands](images/map/islands.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Random members | Where every search begins. | [islands/population.py](../src/mgalt_stops/islands/population.py), [islands/random.py](../src/mgalt_stops/islands/random.py) |
| [DE](#de-differential-evolution) | Differential evolution. Section 3.2 of the thesis. | [islands/de.py](../src/mgalt_stops/islands/de.py) |
| [GA](#ga-genetic-algorithm) | Genetic algorithm. Section 3.1 of the thesis. | [islands/ga.py](../src/mgalt_stops/islands/ga.py) |
| [PSO](#pso-particle-swarm) | Particle swarm. Section 3.3 of the thesis. | [islands/pso.py](../src/mgalt_stops/islands/pso.py) |
| [MBH](#mbh-monotonic-basin-hopping) | Monotonic basin hopping. Section 3.4 of the thesis. | [islands/mbh.py](../src/mgalt_stops/islands/mbh.py) |
| [LM](#lm-levenberg-marquardt) | Levenberg-Marquardt. It follows the derivatives. | [islands/lm.py](../src/mgalt_stops/islands/lm.py) |
| [SURROGATE](#surrogate-learn-where-to-start) | LM, with starts that a model has chosen. | [islands/surrogate.py](../src/mgalt_stops/islands/surrogate.py) |
| [GENERATIVE](#generative-propose-whole-flights) | LM, with starts that a network has made up. | [islands/generative.py](../src/mgalt_stops/islands/generative.py) |
| One turn | What every island gets and returns. | [islands/island.py](../src/mgalt_stops/islands/island.py), [islands/__init__.py](../src/mgalt_stops/islands/__init__.py) |
| Repair | Brings a changed member back inside the limits, with dates that fit each other. | [islands/repair.py](../src/mgalt_stops/islands/repair.py) |
| Migration | Every island offers its 15 best members, and takes in the 15 best of all offers. Section 3.5 of the thesis. | [islands/sharing.py](../src/mgalt_stops/islands/sharing.py) |
| Best legs | Best Leg Tracking: a good leg is kept even if the rest of its member is bad. Section 6.3 of the thesis. | [islands/best_legs.py](../src/mgalt_stops/islands/best_legs.py) |
| Cluster Pruning | After the second round, all dates are limited to where the members of DE have gathered. Chapter 5 of the thesis. | [islands/pruning.py](../src/mgalt_stops/islands/pruning.py), [numerics/clusters.py](../src/mgalt_stops/numerics/clusters.py) |
| [Learning](#learning) | The models of SURROGATE and GENERATIVE. | [learning/__init__.py](../src/mgalt_stops/learning/__init__.py) |

## DE: differential evolution

The steps are as long as the members are far apart. So they shrink by themselves while the members gather.

Part of [Islands](#islands).

![DE: differential evolution](images/map/de.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Members | 75 in a small search, 450 in a large one. | [random_members](../src/mgalt_stops/islands/population.py#L8) |
| Base | Another member, chosen at random. | [_base_indices](../src/mgalt_stops/islands/de.py#L67) |
| Two others | Their difference sets the direction and length of the step. | [_other_member](../src/mgalt_stops/islands/de.py#L90) |
| Trial | A part of its variables stays as in the old member. Eq. 3.1 of the thesis. | [trial_members](../src/mgalt_stops/islands/de.py#L55), [_trial](../src/mgalt_stops/islands/de.py#L75) |
| Repair | Back inside the limits. | [repair_member](../src/mgalt_stops/islands/repair.py#L6) |
| Better half | Old members and trials compete. | [survivors](../src/mgalt_stops/islands/de.py#L98), [_order_of_survival](../src/mgalt_stops/islands/de.py#L104) |

## GA: genetic algorithm

Good members have children, which mix the variables of two parents.

Part of [Islands](#islands).

![GA: genetic algorithm](images/map/ga.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Members | One generation. | [random_members](../src/mgalt_stops/islands/population.py#L8) |
| Choose parents | By tournaments, by rank or by cost. | [select_parents](../src/mgalt_stops/islands/ga.py#L56), [tournament](../src/mgalt_stops/islands/ga.py#L74) |
| Mix two parents | By swapping pieces of their bits, or by blending. | [mate](../src/mgalt_stops/islands/ga.py#L90), [crossover](../src/mgalt_stops/islands/ga.py#L124), [blend](../src/mgalt_stops/islands/ga.py#L108) |
| Mutation | A few children are replaced by random members. | [mate](../src/mgalt_stops/islands/ga.py#L90) |
| Repair | Back inside the limits. | [repair_member](../src/mgalt_stops/islands/repair.py#L6) |
| Elite | The best members go on unchanged. | [next_generation](../src/mgalt_stops/islands/ga.py#L37) |

## PSO: particle swarm

Every bee flies on, pulled to the best place that it has found and to the best one that others have told it.

Part of [Islands](#islands).

![PSO: particle swarm](images/map/pso.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Swarm | Positions and velocities. | [Swarm](../src/mgalt_stops/islands/pso.py#L17) |
| Own best | Each bee remembers it. | [Swarm.remember](../src/mgalt_stops/islands/pso.py#L33) |
| Ask others | A few other bees, different ones each time. | [_informants](../src/mgalt_stops/islands/pso.py#L99) |
| New velocity | Its own share falls from 0.9 to 0.4 during a round, so the swarm settles. | [move](../src/mgalt_stops/islands/pso.py#L68), [own_confidence](../src/mgalt_stops/islands/pso.py#L56) |
| Move | A bee that leaves the limits turns back. | [move](../src/mgalt_stops/islands/pso.py#L68), [repair_member](../src/mgalt_stops/islands/repair.py#L6) |

## MBH: monotonic basin hopping

A global search looks for members whose arcs nearly meet. A local one then explores the surroundings of each.

Part of [Islands](#islands).

![MBH: monotonic basin hopping](images/map/mbh.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Random members | The global search. | [run_mbh](../src/mgalt_stops/islands/mbh.py#L32), [random_members](../src/mgalt_stops/islands/population.py#L8) |
| Nearly closed? | Every part of the gap must be within a tolerance. | [feasible_legs](../src/mgalt_stops/islands/mbh.py#L146), [search_tolerance](../src/mgalt_stops/islands/mbh.py#L98) |
| Close to the target? | For the LT solvers with their single leg: whether the flight enters the sphere of influence. | [solvers/encounter.py](../src/mgalt_stops/solvers/encounter.py) |
| Best so far | The place that the local search starts from. | [explore_basin](../src/mgalt_stops/islands/mbh.py#L105) |
| Small random change | Of every variable. | [perturb](../src/mgalt_stops/islands/mbh.py#L125) |
| Feasible and better? | Each success halves the tolerance and the size of the changes. | [explore_basin](../src/mgalt_stops/islands/mbh.py#L105) |

## LM: Levenberg-Marquardt

The other islands see one number, the cost. This one sees every gap with its sign, and steps to where all vanish.

Part of [Islands](#islands).

![LM: Levenberg-Marquardt](images/map/lm.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Random starts | With thrust that turns slowly. The best of several begins a search. | [random_candidates](../src/mgalt_stops/islands/lm.py#L245), [aim_costates](../src/mgalt_stops/islands/lm.py#L253) |
| Where a search is | Many searches run side by side. | [Searches](../src/mgalt_stops/islands/lm.py#L70), [run_searches](../src/mgalt_stops/islands/lm.py#L60) |
| Derivatives | How each gap changes with each variable. One evaluation serves several variables. | [Probes](../src/mgalt_stops/islands/lm.py#L360), [probe_groups](../src/mgalt_stops/islands/lm.py#L334) |
| Step | To where the gaps vanish, if they go on changing like that. | [bounded_step](../src/mgalt_stops/islands/lm.py#L291) |
| Lower cost? | If so it moves, and the damping falls. If not it stays, and the next step is shorter. | [Searches.step](../src/mgalt_stops/islands/lm.py#L108) |
| Closed or stuck? | A descent ends when it is good enough or hardly gets better. | [Searches._go_on](../src/mgalt_stops/islands/lm.py#L142) |
| Hop | A random change, mostly small and sometimes large, from the best place so far. | [Searches._hop](../src/mgalt_stops/islands/lm.py#L165) |
| Result of the search | Keep the results of searches, and forget where they were. | [Searches.close](../src/mgalt_stops/islands/lm.py#L174) |

## SURROGATE: learn where to start

Whether a search of LM closes depends on where it begins. A model learns that from the searches that have ended.

Part of [Islands](#islands).

![SURROGATE: learn where to start](images/map/surrogate.svg)

| Block | What it does | Code |
| --- | --- | --- |
| 300 random members | For every new search. | [random_candidates](../src/mgalt_stops/islands/lm.py#L245) |
| Inputs | Members as numbers that a model can learn from. | [learning/encoding.py](../src/mgalt_stops/learning/encoding.py) |
| Model | It predicts the cost at the end of a search. | [learning/regression.py](../src/mgalt_stops/learning/regression.py), [_ChosenStarts](../src/mgalt_stops/islands/surrogate.py#L36) |
| Most promising | Some searches start anywhere, so that it does not only see what it expects. | [_ChosenStarts.candidates](../src/mgalt_stops/islands/surrogate.py#L43) |
| Experience | Start, end and cost of every search of the run. | [learning/experience.py](../src/mgalt_stops/learning/experience.py) |

## GENERATIVE: propose whole flights

A small network turns random numbers into flights that could work, and LM closes them.

Part of [Islands](#islands).

![GENERATIVE: propose whole flights](images/map/generative.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Random numbers | And random dates. | [random_members](../src/mgalt_stops/islands/population.py#L8) |
| Trained network | It comes with the package, and has learned from closed legs of random missions. | [learning/flow.py](../src/mgalt_stops/learning/flow.py), [trained_flow](../src/mgalt_stops/islands/generative.py#L37) |
| Network of this run | It learns from the flights that this run has closed. | [_ProposedStarts](../src/mgalt_stops/islands/generative.py#L47) |
| Steer | From the proposal to the thrust of every segment, or to the costates. | [steer](../src/mgalt_stops/learning/legs.py#L215) |
| Closed flights | What the searches of a run have found so far, for the islands that learn from it. | [learning/experience.py](../src/mgalt_stops/learning/experience.py) |

## Learning

Small models in plain numpy and Numba. No large library is needed.

Part of [Islands](#islands).

![Learning](images/map/learning.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Experience | What the searches of this run have found. | [learning/experience.py](../src/mgalt_stops/learning/experience.py) |
| Members as inputs | Members as inputs of a model. | [learning/encoding.py](../src/mgalt_stops/learning/encoding.py) |
| Regression | A linear fit, helped by a small network. | [learning/regression.py](../src/mgalt_stops/learning/regression.py) |
| Network | Layers, training and derivatives. | [learning/network.py](../src/mgalt_stops/learning/network.py) |
| Legs as numbers | The same for every mission, so that one network fits all. | [learning/legs.py](../src/mgalt_stops/learning/legs.py) |
| Flow | From random numbers to proposals. | [learning/flow.py](../src/mgalt_stops/learning/flow.py) |

## Trajectory solver

Every leg is flown from both ends: forward from its first planet and backward from the next one, to the middle. A flyby turns the velocity, and the next leg begins.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Trajectory solver](images/map/solver.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Evaluate members | On all cores. The result does not depend on how many. | [solvers/evaluation.py](../src/mgalt_stops/solvers/evaluation.py), [solvers/__init__.py](../src/mgalt_stops/solvers/__init__.py), [numerics/threads.py](../src/mgalt_stops/numerics/threads.py) |
| Launch | The velocity of the Earth, or of another first planet, and that of the launch vehicle. | [launch_conditions](../src/mgalt_stops/solvers/shooting.py#L57), [solvers/conditions.py](../src/mgalt_stops/solvers/conditions.py) |
| [Forward arc](#one-arc) | The first half of the leg. Section 2.2 of the thesis. | [solvers/shooting.py](../src/mgalt_stops/solvers/shooting.py) |
| Gap in the middle | Distance, angle and both parts of the velocity, each in units of its tolerance. Section 2.3 of the thesis. | [solvers/cost.py](../src/mgalt_stops/solvers/cost.py) |
| [Backward arc](#one-arc) | The second half, backward in time. Section 2.2 of the thesis. | [solvers/shooting.py](../src/mgalt_stops/solvers/shooting.py) |
| Next planet | Where it is at the arrival, and the velocity that the spacecraft has there. | [arrival_conditions](../src/mgalt_stops/solvers/flyby.py#L28) |
| [Flyby](#flyby) | The gravity of the planet turns the velocity. Nothing is burned. | [gravity_assist](../src/mgalt_stops/solvers/flyby.py#L50) |
| Forward only | The LT solvers, for a single leg: they fly all the way and compare the end with the target. | [solvers/forward.py](../src/mgalt_stops/solvers/forward.py) |
| Evaluation | Costs of the legs, and both ends of all arcs. | [solvers/result.py](../src/mgalt_stops/solvers/result.py) |

## One arc

The engine pushes, the Sun pulls, and the integrator follows the spacecraft through the time.

Part of [Trajectory solver](#trajectory-solver).

![One arc](images/map/arc.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Direct steering | Thrust and angle stay the same within each of, for example, 30 segments. Section 2.1.1 of the thesis. | [solvers/direct.py](../src/mgalt_stops/solvers/direct.py) |
| Indirect steering | Three costates turn the thrust steadily. Section 2.1.2 of the thesis. | [solvers/indirect.py](../src/mgalt_stops/solvers/indirect.py) |
| Solar power | Only for engines that run on solar cells. | [solvers/engine.py](../src/mgalt_stops/solvers/engine.py) |
| Equations of motion | How distance, angle, velocity and mass change. | [solvers/eom.py](../src/mgalt_stops/solvers/eom.py) |
| Integrator | It chooses its own steps, so that the error stays small. | [numerics/integrator.py](../src/mgalt_stops/numerics/integrator.py) |
| Limits of costates | A step ends exactly where a costate reaches -1 or 1. | [solvers/costate_limits.py](../src/mgalt_stops/solvers/costate_limits.py) |

## Flyby

A flyby happens in an instant. Seen from the planet, the velocity only turns. Seen from the Sun, it also gets longer or shorter.

Part of [Trajectory solver](#trajectory-solver).

![Flyby](images/map/flyby.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Velocity at arrival | The engine has changed it on the way. | [arrival_conditions](../src/mgalt_stops/solvers/flyby.py#L28), [limit_controls](../src/mgalt_stops/solvers/flyby.py#L19) |
| Seen from the planet | Heliocentric velocity after a flyby [km/s] and its periapsis radius [km]. | [gravity_assist](../src/mgalt_stops/solvers/flyby.py#L50) |
| Closest approach | Between the lowest safe one and the edge of the sphere of influence. | [Body](../src/mgalt_stops/ephemeris/constants.py#L17) |
| Turn angle | The closer and the slower, the larger. | [gravity_assist](../src/mgalt_stops/solvers/flyby.py#L50) |
| Turn | Its length stays the same. | [gravity_assist](../src/mgalt_stops/solvers/flyby.py#L50) |
| Seen from the Sun | As distance, angle, and the two parts of the velocity. | [lvlh_frame](../src/mgalt_stops/solvers/conditions.py#L15) |

## Numerical tools

Tools that would work in any other project too.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Numerical tools](images/map/numerics.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Compiled code | Numba turns Python into machine code at the first run, and keeps it on the disk. | [numerics/compiled.py](../src/mgalt_stops/numerics/compiled.py), [numerics/__init__.py](../src/mgalt_stops/numerics/__init__.py) |
| Vectors | Products of vectors in space. | [numerics/vectors.py](../src/mgalt_stops/numerics/vectors.py) |
| Integrator | Runge-Kutta of order 8 with its own choice of steps. | [numerics/integrator.py](../src/mgalt_stops/numerics/integrator.py) |
| Coefficients | Coefficients of DOP853, the Runge-Kutta method of order 8 by Dormand and Prince. | [numerics/dop853.py](../src/mgalt_stops/numerics/dop853.py) |
| Clusters | Groups of points by their density (DBSCAN), for Cluster Pruning. Section 5.1.2 of the thesis. | [numerics/clusters.py](../src/mgalt_stops/numerics/clusters.py) |
| Threads | Several cores at the same time. | [numerics/threads.py](../src/mgalt_stops/numerics/threads.py) |

## Least propellant

The second stage of a run with the goal 'propellant'. It starts from the closed flights of all islands.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Least propellant](images/map/propellant.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Different flights | The best ones that are not nearly the same. | [_different](../src/mgalt_stops/propellant.py#L103) |
| Close the gaps | As LM does. | [_Neighbourhood.close](../src/mgalt_stops/propellant.py#L360) |
| Derivatives | Of the gaps, and of the propellant. | [_Neighbourhood._slopes](../src/mgalt_stops/propellant.py#L318) |
| Burn less | SLSQP changes all variables together. The arcs must keep meeting. | [_Neighbourhood.save_propellant](../src/mgalt_stops/propellant.py#L380) |
| Close again | The best trajectory near ``member``, and the number of evaluations. | [_improve](../src/mgalt_stops/propellant.py#L160) |
| Choices | Least propellant first, and some faster flights that burn more. | [least_propellant](../src/mgalt_stops/propellant.py#L61), [_best_first](../src/mgalt_stops/propellant.py#L96) |

## Live progress

Every island reports after each step. Whoever wants to know listens.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Live progress](images/map/monitoring.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Progress | The state of a run after one step. Give 'optimize' any function that takes it. | [progress.py](../src/mgalt_stops/progress.py) |
| Tracker | Adds it all up: how far, how fast, how long it may still take. | [monitoring/tracker.py](../src/mgalt_stops/monitoring/tracker.py), [monitoring/monitor.py](../src/mgalt_stops/monitoring/monitor.py), [monitoring/__init__.py](../src/mgalt_stops/monitoring/__init__.py) |
| Line in the terminal | One line in the terminal that always shows the state of the run. | [monitoring/terminal.py](../src/mgalt_stops/monitoring/terminal.py) |
| Live page | An HTML file that the browser loads again by itself. | [monitoring/page.py](../src/mgalt_stops/monitoring/page.py) |

## Report and plots

The same numbers for all of them, from one description of the flight.

Part of [PI-MGALT-STOpS](#pi-mgalt-stops).

![Report and plots](images/map/results.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Best flight | Dates, AU, km/s and N. | [flight.py](../src/mgalt_stops/flight.py) |
| Report | With hints if a flight does not close. | [report.py](../src/mgalt_stops/report.py) |
| JSON | For scripts, and for AI assistants. | [export.py](../src/mgalt_stops/export.py) |
| [Plots](#plots) | Shown in windows, or saved. | [plotting/__init__.py](../src/mgalt_stops/plotting/__init__.py) |

## Plots

One file for each figure. All share their look.

Part of [Report and plots](#report-and-plots).

![Plots](images/map/plots.svg)

| Block | What it does | Code |
| --- | --- | --- |
| Trajectory | The trajectory around the Sun, and the list of its planets and legs beside it. | [plotting/trajectory.py](../src/mgalt_stops/plotting/trajectory.py) |
| Time history | What the engine and the spacecraft do from the departure to the arrival. | [plotting/history.py](../src/mgalt_stops/plotting/history.py) |
| Convergence | How the search came to its result. | [plotting/convergence.py](../src/mgalt_stops/plotting/convergence.py) |
| Summary | The three together on one page. | [plotting/summary.py](../src/mgalt_stops/plotting/summary.py) |
| Flybys | The geometry of every flyby. | [plotting/flybys.py](../src/mgalt_stops/plotting/flybys.py) |
| Costs of the legs | What the single legs cost in the last round. | [plotting/leg_costs.py](../src/mgalt_stops/plotting/leg_costs.py) |
| Propellant and time | Propellant against flight time for all closed trajectories. | [plotting/propellant.py](../src/mgalt_stops/plotting/propellant.py) |
| Style | The look of all figures, and the parts that several of them share. | [plotting/style.py](../src/mgalt_stops/plotting/style.py) |
| Colors | Colors and words that the figures and the live page share. | [colors.py](../src/mgalt_stops/colors.py) |
| Windows | Windows for the figures, small enough for the screen. | [plotting/windows.py](../src/mgalt_stops/plotting/windows.py) |
