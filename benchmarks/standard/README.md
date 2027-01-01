# Standard benchmarks

Published problems with known answers, from the integrator up to whole missions. Every definition and every
published number was taken from a source that is cited next to it, in `tests/reference/standard/*.json` or at the
top of the script.

```
python benchmarks/standard/run.py quick                              # minutes
python benchmarks/standard/run.py standard --output results.json     # 45 minutes, the numbers below
python benchmarks/standard/run.py full --only optimizers missions    # hours
python benchmarks/standard/run.py --report results.json              # tables of an earlier run
```

COCO needs `pip install -e ".[benchmarks]"` and Python 3.12 or newer. Without it, leave out `optimizers` with `--only`.

| Script | Problems | Compared with | Also a test |
| --- | --- | --- | --- |
| `propagators.py` | 25 DETEST problems, the Arenstorf orbit, a Kepler orbit with e = 0.99 | published end states, DOP853 and LSODA of SciPy | yes |
| `transfers.py` | fastest and largest transfers between circular orbits | Quarta 2024, Bryson and Ho by Muresan 2015, Ahrens and others 2025 | yes |
| `flybys.py` | Pioneer 10 at Jupiter, a probe at Mars, a transfer to Jupiter | Van Allen 2003 and two textbook problems | yes |
| `tops.py` | the three planar problems with an engine of ESA's TOPS | the best published masses | one of them |
| `optimizers.py` | GA, DE, PSO, MBH and all four on the 24 functions of COCO/BBOB | random search, SciPy's differential evolution | a tiny run |
| `earth_mars_jupiter.py` | Test Case 2 of the thesis | GALLOP, STOUR-LTGA, earlier versions of STOpS | no |
| `island_settings.py` | six missions with other settings of GA and MBH | the settings of that time | no |
| `default_islands.py` | nine missions with LM in place of MBH | the islands until version 1.3 | no |
| `flight_times.py` | EVMVEJ_IN and LT_STOpS_IN_SHORT with other flight times and masses | their own limits | no |
| `cluster_pruning.py` | the dates of 33 runs, and made-up ones that are hard | DBSCAN of scikit-learn | the clusters |

The tests also check that coast arcs conserve energy and angular momentum. `arcs.py` is the only file that calls the
propagators of the package, and `plain_functions.py` the only one that calls its islands without a mission.
Seeds, instances, budgets and settings were chosen before the first results, except where it says so.

## Results

One laptop, 8 cores (Intel i7-11800H), Windows 11, Python 3.13, version 1.3.0. Medians with quartiles where chance is
involved.

| Benchmark | measure | published or reference | this package |
| --- | ---: | ---: | ---: |
| 25 DETEST problems | largest error, median function calls | 7e-10, 686 (SciPy DOP853) | 8e-10, 716 |
| Arenstorf | error | 2e-08 (SciPy DOP853) | 1e-07 |
| Kepler e=0.99 | error | 7e-10 (SciPy DOP853) | 1e-09 |
| 80 fastest transfers (Quarta) | largest error of the time | 4 decimals | 5e-05 |
| Largest radius (Bryson and Ho, by Muresan) | radius | 1.54228 | 1.54228 |
| Pioneer 10 at Jupiter | speed after it [km/s] | 22.4 | 22.12 |
| Pioneer 10 | direction after it [deg] | 83 | 83.16 |
| Probe at Mars | turn [deg] | 22.744 | 22.75 |
| From Earth to Jupiter | turn at its surface [deg], 'about' | 160 | 158.6 |
| TOPS twobody P3, 40 segments | final mass | 0.6903 | 0.6914 |
| TOPS twobody P4, 40 segments | final mass | 0.6139 | 0.6139 |
| TOPS mee P8, 40 segments | final mass | 0.7064 | 0.7056 |
| COCO/BBOB, 5-D, 5,000 calls | targets reached | random search 10%, SciPy DE 38% | GA 11%, DE 39%, PSO 34%, MBH 10%, all four 18%, PSO, constant confidence 24%, all four, constant confidence 17% |
| COCO/BBOB, 10-D, 10,000 calls | targets reached | random search 5%, SciPy DE 17% | GA 6%, DE 30%, PSO 21%, MBH 5%, all four 11%, PSO, constant confidence 19%, all four, constant confidence 10% |
| COCO/BBOB, 20-D, 20,000 calls | targets reached | random search 3%, SciPy DE 9% | GA 3%, DE 24%, PSO 11%, MBH 3%, all four 8%, PSO, constant confidence 13%, all four, constant confidence 7% |
| Earth-Mars-Jupiter, direct | launch, years, propellant | 2021-11-16, 6.02, 19.9% (GALLOP) | 2021-08-18, 6.27, 36.0% |
| Earth-Mars-Jupiter, direct, flow follows thrust | launch, years, propellant | 2021-11-16, 6.02, 19.9% (GALLOP) | 2021-09-01, 6.24, 24.0% |
| Earth-Mars-Jupiter, indirect | launch, years, propellant | 2021-11-16, 6.02, 19.9% (GALLOP) | 2021-11-02, 6.62, 40.1% |

**Propagators.** At the same tolerance the integrator of the package is as accurate as SciPy's DOP853 and needs as
many function calls. It takes about a sixtieth of the time, because the equations are compiled. Median over 27 problems:

| tolerance | package: error | largest | calls | time [ms] | DOP853: error | largest | calls | time [ms] | LSODA: error | largest | calls | time [ms] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1e-03 | 4.6e-04 | 6.9e-01 | 202 | 0.0193 | 4.4e-04 | 8.7e-01 | 206 | 1.32 | 8.0e-03 | 1.9e+08 | 149 | 0.664 |
| 1e-05 | 1.0e-05 | 7.3e-02 | 274 | 0.0247 | 1.2e-05 | 3.2e-02 | 290 | 1.86 | 9.4e-05 | 4.2e-01 | 247 | 0.959 |
| 1e-07 | 1.2e-07 | 1.1e-03 | 432 | 0.0378 | 1.1e-07 | 6.7e-04 | 434 | 2.88 | 1.4e-06 | 1.4e-03 | 379 | 1.42 |
| 1e-09 | 1.5e-09 | 8.4e-06 | 569 | 0.0595 | 1.7e-09 | 7.3e-06 | 566 | 3.82 | 7.2e-09 | 6.3e-05 | 529 | 2.02 |
| 1e-11 | 1.6e-11 | 1.4e-07 | 805 | 0.098 | 1.4e-11 | 2.3e-08 | 830 | 5.73 | 2.7e-10 | 7.4e-07 | 759 | 2.86 |
| 1e-13 | 1.3e-13 | 1.4e-09 | 1428 | 0.16 | 1.1e-13 | 7.6e-10 | 1454 | 9.83 | 3.2e-12 | 1.9e-08 | 1095 | 4.09 |

**Transfers and flybys.** The 80 transfers agree with every published digit, and so does the largest radius of Bryson
and Ho. Three differences stood out:

- Ahrens and others limit how fast the thrust may turn. Without the limit the transfer is 0.0017 faster.
  In a separate trial with the limit, the time differs from theirs by less than 0.0001.
- Quarta's Table 4 (LEO to GEO) was computed with a radius ratio of 6.4, not 6.41 as in the text.
- Van Allen gives Pioneer 10 a turn of 116 degrees. His own periapsis and speed give 125 degrees with the formula for a
  hyperbola. That is not explained. The speed after the flyby differs by 1.3%, the direction by 0.2 degrees.

**TOPS.** Largest final mass, 64 seeds:

| Problem | segments | published best | best, random start | best, refined | median, refined |
| --- | ---: | ---: | ---: | ---: | ---: |
| twobody P3 | 10 | 0.65681 | 0.67948 | - | - |
| twobody P3 | 20 | 0.68213 | 0.68752 | 0.68752 | 0.68596 (0.67319 to 0.68681) |
| twobody P3 | 40 | 0.69032 | 0.69141 | 0.69144 | 0.68935 (0.68126 to 0.69100) |
| twobody P4 | 10 | 0.61028 | 0.61057 | - | - |
| twobody P4 | 20 | 0.61343 | 0.61351 | 0.61351 | 0.60065 (0.56724 to 0.61200) |
| twobody P4 | 40 | 0.61392 | 0.60653 | 0.61394 | 0.60158 (0.59001 to 0.61394) |
| mee P8 | 10 | 0.66921 | 0.66921 | - | - |
| mee P8 | 20 | 0.69827 | 0.69820 | 0.69827 | 0.68860 (0.68426 to 0.69466) |
| mee P8 | 40 | 0.70638 | 0.70519 | 0.70563 | 0.70186 (0.69691 to 0.70366) |

P8 is the exact comparison. With 40 segments the limit set beforehand was 0.002 below the published mass. P4 missed it
from random starts, which end in local optima, and meets it when each solution is refined from half as many segments.
Refining was added after that result. P8 agrees to 5 digits with 10 and 20 segments.

**Optimizers.** Share of the 51 targets from 100 to 1e-8 that were reached, over 24 functions and 10 instances, after
1000 function calls for each dimension:

| Functions | random search | SciPy DE | GA | DE | PSO | MBH | all four | PSO, constant confidence | all four, constant confidence |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5-D, separable | 8% | 51% | 12% | 62% | 49% | 7% | 29% | 36% | 28% |
| 5-D, moderate condition | 6% | 53% | 8% | 53% | 41% | 5% | 14% | 24% | 12% |
| 5-D, high condition | 6% | 28% | 6% | 23% | 22% | 6% | 8% | 13% | 8% |
| 5-D, many minima | 14% | 25% | 14% | 25% | 29% | 16% | 19% | 21% | 18% |
| 5-D, weak structure | 16% | 37% | 15% | 35% | 31% | 15% | 20% | 27% | 19% |
| 5-D, all | 10% | 38% | 11% | 39% | 34% | 10% | 18% | 24% | 17% |
| 10-D, separable | 3% | 25% | 5% | 58% | 37% | 2% | 14% | 35% | 15% |
| 10-D, moderate condition | 1% | 16% | 2% | 32% | 15% | 1% | 7% | 14% | 4% |
| 10-D, high condition | 3% | 12% | 4% | 19% | 16% | 4% | 6% | 11% | 5% |
| 10-D, many minima | 9% | 15% | 9% | 20% | 19% | 11% | 14% | 16% | 13% |
| 10-D, weak structure | 7% | 17% | 8% | 21% | 18% | 7% | 15% | 18% | 13% |
| 10-D, all | 5% | 17% | 6% | 30% | 21% | 5% | 11% | 19% | 10% |
| 20-D, separable | 1% | 8% | 2% | 56% | 16% | 1% | 7% | 27% | 8% |
| 20-D, moderate condition | 0% | 5% | 0% | 17% | 4% | 0% | 3% | 5% | 2% |
| 20-D, high condition | 2% | 6% | 2% | 19% | 6% | 2% | 4% | 7% | 3% |
| 20-D, many minima | 7% | 11% | 8% | 16% | 12% | 8% | 11% | 12% | 11% |
| 20-D, weak structure | 4% | 14% | 5% | 13% | 14% | 5% | 13% | 13% | 12% |
| 20-D, all | 3% | 9% | 3% | 24% | 11% | 3% | 8% | 13% | 7% |

"PSO" and "all four" have the default since 2026-12-31: the confidence of PSO in its own velocity falls from 0.9 to 0.4
(`final_own_confidence=0.4`). "Constant confidence" is the default before that (`final_own_confidence=None`), with the
same seeds. Functions on which the falling one has a lower median, and a higher one. In brackets those with p < 0.05 by a
signed-rank test over the instances, not corrected for the number of functions:

| Method | better | worse |
| --- | ---: | ---: |
| 5-D, PSO | 22 (14) | 1 (0) |
| 5-D, all four | 15 (0) | 7 (0) |
| 10-D, PSO | 15 (9) | 8 (2) |
| 10-D, all four | 21 (12) | 3 (0) |
| 20-D, PSO | 7 (2) | 17 (8) |
| 20-D, all four | 23 (14) | 1 (0) |

So it helps PSO with 5 and 10 variables and hurts it with 20, where it loses most on separable functions. All four
together gain a little in every dimension.

DE is the strongest island. In 10 and 20 dimensions it beats SciPy's at its default settings and this budget. GA and
MBH do hardly better than random search on these functions. It is not the adapter: in a separate trial with 5
dimensions GA went from 11% to 22% with its own option `mating_method="blending"`, and MBH from 10% to 20% with steps
in proportion to the range of a variable instead of its value, and without halving the step after each success.
Functions are not missions, so this does not say that those settings are better for trajectories. The next part does.

**Settings of GA and MBH on missions.** Commit c4b51c6, 30 seeds for each mission, compared seed by seed. The table has
the median ratio of the final cost to that of the present setting, so below 1 is better. In bold: p < 0.05 by a
signed-rank test, corrected for all 54 comparisons of its budget (Holm). EVMVEJ_IN has the island settings of demo_short.
PSO still had its constant confidence.

| Mission | GA alone, blending: equal evaluations | equal time | all four, blending: equal evaluations | equal time |
| --- | ---: | ---: | ---: | ---: |
| custom | **0.55** | **0.52** | 0.94 | 0.82 |
| demo_short | **0.20** | **0.20** | 0.75 | 0.85 |
| MGALT_STOpS_T2_DIR_SHORT | **0.18** | **0.09** | 1.04 | 0.67 |
| EVMVEJ_IN | **0.94** | **0.92** | 1.00 | 1.00 |
| LT_STOpS_IN_SHORT | 0.32 | **0.25** | 0.99 | 0.99 |
| LT_STOpS_DIR_SHORT | **3.70** | 2.96 | 0.84 | 1.00 |

Blending helps GA alone on five missions and hurts it on LT_STOpS_DIR_SHORT. With all four islands no single mission
shows a difference. Over all missions together it was better in 117 of 180 pairs at equal time (p = 0.002) and in 109
at equal evaluations (p = 0.19). That test was added after the results were seen.

MBH only searches around members whose arcs meet within its tolerance. On the four missions whose arcs meet half-way
that never happened in 30 seeds, so its steps changed nothing. It did not happen in six long runs of Test Case 2 either
(three seeds each, direct and indirect), not even in one that ended with a cost of 0.005. The tolerance shrinks from
7.5e-4 to 1.3e-5 in four rounds. In the four runs looked at closely, the best member was 2 to 4,000 times further off,
even on its better leg. The two missions with forward shooting, where passing near the target is enough, do start basins:

| Mission | Steps | MBH alone: equal evaluations | equal time | all four: equal evaluations | equal time |
| --- | --- | ---: | ---: | ---: | ---: |
| LT_STOpS_IN_SHORT | by value, not halved | 0.96 | 0.78 | 0.99 | 0.99 |
| LT_STOpS_IN_SHORT | by range | 0.76 | 0.66 | **0.99** | 0.99 |
| LT_STOpS_IN_SHORT | by range, not halved | 0.88 | 0.77 | **0.99** | **0.98** |
| LT_STOpS_DIR_SHORT | by value, not halved | **6.18** | **4.60** | 1.84 | 3.00 |
| LT_STOpS_DIR_SHORT | by range | 0.84 | 2.13 | 0.99 | 1.66 |
| LT_STOpS_DIR_SHORT | by range, not halved | **6.17** | **5.62** | 2.03 | 1.59 |

So halving the step should stay, unlike on the functions of COCO, and steps by range are no clear gain.

**LM in place of MBH.** Commit 071d112, every mission with its own settings, 30 seeds for the short missions and 8 for
the last three. "Old" are the islands DE, GA, PSO and MBH, "new" are DE, GA, PSO and LM, and "blend" is new with the
mating method 'blending' in GA. A run is closed if its arcs meet within the tolerances (`Problem.is_closed`). Medians,
one run at a time with 4 threads:

| Mission | closed: old | new | blend | cost: old | new | evaluations: old | new | time [s]: old | new |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| custom | 0 | 30 | 30 | 3,100 | 5e-11 | 25,575 | 32,724 | 2.5 | 3.0 |
| demo_short | 0 | 28 | 29 | 27,000 | 2e-08 | 25,575 | 40,266 | 2.9 | 3.8 |
| MGALT_STOpS_T2_DIR_SHORT | 0 | 30 | 30 | 660 | 6e-10 | 23,475 | 82,437 | 2.6 | 4.5 |
| LT_STOpS_IN_SHORT | 25 | 30 | 30 | 1.21 | 1.21 | 70,560 | 33,523 | 7.3 | 2.5 |
| LT_STOpS_DIR_SHORT | 29 | 30 | 30 | 0.09 | 6e-07 | 77,108 | 56,536 | 7.9 | 3.3 |
| LT_STOpS_DIR_SOLAR | 29 | 30 | 30 | 0.12 | 3e-07 | 78,110 | 56,484 | 8.1 | 3.4 |
| MGALT_STOpS_T2_IN_LONG | 2 | 8 | 8 | 3,800 | 1e-14 | 1,149,750 | 1,379,815 | 128 | 132 |
| MGALT_STOpS_T2_DIR_LONG | 8 | 8 | 8 | 0.002 | 9e-11 | 598,588 | 1,148,204 | 58 | 61 |
| EVMVEJ_IN | 0 | 0 | 0 | 9.8e6 | 9.8e6 | 1,149,750 | 1,353,928 | 145 | 163 |

No seed closed with the old islands only. The gain in closed seeds has p < 0.001 on the first three missions and
p = 0.03 on MGALT_STOpS_T2_IN_LONG (exact McNemar test). On LT_STOpS_IN_SHORT it is five seeds, with p = 0.06. Blending
adds nothing that can be measured once LM is there. The larger LM ("40_200") closes demo_short for all 30 seeds, in 13 s.

An earlier version of this table had 0 closed seeds for LT_STOpS_IN_SHORT. It counted costs of at most 1, but the cost of
the three LT missions also has a part for the difference from the wanted flight time, which says nothing about the arcs.

- **EVMVEJ_IN does not close with any islands here.** 95% of its cost is the last leg, which stops at its limit of 820
  days with a gap of 3 AU. The next part shows what it takes to close it.
- **Propellant.** The cost does not see it. On LT_STOpS_DIR_SHORT and LT_STOpS_DIR_SOLAR the closed trajectories of the
  new islands burn more, by 3.5 and 7.6 percentage points in the median over the seeds (p = 0.003 and 0.014 by a
  signed-rank test, added after the results were seen). The goal 'propellant' of a mission is made for that.

**Flight times.** Commit d9d6a2d, the settings of the missions, seeds that no trial run had used. The cost of the gaps
leaves out the part for the wanted flight time, and a run is closed if it is at most 1. Medians with quartiles, the last
three columns over the closed runs only:

| Mission | flight times allowed [days] | closed | cost of the gaps | flight times if closed | years | propellant |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LT_STOpS_IN_SHORT, own limits | 500 to 700 | 30 of 30 | 0.96 (0.96 to 0.96) | 700 | 1.92 (1.92 to 1.92) | 11.6% (11.6% to 11.6%) |
| LT_STOpS_IN_SHORT | 500 to 750 | 30 of 30 | 0.0077 (0.0077 to 0.0077) | 724 | 1.98 (1.98 to 1.98) | 12.0% (12.0% to 12.0%) |
| EVMVEJ_IN | 540 to 680, 500 to 620, 480 to 580, 360 to 450, 900 to 990 | 8 of 10 | 7.4e-08 (4.2e-09 to 0.00011) | 677, 539, 545, 425, 980 | 8.67 (8.65 to 8.68) | 52.6% (52.4% to 52.6%) |
| EVMVEJ_IN, both sides | 540 to 680, 500 to 620, 480 to 580, 360 to 450, 900 to 990 | 8 of 10 | 1.6e-08 (1.1e-09 to 1.9e-07) | 657, 543, 554, 433, 976 | 8.65 (8.61 to 8.66) | 52.4% (52.2% to 52.5%) |
| EVMVEJ_IN, launch 360 days earlier | 450 to 620, 500 to 660, 450 to 650, 300 to 550, 800 to 1200 | 5 of 10 | 0.57 (6.1e-08 to 1.1e+02) | 619, 547, 627, 505, 977 | 8.83 (8.82 to 9.39) | 53.5% (53.5% to 56.9%) |
| EVMVEJ_IN, launch 360 days earlier, both sides | 450 to 620, 500 to 660, 450 to 650, 300 to 550, 800 to 1200 | 5 of 10 | 41 (2.3e-07 to 1.3e+02) | 620, 614, 526, 415, 976 | 9.05 (8.62 to 9.20) | 54.9% (52.2% to 55.8%) |
| EVMVEJ_IN, shortest | 550 to 665, 450 to 561, 440 to 543, 330 to 438, 870 to 983 | 10 of 10 | 3e-08 (6.5e-10 to 1.4e-06) | 656, 549, 537, 428, 980 | 8.61 (8.61 to 8.62) | 52.2% (52.2% to 52.3%) |
| EVMVEJ_IN, own limits, 6,500 kg | 100 to 200, 78 to 178, 280 to 380, 43 to 108, 720 to 820 | 10 of 10 | 1.3e-09 (5.2e-10 to 1.7e-09) | 190, 150, 315, 99, 775 | 4.18 (4.11 to 4.23) | 77.9% (76.5% to 78.9%) |
| EVMVEJ_IN, own limits, 6,900 kg | 100 to 200, 78 to 178, 280 to 380, 43 to 108, 720 to 820 | 5 of 10 | 0.94 (0.55 to 1.4) | 199, 178, 280, 107, 807 | 4.28 (4.27 to 4.33) | 75.1% (74.9% to 76.0%) |
| EVMVEJ_IN, own limits, 7,000 kg | 100 to 200, 78 to 178, 280 to 380, 43 to 108, 720 to 820 | 0 of 10 | 15 (13 to 16) |  | - | - |

- **LT_STOpS_IN_SHORT** closes with its own limit of 700 days, but just so. It always uses all of them. With 50 days more
  it takes 724, and the gaps are less than a hundredth as costly.
- **EVMVEJ_IN with its 20,000 kg** needs about twice the flight time. Its own limits allow 1,686 days at most. The
  shortest closed flight found with its own flyby setting takes 3,114 days (650, 546, 528, 423 and 968), and 3,090 if the
  planets may be passed on either side. Every leg needs more than its limit, 1,404 to 1,458 days in total. Eight searches
  that shortened closed flights step by step ended there. All of them started from similar flights, so this is no proof
  that a different one cannot be shorter. Launching 360 days earlier did not help.
- **EVMVEJ_IN with its own flight times** closes up to about 6,900 kg at launch: all seeds with 6,500 kg, half with
  6,900, none with 7,000. The engine stays the same. With 6,900 kg the first two legs use all of their 200 and 178 days.
  The flights burn about three quarters of the mass.

**Clusters for the pruning.** A list of all pairs of neighbours takes 7 to 23 GB with the long presets and five legs.
`find_clusters` of the package finds the same clusters with less than 20 MB there, in 0.04 to 0.8 s.

**Earth, Mars, Jupiter.** Test Case 2 of the thesis with the long presets and 10 seeds:

| Solution | launch | Mars | Jupiter | years | propellant |
| --- | ---: | ---: | ---: | ---: | ---: |
| GALLOP | 2021-11-16 | 2024-03-20 | 2027-11-26 | 6.02 | 19.9% |
| STOUR-LTGA | 2021-11-06 | 2023-11-28 | 2027-11-15 | 6.02 | 27.9% |
| MATLAB direct | 2021-10-16 | 2023-12-30 | 2027-10-26 | 6.03 | 34.2% |
| MATLAB indirect | 2021-09-19 | 2023-10-15 | 2027-11-30 | 6.11 | 37.0% |
| Python direct | 2021-08-01 | 2023-11-04 | 2027-08-31 | 6.08 | 36.9% |
| Python indirect | 2021-09-01 | 2023-08-10 | 2028-05-23 | 6.72 | 40.8% |
| **direct**, 10 seeds | 2021-08-18 (2021-08-04 to 2021-08-27) | 2024-01-29 (2024-01-23 to 2024-02-04) | 2027-11-18 (2027-11-11 to 2027-11-28) | 6.27 (6.25 to 6.30) | 36.0% (34.8% to 36.8%) |
| **direct, flow follows thrust**, 10 seeds | 2021-09-01 (2021-08-28 to 2021-09-08) | 2024-02-12 (2024-02-07 to 2024-02-16) | 2027-11-28 (2027-11-24 to 2027-12-10) | 6.24 (6.18 to 6.26) | 24.0% (23.7% to 24.7%) |
| **indirect**, 10 seeds | 2021-11-02 (2021-08-01 to 2021-11-24) | 2023-10-14 (2023-10-05 to 2023-10-15) | 2028-06-22 (2028-02-28 to 2028-07-26) | 6.62 (6.28 to 7.04) | 40.1% (38.0% to 42.6%) |

| Variant | cost | below 10,000 | radius [AU] | angle [deg] | velocity [km/s] | time [s] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| direct | 0 (0 to 2) | 10 of 10 | 0.0002 (0.0001 to 0.0007) | 0.01 (0.00 to 0.01) | 0.006 (0.003 to 0.036) | 126 (96 to 129) |
| direct, flow follows thrust | 0 (0 to 1) | 10 of 10 | 0.0001 (0.0000 to 0.0003) | 0.00 (0.00 to 0.01) | 0.007 (0.003 to 0.016) | 100 (97 to 123) |
| indirect | 15,038 (193 to 29,130) | 5 of 10 | 0.0135 (0.0005 to 0.0499) | 0.10 (0.03 to 0.22) | 2.730 (0.173 to 4.480) | 391 (349 to 476) |

The direct solver closes the arcs for every seed, and its median flight times are 4% longer than GALLOP's. Two things
differ:

- **Launch.** It leaves two to three months earlier, near the start of the window on August 1. The cost only says how
  well the arcs meet, so all flights that close are equally good to it. GALLOP's low propellant does not count.
- **Propellant.** In the mission of the package the engine burns the full flow at any thrust above zero, which gives
  36% instead of 20%. With a flow that follows the thrust it is 24%. The missing goal probably explains the rest.

The indirect solver closes the arcs for some seeds only: three have a cost of 1 or less, with 6.25 to 6.28 years and
38% propellant, and five end above 26,000 with arcs that do not meet. Its medians mix both groups.

## Which collections of ESA fit a planar low-thrust code

**TOPS** (28 problems, [arXiv 2605.11043](https://arxiv.org/abs/2605.11043)) has fixed end points, mostly a fixed
time, and asks for the largest final mass. By its definitions
([zero-order-hold](https://gitlab.com/EuropeanSpaceAgency/zero-order-hold), commit 53a96974):

- `twobody` P3 and P4 are planar, and so is `mee` P8, an orbit around the Earth that turns its line of apsides. They
  are used here. In P8 the thrust also keeps its angle from the local horizontal during a segment, so the results
  can be compared to the last digit. In `twobody` it keeps its direction in space, which this package does not offer.
- All others of `twobody` and `mee` leave the plane.
- `ss` has planar problems, but the thrust of a solar sail follows another law than that of an engine.
- `cr3bp` has the gravity of two bodies at the same time, which the equations of this package do not have.

None of them has a flyby, a launch window or an ephemeris. They compare the propagator and the segments, not the
islands, whose cost does not know about mass.

**GTOP** ([ESA](https://www.esa.int/gsp/ACT/projects/gtop/)) and **GTOPX**
([arXiv 2010.07517](https://arxiv.org/abs/2010.07517)) cannot be compared. Cassini, Messenger, Rosetta, Sagas and GTOC1
have chemical engines: velocity changes at planets, or once per leg, in space. The objective is mostly their sum. A
code with continuous thrust solves another problem. They could test the islands as plain functions, like BBOB does.
