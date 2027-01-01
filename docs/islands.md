# The islands

An island is a search algorithm. All of them work on the same *members*: lists of numbers that describe a complete
flight, with the dates, the steering of every leg and the flybys, see [the model](model.md#the-variables). An island
starts with random members, changes them step by step, and keeps what lowers the cost.

In the **island model** several islands take turns. One round runs every island once. Between two rounds comes a
*migration*: each island offers its 15 best members, and each takes in the 15 best of all offers. So one algorithm can
go on where another one got stuck. This is section 3.5 of the thesis by Caldwell, and it has been part of STOpS since
Fitzgerald's first version.

```python
from mgalt_stops.options import IslandOptions
from mgalt_stops.presets import ISLANDS

IslandOptions(migrations=2, algorithms=["DE", "GA", "PSO", "LM"])  # 3 rounds, in this order: the default missions
ISLANDS["2M-all"]  # the set of the thesis, with MBH: DE, GA, PSO, MBH
```

The mission needs the options of each algorithm in the list: `de=...`, `ga=...` and so on. `mgalt_stops.presets` has
tested ones. `"75_30"` is a small search, `"450_180"` a large one: the numbers are members and generations. For LM,
SURROGATE and GENERATIVE they are searches and steps.

## Which ones to use

- **Start with `["DE", "GA", "PSO", "LM"]`**, the set of the included missions.
- **Add GENERATIVE** if you want many different closed trajectories and can spend a few seconds more.
- **LM or GENERATIVE alone** is worth a try if every second counts. Both closed sooner than any mixed set here.
- **MBH in place of LM** only to repeat the thesis, or for single legs.

## DE, differential evolution

Every member gets a trial: another member, moved by the scaled difference of two more. While the members are far apart
the steps are large, and they shrink as the members gather. *Use it* in every mixed set. Cluster Pruning also needs it,
because it looks at where the members of DE have gathered. *Do not expect* it to close a flight with flybys by itself in
a short run. It was the strongest of the four classic islands on the 24 test functions of COCO/BBOB. It reached 39, 30
and 24 percent of the targets with 5, 10 and 20 variables, and the DE of SciPy 38, 17 and 9 percent. Thesis section 3.2,
after Price, Storn and Lampinen.

## GA, genetic algorithm

Good members have children, which mix the variables of two parents, and a few children are replaced by random members.
*Use it* as part of the original set. *Not alone*: on the test functions it did hardly better than random search (11, 6
and 3 percent against 10, 5 and 3). With `mating_method="blending"` it does much better alone on five of six missions and
worse on `LT_STOpS_DIR_SHORT`. In a set with LM that makes no difference that could be measured. Thesis section 3.1,
after Goldberg and Haupt.

## PSO, particle swarm

The members fly through the search space like bees. Each is pulled to the best place it has found itself and to the best
one that a few others have told it about. They explore at first and settle later, because the share of its velocity that
a bee keeps falls from 0.9 to 0.4. *Use it* in a mixed set. It did best with few variables: 34, 21 and 11 percent of the
targets. *With many variables*, as in the direct solvers, a constant share may be better:
`PSOOptions(..., final_own_confidence=None)`. With 20 variables it reached 13 percent. Thesis section 3.3, after Clerc.

## MBH, monotonic basin hopping

A global search looks for members whose arcs nearly meet, and a local search then explores the surroundings of each by
small random changes. *Use it* with the single-leg solvers, or to repeat the thesis. *Not with flybys*: there, no random
member was close enough in 30 seeds, so the local search never began, and the island was only a random search. Thesis
section 3.4, brought to STOpS by Malloy, after Englander, Conway and Williams.

## LM, Levenberg-Marquardt

The other islands only see the cost, one number. This one sees every gap with its sign, measures how each changes with
each variable, and steps to where they all vanish. Where a descent gets stuck, it hops away by a small random change, as
MBH does. *Use it* always. It takes the place of MBH in the included missions, for this reason:

| Mission | Closed with MBH | Closed with LM | Time with MBH | with LM |
| --- | ---: | ---: | ---: | ---: |
| `custom` | 0 of 30 | 30 of 30 | 2.5 s | 3.0 s |
| `demo_short` | 0 of 30 | 28 of 30 | 2.9 s | 3.8 s |
| `MGALT_STOpS_T2_DIR_SHORT` | 0 of 30 | 30 of 30 | 2.6 s | 4.5 s |
| `LT_STOpS_DIR_SHORT` | 29 of 30 | 30 of 30 | 7.9 s | 3.3 s |
| `LT_STOpS_DIR_SOLAR` | 29 of 30 | 30 of 30 | 8.1 s | 3.4 s |
| `MGALT_STOpS_T2_IN_LONG` | 2 of 8 | 8 of 8 | 128 s | 132 s |
| `MGALT_STOpS_T2_DIR_LONG` | 8 of 8 | 8 of 8 | 58 s | 61 s |

(Together with DE, GA and PSO. Medians on a laptop with an Intel i7-11800H, 4 threads, from
[the benchmarks](../benchmarks/standard/README.md).) *What it does not do*: it closes a flight, and then stops. Nothing in
it asks for little propellant. On the two `LT_STOpS_DIR` missions its flights burned 3.5 and 7.6 percentage points more
than those with MBH. Use `goal="propellant"` if that matters. The steps follow Madsen, Nielsen and Tingleff (2004).

## SURROGATE

Whether a descent of LM closes the gaps depends on where it begins. This island learns from every finished descent of the
run where good starts are. It draws 300 random members, lets a small model predict where each would end, and starts from
the best. Every cost that it reports still comes from the solver. *Use it* in runs of 100,000 evaluations or more, where you
want more different flights than LM finds. *Not in short runs*: it has nothing to learn from before 40 descents have ended,
and in runs of a few seconds it was worse than LM on two of four missions. A linear model, `hidden=()`, was about as good
as the network.

## GENERATIVE

A small neural network proposes complete flights, and LM closes them. The network comes with the package (145 KB) and was
trained on closed legs of random missions ([tools/train_generator.py](../tools/train_generator.py)). The planet sequences of the included flyby missions were left out of the
training, so the numbers below are for missions it had not seen. A second model learns during the run. *Use it* when you
want many different flights to choose from. *Not as the fifth island of a very small budget*, because it takes evaluations
from the others. On `MGALT_STOpS_T2_DIR_SHORT` with 25,000 evaluations in all, the median run with GENERATIVE did not
close, and the one without did. And it does not help where the engine is too weak: like all others it found nothing for
`EVMVEJ_IN`.

## Measurements

Different closed trajectories found in one run on a Raspberry Pi 5, median of 20 seeds. Trajectories that are nearly the
same count once.
The mission with five legs is `EVMVEJ_IN` with 6,000 kg.

| At equal time | Time | DE, GA, PSO, MBH | with LM for MBH | and GENERATIVE | LM alone | SURROGATE alone | GENERATIVE alone |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `demo_short` | 3.8 s | 0 | 3 | 17 | 11.5 | 19 | 48.5 |
| `MGALT_STOpS_T2_DIR_SHORT` | 3.3 s | 0 | 6 | 16 | 9 | 7 | 36 |
| five legs, 6,000 kg | 5.3 s | 0 | 1 | 2 | 4.5 | 2 | 11.5 |

| With 100,000 evaluations | LM alone | SURROGATE alone | GENERATIVE alone |
| --- | ---: | ---: | ---: |
| `demo_short` | 21 | 71 | 105 |
| `MGALT_STOpS_T2_DIR_SHORT` | 13.5 | 17.5 | 62 |
| five legs, 6,000 kg | 11.5 | 43 | 86 |

More trajectories do not mean less propellant: the lightest flight of each run burned about the same with all three.

`benchmarks/islands.py` made these numbers:

```bash
python benchmarks/islands.py run results.jsonl --missions demo_short --sets lm generative --seeds 1000 1004 --budget evaluations
python benchmarks/islands.py report results.jsonl --reference lm
```

[examples/learning_islands.py](../examples/learning_islands.py) is a smaller comparison that takes half a minute.
