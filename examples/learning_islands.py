"""The islands with neural networks: Earth to Mars to Jupiter, once with each of them and once with LM alone.

All three follow the derivatives of the gaps between the arcs, and differ in where their searches start. LM takes
random members and also hops from where it got stuck. SURROGATE takes those that a model expects to close, and
GENERATIVE those that a generative model makes up. The table shows how many trajectories each of them closes, among the
100 best that an island returns. Takes 40 seconds on a Raspberry Pi 5.
"""

from dataclasses import replace

from mgalt_stops.missions import get_mission
from mgalt_stops.optimizer import optimize
from mgalt_stops.options import GenerativeOptions, IslandOptions, LMOptions, SurrogateOptions

MISSION = replace(
    get_mission("demo_short"),
    lm=LMOptions(searches=20, steps=300),
    surrogate=SurrogateOptions(searches=20, steps=300),
    generative=GenerativeOptions(searches=20, steps=300),
)

if __name__ == "__main__":
    print(f"{'island':12}{'best cost':>12}{'closed':>8}{'evaluations':>13}{'seconds':>9}")
    for island in ("LM", "SURROGATE", "GENERATIVE"):
        result = optimize(replace(MISSION, islands=IslandOptions(migrations=0, algorithms=[island])), seed=1)
        closed = sum(result.islands[0][0].costs < 1)
        print(f"{island:12}{result.best.cost:12.3g}{closed:8}{result.evaluations:13}{result.seconds:9.1f}")
    # To let the islands work together instead: IslandOptions(2, ["DE", "GA", "PSO", "LM", "GENERATIVE"])
