"""Options of a mission. Each class checks its values when it is created.

``GA``, ``DE``, ``PSO``, ``MBH``, ``THRUST`` and ``ISLANDS`` in ``presets`` hold tested settings.
Appendix A of the thesis describes the methods in detail.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field


def check_choice(option, value, ported, unported=()):
    """Accept a ported method. Known methods without a Python version get their own error."""
    if value in unported:
        choices = " or ".join(map(repr, ported))
        raise NotImplementedError(f"{option} {value!r} is not ported to Python yet; use {choices}")
    if value not in ported:
        raise ValueError(f"{option} must be one of {', '.join(map(repr, (*ported, *unported)))}, not {value!r}")


@dataclass
class ThrustOptions:
    """Spacecraft and engines."""

    mass: float  # at launch [kg]
    thrust: float | tuple[float, float]  # all engines [N]; lowest and highest if the method is 'variable'
    mass_flow: float  # [kg/s]
    isp: float  # specific impulse [s], only reported
    method: str = "constant"  # with the direct solver: on or off in each segment, or 'variable'
    mass_flow_method: str = "constant"
    segments: int = 30  # per leg, direct solvers only
    engines: int = 1  # how many share the thrust
    duty_cycle_method: str = "calculated"  # from the segments that thrust, or 'constant'
    duty_cycle: float = 1  # share of the time the engines are on, for 'constant'
    launch_dv_radial: float = 0  # added by the launch vehicle [km/s]
    launch_dv_tangential: float = 0  # added by the launch vehicle [km/s]
    force_revolutions: bool = False  # not supported, see validate()
    revolutions: int = 0  # around the Sun, if they are forced

    def __post_init__(self):
        self.validate()

    def validate(self):
        check_choice("thrust method", self.method, ("constant", "variable"), ("equation",))
        check_choice("mass flow method", self.mass_flow_method, ("constant",), ("equation",))
        check_choice("duty cycle method", self.duty_cycle_method, ("calculated", "constant"))
        if (self.method == "variable") != isinstance(self.thrust, Sequence):
            raise ValueError("thrust must be a lowest and highest value for variable thrust, and one number otherwise")
        if self.force_revolutions:
            raise NotImplementedError("forced revolutions around the Sun are not supported")

    def validate_for_flybys(self):
        """The velocity change before a flyby depends on these."""
        if not self.duty_cycle:
            raise ValueError("the duty cycle of the engines must be given")
        if not self.engines:
            raise ValueError("the number of engines must be given")


@dataclass
class CostOptions:
    """Errors at the match point, each divided by its tolerance, squared and weighted."""

    radius_tolerance: float = 0.001  # [DU]
    angle_tolerance: float = 0.05  # [deg]
    radial_velocity_tolerance: float = 0.001  # [DU/TU]
    tangential_velocity_tolerance: float = 0.001  # [DU/TU]
    radius_weight: float = 1
    angle_weight: float = 1  # 0 lets the trajectory end anywhere on the planet's orbit
    radial_velocity_weight: float = 1
    tangential_velocity_weight: float = 1
    time_weight: float = 0  # of the difference from the wanted time of flight
    time_tolerance: float = 3.5  # [TU]
    control_step: float = 0.005  # step for shrinking flyby controls to the unit circle


@dataclass
class GAOptions:
    """Genetic algorithm."""

    population: int
    generations: int
    tournament_size: int  # members in each tournament, at least 2
    crossover_probability: float = 0.8
    mutation_probability: float = 0.01  # of a child getting all new variables
    cross_points: int = 30  # cuts in the binary string of a member, for 'random_crossover'
    elite: int = 1  # best members that always survive
    generation_method: str = "tournament"
    mating_method: str = "random_crossover"  # or 'uniform_crossover'
    # Settings of methods that are not ported yet
    keep: int = 50  # members kept by 'natural_selection' and 'weighted_random'
    threshold: float = 1000  # highest cost for 'thresholding'
    weight: str = "cost"  # 'cost' or 'rank', for 'weighted_random'
    out_of_bounds: float = 0.1  # for 'blending'

    def __post_init__(self):
        self.validate()

    def validate(self):
        check_choice(
            "GA generation method",
            self.generation_method,
            ("tournament",),
            ("total_random_replacement", "natural_selection", "thresholding", "weighted_random"),
        )
        if self.elite >= self.population:
            raise ValueError("the elite of GA must be smaller than its population")
        check_choice("GA mating method", self.mating_method, ("random_crossover", "uniform_crossover"), ("blending",))


@dataclass
class DEOptions:
    """Differential evolution."""

    population: int
    generations: int
    tournament_size: int  # opponents of each member, at least 2
    crossover_probability: float = 0.8
    scale: tuple[float, float] = (0.5, 0.9)  # range of the factor on the difference of two members
    base_method: str = "random_best_blend"
    scale_method: str = "jitter"  # a new factor for each variable
    survival_method: str = "tournament"
    weight: str = "cost"  # 'cost' or 'rank', for 'weighted_random' (not ported yet)

    def __post_init__(self):
        self.validate()

    def validate(self):
        if self.population < 4:
            raise ValueError("DE needs a population of at least 4: it combines four different members")
        check_choice("DE base method", self.base_method, ("random_best_blend",), ("random", "best_so_far"))
        check_choice("DE scale method", self.scale_method, ("jitter",), ("constant", "dither"))
        check_choice(
            "DE survival method", self.survival_method, ("tournament",), ("natural_selection", "weighted_random")
        )


@dataclass
class PSOOptions:
    """Particle swarm. Its members are called bees."""

    population: int
    steps: int
    informants: int  # bees that share their position with each bee
    max_velocity: float = 0.7  # share of the range of each variable
    own_confidence: float = 0.9  # share of its velocity a bee keeps, 0 to 1
    others_confidence: float = 0.7  # pull towards the best known positions, 0 to 1

    def __post_init__(self):
        self.validate()

    def validate(self):
        if self.population < 2 or self.informants < 1:
            raise ValueError("PSO needs at least 2 bees and 1 informant")


@dataclass
class MBHOptions:
    """Monotonic basin hopping: a global search, a local search around each feasible
    member, then the same again around the best of them."""

    global_members: int
    global_tries: int  # tries without improvement before a basin is left
    local_members: int  # around each cluster of the second search
    local_tries: int
    # For each migration, a factor on the tolerance. With forward shooting, how much larger the sphere of
    # influence is that the trajectory must pass through: 0.5 for 1.5 times its radius
    feasibility_percent: Sequence[float]
    perturbation_percent: Sequence[float]  # largest change of a variable as a share of it, for each migration
    max_clusters: int = 5
    feasibility_tolerance: float = 1e-5  # largest gap at the match point [DU, DU/TU], not for forward shooting
    all_legs_feasible: bool = False  # otherwise one feasible leg is enough


@dataclass
class IslandOptions:
    """Which algorithms run, in which order, and how they share solutions."""

    migrations: int  # rounds after the first one
    algorithms: list[str] = field(default_factory=lambda: ["DE", "GA", "PSO", "MBH"])
    share: Sequence[int] | int = 15  # solutions each island offers
    receive: Sequence[int] | int = 15  # solutions each island takes in
    connections: Sequence[Sequence[int]] | None = None  # [giver][receiver], default: all connected
    selection_method: str = "natural_selection"  # offers the best solutions
    replacement_method: str = "best_n"  # takes the best of all offers

    def __post_init__(self):
        count = len(self.algorithms)
        self.algorithms = list(self.algorithms)
        if isinstance(self.share, int):
            self.share = (self.share,) * count
        if isinstance(self.receive, int):
            self.receive = (self.receive,) * count
        if self.connections is None:
            self.connections = ((1,) * count,) * count
        self.validate()

    def validate(self):
        for name in self.algorithms:
            check_choice("algorithm", name, ("GA", "DE", "PSO", "MBH"))
        count = len(self.algorithms)
        sizes = [len(self.share), len(self.receive), len(self.connections), *map(len, self.connections)]
        if any(size != count for size in sizes):
            raise ValueError(f"share, receive and connections must have a value for each of the {count} islands")
        check_choice(
            "selection method",
            self.selection_method,
            ("natural_selection",),
            ("random", "threshold", "rank_weighted", "cost_weighted"),
        )
        check_choice(
            "replacement method",
            self.replacement_method,
            ("best_n",),
            ("all", "random_n", "threshold_cost", "threshold_percent"),
        )
