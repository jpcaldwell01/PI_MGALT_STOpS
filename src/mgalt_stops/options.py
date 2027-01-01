"""Options of a mission. Each class checks its values when it is created.

``presets`` has tested settings for the spacecraft, the cost, the islands and every algorithm. Appendix A of the thesis
describes the options of GA, DE, PSO and MBH (Tables A.1 to A.4). The other islands are newer than the thesis.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field

from mgalt_stops.solvers.engine import STANDARD_GRAVITY


def check_choice(option, value, choices):
    """Raise ValueError if the ``value`` of an option is not one of its ``choices``."""
    if value not in choices:
        raise ValueError(f"{option} must be one of {', '.join(map(repr, choices))}, not {value!r}")


def _check_count(option, value, method):
    if not isinstance(value, int) or value < 0:
        raise ValueError(f"{option} must be a number of solutions for the method {method!r}, not {value!r}")


def _check_positive(options, name):
    value = getattr(options, name)
    if not isinstance(value, int) or value < 1:
        raise ValueError(f"{name} of {options.island} must be a whole number of at least 1, not {value!r}")


def _check_hidden(options):
    if any(size < 1 for size in options.hidden):
        raise ValueError(f"every hidden layer of {options.island} needs at least 1 value")


@dataclass
class ThrustOptions:
    """Spacecraft and engines."""

    mass: float  # at launch [kg]
    thrust: float | tuple[float, float] | None  # all engines [N]; lowest and highest if the method is 'variable'
    mass_flow: float | None  # [kg/s]
    isp: float  # specific impulse [s], only used by equations
    # 'constant', 'variable' or 'equation'. The last one is an electric engine with solar cells: its thrust
    # follows from ``power`` and changes with the distance from the Sun. Except for 'variable', the direct
    # solvers switch the engine on or off in each segment.
    method: str = "constant"
    mass_flow_method: str = "constant"  # or 'equation': follows from the thrust and ``isp``
    power: float = 49717.5705  # for the thrust 'equation': of the engine at 1 AU from the Sun [W]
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
        """Raise ValueError for values that do not fit together, and NotImplementedError for forced revolutions."""
        check_choice("thrust method", self.method, ("constant", "variable", "equation"))
        check_choice("mass flow method", self.mass_flow_method, ("constant", "equation"))
        check_choice("duty cycle method", self.duty_cycle_method, ("calculated", "constant"))
        for name, value, method in (
            ("thrust", self.thrust, self.method),
            ("mass_flow", self.mass_flow, self.mass_flow_method),
        ):
            if (method == "equation") != (value is None):
                raise ValueError(f"{name} must be None if its method is 'equation', and be given otherwise")
        if "equation" in (self.method, self.mass_flow_method) and not (self.isp > 0 and self.power > 0):
            raise ValueError("the equations for thrust and mass flow need a positive isp and power")
        if self.mass_flow_method == "equation" and not self.full_thrust > 0:
            raise ValueError("the equation for the mass flow needs an engine with thrust")
        if (self.method == "variable") != isinstance(self.thrust, Sequence):
            raise ValueError("thrust must be a lowest and highest value for variable thrust, and one number otherwise")
        if self.force_revolutions:
            raise NotImplementedError("forced revolutions around the Sun are not supported")

    @property
    def full_thrust(self) -> float:
        """Largest thrust [N]. With solar power, that at 1 AU from the Sun."""
        if self.method == "equation":  # SolarSail_thrust.m: the jet has all of the power, P = T * isp * g / 2
            return 2 * self.power / (STANDARD_GRAVITY * self.isp)
        return max(self.thrust) if self.method == "variable" else self.thrust

    @property
    def full_mass_flow(self) -> float:
        """Mass flow at the largest thrust [kg/s]."""
        if self.mass_flow_method == "equation":  # SolarSail_mdot.m
            return self.full_thrust / (STANDARD_GRAVITY * self.isp)
        return self.mass_flow

    def validate_for_flybys(self):
        """The velocity change before a flyby depends on these."""
        if not self.duty_cycle:
            raise ValueError("the duty cycle of the engines must be given")
        if not self.engines:
            raise ValueError("the number of engines must be given")


@dataclass
class CostOptions:
    """How much each error of a trajectory counts.

    The cost of a leg is the sum of weight * (error / tolerance)^2 over the gaps between its two arcs at the match
    point, and over the difference from the wanted flight time: Eqs. 2.14 to 2.19 of the thesis. An error as large as
    its tolerance costs 1. The defaults are for the solvers with flybys, and ``presets.COST`` has those for a single
    leg.
    """

    radius_tolerance: float = 0.001  # [DU]
    angle_tolerance: float = 0.05  # [deg]
    radial_velocity_tolerance: float = 0.001  # [DU/TU]
    tangential_velocity_tolerance: float = 0.001  # [DU/TU]
    radius_weight: float = 1
    angle_weight: float = 1  # 0 lets a trajectory with forward shooting end anywhere on the planet's orbit
    radial_velocity_weight: float = 1
    tangential_velocity_weight: float = 1
    time_weight: float = 0  # of the difference from the wanted time of flight
    time_tolerance: float = 3.5  # [TU]
    control_step: float = 0.005  # step for shrinking flyby controls to the unit circle


@dataclass
class GAOptions:
    """Genetic algorithm, see section 3.1 and Table A.2 of the thesis."""

    population: int
    generations: int
    tournament_size: int  # members in each tournament, at least 2
    crossover_probability: float = 0.8
    mutation_probability: float = 0.01  # of a child getting all new variables
    cross_points: int = 30  # cuts in the binary string of a member, for 'random_crossover'
    elite: int = 1  # best members that always survive
    # Who may have children, next to the elite. 'tournament': winners of fights. 'natural_selection': the best.
    # 'weighted_random': random members, better ones more often. 'thresholding': all with a low cost, or a new
    # random population if there are none. 'total_random_replacement': everyone, and no elite survives.
    generation_method: str = "tournament"
    mating_method: str = "random_crossover"  # or 'uniform_crossover', cuts between all bits, or 'blending'
    keep: int = 50  # members that 'natural_selection' and 'weighted_random' select, next to the elite
    threshold: float = 1000  # highest cost for 'thresholding'
    weight: str = "cost"  # chance of a member for 'weighted_random': by its 'cost' or its 'rank'
    out_of_bounds: float = 0.1  # for 'blending': how far children may lie outside their parents, as a share

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        check_choice(
            "GA generation method",
            self.generation_method,
            ("tournament", "total_random_replacement", "natural_selection", "thresholding", "weighted_random"),
        )
        if self.elite >= self.population:
            raise ValueError("the elite of GA must be smaller than its population")
        if self.generation_method in ("natural_selection", "weighted_random"):
            if not 1 <= self.keep <= self.population - self.elite:
                raise ValueError("keep of GA must be at least 1 and leave room for the elite in the population")
        check_choice("GA weight", self.weight, ("cost", "rank"))
        check_choice("GA mating method", self.mating_method, ("random_crossover", "uniform_crossover", "blending"))
        if self.out_of_bounds < 0:
            raise ValueError("out_of_bounds of GA cannot be negative")


@dataclass
class DEOptions:
    """Differential evolution, see section 3.2 and Table A.1 of the thesis."""

    population: int
    generations: int
    tournament_size: int  # opponents of each member, at least 2
    crossover_probability: float = 0.8
    # Range of the factor on the difference of two members, or one number for the scale method 'constant'
    scale: tuple[float, float] | float = (0.5, 0.9)
    # What the difference is added to: 'random', a random member. 'best_so_far', the best one.
    # 'random_best_blend', a point between those two.
    base_method: str = "random_best_blend"
    scale_method: str = "jitter"  # a new factor for each variable, 'dither' for each member, or 'constant'
    # Who goes on, out of the members and their trials. 'tournament': those that lose the fewest fights.
    # 'natural_selection': the best. 'weighted_random': random ones, better ones more often.
    survival_method: str = "tournament"
    weight: str = "cost"  # chance of a member for 'weighted_random': by its 'cost' or its 'rank'

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        if self.population < 4:
            raise ValueError("DE needs a population of at least 4: it combines four different members")
        check_choice("DE base method", self.base_method, ("random_best_blend", "random", "best_so_far"))
        check_choice("DE scale method", self.scale_method, ("jitter", "dither", "constant"))
        if (self.scale_method == "constant") == isinstance(self.scale, Sequence):
            raise ValueError("scale of DE must be one number for the scale method 'constant', and a range otherwise")
        check_choice("DE survival method", self.survival_method, ("tournament", "natural_selection", "weighted_random"))
        check_choice("DE weight", self.weight, ("cost", "rank"))


@dataclass
class PSOOptions:
    """Particle swarm, see section 3.3 and Table A.3 of the thesis. Its members are called bees."""

    population: int
    steps: int
    informants: int  # bees that share their best position with each bee
    max_velocity: float = 0.7  # share of the range of each variable
    own_confidence: float = 0.9  # share of its velocity a bee keeps, 0 to 1
    # The confidence falls in a straight line from ``own_confidence`` to this, from the first move of each round to the
    # last one, so that bees explore at first and settle later. None, or a value above ``own_confidence``, keeps it
    # constant, as in the original code. Table A.3 of the thesis says that it decreases, but not how far. From 0.9 to
    # 0.4 is the standard convention according to S. Sengupta et al. (arXiv 1804.05319, section 4.1.2).
    final_own_confidence: float | None = 0.4
    others_confidence: float = 0.7  # pull towards the best known positions, 0 to 1

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        if self.population < 2 or self.informants < 1:
            raise ValueError("PSO needs at least 2 bees and 1 informant")
        if self.final_own_confidence is not None and not 0 <= self.final_own_confidence <= 1:
            raise ValueError("final_own_confidence of PSO must lie between 0 and 1")


@dataclass
class MBHOptions:
    """Monotonic basin hopping, see section 3.4 and Table A.4 of the thesis.

    A global search, a local search around each feasible member, then the same again around the best of them. On
    missions with flybys hardly any random member is feasible with these tolerances. Then there are no local searches,
    and the LM island does better.
    """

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

    island = "MBH"  # in error messages

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        for name in ("global_members", "global_tries", "local_members", "local_tries", "max_clusters"):
            _check_positive(self, name)
        for name in ("feasibility_percent", "perturbation_percent", "feasibility_tolerance"):
            values = getattr(self, name)
            if any(value < 0 for value in (values if isinstance(values, Sequence) else [values])):
                raise ValueError(f"{name} of MBH cannot be negative")


@dataclass
class LMOptions:
    """Levenberg-Marquardt: local searches that follow the derivatives of the gaps at the match points, and hop on.

    In each step a search needs one evaluation for the new member, and if that is better, one for each group of
    variables to measure the derivatives: 5 with one leg, 9 with two and 12 with five for the indirect solver, and
    one more for each segment of half a leg and each of its variables for the direct one, but no more for more legs.
    """

    searches: int  # side by side
    steps: int  # of every search. One that ends makes room for a new one
    candidates: int = 10  # random members for each new search, which starts from the best of them
    # How fast the thrust may turn in random members, as a share of how fast the planet moves around the Sun. Only for
    # the indirect solvers. None for costates that are drawn one by one
    turn_rate: float | None = 1.0
    damping: float = 1e-3  # at the start. Larger values for shorter and safer first steps
    patience: int = 6  # steps without progress before a descent ends
    least_progress: float = 0.05  # of a step or a hop, as a share of the cost
    longest: int = 100  # steps of one descent
    hops: int = 5  # random changes of the best member of a search that may fail before it ends, 0 for none
    hop_size: float = 0.03  # of a typical change, as a share of the range of a variable
    good_enough: float = 1e-6  # cost at which a search ends

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        for name in ("searches", "steps", "candidates", "patience", "longest"):
            _check_positive(self, name)
        if self.turn_rate is not None and self.turn_rate < 0:
            raise ValueError(f"turn_rate of {self.island} cannot be negative")
        if not self.damping > 0:
            raise ValueError(f"damping of {self.island} must be positive")
        if not 0 <= self.least_progress < 1:
            raise ValueError(f"least_progress of {self.island} must be at least 0 and less than 1")
        if not isinstance(self.hops, int) or min(self.hops, self.hop_size, self.good_enough) < 0:
            raise ValueError(f"hops, hop_size and good_enough of {self.island} cannot be negative")

    @property
    def island(self):
        """Name of the island in messages."""
        return "LM"


@dataclass
class PropellantOptions:
    """The second stage of a run with the goal 'propellant'."""

    starts: int = 10  # best trajectories of the islands that it improves, each on its own
    choices: int = 5  # most trajectories in the result, which trade propellant for flight time

    def __post_init__(self):
        self.validate()

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        for name in ("starts", "choices"):
            value = getattr(self, name)
            if not isinstance(value, int) or value < 1:
                raise ValueError(
                    f"{name} of the propellant options must be a whole number of at least 1, not {value!r}"
                )


@dataclass
class SurrogateOptions(LMOptions):
    """The searches of the LM island, which begin where a model expects that they will close the gaps.

    The model learns from the descents of the run so far. All options of LM apply too. It pays off in long runs, because
    there is no model before 40 descents have ended. In benchmarks/islands.py, with 100,000 evaluations, it found 1.3 to
    4 times as many different closed trajectories as LM. GENERATIVE found still more on the same missions. In runs of a
    few seconds, LM was as good or better on two of four missions.
    """

    hops: int = 0  # a new start from the model is worth more than a hop from where a descent got stuck
    pool: int = 300  # random members that the model compares for each new search. It keeps the best ``candidates``
    unguided: float = 0.2  # share of the searches that start without the model, to learn about other places too
    hidden: Sequence[int] = (32, 32)  # hidden values in each layer, () for a linear model, which was as good
    copies: int = 3  # networks that learn the same, for an average of their predictions
    epochs: int = 60  # times the networks see each example

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        super().validate()
        for name in ("copies", "epochs"):
            _check_positive(self, name)
        if self.pool < self.candidates:
            raise ValueError("the pool of SURROGATE must hold at least its candidates")
        if not 0 <= self.unguided <= 1:
            raise ValueError("unguided of SURROGATE must lie between 0 and 1")
        _check_hidden(self)

    @property
    def island(self):
        """Name of the island in messages."""
        return "SURROGATE"


@dataclass
class GenerativeOptions(LMOptions):
    """The searches of the LM island, which begin with trajectories that a generative model proposes.

    All options of LM apply too, but ``turn_rate`` only without the trained network. In benchmarks/islands.py it mostly
    closed its first trajectory sooner than LM, and found 5 to 8 times as many different ones with 100,000 evaluations.
    Like LM, it found none where the engine is too weak for the mission.
    """

    hops: int = 0  # a new proposal is worth more than a hop from where a descent got stuck
    trained: bool = True  # use the network that comes with the package. Otherwise random members take its place
    learned: float = 0.5  # share of the searches that start from what a model of this run proposes, 0 for no such model
    hidden: Sequence[int] = (64, 64)  # hidden values in each layer of the network of this run
    training: int = 500  # steps in which that network learns

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        super().validate()
        _check_positive(self, "training")
        if not isinstance(self.trained, bool):
            raise ValueError(f"trained of GENERATIVE must be True or False, not {self.trained!r}")
        if not 0 <= self.learned <= 1:
            raise ValueError("learned of GENERATIVE must lie between 0 and 1")
        _check_hidden(self)

    @property
    def island(self):
        """Name of the island in messages."""
        return "GENERATIVE"


@dataclass
class IslandOptions:
    """Which algorithms run, in which order, and how they share solutions.

    This is the Island Model Paradigm, section 3.5 of the thesis. In each round all islands run one after the other.
    Between two rounds, which is a migration, every island takes in some of the solutions that the others offer.
    """

    migrations: int  # rounds after the first one
    # By default the four of the thesis. The missions of this package have LM in place of MBH, which closes more of them
    algorithms: list[str] = field(default_factory=lambda: ["DE", "GA", "PSO", "MBH"])
    # Solutions each island offers and takes in. All settings from here on can be given for each island, or
    # once for all of them. For the methods with a threshold this is that threshold instead.
    share: Sequence[float] | float = 15
    receive: Sequence[float] | float = 15
    connections: Sequence[Sequence[int]] | None = None  # [giver][receiver], default: all connected
    # What to offer. 'natural_selection': the best. 'random': any. 'rank_weighted' and 'cost_weighted': random
    # ones, better ones more often. 'threshold': all with a cost up to ``share``.
    selection_method: Sequence[str] | str = "natural_selection"
    # What to take out of all offers. 'best_n': the best. 'random_n': any. 'all'. 'threshold_cost': all with a
    # cost up to ``receive``. 'threshold_percent': the best, as a share ``receive`` of all offers from 0 to 1.
    replacement_method: Sequence[str] | str = "best_n"

    def __post_init__(self):
        count = len(self.algorithms)
        self.algorithms = list(self.algorithms)
        if isinstance(self.share, (int, float)):
            self.share = (self.share,) * count
        if isinstance(self.receive, (int, float)):
            self.receive = (self.receive,) * count
        if self.connections is None:
            self.connections = ((1,) * count,) * count
        self.validate()

    def selection_of(self, island: int) -> str:
        """How an island, counted from 0, chooses what it offers."""
        return self.selection_method if isinstance(self.selection_method, str) else self.selection_method[island]

    def replacement_of(self, island: int) -> str:
        """How an island, counted from 0, chooses what it takes in."""
        return self.replacement_method if isinstance(self.replacement_method, str) else self.replacement_method[island]

    def validate(self):
        """Raise ValueError for settings that cannot work."""
        for name in self.algorithms:
            check_choice("algorithm", name, ("GA", "DE", "PSO", "MBH", "LM", "SURROGATE", "GENERATIVE"))
        count = len(self.algorithms)
        sizes = [len(self.share), len(self.receive), len(self.connections), *map(len, self.connections)]
        if any(size != count for size in sizes):
            raise ValueError(f"share, receive and connections must have a value for each of the {count} islands")
        for methods in (self.selection_method, self.replacement_method):
            if not isinstance(methods, str) and len(methods) != count:
                raise ValueError(f"give one selection and replacement method, or one for each of the {count} islands")
        for i in range(count):
            selection, replacement = self.selection_of(i), self.replacement_of(i)
            check_choice(
                "selection method",
                selection,
                ("natural_selection", "random", "rank_weighted", "cost_weighted", "threshold"),
            )
            check_choice(
                "replacement method",
                replacement,
                ("best_n", "random_n", "all", "threshold_cost", "threshold_percent"),
            )
            if selection != "threshold":
                _check_count("share", self.share[i], selection)
            if replacement in ("best_n", "random_n"):
                _check_count("receive", self.receive[i], replacement)
            if replacement == "threshold_percent" and not 0 <= self.receive[i] <= 1:
                raise ValueError("receive must lie between 0 and 1 for the replacement method 'threshold_percent'")
