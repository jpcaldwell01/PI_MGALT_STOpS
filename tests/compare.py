"""How close a value must be to the stored reference.

The rule: a new value may lie anywhere between the value the original code gave
and the value of the same equations integrated almost exactly, widened by 1e-6
relative. So code passes if it reproduces the original integrator, or if it is
more accurate, but not if it is off in some other way.

Why not simply 1e-6 from the original value: the original indirect solver calls
solve_ivp with rtol=1e-8 but SciPy's default atol=1e-6, and the states are of
order 1. Its costs are therefore wrong by 1e-7 to 3e-4 relative. Asking a better
integrator to match those digits would mean copying the error. The direct solver
is good to 1e-8 to 7e-7 (two single-transfer members with a cost near 400: 1e-5).
"""
import numpy as np

RELATIVE = 1e-6                                         # the project's goal
START_RELATIVE = 1e-9                                   # start states come from algebra, not integration
STATE_SCALE = np.array([1.0, 360.0, 1.0, 1.0, 20000.0])  # DU, deg, DU/TU, DU/TU, kg


def assert_between(actual, original, exact, allowance, what):
    actual, original, exact = (np.asarray(a, dtype=float) for a in (actual, original, exact))
    assert actual.shape == original.shape, f"{what}: shape {actual.shape}, expected {original.shape}"
    low, high = np.minimum(original, exact) - allowance, np.maximum(original, exact) + allowance
    ok = (actual >= low) & (actual <= high)
    assert ok.all(), (f"{what} left the allowed range\n  actual   {actual[~ok]}\n  original {original[~ok]}\n"
                      f"  exact    {exact[~ok]}")


def assert_trajectory_matches(actual, reference):
    original, exact = reference["value"], reference["tight"]
    total = original["cost"]
    assert_between(actual.cost, total, exact["cost"], RELATIVE * total, "cost")
    legs = np.array(original["leg_costs"])
    # A leg that contributes almost nothing is held to 1e-7 of the total instead.
    assert_between(actual.leg_costs, legs, exact["leg_costs"], np.maximum(RELATIVE * legs, 0.1 * RELATIVE * total), "leg costs")
    for name, relative in (("forward_start", START_RELATIVE), ("backward_start", START_RELATIVE),
                           ("forward_end", RELATIVE), ("backward_end", RELATIVE)):
        assert_between(getattr(actual, name), original[name], exact[name], relative * STATE_SCALE, name)
