"""Missions used by the tests, in plain types. Dates and times follow the shipped presets."""

from adapter import DIRECT, INDIRECT, LT_DIRECT, LT_INDIRECT, make_spec

_EARTH_MARS = (("Earth", "Mars"), "2021-10-01", "2022-12-01", [752], [(100, 100)])  # custom
_DEMO = (("Earth", "Mars", "Jupiter"), "2020-11-01", "2022-12-01", [752, 1448], [(100, 100), (300, 300)])  # demo_short
_T2_DIRECT = (("Earth", "Mars", "Jupiter"), "2021-09-16", "2022-01-16", [855, 1346], [(50, 50), (50, 50)])
_EVMVEJ = (
    ("Earth", "Venus", "Mars", "Venus", "Earth", "Jupiter"),
    "2021-09-24",
    "2021-11-24",
    [150, 128, 330, 58, 770],
    [(50, 50), (50, 50), (50, 50), (15, 50), (50, 50)],
)

SPECS = {
    "indirect_1": make_spec(*_EARTH_MARS, INDIRECT, "Yam-STOUR"),
    "indirect_2": make_spec(*_DEMO, INDIRECT, "Yam-STOUR"),
    "indirect_5": make_spec(*_EVMVEJ, INDIRECT, "Yam-STOUR"),
    "direct_1": make_spec(*_EARTH_MARS, DIRECT, "Yam-GALLOP"),
    "direct_2": make_spec(*_T2_DIRECT, DIRECT, "Yam-GALLOP", pruning="y"),
    "direct_5": make_spec(*_EVMVEJ, DIRECT, "Yam-GALLOP"),
    # On/off thrust. The original solver accepted it, but its MGALT_varLimits could not build limits for it.
    "direct_2_onoff": make_spec(*_T2_DIRECT, DIRECT, "Yam-STOUR"),
    # Forward shooting
    "lt_indirect": make_spec(*_EARTH_MARS, LT_INDIRECT, "Yam-STOUR"),
    "lt_direct": make_spec(*_EARTH_MARS, LT_DIRECT, "Yam-GALLOP", Nseg=7),
    "lt_direct_onoff": make_spec(*_EARTH_MARS[:3], [400], [(100, 100)], LT_DIRECT, "Rauwolf"),
    # Thrust from solar power
    "indirect_2_solar": make_spec(*_T2_DIRECT, INDIRECT, "Rauwolf-solar", power=8000),
    "direct_2_solar": make_spec(*_T2_DIRECT, DIRECT, "Rauwolf-solar", power=8000),
    "lt_indirect_solar": make_spec(*_EARTH_MARS, LT_INDIRECT, "Rauwolf-solar", power=15000),
    "lt_direct_solar": make_spec(*_EARTH_MARS, LT_DIRECT, "Rauwolf-solar", power=15000),
    # Mass flow proportional to a variable thrust
    "direct_2_flow": make_spec(*_T2_DIRECT, DIRECT, "Yam-GALLOP", mdot_method="equation", mdot=None),
}
# Flybys on either side of the planet
SPECS |= {
    f"{name}_sides": {**SPECS[name], "both_flyby_sides": "y"} for name in ("indirect_2", "indirect_5", "direct_2")
}
