"""Turn a member, the variables of one trajectory, into that trajectory and its cost.

There are four solvers. Two fly by planets and shoot from both ends of every leg, section 2.2 of the thesis. Two are
for a single leg and shoot forward only. Of each pair, one is direct (section 2.1.1) and one indirect (2.1.2). All use
equations of motion in the plane of the ecliptic, in polar coordinates around the Sun.
"""
