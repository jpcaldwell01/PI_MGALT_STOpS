"""Multiple gravity assist low-thrust trajectory optimization with an island model.

How a run works, and where its parts are:

- ``config.Mission`` says what is wanted: planets, dates, spacecraft, solver and islands. ``missions`` has examples.
- ``problem`` prepares it: planet positions, limits of every variable, and the input of the solver.
- ``optimizer.optimize`` lets the islands search in turn and share what they find. They are in ``islands``.
- ``solvers`` turn a member, the list of the variables of one trajectory, into that trajectory and its cost. The cost
  says how far the arcs of the trajectory miss each other.
- ``report``, ``plotting`` and ``monitoring`` show the result and the run.

"The thesis" in comments is that of J. P. Caldwell, Performance Improvements for the Multiple Gravity Assist Low Thrust
Spacecraft Trajectory Optimization Suite (2023). Its PDF is in the repository. It builds on STOpS by T. J. Fitzgerald
(2015), its version for low thrust by S. P. Sheehan (2017), and that with gravity assists by M. G. Malloy (2020). File
names that end in .m belong to their MATLAB code, from which these parts were ported.
"""

__version__ = "2.0.0.dev0"
