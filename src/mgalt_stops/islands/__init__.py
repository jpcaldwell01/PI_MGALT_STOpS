"""The islands: algorithms that search for good members, and the ways in which they share them.

Each ``run_`` function is one turn of an island. It takes an ``IslandRun`` and returns an ``IslandResult``. GA, DE, PSO
and MBH are those of the thesis, chapter 3. LM, SURROGATE and GENERATIVE came later. They follow the derivatives of the
gaps, and differ in where their searches start.
"""
