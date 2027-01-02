# For AI assistants

PI-MGALT-STOpS finds low-thrust trajectories between planets, with and without flybys. This guide is for planning
trajectories with it. If a user asks for a flight, a launch date or the propellant of a trip, **read
[.claude/skills/plan-trajectory/SKILL.md](.claude/skills/plan-trajectory/SKILL.md) first** and follow it.

In short:

1. Check `mgalt-stops --version`. If the command is not found, try `.venv/bin/mgalt-stops` (Windows:
   `.venv\Scripts\mgalt-stops`). Only if that is not there either, install it as the [README](README.md#first-run) says.
2. `mgalt-stops new my_mission.py` writes a commented mission. Change the values in that file, never the package.
3. `mgalt-stops run my_mission.py --seed 1 --goal propellant --no-plots --quiet --json result.json` runs it.
4. If `closed` is `false` in the result, **it is not a flight**. Follow `what_could_help` and run again.
5. Explain the result with its assumptions and limits. Take every number from the result, none from memory.
