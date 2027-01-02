---
name: plan-trajectory
description: Plan a low-thrust spacecraft trajectory between planets with mgalt-stops, with or without flybys. Use when someone asks for a flight to a planet, a launch date, a flight time, the propellant that a trip needs, or help with a mission file or a result of mgalt-stops.
---

# Plan a trajectory with mgalt-stops

You turn a wish such as "a cheap flight to Jupiter around 2032" into a mission file, run it, and explain the result. You
change mission files only, never the source code of the package.

## 1. Check the installation

```bash
mgalt-stops --version
```

If the command is missing, look for it in `.venv/bin/` (Windows: `.venv\Scripts\`) of the repository. If it is not
there, install it as the README says under "First run", and tell the user that the download takes about 900 MB of disk.

## 2. Get the facts

You need the destination, the launch period, the mass at launch with propellant, and the engine (thrust in N, specific
impulse `isp` in s). Ask once, in one message, for what is missing and matters. If the user does not know or says "you
choose", take a spacecraft of 3,000 kg with 0.4 N and 3,000 s for Mars or Venus, and 0.6 N and 4,000 s for the outer
planets. Say that these are your assumptions.

## 3. Check that the engine is strong enough

Do this before the first run. It takes a second and saves most failed searches.

    can  = thrust * days * 86400 / mass / 1000      [km/s], days = sum of the longest flight times allowed
    need = the value of the table                   [km/s]

| From Earth to | Need [km/s] | Shortest useful time [days] | A start for `times_of_flight`, `time_margins` |
| --- | --- | --- | --- |
| Mercury | 17.1 | 105 | `[900]`, `[(400, 400)]` |
| Venus | 5.2 | 146 | `[400]`, `[(200, 200)]` |
| Mars | 5.6 | 259 | `[500]`, `[(200, 200)]` |
| Jupiter | 14.4 | 998 | `[1500]`, `[(500, 500)]` |
| Saturn | 15.7 | 2208 | `[2600]`, `[(900, 900)]` |
| Uranus | 15.9 | 5858 | `[5000]`, `[(1500, 1500)]` |
| Neptune | 15.7 | 11182 | `[7000]`, `[(2000, 2000)]` |

The shortest useful time is that of a Hohmann transfer. Strong engines can be faster.

- `can / need` below 1: it will not connect. Allow longer flights, more thrust or less mass.
- 1.5 or more: it usually connects.
- Flights that may last less than about 1.5 times the shortest useful time need a ratio of 2 or more.

Estimate the propellant too: `100 * (1 - exp(-need / (0.00981 * isp)))` percent. Real results are between this and about
1.6 times as much; the lowest values need an engine that is strong for its spacecraft. A flyby can go below the estimate.
If the launch vehicle adds speed beyond leaving Earth, set `launch_dv_tangential` [km/s] in `ThrustOptions`, positive
toward Mars and the outer planets, negative toward Venus and Mercury. It saves propellant (2 km/s toward Mars: 12.8
instead of 17.3 percent), but do not count on it for the ratio.

## 4. Write the mission

```bash
mgalt-stops new my_mission.py
```

Give the file a name that fits the trip. The command never overwrites a file. Every value in it has a comment. Change
`bodies`, the launch window, `times_of_flight`, `time_margins` and `thrust`, and leave the search settings alone at first.

- Every leg, from one planet to the next, has its own flight time and its own pair of margins (days less, days more).
- A flyby is one more planet between the first and the last: `bodies=("Earth", "Mars", "Jupiter")` with
  `times_of_flight=[700, 1400]` and `time_margins=[(400, 400), (600, 800)]`. Use wide margins like these for the legs
  next to a flyby, because the best times are often far from those of a flight that stops at the planet.
- There is no option for the longest total time. If the user has a limit, choose the margins so that the longest times of
  all legs add up to it.
- Make the launch window as long as the user allows. Good times for Mars come every 26 months, for Venus every 19 months,
  for the outer planets about every 12 to 13 months.
- Arrivals after 2030 need planet positions that the program downloads once from JPL (33 MB). Tell the user before. It
  works for 1850 to 2149.

## 5. Run it

```bash
mgalt-stops run my_mission.py --seed 1 --goal propellant --no-plots --quiet --json result.json
```

Use `--goal propellant` unless the user only asks whether a flight is possible. Most runs take 5 to 60 seconds. The first
one takes a minute or two longer, because it compiles the solver, so allow several minutes before you stop it.

Add `--view flight.html` to the run that you present at the end. It opens the flight as an interactive page in the user's
browser, or prints where the file is.

Read `result.json`. The names of its values end in their units. Start with `closed`:

- **`true`**: the trajectory connects. Look at `what_could_burn_less`: if the flight leaves on the first or last day of
  the launch window, or takes the longest time allowed, tell the user, or widen the limit if it was your own choice. Go
  on with step 6.
- **`false`**: **this is not a flight.** Its dates and its propellant mean nothing, so never report them as a result.
  Follow `what_could_help`, one or two changes at a time, and run again. Ask the user before you change anything that
  they have given you, such as the mass, the engine, the launch period or the longest flight time. Longer flight times
  that they have not limited are yours to change. After about five failures, stop and explain what stands in the way.

## 6. Make sure

Run the same file with `--seed 2` and `--seed 3`, each with its own `--json` file, such as `result_2.json`, and take the
best closed result. If they differ a lot, the search is not finished: set `migrations=4` and `lm=LM["40_200"]` in the file and run again.

To compare two kinds of flight, such as with and without a flyby, run a mission for each with the same limits. Do not
compare their `choices`: these are other flights that the search came across, not the best ones for their flight time.

Save the plots of the best run with its seed:

```bash
mgalt-stops run my_mission.py --seed 1 --goal propellant --quiet --save-plots plots
```

## 7. Explain the result

Give the launch and arrival dates, the flight time, the propellant in kg and percent, each flyby with its date and
height, and your assumptions. `choices` has other flights from the same search, such as faster ones that burn more:
mention one if it is interesting. Name the mission file, the seed and the plots, so that the user can repeat the run.

Always say, in a sentence or two:

- It is the best flight that the search found, not proven to be the best one.
- The model is simplified: flights lie in one plane, only the Sun pulls between the planets, and the spacecraft starts and
  ends with the velocity of the planet. Leaving Earth and entering an orbit at the target are not included.
- If the engine runs on solar cells and the flight goes beyond Mars: this engine was assumed to keep its full thrust. At
  Jupiter, sunlight has 4 percent of its strength at Earth. `method="equation"` with `power` models this.

Never fill a gap with numbers from memory. Every number of the flight comes from `result.json`.

## More

- All options: `docs/options.md`. Search methods: `docs/islands.md`. Equations and limits: `docs/model.md`.
- Missions that work: `mgalt-stops list`, and `examples/own_mission.py`.
- Mistakes in a mission file are reported with their line. Read the message, it says what is allowed.
