# The model

What the program calculates, in the units that it uses inside. Everything lies in one plane, that of the ecliptic.

| Unit | Value |
| --- | --- |
| DU, distance | 149.6 million km, the mean distance of the Earth from the Sun |
| TU, time | 58.13 days |
| DU/TU, speed | 29.79 km/s, the speed of the Earth around the Sun |

With these units the gravitational parameter of the Sun, $\mu$, is very nearly 1 DU³/TU². Angles are in degrees, masses
in kg and dates are Julian dates.

## The path of the spacecraft

Its state is the distance $r$ from the Sun, the angle $\theta$ around the Sun, the speed outward $u$ and along the orbit
$v$, and the mass $m$. Only the Sun and the engine act on it. The engine pushes with the thrust $T$ at the angle $\phi$
from the local horizontal, which is positive away from the Sun:

```math
\dot r = u \qquad \dot\theta = \frac{v}{r} \qquad \dot m = -\dot m_p
```

```math
\dot u = \frac{v^2}{r} - \frac{\mu}{r^2} + \frac{T}{m}\sin\phi \qquad \dot v = -\frac{u v}{r} + \frac{T}{m}\cos\phi
```

![The state of the spacecraft: distance and angle from the Sun, two speeds, mass, and the thrust with its angle](images/model/state.svg)

Here $\dot m_p$ is the mass flow of the engine. An adaptive Runge-Kutta method of order 8 (DOP853) integrates these
equations.

**Direct solvers** keep $T$ and $\phi$ constant in each segment of a leg (section 2.1.1 of the thesis).

**Indirect solvers** keep the engine on and steer with three costates $\lambda_1, \lambda_2, \lambda_3$ (section 2.1.2,
after Conway, *Spacecraft Trajectory Optimization*):

```math
\sin\phi = \frac{-\lambda_1}{\sqrt{\lambda_1^2 + \lambda_2^2}} \qquad
\cos\phi = \frac{-\lambda_2}{\sqrt{\lambda_1^2 + \lambda_2^2}}
```

```math
\dot\lambda_1 = -\lambda_3 + \frac{v}{r}\lambda_2 \qquad
\dot\lambda_2 = \frac{-2 v \lambda_1 + u \lambda_2}{r} \qquad
\dot\lambda_3 = \frac{v^2\lambda_1 - u v\lambda_2}{r^2} - \frac{2\mu}{r^3}\lambda_1
```

The equations of `INDIRECT` limit every costate to the range from -1 to 1. Those of `LT_INDIRECT` do not.

This is how both steer on a flight from the Earth over Mars (blue) to Jupiter (violet). Where a line of the direct
solver is missing, the engine is off. The costates begin anew at both ends of a leg, so the angle of the indirect solver
may jump where the two arcs of a leg meet:

![Angle of the thrust in time: steps with the direct solver, curves with the indirect one](images/model/steering.svg)

**An engine on solar power** has the thrust $T = 2 P / (g_0 I_{sp})$. The power $P$ falls with the distance from the Sun
($r$ in DU, $P_0$ the power at 1 DU), after Rauwolf and Coverstone-Carroll (1996):

```math
P = \frac{P_0}{r^2}\cdot\frac{1.4279 - 0.6139/r + 0.0038/r^2}{1 - 0.2619 r + 0.0797 r^2}
```

Within 0.65 DU the formula would fall again. There the power keeps its highest value.

![Power of the solar cells against the distance from the Sun: 132 % at Venus, 56 % at Mars, 3 % at Jupiter](images/model/solar_power.svg)

## Flybys

A flyby happens in an instant, at the center of the planet. The engine may have changed the velocity of the spacecraft
on the way there. The two controls $x$ and $y$, with $x^2 + y^2 \le 1$, choose the part of the largest change that it can
make during the leg:

```math
\mathbf v_{in} = \mathbf v_{planet} + \Delta v_{max} (x, y) \qquad \Delta v_{max} = \frac{D\,T\,\Delta t}{m}
```

Here $\Delta t$ is the flight time of the leg, $D$ the share of it with the engine on, and $m$ the mass at the planet
(after Englander). The gravity of the planet then turns the velocity relative to the planet, $\mathbf v_\infty$, and
keeps its length (Curtis, *Orbital Mechanics for Engineering Students*, section 8.9):

```math
\delta = 2\arcsin\frac{1}{1 + r_p v_\infty^2 / \mu_{planet}}
```

The distance of the closest approach $r_p$ lies between the lowest safe one and the radius of the sphere of influence.

![A flyby of the Earth seen from the planet, and the velocities around the Sun before and after it](images/model/flyby.svg)

This is a flyby of the Earth at a height of 300 km, with a $v_\infty$ of 8 km/s. Seen from the planet, the spacecraft
leaves as fast as it came, in a direction turned by $\delta = 58$ degrees: $\mathbf v_\infty$ stays on the dashed
circle. Around the Sun it flies 36.8 km/s in place of 30.8 km/s, without any propellant.

## The cost

The `MGALT` solvers integrate every leg forward from its first planet and backward from its second one to a point in the
middle (section 2.2). At that point the arcs differ by $\Delta r$, $\Delta\theta$, $\Delta u$ and $\Delta v$. With a
weight $w$ and a tolerance $\tau$ for each, the cost is

```math
J = \sum_{legs}\left[ w_r\left(\frac{\Delta r}{\tau_r}\right)^2 + w_\theta\left(\frac{\Delta\theta}{\tau_\theta}\right)^2
+ w_u\left(\frac{\Delta u}{\tau_u}\right)^2 + w_v\left(\frac{\Delta v}{\tau_v}\right)^2
+ w_t\left(\frac{\Delta t - \Delta t^*}{\tau_t}\right)^2 \right]
```

where $\Delta t^*$ is the flight time that you asked for. An error as large as its tolerance costs 1. The `LT` solvers
compare the end of the flight with the target planet instead.

These are Eqs. 2.14 to 2.19 of the thesis, with one difference. Eq. 2.18 subtracts the part for the flight
time if a flight takes too long, which rewards it. Here every difference from the wanted time raises the cost.

| Default | $\tau_r$ [DU] | $\tau_\theta$ [deg] | $\tau_u, \tau_v$ [DU/TU] | $\tau_t$ [TU] | $w_t$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `MGALT` solvers | 0.001 | 0.05 | 0.001 | 3.5 | 0 |
| `LT` solvers | 0.01 | 0.1 | 0.01 | 3.5 | 1 |

Three members of one run show what the cost means. Every leg has an arc forward in time (solid) and one backward
(dashed). The red lines are the gaps between them. The first member is one of the first guesses, the second one comes from the PSO
island, and the third one is what the LM island made of such guesses:

![Three members of a run: large gaps at a cost of millions, smaller ones, and a closed flight](images/model/arcs.svg)

A flight is **closed** if the first four parts, added over all legs, are at most 1, and it burns less than its own mass.

## The variables

A member is the list of numbers that the islands change. For two legs and the indirect solver it holds (Eqs. 2.10 to
2.13 of the thesis):

| Variables | Number | Range |
| --- | ---: | --- |
| launch date | 1 | the launch window |
| costates at both ends of the first leg | 6 | -1 to 1 |
| side of the flyby, only with `both_flyby_sides` | 0 or 1 | 0 or 1 |
| how close the flyby is, from the lowest safe one to the sphere of influence | 1 | 0 to 1 |
| velocity controls $x$ and $y$ | 2 | -1 to 1 |
| flight time of the first leg | 1 | the wanted time with its margins |
| date of the flyby | 1 | follows from the two above |
| costates at both ends of the second leg | 6 | -1 to 1 |
| flight time of the second leg | 1 | the wanted time with its margins |

The direct solvers have a thrust and an angle for every segment in place of the costates.
