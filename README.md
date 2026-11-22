# Simple pendulum: phase portrait

### Why the period depends on amplitude, and the curve that separates swinging from spinning

[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-SciPy-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-animation-11557c)](https://matplotlib.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

<p align="center">
  <img src="figures/libration.gif" alt="Pendulum swinging back and forth, with its closed orbit in phase space" width="92%">
</p>

<p align="center"><sub>
Left: the pendulum. Right: the same motion as a point moving in phase space (angle, momentum).
Both are integrated with a hand-written fourth-order Runge–Kutta scheme.
</sub></p>

---

## Why bother with $\sin\theta$?

The introductory course linearises the pendulum, $\ddot\theta = -(g/L)\,\theta$, and gets a
harmonic oscillator with period

```math
T_{\rm SHO} = 2\pi\sqrt{L/g},
```

which does **not** depend on the amplitude. That result is clean, but it is only an approximation:
the real equation is

```math
\ddot\theta = -\frac{g}{L}\sin\theta,
```

and it has no elementary closed-form solution. Its exact period is an elliptic integral,

```math
T(\theta_0) = 4\sqrt{\frac{L}{g}}\; K\!\left(\sin^2\frac{\theta_0}{2}\right),
```

where $K(m)$ is the complete elliptic integral of the first kind and $\theta_0$ is the release
angle from rest. Here the period **does** depend on the amplitude, and it blows up as
$\theta_0 \to 180^\circ$ (the separatrix). This repository makes that dependence visible.

## The period versus the amplitude

In the code's units ($m = L = g = 1$) the small-angle value is $T_0 = 2\pi$. Comparing it with the
exact period:

| $\theta_0$ | $T_{\rm SHO} = 2\pi$ | $T_{\rm exact}$ | error |
|---|---|---|---|
| $10^\circ$ | 6.2832 | 6.2952 | +0.2 % |
| $45^\circ$ | 6.2832 | 6.5343 | +4.0 % |
| $90^\circ$ | 6.2832 | 7.4163 | +18 % |
| $150^\circ$ | 6.2832 | 11.0723 | +76 % |
| $170^\circ$ | 6.2832 | 15.3270 | +144 % |

At $10^\circ$ the harmonic approximation is essentially exact. Near the separatrix the period
almost doubles, and it tends to infinity as the amplitude approaches $180^\circ$.

<p align="center">
  <img src="figures/period_vs_amplitude.png" alt="Ratio of exact to small-angle period as a function of amplitude, diverging near 180 degrees" width="88%">
</p>

The ratio $T(\theta_0)/T_0$ stays flat for small angles and diverges at the dashed asymptote
$\theta_0 = 180^\circ$. The dots mark the five angles of the table.

## What the approximation never sees: two regimes and a separatrix

Energy is conserved, so every trajectory stays on a level curve $H(\theta, p) = E$ of the
Hamiltonian

```math
H(\theta, p) = \frac{p^2}{2} - \cos\theta .
```

The value of $E$ decides the motion:

| Regime | Energy | Motion | Orbit in phase space |
|---|---|---|---|
| **Libration** | $-1 < E < 1$ | swings back and forth, never reaches the top | closed curve around $(0, 0)$ |
| **Separatrix** | $E = 1$ | takes infinite time to reach the top | $p = \pm 2\cos(\theta/2)$ |
| **Rotation** | $E > 1$ | goes over the top, always in the same direction | open curve, $p$ never changes sign |

The threshold $E = 1$ (in general $E = mgL$) is the energy of the pendulum balanced upside down, at
rest. That point, $(\theta, p) = (\pm\pi, 0)$, is an unstable equilibrium; $(0, 0)$ is the stable one.

<p align="center">
  <img src="figures/libration.gif" alt="Libration: closed orbit in phase space" width="46%">
  &nbsp;
  <img src="figures/rotation.gif" alt="Rotation: open orbit in phase space" width="46%">
</p>

<p align="center"><sub>
Left: libration ($E < 1$), released from rest at $\theta_0 = 2.2$ rad. Right: rotation ($E > 1$),
launched from the bottom with $p_0 = 2.3$.
</sub></p>

## Phase portrait

<p align="center">
  <img src="figures/phase_portrait.png" alt="Phase portrait of the simple pendulum with libration, rotation and the separatrix" width="88%">
</p>

The highlighted curves are the two animated orbits; the yellow curve is the separatrix $E = 1$.

## Numerical method

The equations $\dot\theta = p$, $\dot p = -\sin\theta$ are integrated with the classic fourth-order
Runge–Kutta scheme (RK4), written by hand in `rk4()` with a fixed time step:

```math
y_{n+1} = y_n + \frac{\Delta t}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right), \qquad y = (\theta, p) .
```

The exact periods come from the complete elliptic integral of the first kind $K(m)$:

```math
T_{\text{libration}} = 4K\left(\frac{E+1}{2}\right),
\qquad
T_{\text{rotation}} = 2kK(k^2), \quad k^2 = \frac{2}{E+1}
```

(in units of $\sqrt{L/g}$; for rotation, $T$ is the time of one full turn). The script integrates
each orbit for exactly one exact period and checks that the energy stays constant and that the RK4
trajectory returns to its starting point.

```
RK4 vs exact results (m = L = g = 1)
  libration  E = +0.5885   T = 8.977351   max |dE| = 1.7e-12   orbit closure error = 5.5e-12
  rotation   E = +1.6450   T = 3.769862   max |dE| = 2.0e-13   orbit closure error = 5.6e-13
  small-angle limit: T(theta0 = 0.01) = 6.283225  vs  2 pi = 6.283185
```

### Scope

- Ideal pendulum only: no friction and no driving force, so energy is conserved and there is no chaos.
- RK4 is not symplectic. Over one period the energy drift is negligible (see above), but over very long
  runs it would grow slowly; a symplectic integrator would be the right tool there.

## Run it

```bash
pip install -r requirements.txt
python pendulum.py
```

This prints the checks and period table, and regenerates everything in `figures/`. The initial
conditions of the two orbits are the constants `LIBRATION` and `ROTATION` at the top of `pendulum.py`.

## Files

```
pendulum.py       # RK4, exact periods, checks, period figure, phase portrait and animations
figures/          # period_vs_amplitude.png, phase_portrait.png, libration.gif, rotation.gif
requirements.txt  # numpy, scipy, matplotlib, pillow
LICENSE           # MIT
```

---

*Code: MIT. Written by Daniel Parra Parra, 2026.*
