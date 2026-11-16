# Simple pendulum: phase portrait

### One Hamiltonian, two kinds of motion, and the curve that separates them

[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-SciPy-013243?logo=numpy&logoColor=white)](https://numpy.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-animation-11557c)](https://matplotlib.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

<p align="center">
  <img src="figures/libration.gif" alt="Pendulum swinging back and forth, with its closed orbit in phase space" width="92%">
</p>
<p align="center">
  <img src="figures/rotation.gif" alt="Pendulum rotating over the top, with its open orbit in phase space" width="92%">
</p>

<sub>Left: the pendulum. Right: the same motion as a point moving in phase space (angle, momentum).
Both are integrated with a hand-written fourth-order Runge–Kutta scheme.</sub>

---

## The physics

A mass $m$ on a rigid rod of length $L$, with angle $\theta$ measured from the downward vertical. The
conjugate momentum is $p = mL^2\dot\theta$, and the Hamiltonian is the total energy:

```math
H(\theta, p) = \frac{p^2}{2mL^2} - mgL\cos\theta
```

Hamilton's equations give the equations of motion:

```math
\dot\theta = \frac{\partial H}{\partial p} = \frac{p}{mL^2},
\qquad
\dot p = -\frac{\partial H}{\partial \theta} = -mgL\sin\theta
```

which together are the familiar pendulum equation $\ddot\theta = -(g/L)\sin\theta$. No small-angle
approximation is made.

The code uses units with $m = L = g = 1$, so

```math
H = \frac{p^2}{2} - \cos\theta, \qquad \dot\theta = p, \qquad \dot p = -\sin\theta .
```

## Two regimes and a separatrix

Energy is conserved, so every trajectory stays on a level curve $H(\theta, p) = E$. The value of $E$
decides what the pendulum does:

| Regime | Energy | Motion | Orbit in phase space |
|---|---|---|---|
| **Libration** | $-1 < E < 1$ | swings back and forth, never reaches the top | closed curve around $(0, 0)$ |
| **Separatrix** | $E = 1$ | takes infinite time to reach the top | $p = \pm 2\cos(\theta/2)$ |
| **Rotation** | $E > 1$ | goes over the top, always in the same direction | open curve, $p$ never changes sign |

The threshold $E = 1$ (in general $E = mgL$) is the energy of the pendulum balanced upside down, at
rest. That point, $(\theta, p) = (\pm\pi, 0)$, is an unstable equilibrium; $(0, 0)$ is the stable one.

<p align="center">
  <img src="figures/phase_portrait.png" alt="Phase portrait of the simple pendulum with libration, rotation and the separatrix" width="88%">
</p>

The two animated orbits are the highlighted curves: libration released from rest at $\theta_0 = 2.2$ rad
($E = 0.59$), and rotation launched from the bottom with $p_0 = 2.3$ ($E = 1.65$).

## Numerical method

The equations are integrated with the classic fourth-order Runge–Kutta scheme (RK4), written by hand
in `rk4()`, with a fixed time step:

```math
y_{n+1} = y_n + \frac{\Delta t}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right), \qquad y = (\theta, p)
```

## Verification

The pendulum has an exact period in terms of the complete elliptic integral of the first kind $K(m)$:

```math
T_{\text{libration}} = 4K\left(\frac{E+1}{2}\right),
\qquad
T_{\text{rotation}} = 2kK(k^2), \quad k^2 = \frac{2}{E+1}
```

(in units of $\sqrt{L/g}$; for rotation, $T$ is the time of one full turn). The script integrates each
orbit for exactly one exact period and checks two things: that the energy stays constant, and that the
RK4 trajectory returns to its starting point.

```
RK4 vs exact results (m = L = g = 1)
  libration  E = +0.5885   T = 8.977351   max |dE| = 1.7e-12   orbit closure error = 5.5e-12
  rotation   E = +1.6450   T = 3.769862   max |dE| = 2.0e-13   orbit closure error = 5.6e-13
  small-angle limit: T(theta0 = 0.01) = 6.283225  vs  2 pi = 6.283185
```

The libration period is 43 % longer than the small-angle value $2\pi$: at large amplitude the pendulum
is far from a harmonic oscillator.

### Scope

- Ideal pendulum only: no friction and no driving force, so energy is conserved and there is no chaos.
- RK4 is not symplectic. Over one period the energy drift is negligible (see above), but over very long
  runs it would grow slowly; a symplectic integrator would be the right tool there.

## Run it

```bash
pip install -r requirements.txt
python pendulum.py
```

This prints the checks and regenerates everything in `figures/`. The initial conditions of the two
orbits are the constants `LIBRATION` and `ROTATION` at the top of `pendulum.py`.

## Files

```
pendulum.py       # RK4, exact periods, checks, phase portrait and animations
figures/          # phase_portrait.png, libration.gif, rotation.gif
requirements.txt  # numpy, scipy, matplotlib, pillow
LICENSE           # MIT
```

---

*Code: MIT. Written by Daniel Parra Parra, 2026.*
