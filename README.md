# The real pendulum: what the small-angle approximation hides

### Amplitude-dependent period and the libration / rotation split

[![Python](https://img.shields.io/badge/Python-3.11%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Matplotlib](https://img.shields.io/badge/Matplotlib-animation-11557c)](https://matplotlib.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

<p align="center">
  <img src="figures/phase_portrait.png" alt="Phase portrait of the real pendulum: closed libration orbits, open rotation curves and the separatrix" width="92%">
</p>

The pendulum from introductory mechanics is linearised to $\ddot\theta = -(g/L)\theta$, which predicts
a period **independent of amplitude**. That result is clean but incomplete: the real pendulum's period
lengthens with amplitude and diverges near the top, and its phase space splits into two distinct
motions — swinging and continuous rotation — separated by a curve called the **separatrix**.

---

## The period is not constant

The real equation, $\ddot\theta = -(g/L)\sin\theta$, has no elementary closed-form solution. Its exact
period is an elliptic integral,

```math
T(\theta_0) = 4\sqrt{\frac{L}{g}}\; K\!\left(\sin^2\frac{\theta_0}{2}\right),
```

where $K(m)$ is the complete elliptic integral of the first kind and $\theta_0$ the release angle.
In units $m = L = g = 1$ the small-angle value is $T_0 = 2\pi$.

<p align="center">
  <img src="figures/period_vs_amplitude.png" alt="Exact period divided by the small-angle period, growing with amplitude and diverging near 180 degrees" width="88%">
</p>

| $\theta_0$ | $T_{\rm SHO} = 2\pi$ | $T_{\rm exact}$ | error |
|---|---|---|---|
| $10^\circ$ | 6.2832 | 6.2952 | +0.2 % |
| $90^\circ$ | 6.2832 | 7.4163 | +18 % |
| $170^\circ$ | 6.2832 | 15.3270 | +144 % |

At $10^\circ$ the approximation is essentially exact. Near $\theta_0 = 180^\circ$ the period doubles,
triples and tends to infinity.

---

## Two regimes, one separatrix

Energy is conserved along every trajectory, so each orbit is a level curve of

```math
H(\theta, p) = \frac{p^2}{2} - \cos\theta .
```

| Regime | Energy | Motion | Orbit in phase space |
|---|---|---|---|
| **Libration** | $-1 < E < 1$ | swings back and forth | closed curve around $(0,0)$ |
| **Separatrix** | $E = 1$ | takes infinite time to reach the top | $p = \pm 2\cos(\theta/2)$ |
| **Rotation** | $E > 1$ | goes over the top, same direction | open curve, $p$ keeps its sign |

<p align="center">
  <img src="figures/libration.gif" alt="Libration: the pendulum swings and its phase-space point traces a closed orbit" width="80%">
  <br><sub><b>Libration.</b> The pendulum swings, and the same motion is a closed loop in phase space.
  Rotation is the open-orbit counterpart shown in the portrait above.</sub>
</p>

---

## Method

The equations $\dot\theta = p$, $\dot p = -\sin\theta$ are integrated with a hand-written fourth-order
Runge–Kutta scheme; exact periods come from $K(m)$. Each animation integrates exactly one period, so it
loops seamlessly. The script checks energy conservation and orbit closure:

```
libration  E = +0.5885   T = 8.977351   max |dE| = 1.7e-12   closure = 5.5e-12
rotation   E = +1.6450   T = 3.769862   max |dE| = 2.0e-13   closure = 5.6e-13
```

Ideal pendulum only: no friction, no forcing, no chaos.

---

## Run it

```bash
pip install -r requirements.txt
python pendulum.py
```

Prints the checks and regenerates `figures/`: `phase_portrait.png`, `period_vs_amplitude.png`,
`libration.gif`, `rotation.gif`.

```
pendulum.py   RK4, exact periods, checks and figures
figures/      static figures and animations
LICENSE       MIT
```

*Code: MIT. Written by Daniel Parra Parra, 2026.*
