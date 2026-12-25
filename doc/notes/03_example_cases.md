# 3. Example Cases

This chapter goes through the test problems in [`tests/`](../../tests/). Each case lists its setup, the reference
solution it is compared against, and what it shows about the methods of Chapters [1](01_staggered_grid_fvm.md)
and [2](02_two_phase_models.md).

All results here can be reproduced with [`scripts/run_examples.py`](scripts/run_examples.py). The script runs the
test inputs with command-line overrides (mesh, time step, end time), so the regression-test inputs themselves stay
unchanged:

```bash
conda activate moose
python doc/notes/scripts/run_examples.py            # runs all cases (about 1 min), then makes the figures
python doc/notes/scripts/run_examples.py --plot-only
```

**Contents**

- [3.1 Scalar advection: comparing reconstruction schemes](#31-scalar-advection-comparing-reconstruction-schemes)
- [3.2 Void fraction advection](#32-void-fraction-advection)
- [3.3 Water faucet](#33-water-faucet)
- [3.4 Oscillating manometer](#34-oscillating-manometer)
- [3.5 Sedimentation](#35-sedimentation)
- [3.6 Single-phase flow with a vanishing phase](#36-single-phase-flow-with-a-vanishing-phase)
- [3.7 Drift-flux model: vertical upflow and downflow](#37-drift-flux-model-vertical-upflow-and-downflow)
- [3.8 Observations to follow up](#38-observations-to-follow-up)
- [References](#references)

---

## 3.1 Scalar advection: comparing reconstruction schemes

**Inputs:** [`tests/numerics/advection-*.i`](../../tests/numerics/) (system type `Advection`)

The linear advection equation $\phi_t + \phi_x = 0$ on $[0, 1]$ with periodic boundaries is solved simultaneously
with four reconstructions of the face values: first-order upwind, TVD with the van Albada limiter (Section 1.5),
WENO3, and WENO5. The exact solution is the initial profile shifted by $t$.

- **Sine wave:** $\phi_0 = \sin(2\pi x)$, solved to $t = 0.5$ with BDF2 on 40 to 320 cells at a constant CFL number
  of 0.04.
- **Square wave:** $\phi_0 = 1$ for $0.2 < x < 0.6$ and $0$ otherwise, solved to $t = 0.9$ on 100 cells with CFL = 0.5,
  using BDF1 and BDF2.

![Scalar advection results](figures/ex_advection.png)

*Figure 3.1. (a) $L_1$ error of the sine wave versus mesh size. (b, c) Square wave at $t = 0.9$ with BDF1 and BDF2.*

| Scheme | $L_1$ error, 40 cells | $L_1$ error, 320 cells | Observed order |
|---|---|---|---|
| first-order upwind | $1.4 \times 10^{-1}$ | $1.9 \times 10^{-2}$ | 0.97 |
| TVD (van Albada) | $1.8 \times 10^{-2}$ | $2.6 \times 10^{-4}$ | 2.04 |
| WENO3 | $2.1 \times 10^{-2}$ | $1.3 \times 10^{-4}$ | 2.67 |
| WENO5 | $4.9 \times 10^{-5}$ | $5.1 \times 10^{-7}$ | 2.04 |

The observed order is the least-squares slope over the three finest meshes.

- The upwind and TVD schemes reach their design orders of 1 and 2.
- WENO3 is not much better than TVD on coarse meshes. This is the known accuracy loss of WENO3 near smooth extrema
  [[1](#ref1)].
- WENO5 is the most accurate by orders of magnitude. Its observed order is only 2, though, because at constant CFL
  the BDF2 time error ($\propto \Delta t^2 \propto \Delta x^2$) dominates at this error level.
- For the square wave, BDF1 adds a lot of numerical diffusion at CFL = 0.5, so all high-order schemes give similar,
  smeared profiles. With BDF2 the fronts are much sharper, but WENO5 over- and undershoots by about 5%. TVD and WENO3
  stay bounded.

## 3.2 Void fraction advection

**Inputs:** [`sine_wave_4e1p.i`](../../tests/4E1P/sine_wave_4e1p.i), [`square_wave_4e1p.i`](../../tests/4E1P/square_wave_4e1p.i)
(`problem_type` 1 and 2)

Both phases move at $u_l = u_g = 1$ m/s in a 1 m periodic pipe at uniform pressure, with no gravity or drag.
The void fraction profile is simply advected, which tests the mass equations of the full two-phase system. The
setup follows [[2](#ref2)].

- **Sine wave:** $\alpha_0 = 0.5 + 0.2\sin(2\pi x)$, one full period ($t = 1$ s), 25 to 400 cells, BDF2, CFL = 0.1.
- **Square wave:** $\alpha_0 = 0$ for $0.2 < x < 0.4$ and $1$ otherwise, $t = 0.3$ s, 200 cells, BDF2, CFL = 0.1.
  The pipe contains pure liquid and pure gas regions, so each phase disappears and reappears as the front passes
  every point.

![Void fraction advection results](figures/ex_void_advection.png)

*Figure 3.2. (a) $L_1$ error of $\alpha$ for the sine wave. (b) Square wave at $t = 0.3$ s.*

- The observed orders are 0.95 (first order) and 1.93 (second order). The high-resolution scheme reaches second
  order for the coupled two-phase system, as reported in [[2](#ref2)].
- In the square-wave case, the second-order scheme keeps $\alpha$ within $[0, 1]$; its minimum is $2.6 \times 10^{-7}$.
  The first-order scheme is so diffusive that the liquid slug never reaches $\alpha = 0$ again (minimum 0.0097).
  At larger CFL numbers, BDF2 can produce small negative void fractions ($\sim 10^{-6}$) at the fronts, because it is
  not strongly stability preserving [[2](#ref2)].

## 3.3 Water faucet

**Inputs:** [`water_faucet_4e1p.i`](../../tests/4E1P/water_faucet_4e1p.i),
[`water_faucet_6e1p.i`](../../tests/6E1P/6E1P_isothermal/water_faucet_6e1p.i) (`problem_type` 5)

Ransom's water faucet [[3](#ref3)]. A vertical pipe, 12 m long, is initially filled with liquid at $u_l = 10$ m/s
and $\alpha = 0.2$, with the gas at rest. The inlet at the top ($x = 0$) keeps feeding liquid at 10 m/s with
$\alpha = 0.2$. The bottom is open to $p = 10^5$ Pa. Under gravity, the liquid column accelerates and thins.
There is no drag or wall friction.

**Reference solutions.** Assuming massless gas and constant pressure in the liquid, Ransom's solution is

```math
u_l(x, t) =
\begin{cases}
\sqrt{u_{l,0}^2 + 2 g x} & x \le x_d \\
u_{l,0} + g t & \text{otherwise}
\end{cases}
\qquad
\alpha(x, t) =
\begin{cases}
1 - \dfrac{(1 - \alpha_0)\, u_{l,0}}{\sqrt{u_{l,0}^2 + 2 g x}} & x \le x_d \\
\alpha_0 & \text{otherwise}
\end{cases}
\tag{3.1}
```

where $x_d = u_{l,0} t + g t^2/2$ is the location of the void fraction discontinuity.

The two-fluid model has a single pressure, and the gas is not massless. At steady state, the gas is at rest and its
momentum equation gives a hydrostatic pressure gradient $\rho_g g$. Ref. [[4](#ref4)] showed that the exact
steady-state solution of the single-pressure model is Eq. (3.1) with $g$ replaced by an effective gravity:

$$
g_{\text{eff}} = g \left(1 - \frac{\rho_g}{\rho_l}\right) .
\tag{3.2}
$$

![Water faucet results](figures/ex_water_faucet.png)

*Figure 3.3. (a) Void fraction at $t = 0.5$ s (100 cells, $\Delta t = 0.01$ s, BDF2). (b) $L_1$ error at steady
state ($t = 6$ s) against Ransom's solution and the new solution, Eq. (3.2).*

- At $t = 0.5$ s, the second-order scheme captures the void discontinuity much more sharply than the first-order one.
  The 4E1P and 6E1P results lie on top of each other. Both second-order solutions show a bump just upstream of the
  front, where $\alpha$ is about 0.02 above Ransom's profile.
- At steady state, the first-order error decreases at first order against either reference; the difference between
  the two references is too small to matter at this error level. The second-order error, measured against Ransom's
  solution, stalls at about $9 \times 10^{-4}$. Measured against the new solution, it keeps decreasing:
  $7.0 \times 10^{-3}$, $2.0 \times 10^{-3}$, $5.4 \times 10^{-4}$, and $1.4 \times 10^{-4}$ on 25 to 200 cells
  (observed order 1.9). This reproduces the finding of [[4](#ref4)]: Ransom's solution is not the exact
  solution of the single-pressure model, so it cannot be used to verify second-order accuracy.

### Mesh refinement: the void fraction blows up

The results above use 25 to 200 cells. When the mesh is refined further, the second-order solution does not
converge. Instead, the void fraction profile near the front blows up. This is expected, because the two-fluid model
used here (4E1P and 6E1P) is ill-posed. Without additional terms (e.g., an interfacial pressure or virtual mass
term, see [Chapter 2](02_two_phase_models.md)), the single-pressure two-fluid model has complex characteristics
whenever the phasic velocities differ [[6](#ref6), [7](#ref7), [8](#ref8)]. Its initial value problem is then
ill-posed: small disturbances grow, and the shorter the wavelength, the faster they grow. On a mesh, the shortest wavelength is about $2\Delta x$,
and the numerical diffusion of the scheme damps the short waves. Refining the mesh, or using a less diffusive scheme,
lets shorter and faster-growing disturbances develop. The water faucet is a severe case: the gas is nearly at rest
while the liquid falls at 10–16 m/s.

To show this, the 4E1P water faucet was run on 100 to 800 cells with the same time step, $\Delta t = 0.0025$ s (BDF2),
up to $t = 0.65$ s, i.e., before the void front reaches the outlet at $t \approx 0.85$ s. One 400-cell run was
continued until the nonlinear solver failed.

![Water faucet void fraction blow-up under mesh refinement](figures/ex_water_faucet_blowup.png)

*Figure 3.4. (a) Second order, 400 cells, at several times until the last converged step; dashed lines are Ransom's
solution. (b) Profiles near the void front at $t = 0.65$ s. (c) Maximum (solid) and minimum (dashed) of $\alpha$
versus time.*

| Cells | 100 | 200 | 400 | 800 |
|---|---|---|---|---|
| min / max of $\alpha$ at $t = 0.65$ s, second order | 0.196 / 0.501 | 0.168 / 0.535 | 0.111 / 0.597 | 0.000 / 0.614 |
| min / max of $\alpha$ at $t = 0.65$ s, first order | 0.200 / 0.460 | 0.200 / 0.473 | 0.199 / 0.485 | 0.194 / 0.496 |
| time step cuts (second order) | 0 | 0 | 10 | 67 |

Ransom's solution has $0.2 \le \alpha \le 0.511$ at this time.

- The disturbance starts at the void front and grows as the front moves down the pipe (panel a). Upstream of the
  front, the solution stays smooth and on top of Ransom's profile.
- The growth gets faster with every refinement (panels b and c). On 800 cells, $\alpha$ has already reached 0 at
  $t = 0.65$ s. The oscillations also become shorter on finer meshes, and more time steps have to be cut.
- In the continued 400-cell run, $\alpha$ drops to 0.007 at $t = 0.68$ s and rises to 0.88 at $t = 0.83$ s. The
  solver fails at $t = 0.879$ s, shortly after the disturbed front reaches the outlet. The failure is a consequence of
  the blow-up, not of the outlet boundary.
- The first-order scheme shows the same trend much later. Its numerical diffusion hides the instability on these
  meshes: even on 800 cells the undershoot is only 0.006.

The well-behaved results on 25 to 200 cells are therefore partly a result of the numerical diffusion of the scheme.
A mesh convergence study of the two-fluid model cannot be pushed to arbitrarily fine meshes.

> [!NOTE]
> On fine meshes, PETSc's step-size test (`-snes_stol`, default $10^{-8}$) sometimes ends a solve after **zero** Newton
> iterations, with the residual still large. The solution then stays frozen while the time keeps advancing. In an
> earlier 400-cell run with $\Delta t = 0.01$ s, this froze the solution from $t = 0.64$ s to the end, which made it
> look like a wrong steady state. The refinement runs therefore use `-snes_stol 0` and `dtmin = 1e-5`. In all other
> runs of this chapter, the step-size test only triggered after the residual had dropped by more than three orders of
> magnitude, which is harmless. `run_examples.py` checks every log for zero-iteration stops.

## 3.4 Oscillating manometer

**Inputs:** [`manometer_4e1p.i`](../../tests/4E1P/manometer_4e1p.i),
[`manometer_6e1p.i`](../../tests/6E1P/6E1P_isothermal/manometer_6e1p.i) (`problem_type` 3)

A U-tube, 20 m long, is modeled as a straight pipe in which gravity changes sign at the midpoint
($g_x = +9.81$ in the left half, $-9.81$ in the right half). A 10 m liquid column sits at the bottom, with gas
above it in both legs. Both ends are open to $10^5$ Pa. The liquid starts with $u_l = -1$ m/s, and the drag keeps the
gas moving with it. The setup follows [[2](#ref2)]. Here: 100 cells, $\Delta t = 0.01$ s, BDF2, $t = 15$ s.

**Reference solution.** For a rigid liquid column of length $L_l = 10$ m, the motion is a harmonic oscillation:

$$
u_l^{\text{bottom}}(t) = -\cos(\omega t), \qquad
h_\text{left}(t) = 5 + \frac{\sin(\omega t)}{\omega}, \qquad
\omega = \sqrt{2g/L_l} .
\tag{3.3}
$$

This gives a period of 4.49 s and a level amplitude of 0.71 m.

![Manometer results](figures/ex_manometer.png)

*Figure 3.5. (a) Liquid velocity at the bottom of the U-tube. (b) Liquid level in the left leg, computed as
$\int (1-\alpha)\,dx$ over the left half.*

- All runs follow the analytical solution closely. Over three periods, the main error is a small phase lag. The
  maximum deviation of $u_l$ by $t = 15$ s is 0.12 m/s for first order and 0.09 m/s for second order.
- The 4E1P and 6E1P results are almost identical. This confirms that the isothermal six-equation model reduces to the
  four-equation model when the temperatures stay uniform.
- The liquid–gas interfaces in both legs move through the cells, so each phase repeatedly appears and disappears in
  the cells near the interfaces. The vanishing-phase treatment of Section 2.2 handles this without any cut-off on
  $\alpha$. In two of the three runs (4E1P first order, 6E1P), one or two time steps had to be cut to converge.

## 3.5 Sedimentation

**Inputs:** [`sedimentation_4e1p.i`](../../tests/4E1P/sedimentation_4e1p.i),
[`sedimentation_6e1p.i`](../../tests/6E1P/6E1P_isothermal/sedimentation_6e1p.i) (`problem_type` 4)

Youngs' sedimentation problem [[5](#ref5)]. A closed vertical pipe, 2 m long, is filled with a uniform mixture,
$\alpha = 0.5$, at rest. Gravity points to $-x$. The phases separate under gravity, which is slowed by interfacial drag,
until the liquid fills the bottom half and the gas fills the top half. Both ends are walls. Here: 50 cells,
$\Delta t = 5 \times 10^{-3}$ s, BDF2, $t = 10$ s.

![Sedimentation results](figures/ex_sedimentation.png)

*Figure 3.6. (a) Void fraction at several times. (b) Final pressure, compared with the hydrostatic profile of the
separated state (anchored at the top cell). (c) Temperature in the 6E1P run.*

- Two fronts form: a liquid–mixture front rising from the bottom and a gas–mixture front descending from the top.
  They meet at $x = 1$ m at about $t = 8.5$ s. In the final state, $\alpha \le 3.3 \times 10^{-5}$ below the interface
  and $\alpha \ge 0.99998$ above it, and the interface is about one cell wide.
- The final 4E1P pressure is hydrostatic: $\rho_l g$ in the liquid and $\rho_g g$ in the gas, within 46 Pa.
- The 6E1P run separates the phases in the same way, but its pressure level is 2.24 kPa higher. The temperature of the
  gas column rises during the run, up to 313.7 K at the top, while the liquid stays at 300 K. The gas mass and volume
  in the closed pipe are fixed, so its density cannot change. With the linearized EOS
  ($\partial\rho_g/\partial T = -4 \times 10^{-3}$, $\partial\rho_g/\partial p = 10^{-5}$), a gas temperature rise of
  about 5.5 K on average must be balanced by a pressure rise of about 2.2 kPa. This matches the offset. Where the
  heating comes from is discussed in [Section 3.8](#38-observations-to-follow-up).

## 3.6 Single-phase flow with a vanishing phase

**Inputs:** [`single_phase_liquid_4e1p.i`](../../tests/4E1P/single_phase_liquid_4e1p.i),
[`single_phase_gas_4e1p.i`](../../tests/4E1P/single_phase_gas_4e1p.i) and their `_mode2` variants
(`problem_type` 6 and 7)

A 1 m periodic pipe holds pure liquid ($\alpha = 0$) or pure gas ($\alpha = 1$) moving at 1 m/s. The velocity of the
absent phase starts at zero. Its momentum equation contains only the bounded interfacial drag (Section 2.2), which
should drive it to the velocity of the present phase. Both momentum forms are run: 50 cells, $\Delta t = 0.01$ s,
BDF2.

![Single-phase results](figures/ex_single_phase.png)

*Figure 3.7. Velocity of the absent phase. (a) Pure liquid. (b) Pure gas.*

- **Pure liquid:** in both forms, the gas velocity reaches the liquid velocity within one time step
  (0.988 m/s with the "motion" form, 0.999 m/s with the "full" form).
- **Pure gas, "full" form:** the liquid velocity also jumps to the gas velocity in one time step.
- **Pure gas, "motion" form:** the liquid is barely dragged; it reaches only 0.03 m/s after 0.2 s.

This is the asymmetry noted in Section 2.2. In the "motion" form, the drag on the absent phase is divided by
$\alpha_k \rho_k$ and scales with $\rho_m$. As $\alpha \to 0$, $\rho_m \to \rho_l$, so the drag on a vanishing gas is
strong compared with its inertia. As $\alpha \to 1$, $\rho_m \to \rho_g$, so the drag on a vanishing liquid is weak
compared with the liquid inertia. In the "full" form, the inertia term is multiplied by $\alpha_k \rho_k \to 0$,
while the drag is bounded from below, so the drag dominates in both limits.

## 3.7 Drift-flux model: vertical upflow and downflow

**Inputs:** [`dfm_upflow.i`](../../tests/DFM/dfm_upflow.i), [`dfm_downflow.i`](../../tests/DFM/dfm_downflow.i)

Air–water flow in a vertical pipe, 1 m long, with $D_h = 0.05$ m, 20 cells, and superficial velocities
$j_l = 0.7$ m/s and $j_g = 0.3$ m/s at the inlet ($x = 0$). The outlet pressure is $10^5$ Pa. The pipe points up
(`vertical_up`) or down (`vertical_down`), so the same inlet conditions give co-current upflow or downflow.
The model is described in Section 2.4. Both cases are run to steady state: upflow to $t = 20$ s
($\Delta t = 0.5$ s), downflow to $t = 10$ s ($\Delta t = 0.05$ s).

![Drift-flux model results](figures/ex_dfm.png)

*Figure 3.8. Steady-state void fraction, pressure, and phasic velocities.*

| | Upflow | Downflow |
|---|---|---|
| void fraction $\alpha$ | 0.165 – 0.173 | 0.378 – 0.398 |
| distribution parameter $C_0$ | 1.41 | 1.53 – 1.54 |
| drift velocity $V_{gj}$ [m/s] | 0.42 – 0.43 | −0.78 – −0.77 |
| $p_\text{inlet} - p_\text{outlet}$ [kPa] (first cell center to outlet) | +8.12 | −5.73 |
| of which gravity head [kPa] | +7.95 | −5.86 |
| remainder, mostly wall friction [kPa] | +0.17 | +0.13 |

- **Void fraction.** Buoyancy makes the gas move faster than the liquid in upflow and slower in downflow, so the same
  inlet fluxes give a much higher void fraction in downflow. $V_{gj}$ is positive (upward) in both cases. In the
  downward-pointing frame it appears negative.
- **Pressure.** The pressure drop is dominated by the gravity head. The friction part has the expected sign in both
  cases: it raises the inlet pressure.
- **Consistency checks** at the interior edges:
  - the phasic mass fluxes $\rho_l j_l$ and $\rho_g j_g$ are constant along the pipe, within 0.01%, and equal to the
    inlet values;
  - the void fraction satisfies $\alpha = j_g/(C_0 j + V_{gj})$ to a relative error of $10^{-9}$, i.e., the algebraic
    closure, Eq. (2.13), is satisfied to the solver tolerance.

## 3.8 Observations to follow up

The following was found while preparing this chapter. It does not affect the 4E1P results shown above, but it points
to a limitation of the current 6E1P implementation.

> [!WARNING]
> **6E1P sedimentation, gas heating.** The temperature of the gas column rises steadily (Figure 3.6c). It keeps
> rising after the phases have separated, from about 308 K at $t = 4$ s to 313.7 K at $t = 10$ s. Compression of
> the gas alone cannot explain this. This suggests a numerical energy source in the gas energy equation where
> $\alpha \to 1$. The interplay with the linearized EOS, where $e = c_p T - p/\rho$, should also be checked.

## References

<a id="ref1"></a>[1] A. Baeza, R. Bürger, P. Mulet, D. Zorío, "An efficient third-order WENO scheme with unconditionally optimal
accuracy," *SIAM Journal on Scientific Computing* 42 (2020) A1028–A1051.

<a id="ref2"></a>[2] L. Zou, H. Zhao, H. Zhang, "Solving phase appearance/disappearance two-phase flow problems with high resolution
staggered grid and fully implicit schemes by the Jacobian-free Newton–Krylov method,"
*Computers & Fluids* 129 (2016) 179–188.

<a id="ref3"></a>[3] G. F. Hewitt, J. M. Delhaye, N. Zuber (eds.), *Multiphase Science and Technology*, Vol. 3, Hemisphere, 1987
(V. H. Ransom, "Numerical benchmark tests").

<a id="ref4"></a>[4] L. Zou, H. Zhao, H. Zhang, "New analytical solutions to the two-phase water faucet problem,"
*Progress in Nuclear Energy* 91 (2016) 389–398.

<a id="ref5"></a>[5] L. Zou, H. Zhao, H. Zhang, "Implicitly solving phase appearance and disappearance problems using two-fluid
six-equation model," *Progress in Nuclear Energy* 88 (2016) 198–210.

<a id="ref6"></a>[6] R. W. Lyczkowski, D. Gidaspow, C. W. Solbrig, E. D. Hughes, "Characteristics and Stability Analyses of
Transient One-Dimensional Two-Phase Flow Equations and Their Finite Difference Approximations," 1975 Winter Annual
Meeting of the ASME, Houston, TX, November 30 – December 4, 1975.

<a id="ref7"></a>[7] R. W. Lyczkowski, D. Gidaspow, C. W. Solbrig, E. D. Hughes, "Characteristics and Stability Analyses of
Transient One-Dimensional Two-Phase Flow Equations and Their Finite Difference Approximations,"
*Nuclear Science and Engineering* 66 (1978) 378–396.

<a id="ref8"></a>[8] H. Städtke, *Gasdynamic Aspects of Two-Phase Flow: Hyperbolicity, Wave Propagation Phenomena, and Related
Numerical Methods*, Wiley-VCH, 2006.
