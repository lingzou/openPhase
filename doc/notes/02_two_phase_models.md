# 2. Two-Phase Flow Models

openPhase implements three one-dimensional, single-pressure two-phase flow models. All three use the
staggered-grid finite volume method of [Chapter 1](01_staggered_grid_fvm.md).

| | 4E1P | 6E1P (isothermal) | Drift-flux model (DFM) |
|---|---|---|---|
| System type | `FourEqnOneP` | `SixEqnOneP_IsoT` | `DriftFluxModel` |
| Equations | 2 phasic mass, 2 phasic momentum | 4E1P + 2 phasic energy | mixture mass, gas mass, mixture momentum, mixture energy, drift-flux closure |
| Cell unknowns | $\alpha$, $p$ | $\alpha$, $p$, $T_l$, $T_g$ | $p$, $\alpha$, $T$ |
| Edge unknowns | $u_l$, $u_g$ | $u_l$, $u_g$ | $v_m$, $\overline{V}_{gj}$ |
| Spatial order | 1 or 2 (`order`) | 1 or 2 (`order`) | 1 |
| Setup | built-in test problems (`problem_type`) | built-in test problems (`problem_type`) | from the input file (pipe, inlet, outlet) |
| Main references | [[1](#ref1)] | [[2](#ref2), [3](#ref3)] | [[4](#ref4), [5](#ref5)] |

**Contents**

- [2.1 Fluid properties](#21-fluid-properties)
- [2.2 Two-fluid four-equation model (4E1P)](#22-two-fluid-four-equation-model-4e1p)
- [2.3 Two-fluid six-equation model (6E1P, isothermal)](#23-two-fluid-six-equation-model-6e1p-isothermal)
- [2.4 Drift-flux model (DFM)](#24-drift-flux-model-dfm)
<!-- - [2.5 Where things are in the code](#25-where-things-are-in-the-code) -->
- [References](#references)

---

## 2.1 Fluid properties

All models get phasic properties from MOOSE `SinglePhaseFluidProperties` objects, given in the
`[FluidProperties]` block and selected with the `liquid` and `gas` parameters. The test inputs use
`LinearizedFluid` ([LinearizedFluid.C](../../src/properties/LinearizedFluid.C)), a linearized equation of state
around a reference state $(p_0, T_0)$:

$$
\rho(p, T) = \rho_0 + \frac{\partial \rho}{\partial p}\bigg|_0 (p - p_0) + \frac{\partial \rho}{\partial T}\bigg|_0 (T - T_0),
\qquad h = c_p T, \qquad e = h - \frac{p}{\rho} .
\tag{2.1}
$$

Viscosity and thermal conductivity are constant. This is the simplified barotropic EOS of [[1](#ref1), Eq. (5)].
For example, $\partial\rho_l/\partial p = 10^{-7}$ and $\partial\rho_g/\partial p = 10^{-5}$ s²/m² correspond to the
reference values $(dp/d\rho_l)_0 = 10^{7}$ and $(dp/d\rho_g)_0 = 10^{5}$ Pa/(kg/m³) used there.
It gives qualitatively correct answers for the hydrodynamic test problems and keeps the focus on the numerics.

## 2.2 Two-fluid four-equation model (4E1P)

This is the model used as the example in Chapter 1. It is the single-pressure two-fluid model of many existing codes, with the energy equations, mass transfer, and wall friction removed [[1](#ref1)].

### Equations

For phase $k \in \lbrace l, g \rbrace$, with $\alpha_g = \alpha$ and $\alpha_l = 1 - \alpha$:

$$
\frac{\partial (\alpha_k \rho_k)}{\partial t} + \frac{\partial (\alpha_k \rho_k u_k)}{\partial x} = 0 .
\tag{2.2}
$$

The momentum equation can be written in two forms, selected with `momentum_form`:

**"motion" form** (default), as in [[1](#ref1)]:

$$
\frac{\partial u_k}{\partial t} + u_k \frac{\partial u_k}{\partial x} + \frac{1}{\rho_k}\frac{\partial p}{\partial x}
- g_x \mp \frac{F_{int}}{\alpha_k \rho_k} = 0 ,
\tag{2.3}
$$

**"full" form**, as in [[2](#ref2)]:

$$
\alpha_k \rho_k \frac{\partial u_k}{\partial t} + \alpha_k \rho_k u_k \frac{\partial u_k}{\partial x}
+ \alpha_k \frac{\partial p}{\partial x} - \alpha_k \rho_k g_x \mp F_{int} = 0 .
\tag{2.4}
$$

The upper sign is for the liquid and the lower sign for the gas. $g_x$ is the component of gravity along $+x$.
It is set per cell, so a U-tube (the manometer) is modeled by changing the sign of $g_x$ along the pipe.
The two forms are mathematically equivalent. Numerically, Eq. (2.4) is Eq. (2.3) multiplied by the edge value of
$\alpha_k \rho_k$, including the time derivative term.

### Well-posedness

Eqs. (2.2)–(2.4) are the basic single-pressure two-fluid model, without an interfacial pressure, virtual mass, or
other regularizing terms. This model is not hyperbolic: its characteristic speeds become complex whenever
$u_g \ne u_l$ [[6](#ref6), [7](#ref7), [8](#ref8)]. Its initial value problem is therefore ill-posed:
short-wavelength disturbances grow, and the shorter the wavelength, the faster they grow. The same applies to the 6E1P model of Section 2.3. In practice,
the numerical diffusion of the discretization damps these disturbances on typical meshes, but not on arbitrarily
fine ones. [Section 3.3](03_example_cases.md#mesh-refinement-the-void-fraction-blows-up) shows the void fraction
blowing up in the water faucet problem under mesh refinement.

### Interfacial drag

A simplified drag model, similar to the one in Städtke's work [[8](#ref8)], is used:

$$
F_{int} = C_i\,(u_g - u_l)\,\lvert u_g - u_l \rvert, \qquad
C_i = \frac{1}{8} C_d\, a_{int}\, \rho_m, \qquad
a_{int} = \frac{3\,\alpha(1 - \alpha)}{r_p}, \qquad
\rho_m = \alpha \rho_g + (1 - \alpha)\rho_l ,
\tag{2.5}
$$

with constant $C_d = 0.44$ and $r_p = 5 \times 10^{-4}$ m. All quantities are evaluated at the edge.
Each problem type turns the drag on or off (table below).

### Vanishing phase

When phase $k$ disappears, its momentum equation loses all its terms and admits any velocity. Two bounds keep it
well posed [[1](#ref1), [2](#ref2)]:

1. In the interfacial area density, $\alpha(1-\alpha)$ is bounded from below by
   $\alpha_{\min}(1 - \alpha_{\min})$ with $\alpha_{\min} = 10^{-6}$. The drag coefficient therefore stays non-zero
   as $\alpha \to 0$ or $1$, and the drag drives the velocity of the absent phase toward that of the present phase.
2. In the "motion" form, the $\alpha_k$ that divides the gravity and drag terms is bounded from below by
   $10^{-6}$ (Eq. 1.7).

> [!NOTE]
> **Observations recorded in the code** ([FourEqnOneP.C](../../src/physics_models/4E1P/FourEqnOneP.C)):
>
> - The "motion" form is more robust than the "full" form when $\alpha = 0$ or $1$. The square-wave case is the most
>   sensitive: second-order results on $p$ and $u$ are worse with the "full" form. The manometer converges slightly
>   worse. Sine wave, water faucet, and sedimentation show no obvious difference.
> - Raising the drag bound to $10^{-3}$ helps convergence but hardly changes the results. This is probably a scaling
>   effect: the drag is the only remaining term in the equation of the vanishing phase.
> - The drag is asymmetric between $\alpha \to 0$ and $\alpha \to 1$ because of $\rho_m$, not $a_{int}$.
>   As $\alpha \to 0$, $\rho_m \to \rho_l$, so a small bubble is strongly coupled to the liquid. As $\alpha \to 1$,
>   $\rho_m \to \rho_g$, so a small droplet is only weakly coupled to the gas.
>   To some degree, this makes physical sense.
>   The single-phase liquid and single-phase gas cases show this difference.

### Built-in problems

The geometry, initial conditions, and boundary conditions are defined in code for each `problem_type`
(`makeProblemConfig()` in [FourEqnOneP.C](../../src/physics_models/4E1P/FourEqnOneP.C)). The cases themselves are
described in Chapter 3.

| `problem_type` | Problem | Domain | Interfacial drag |
|---|---|---|---|
| 1 | sine-wave void advection | periodic | off |
| 2 | square-wave void advection, $\alpha = 0$ and $1$ | periodic | off |
| 3 | oscillating manometer | pressure–pressure | on |
| 4 | sedimentation | closed (velocity–velocity) | on |
| 5 | water faucet | velocity inlet, pressure outlet | off |
| 6 | single-phase liquid ($\alpha = 0$) | periodic | on |
| 7 | single-phase gas ($\alpha = 1$) | periodic | on |

## 2.3 Two-fluid six-equation model (6E1P, isothermal)

This model adds the two phasic energy equations to 4E1P. It follows the six-equation model of [[2](#ref2), [3](#ref3)]
without the terms needed for heated flows. The current implementation has no mass transfer between the phases
($\Gamma_k = 0$), no wall heat flux, and no wall friction. A very large interfacial heat transfer keeps the two
phases at the same temperature, which is why it is called *isothermal*. It is intended for air–water type problems.

### Equations

Mass and momentum are the same as in 4E1P, Eqs. (2.2)–(2.5), except that the densities now depend on the phasic
temperatures, $\rho_k = \rho_k(p, T_k)$. The phasic internal energy equations are [[2](#ref2), Eqs. (5)–(6)]

$$
\frac{\partial (\alpha_k \rho_k e_k)}{\partial t} + \frac{\partial (\alpha_k \rho_k u_k e_k)}{\partial x}
+ p\frac{\partial \alpha_k}{\partial t} + p\frac{\partial (\alpha_k u_k)}{\partial x} - Q_{ik} = 0 ,
\tag{2.6}
$$

with $e_k = e_k(p, T_k)$. The unknowns are $\mathbf{U} = [p, \alpha, u_l, u_g, T_l, T_g]^T$.
The interfacial heat transfer uses a constant coefficient [[2](#ref2), Eq. (10)]:

$$
Q_{il} = -Q_{ig} = H\, a_{int}\,(T_g - T_l), \qquad H = 10^{5}\ \text{W/(m}^2\text{K)} ,
\tag{2.7}
$$

where $a_{int}$ is the bounded interfacial area density of Eq. (2.5). $H$ is chosen arbitrarily large so that
$T_l$ and $T_g$ stay together. Because $a_{int}$ is bounded from below, this term also defines the temperature
of a vanishing phase: it relaxes to the temperature of the present phase. This is the energy counterpart of the
drag treatment in the momentum equations [[2](#ref2), Sec. 3.5].

### Discretization of the energy equations

The energy equations live in the cells, like the mass equations:

- The energy flux $(\alpha_k \rho_k u_k e_k)^{\ast}_{i+1/2}$ is upwinded with $u_k$, as in Eq. (1.4).
  In second order, $T_l$ and $T_g$ are reconstructed together with $\alpha$ and $p$, and $\rho_k^{\pm}$ and
  $e_k^{\pm}$ are evaluated from the reconstructed $(p^{\pm}, T_k^{\pm})$.
- The term $p\,\partial(\alpha_k u_k)/\partial x$ uses the cell pressure and the upwinded edge values
  $(\alpha_k u_k)^{\ast}_{i\pm1/2}$ [[2](#ref2), Eq. (34)].
- The term $p\,\partial\alpha_k/\partial t$ uses the same BDF1 or BDF2 formula as $\alpha_k \rho_k e_k$, multiplied
  by the current pressure $p^{n+1}$.
- The energy residuals are scaled by $10^{-6}$ so that they are comparable in size to the other residuals
  (also done in [[2](#ref2)]).

The ghost values of the temperatures at the boundaries are controlled by a separate option, `ghost_T`, with the same
choices as for $p$ and $\alpha$ (Section 1.6). Boundary edges carry a prescribed temperature for inflowing fluid.

### Built-in problems

`problem_type` 1–5 are the same as for 4E1P (sine wave, square wave, manometer, sedimentation, water faucet).
Both phases start at, and enter with, the temperature given by the `temperature` parameter. The single-phase cases
(6 and 7) are not available.

> [!NOTE]
> The full six-equation model of [[2](#ref2), [3](#ref3)] also includes wall heat transfer, wall boiling, bulk
> condensation, non-condensable gas injection, realistic flow-regime-dependent closures, and IAPWS-95 water
> properties. None of these are implemented in openPhase yet.

## 2.4 Drift-flux model (DFM)

The drift-flux model solves for the two-phase mixture, plus a gas mass equation. The relative motion between the
phases comes from an algebraic drift-flux correlation instead of a second momentum equation. The implementation
follows [[5](#ref5)], which re-derived the equations of Ishii [[9](#ref9)] in primitive (mixture momentum) and
internal energy forms. Here they are without phase change.

### Equations

With mixture density $\rho_m = \alpha \rho_g + (1-\alpha)\rho_l$, mixture velocity $v_m$ (the center-of-mass velocity),
and mass-weighted mean drift velocity $\overline{V}_{gj}$:

$$
\frac{\partial \rho_m}{\partial t} + \frac{\partial (\rho_m v_m)}{\partial x} = 0 ,
\tag{2.8}
$$

$$
\frac{\partial (\alpha \rho_g)}{\partial t} + \frac{\partial (\alpha \rho_g v_m)}{\partial x}
+ \frac{\partial}{\partial x}\left(\frac{\alpha \rho_g \rho_l}{\rho_m}\overline{V}_{gj}\right) = 0 ,
\tag{2.9}
$$

$$
\frac{\partial v_m}{\partial t} + v_m \frac{\partial v_m}{\partial x}
+ \frac{1}{\rho_m}\left[\frac{\partial p}{\partial x} + \left(\frac{dp}{dx}\right)_{f} - \rho_m g_x
+ \frac{\partial}{\partial x}\left(\frac{\alpha \rho_g \rho_l}{(1-\alpha)\rho_m}\overline{V}_{gj}^{\,2}\right)\right] = 0 ,
\tag{2.10}
$$

$$
\frac{\partial (\rho_m e_m)}{\partial t} + \frac{\partial (\rho_m v_m h_m)}{\partial x}
+ \frac{\partial}{\partial x}\left(\frac{\alpha \rho_g \rho_l}{\rho_m}\Delta h_{gl}\,\overline{V}_{gj}\right)
- \left[v_m + \frac{\alpha(\rho_l - \rho_g)}{\rho_m}\overline{V}_{gj}\right]\frac{\partial p}{\partial x}
- q''_w a_w = 0 ,
\tag{2.11}
$$

where $\rho_m e_m = \alpha \rho_g e_g + (1-\alpha)\rho_l e_l$, $\rho_m h_m = \rho_m e_m + p$, and
$\Delta h_{gl} = h_g - h_l$. Both phases are at the same temperature $T$, and the cell unknowns are $p$, $\alpha$,
and $T$. The wall heat flux $q''_w$ (`q_wall`) heats the mixture over the heated area density $a_w$
(`a_wall`, default $4/D_h$). There is no wall boiling, so the gas mass equation has no source term.

The phasic velocities follow from $v_m$ and $\overline{V}_{gj}$:

$$
v_g = v_m + \frac{\rho_l}{\rho_m}\overline{V}_{gj}, \qquad
v_l = v_m - \frac{\alpha}{1-\alpha}\frac{\rho_g}{\rho_m}\overline{V}_{gj} .
\tag{2.12}
$$

### The drift-flux closure as an equation

The drift-flux correlation gives the distribution parameter $C_0$ and the drift velocity $V_{gj}$ (written
$\langle\langle V_{gj} \rangle\rangle$ in [[5](#ref5)]). They are related to $\overline{V}_{gj}$ by [[5](#ref5), Eq. (7)]

$$
\overline{V}_{gj} = \frac{\rho_m \left[V_{gj} + (C_0 - 1)\,v_m\right]}{\rho_m - (C_0 - 1)\,\alpha\,(\rho_l - \rho_g)} .
\tag{2.13}
$$

$C_0$ and $V_{gj}$ depend on the phasic superficial velocities, which in turn depend on $\overline{V}_{gj}$ through
Eq. (2.12). This circular dependency used to be resolved by a nested iteration inside each Newton iteration
[[4](#ref4)], which converged poorly on fine meshes and with high-order schemes. Following [[5](#ref5)],
$\overline{V}_{gj}$ is instead a **primary unknown** at every edge, and Eq. (2.13) is its residual:
an algebraic constraint with no time derivative, solved together with the other equations by Newton's method.

### EPRI drift-flux correlation

$C_0$ and $V_{gj}$ come from the EPRI full-range correlation of Chexal and Lellouche [[10](#ref10)], Section 3,
implemented in [EPRIDriftFlux.C](../../src/closures/EPRIDriftFlux.C). In SI units, with
$Re_k = \rho_k j_k D_h / \mu_k$ and the signed superficial velocities $j_g = \alpha v_g$, $j_l = (1-\alpha) v_l$:

$$
C_0 = \frac{L}{K_0 + (1 - K_0)\,\alpha^{r}}, \qquad
L = \frac{1 - e^{-C_1 \alpha}}{1 - e^{-C_1}}, \qquad
C_1 = \frac{4 p_{crit}^2}{p\,(p_{crit} - p)} ,
\tag{2.14}
$$

$$
K_0 = B_1 + (1 - B_1)\left(\frac{\rho_g}{\rho_l}\right)^{1/4}, \qquad
r = \frac{1 + 1.57\,\rho_g/\rho_l}{1 - B_1}, \qquad
B_1 = \min\left(0.8,\ \frac{1}{1 + e^{-Re/60000}}\right) ,
\tag{2.15}
$$

$$
V_{gj} = 1.41\left[\frac{(\rho_l - \rho_g)\,\sigma g}{\rho_l^2}\right]^{1/4} C_2\, C_3\, C_4\, (1 - \alpha)^{K_1} .
\tag{2.16}
$$

$Re$ is $Re_g$ if $Re_g > Re_l$ or $Re_g < 0$, and $Re_l$ otherwise. The factors $C_2$ (density ratio),
$C_3$ (liquid Reynolds number; $C_3'$ for downflow), $C_4$ (pipe diameter), and the exponent $K_1$ are given in
[[10](#ref10)] and in the comments of `EPRIDriftFlux.C`. The following points differ from, or add to, the report:

- **Flow direction.** The correlation is defined with upward as positive. For `orientation = vertical_down`, the
  superficial velocities are flipped before the call and $V_{gj}$ is flipped back afterward.
- **Counter-current flow.** The report's counter-current branch is not implemented. It has two void fraction
  solutions below the CCFL line and none beyond it. If counter-current flow occurs (e.g., from a numerical overshoot),
  the correlation is evaluated at the two nearest co-current points, $(j_l, 0)$ and $(0, j_g)$, and the results are
  blended with weights $\lvert j_l \rvert / (\lvert j_l \rvert + \lvert j_g \rvert)$ and
  $\lvert j_g \rvert / (\lvert j_l \rvert + \lvert j_g \rvert)$.
  This keeps $C_0$ and $V_{gj}$ continuous across all flow quadrants. It is a numerical extension, not a fit to data.
- **Void fraction limit.** $C_0 \to 0$ as $\alpha \to 0$, which would make the gas velocity independent of the
  liquid velocity. The correlation is therefore evaluated with $\alpha$ limited to
  $[\alpha_{lim},\ 1 - \alpha_{lim}]$, with $\alpha_{lim} = 0.01$ by default (`alpha_limit`).
- **Safeguards.** $p$ is limited to $(10^{-6}, 1 - 10^{-6})\,p_{crit}$, $\rho_g/\rho_l \ge 10^{-10}$, and
  $V_{gj} \le 100$ m/s. The product $C_2 C_3' C_4$ can become unphysically large for large $D_h$ at high
  $\lvert Re_l \rvert$, and the cap keeps the Newton solve out of trouble.

For air–water problems, $p_{crit}$ (`critical_pressure`) and $\sigma$ (`surface_tension`) are input parameters,
with default values for water.

### Wall friction

The two-phase frictional pressure gradient follows RELAP5/MOD3 [[11](#ref11), Eqs. (3.3-163)–(3.3-174)], written with
the superficial velocities ([WallFriction.C](../../src/closures/WallFriction.C)):

$$
\left(\frac{dp}{dx}\right)_{f} = \pm\frac{f_l \rho_l j_l^2 + C\sqrt{f_l \rho_l j_l^2\, f_g \rho_g j_g^2} + f_g \rho_g j_g^2}{2 D_h} ,
\tag{2.17}
$$

with the sign of the mixture mass flux $G = \rho_l j_l + \rho_g j_g$, and

$$
C = \max\left(2,\ -2 + f_1 T_1\right), \qquad
f_1 = 28 - 0.3\sqrt{\lvert G \rvert}, \qquad
T_1 = \exp\left[-\frac{(\log_{10}\lambda + 2.5)^2}{2.4 - 10^{-4}\lvert G \rvert}\right], \qquad
\lambda = \frac{\rho_g}{\rho_l}\left(\frac{\mu_l}{\mu_g}\right)^{0.2} .
\tag{2.18}
$$

$f_k$ is the single-phase Darcy friction factor at $Re_k$:

- laminar, $64/Re$, for $Re \le 2200$;
- turbulent, Zigrang–Sylvester [[12](#ref12)], for $Re \ge 3000$:
  $1/\sqrt{f} = -2\log_{10}\left[\frac{\varepsilon/D_h}{3.7} + \frac{2.51}{Re}\left(1.14 - 2\log_{10}\left(\frac{\varepsilon}{D_h} + \frac{21.25}{Re^{0.9}}\right)\right)\right]$;
- interpolated in between.

Eq. (2.17) reduces to the single-phase result for $j_g = 0$ or $j_l = 0$, so no flow regime map is needed. It also
has no singularity as $\alpha \to 1$. Several typos in the printed sources are corrected in the code; the comments in
`WallFriction.C` document each one.

### Discretization

The DFM uses the same staggered grid as Chapter 1: $p$, $\alpha$, $T$ at cell centers, and $v_m$, $\overline{V}_{gj}$
at edges. The spatial discretization is first order. It is Eqs. (28)–(31) of [[5](#ref5)] with $\Gamma_g = 0$, which
also gives the second-order extension of this model.

- **Mass and energy fluxes** are upwinded. The terms carried by $v_m$ ($\rho_m v_m$, $\alpha\rho_g v_m$, $\rho_m h_m v_m$)
  are upwinded with the sign of $v_m$. The drift terms ($\frac{\alpha\rho_g\rho_l}{\rho_m}\overline{V}_{gj}$ and its
  energy counterpart) are upwinded *separately*, with the sign of $\overline{V}_{gj}$.
- **Momentum equation** at edge $i+1/2$: upwinded advection, $(p_{i+1} - p_i)/\Delta x$, the average of the two
  adjacent cells for friction and gravity, and a central difference of the cell values for the drift term.
- **Energy equation**: the pressure gradient in the $[\,\cdot\,]\,\partial p/\partial x$ term is a central difference
  $(p_{i+1} - p_{i-1})/(2\Delta x)$. The bracket uses cell averages of $v_m$ and $\overline{V}_{gj}$.
  The residual is scaled by $10^{-6}$.
- **Friction** is evaluated with cell-averaged superficial velocities. The EPRI correlation and Eq. (2.13) are
  evaluated at the edges, with scalar properties averaged from the two adjacent cells.

### Boundary conditions

- **Inlet** (first edge): the phasic mass fluxes are given, either as `G_l_inlet` and `G_g_inlet`, or as superficial
  velocities `j_l_inlet` and `j_g_inlet`, which are converted using the densities at `T_inlet`. The inlet edge
  carries the given mass and energy fluxes, and $v_m$ is fixed to $(G_l + G_g)/\rho_m$. The inlet pressure used for
  the properties is extrapolated from the first two cells, $\frac{3}{2}p_1 - \frac{1}{2}p_2$.
- **Outlet** (last edge): the pressure `p_outlet` is given, and the momentum equation uses the half-cell gradient
  $2\,(p_\text{out} - p_n)/\Delta x$. Fluid entering through the outlet (back flow) has the void fraction of the last
  cell and the temperature `T_inlet`.
- $x$ is along the pipe and the pipe is vertical. `orientation` sets whether $+x$ points up or down. In the code,
  the gravity term is stored as `_gx` $= -g_x$, i.e., positive when gravity decelerates flow in $+x$.

<!-- ## 2.5 Where things are in the code

| Item | Location |
|---|---|
| Linearized EOS, Eq. (2.1) | [LinearizedFluid.C](../../src/properties/LinearizedFluid.C) |
| 4E1P equations, both momentum forms, drag | `EdgeBase4E1P::assembleMomentumRHS()`, `interfacial_drag()` in [FourEqnOneP.C](../../src/physics_models/4E1P/FourEqnOneP.C) |
| 4E1P/6E1P problem definitions | `makeProblemConfig()` in each model's `.C` file |
| 6E1P energy equations, Eqs. (2.6)–(2.7) | `Cell6E1P_IsoT::*EnergyTranRes*()` in [SixEqnOneP_IsoT.h](../../include/physics_models/6E1P/SixEqnOneP_IsoT.h); `*EnergyRHS()`, `interfacialHeatTransfer()` in [SixEqnOneP_IsoT.C](../../src/physics_models/6E1P/SixEqnOneP_IsoT.C) |
| 6E1P model constants ($C_d$, $r_p$, $H$, bounds) | `Model6E1P_IsoT` in [SixEqnOneP_IsoT.h](../../include/physics_models/6E1P/SixEqnOneP_IsoT.h) |
| DFM equations and boundary conditions | `updateFluxes()`, `momentumEquation()`, `computeSpatialRes()` in [DriftFluxModel.C](../../src/physics_models/DFM/DriftFluxModel.C) |
| EPRI drift-flux correlation | [EPRIDriftFlux.C](../../src/closures/EPRIDriftFlux.C), unit tests in [EPRIDriftFluxTest.C](../../unit/src/EPRIDriftFluxTest.C) |
| Two-phase wall friction | [WallFriction.C](../../src/closures/WallFriction.C) | -->

## References

<a id="ref1"></a>[1] L. Zou, H. Zhao, H. Zhang, "Solving phase appearance/disappearance two-phase flow problems with high resolution
staggered grid and fully implicit schemes by the Jacobian-free Newton–Krylov method,"
*Computers & Fluids* 129 (2016) 179–188.

<a id="ref2"></a>[2] L. Zou, H. Zhao, H. Zhang, "Implicitly solving phase appearance and disappearance problems using two-fluid
six-equation model," *Progress in Nuclear Energy* 88 (2016) 198–210.

<a id="ref3"></a>[3] L. Zou, H. Zhao, H. Zhang, "Application of Jacobian-free Newton–Krylov method in implicitly solving two-fluid
six-equation two-phase flow problems: Implementation, validation and benchmark,"
*Nuclear Engineering and Design* 300 (2016) 268–281.

<a id="ref4"></a>[4] L. Zou, H. Zhao, H. Zhang, "Numerical implementation, verification and validation of two-phase flow
four-equation drift flux model with Jacobian-free Newton–Krylov method,"
*Annals of Nuclear Energy* 87 (2016) 707–719.

<a id="ref5"></a>[5] L. Zou, H. Zhao, H. Zhang, "Application of high-order numerical schemes and Newton-Krylov method to two-phase
drift-flux model," *Progress in Nuclear Energy* 100 (2017) 427–438.

<a id="ref6"></a>[6] R. W. Lyczkowski, D. Gidaspow, C. W. Solbrig, E. D. Hughes, "Characteristics and Stability Analyses of
Transient One-Dimensional Two-Phase Flow Equations and Their Finite Difference Approximations," 1975 Winter Annual
Meeting of the ASME, Houston, TX, November 30 – December 4, 1975.

<a id="ref7"></a>[7] R. W. Lyczkowski, D. Gidaspow, C. W. Solbrig, E. D. Hughes, "Characteristics and Stability Analyses of
Transient One-Dimensional Two-Phase Flow Equations and Their Finite Difference Approximations,"
*Nuclear Science and Engineering* 66 (1978) 378–396.

<a id="ref8"></a>[8] H. Städtke, *Gasdynamic Aspects of Two-Phase Flow: Hyperbolicity, Wave Propagation Phenomena, and Related
Numerical Methods*, Wiley-VCH, 2006.

<a id="ref9"></a>[9] M. Ishii, "One-dimensional drift-flux model and constitutive equations for relative motion between phases in
various two-phase flow regimes," ANL-77-47, Argonne National Laboratory, 1977.

<a id="ref10"></a>[10] B. Chexal et al., "A Full-Range Drift-Flux Correlation for Vertical Flows (Revision 1),"
EPRI NP-3989-SR, Electric Power Research Institute, 1986.

<a id="ref11"></a>[11] U.S. NRC, *RELAP5/MOD3 Code Manual, Volume 1: Code Structure, System Models, and Solution Methods*,
NUREG/CR-5535, INEL-95/0174, 1995.

<a id="ref12"></a>[12] D. J. Zigrang, N. D. Sylvester, "A review of explicit friction factor equations,"
*Journal of Energy Resources Technology* 107 (1985) 280–283.
