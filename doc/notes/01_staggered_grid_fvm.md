# 1. Staggered-Grid Finite Volume Method

This chapter describes the spatial and temporal discretization shared by the two-phase flow models in openPhase.
The method is first-order donor-cell upwinding on a staggered grid, the same arrangement used by many existing codes. It is extended to high resolution by piecewise-linear reconstruction
with a slope limiter, and integrated in time with fully implicit BDF1 or BDF2 schemes [[1](#ref1), [2](#ref2)].

The four-equation, single-pressure model (4E1P) is used as the example throughout:
two phasic mass equations and two phasic momentum equations, with no energy equations.
The same ingredients are used by the 6E1P and drift-flux models, which are described in
[Chapter 2](02_two_phase_models.md).

**Contents**

- [1.1 Governing equations](#11-governing-equations)
- [1.2 Staggered grid arrangement](#12-staggered-grid-arrangement)
- [1.3 First-order upwind discretization](#13-first-order-upwind-discretization)
- [1.4 High-resolution discretization](#14-high-resolution-discretization)
- [1.5 Slope limiters](#15-slope-limiters)
- [1.6 Boundary treatment](#16-boundary-treatment)
- [1.7 Time integration and the nonlinear system](#17-time-integration-and-the-nonlinear-system)
<!-- - [1.8 Where things are in the code](#18-where-things-are-in-the-code) -->
- [References](#references)

---

## 1.1 Governing equations

For each phase $k \in \lbrace l, g \rbrace$, the mass equation is written in conservative form,

$$
\frac{\partial (\alpha_k \rho_k)}{\partial t} + \frac{\partial (\alpha_k \rho_k u_k)}{\partial x} = 0 ,
\tag{1.1}
$$

and the momentum equation in the non-conservative ("motion") form [[1](#ref1)],

$$
\frac{\partial u_k}{\partial t} + u_k \frac{\partial u_k}{\partial x} + \frac{1}{\rho_k}\frac{\partial p}{\partial x}
- g_x + \frac{F_{k}}{\alpha_k \rho_k} = 0 ,
\tag{1.2}
$$

where $F_k$ is the interfacial drag force per unit volume acting on phase $k$ (see Chapter 2).
The unknowns are $\mathbf{U} = [p, \alpha, u_l, u_g]^T$. The densities are given by the equation of state,
$\rho_k = \rho_k(p)$, at a fixed temperature.
openPhase also supports the "full" form of the momentum equation [[2](#ref2)], i.e., Eq. (1.2) multiplied by
$\alpha_k \rho_k$.

$$
\alpha_k \rho_k \frac{\partial u_k}{\partial t} + \alpha_k \rho_k u_k \frac{\partial u_k}{\partial x} + \alpha_k \frac{\partial p}{\partial x}
- \alpha_k \rho_k g_x + F_{k} = 0 ,
\tag{1.3}
$$

It is selected with `momentum_form = full` (the `*_mode2.i` test inputs).
The discretization below applies to both forms. The two forms differ only in how the terms are weighted.
The two forms are equivalent when $\alpha_k$ is away from 0 and 1.
When there is an absent phase, the two forms give slightly different results and also affect the convergence of Newton's method.

## 1.2 Staggered grid arrangement

Scalar variables ($p$, $\alpha$, and therefore $\rho_k$) are stored at cell centers $i$.
Velocities are stored at cell edges $i \pm 1/2$.
Each equation is integrated over its own control volume:

- **mass equations** over the cell $[x_{i-1/2}, x_{i+1/2}]$, centered at the scalar node $i$;
- **momentum equations** over the staggered volume $[x_i, x_{i+1}]$, centered at the velocity node $i+1/2$.

```
          i-1/2            i            i+1/2           i+1           i+3/2
   ---------|--------------o--------------|--------------o--------------|---------
           u_k          p, alpha         u_k          p, alpha         u_k
                         rho_k                         rho_k

            |<------ mass CV of cell i --->|

                           |<-----  momentum CV of  ---->|
                                     edge i+1/2
```

Two features of this arrangement:

1. The staggered-grid arrangement of pressure and velocity prevents the pressure checkerboard issue.
   Co-located grids need special interpolation to avoid it.
2. The use of upwind method to evaluate flux terms at cell boundary does not require the equation system to be strictly hyperbolic (well-posed),
   so no extra regularization terms (e.g., virtual mass) are needed to obtain a solution.
   The underlying two-fluid model is still ill-posed, however. On practical meshes, the numerical diffusion of the
   upwind-based scheme keeps the solution bounded. On fine enough meshes, the solution blows up
   (see the water faucet refinement study in [Section 3.3](03_example_cases.md#mesh-refinement-the-void-fraction-blows-up)).

In the code, the unknowns are interleaved edge-by-edge and cell-by-cell
(see the comment block in [FourEqnOneP.C](../../src/physics_models/4E1P/FourEqnOneP.C)):

```
     cell 0       1         2                            n-1
   |---------|---------|---------|---------|---------|---------|
   0    2    4    6                                            4n
   1    3    5    7                                            4n+1
  u_l  alpha
  u_g  p
```

A non-periodic domain with $n$ cells has $n+1$ edges, i.e., $4n+2$ unknowns. A periodic domain has
$n$ edges, because the first and last edges are the same.

## 1.3 First-order upwind discretization

### Mass equations

Integrating Eq. (1.1) over cell $i$ gives the semi-discrete form

$$
\frac{d (\alpha_k \rho_k)_i}{dt} + \frac{(\alpha_k \rho_k u_k)^{\ast}_{i+1/2} - (\alpha_k \rho_k u_k)^{\ast}_{i-1/2}}{\Delta x} = 0 ,
\tag{1.3}
$$

where the edge mass flux uses the edge velocity and the donor-cell (upwind) value of $\alpha_k \rho_k$:

```math
(\alpha_k \rho_k u_k)^{\ast}_{i+1/2} = u_{k,i+1/2}
\begin{cases}
  \alpha_{k,i}\,\rho_{k,i}       & \text{if } u_{k,i+1/2} > 0 \\
  \alpha_{k,i+1}\,\rho_{k,i+1}   & \text{otherwise}
\end{cases}
\tag{1.4}
```

Each phase is upwinded with its own velocity, so in counter-current flow the two phases take their donor values
from opposite cells.

### Momentum equations

On the momentum control volume of edge $i+1/2$, the advection term is also upwinded,
using the neighboring edge velocities:

```math
u_k \frac{\partial u_k}{\partial x}\bigg|_{i+1/2} = \frac{u_{k,i+1/2}}{\Delta x}
\begin{cases}
  u_{k,i+1/2} - u_{k,i-1/2}  & \text{if } u_{k,i+1/2} > 0 \\
  u_{k,i+3/2} - u_{k,i+1/2}  & \text{otherwise}
\end{cases}
\tag{1.5}
```

The pressure gradient is the central difference of the two neighboring cells,

$$
\frac{\partial p}{\partial x}\bigg|_{i+1/2} = \frac{p_{i+1} - p_i}{\Delta x} .
\tag{1.6}
$$

Scalar quantities needed at the edge (void fraction, densities) are arithmetic averages of the two adjacent cells,
e.g., $\bar{\alpha}_{i+1/2} = \frac{1}{2}(\alpha_i + \alpha_{i+1})$. The gravity term is computed as the average of the
cell values of $\alpha_k \rho_k g_x$, and then divided by the edge value of $\alpha_k \rho_k$. This way, the gravity
vector $g_x$ can change from cell to cell, as in the manometer problem.

When phase $k$ disappears, $\alpha_k \to 0$, and the terms divided by $\alpha_k$ in Eq. (1.2) become singular.
The edge volume fraction in those denominators is therefore bounded from below,

$$
\alpha^{\ast}_{k,i+1/2} = \max\left(\bar{\alpha}_{k,i+1/2},\ \alpha_{\min}\right), \qquad \alpha_{\min} = 10^{-6} .
\tag{1.7}
$$

With this bound, the momentum equation of a vanishing phase stays well defined without a cut-off on $\alpha$ itself.
The velocity of the vanishing phase is then controlled by the interfacial drag.
See [[1](#ref1), Sec. 3.2] and [[2](#ref2)] for the motivation.
Without such a treatment, the velocity of the absent phase becomes unphysically large and causes artificial
pressure jumps.

## 1.4 High-resolution discretization

The first-order scheme is very diffusive. For example, a void fraction front is smeared over many cells.
Following the approach of Stelling and Duinmeijer for shallow-water equations [[3](#ref3)], the scheme is
upgraded by replacing every *donor value* in Eqs. (1.4) and (1.5) with a *reconstructed value* at the edge where it
is needed. The structure of the scheme (control volumes, upwinding direction, pressure gradient) stays the same.

### Cell variables

In each cell, $\alpha$ and $p$ are reconstructed as piecewise-linear functions (Section 1.5), which gives values at
the west and east ends of the cell. The phasic densities at those points come from the equation of state at the
reconstructed pressure, $\rho_k^{\pm} = \rho_k(p^{\pm})$, not from reconstructing $\rho_k$ directly.
The mass flux, Eq. (1.4), becomes

```math
(\alpha_k \rho_k u_k)^{\ast}_{i+1/2} = u_{k,i+1/2}
\begin{cases}
  \alpha^{-}_{k,i+1/2}\,\rho^{-}_{k,i+1/2}  & \text{if } u_{k,i+1/2} > 0 \\
  \alpha^{+}_{k,i+1/2}\,\rho^{+}_{k,i+1/2}  & \text{otherwise}
\end{cases}
\tag{1.8}
```

Here $(\cdot)^{-}_{i+1/2}$ is the reconstructed value just west of edge $i+1/2$ (the east end of cell $i$), and
$(\cdot)^{+}_{i+1/2}$ is the value just east of it (the west end of cell $i+1$).
See figure 1.1 below and more details on slope limiter in the next subsection.

![Linear reconstruction of cell values](figures/linear_reconstruction.png)

*Figure 1.1. Linear reconstructin of cell values.*

### Edge variables

The velocities are reconstructed in the same way, treating each momentum control volume as a "cell" whose
neighbors are the adjacent edges. This gives $u_k^{\pm}$ at the cell centers. The advection term, Eq. (1.5),
becomes

```math
u_k \frac{\partial u_k}{\partial x}\bigg|_{i+1/2} = \frac{u_{k,i+1/2}}{\Delta x}
\begin{cases}
  u^{-}_{k,i+1} - u^{-}_{k,i}  & \text{if } u_{k,i+1/2} > 0 \\
  u^{+}_{k,i+1} - u^{+}_{k,i}  & \text{otherwise}
\end{cases}
\tag{1.9}
```

where, for example, $u^{-}_{k,i+1}$ is the reconstructed velocity of edge $i+1/2$ evaluated at its east end, $x_{i+1}$.

The pressure gradient, Eq. (1.6), and the edge-averaged scalars are **not** reconstructed. They are already
second-order accurate central differences and averages.

> [!NOTE]
> Reconstruction is done inside every residual evaluation, so it is part of the nonlinear system
> (Section 1.7). It widens the stencil: the residual of cell $i$ depends on cells $i-2, \dots, i+2$, and the residual
> of edge $i+1/2$ depends on edges $i-3/2, \dots, i+5/2$.

## 1.5 Slope limiters

This section follows the graphical interpretation of slope limiters in [[4](#ref4)], which is built on
Berger et al. [[5](#ref5)]. It is equivalent to the classical Sweby diagram [[6](#ref6)], but expressed with a
variable that has a direct geometric meaning.

### Setting

Consider three neighboring cell averages $U_{i-1}$, $U_i$, $U_{i+1}$ on a uniform mesh.
To keep cell $i$ conservative, the reconstructed linear function must pass through $(x_i, U_i)$.
The only free parameter is its slope $s$. Picture a bar pinned at its center that can be rotated.
Define the differences

$$
\Delta_- = U_i - U_{i-1}, \qquad \Delta_+ = U_{i+1} - U_i, \qquad \Delta_t = \Delta_- + \Delta_+ = U_{i+1} - U_{i-1} ,
\tag{1.10}
$$

and the **location indicator**

$$
f = \frac{\Delta_-}{\Delta_t} .
\tag{1.11}
$$

$f$ says where $U_i$ sits between its neighbors. If the data are monotone (increasing or decreasing), then
$0 \le f \le 1$. Any other value means $U_i$ is a local extremum. The classical indicator
$r = \Delta_- / \Delta_+$ is related by $r = f/(1-f)$.

All slopes are normalized by the **reference slope**, the slope of the line joining the two neighbors:

$$
s_R = \frac{U_{i+1} - U_{i-1}}{x_{i+1} - x_{i-1}} = \frac{\Delta_t}{2\Delta x}, \qquad \phi = \frac{s}{s_R} .
\tag{1.12}
$$

A slope limiter is then simply a function $\phi(f)$. Four bounding lines through $(x_i, U_i)$ play the key role:

| Line | Slope | Normalized slope $\phi$ |
|---|---|---|
| through $U_{i-1}$ | $s_- = \Delta_-/\Delta x$ | $2f$ |
| through $U_{i+1}$ | $s_+ = \Delta_+/\Delta x$ | $2(1-f)$ |
| west end of cell reaches $U_{i-1}$ | $2 s_-$ | $4f$ |
| east end of cell reaches $U_{i+1}$ | $2 s_+$ | $4(1-f)$ |

### TVD rule

1. At a local extremum ($f < 0$ or $f > 1$), the slope must be zero: $\phi = 0$.
2. For monotone data ($0 \le f \le 1$), the slope must have the same sign as the data,
   and the reconstructed edge values must not go beyond the neighboring cell averages.
   In other words, the line must not be steeper than the $4f$ and $4(1-f)$ lines.

Together:

```math
\begin{cases}
  0 \le \phi(f) \le \min\left(4f,\ 4(1-f)\right) & \text{for } 0 \le f \le 1 \\
  \phi(f) = 0 & \text{otherwise}
\end{cases}
\tag{1.13}
```

### High-resolution TVD rule

To also be second-order accurate in smooth regions, the slope must stay within a narrower band:

> **High-resolution TVD slopes must lie between the two smallest of the four bounding slopes.**

The lower bound of this region is minmod and the upper bound is superbee. All such limiters pass through
$\phi(1/2) = 1$, which means linear data are reconstructed exactly. A limiter is *symmetric* if
$\phi(f) = \phi(1-f)$. Many popular limiters are symmetric, but symmetry is not required.

![TVD and high-resolution TVD regions on the phi-f diagram, and several symmetric limiters](figures/slope_limiters_phi_f.png)

*Figure 1.2. (a) The TVD region (gray) and the high-resolution TVD region (orange) on the $\phi$–$f$ diagram.
(b) Several symmetric high-resolution limiters. Generated by
[`scripts/plot_slope_limiters.py`](scripts/plot_slope_limiters.py).*

| Limiter | $\phi(f)$ for $0 \le f \le 1$ |
|---|---|
| minmod | $\min\left[2f,\ 2(1-f)\right]$ |
| superbee | $\max\left[\min(4f,\ 2(1-f)),\ \min(2f,\ 4(1-f))\right]$ |
| MC (Barth–Jespersen) | $\min\left[1,\ 4f,\ 4(1-f)\right]$ |
| van Leer | $4f(1-f)$ |
| van Albada | $\dfrac{2f(1-f)}{f^2 + (1-f)^2}$ |
| sin [[5](#ref5)] | $\sin(\pi f)$ |

<!-- ### What openPhase uses

openPhase uses the **van Albada** limiter in the form of Berger et al. [[5](#ref5), Eq. (10)].
With $\phi$ known, the reconstructed values at the west and east ends of cell $i$ are

$$
U_i^{\mp} = U_i \mp \frac{\Delta x}{2}\, \phi\, s_R = U_i \mp \frac{\phi}{4}\left(U_{i+1} - U_{i-1}\right) .
\tag{1.14}
$$

The implementation in `UTILS::linearReconstruction()` ([openPhase_utils.C](../../src/utils/openPhase_utils.C)) is:

```cpp
Real wf = 0.0;
if ((u_E - u_P)*(u_P - u_W) > 0.0)    // u_P is in between u_W and u_E, i.e., not a local extremum
  if (std::fabs(u_E - u_W) > 1.e-10)  // The difference is large enough, so reconstruction is meaningful
  {
    Real f = (u_P - u_W) / (u_E - u_W);
    wf = 2.0 * f * (1.0 - f) / ((1.0 - f) * (1.0 - f) + f * f);
  }
u_west = u_P - 0.25 * wf * (u_E - u_W);
u_east = u_P + 0.25 * wf * (u_E - u_W);
```

This is the same limiter as the $r$-form used in [[1](#ref1), Eq. (14)],
$\phi(r) = (r + r^2)/(1 + r^2)$ with slope $\phi(r)\,\Delta_+/\Delta x$.
Substituting $r = f/(1-f)$ and $\Delta_+ = (1-f)\Delta_t$ recovers Eq. (1.14).
Two details of the implementation are worth noting:

- The test `(u_E - u_P)*(u_P - u_W) > 0` excludes $f \le 0$ and $f \ge 1$, which enforces TVD rule 1.
  It also gives $\phi = 0$ when either neighbor equals $U_i$. This matters at boundaries with a
  zero-gradient ghost value (Section 1.6).
- If $\lvert U_{i+1} - U_{i-1} \rvert < 10^{-10}$, the reconstruction falls back to first order.
  This avoids dividing by a vanishing $\Delta_t$, e.g., in uniform-flow regions. -->

> [!NOTE]
> **Non-uniform meshes.** On a non-uniform mesh, the four bounding lines and the reference slope depend on the
> stretching ratios $a = \Delta x_{i-1}/\Delta x_i$ and $b = \Delta x_{i+1}/\Delta x_i$. Ref. [[4](#ref4)]
> conjectures that the same "two smallest slopes" rule still defines the high-resolution TVD region.
> openPhase currently uses uniform meshes only.

> [!NOTE]
> **WENO.** Third- and fifth-order WENO reconstructions (`UTILS::WENOReconstruction()`, `UTILS::WENO5Reconstruction()`)
> are also implemented, but only the scalar advection test problem ([Advection.C](../../src/physics_models/simple_problems/Advection.C))
> uses them, for comparison. WENO3 did not show a clear advantage over the TVD scheme. WENO5 is very accurate for
> smooth profiles, but can oscillate near discontinuities with BDF2 and large time steps.

## 1.6 Boundary treatment

Two kinds of boundaries are supported at each end of a non-periodic domain. The boundary itself is always an
**edge**, so the boundary values enter through the edge mass fluxes and the edge momentum equations.

### Velocity boundary edge

The phasic velocities are prescribed: the momentum equations at this edge are replaced by
$u_{k} - u_{k,\text{bc}} = 0$. The mass flux uses the prescribed void fraction $\alpha_\text{bc}$ and the
density at the pressure of the adjacent cell. For second order, the reconstructed pressure at the boundary side
of that cell is used:

$$
(\alpha_k \rho_k u_k)^{\ast}_\text{bc} = \alpha_{k,\text{bc}}\ \rho_k(p_\text{adj})\ u_{k,\text{bc}} .
\tag{1.15}
$$

This boundary is intended for inlets and closed ends ($u_{k,\text{bc}} = 0$).

### Pressure boundary edge

The pressure $p_\text{bc}$ and void fraction $\alpha_\text{bc}$ are prescribed outside the domain, and the momentum
equations are solved at the boundary edge:

- **Pressure gradient** over the half cell between the boundary and the first cell center, e.g., at the west end,
  $\partial p / \partial x \approx 2\,(p_1 - p_\text{bc})/\Delta x$.
- **Advection** is upwinded from the interior edge when the flow leaves the domain. It is set to zero (zero gradient)
  when the flow enters. The advection term at pressure boundaries is always first order.
- **Gravity** is taken from the adjacent cell.
- **Mass flux** is upwinded as in Eq. (1.4). When the flow enters, the outside state is $\alpha_\text{bc}$ and
  $\rho_k(p_\text{bc})$.

### Ghost values for reconstruction

Reconstructing the first and last cells needs a neighbor value outside the domain. Each boundary chooses one of
three options independently for $p$ and $\alpha$ (`BndryConfig4E1P::Ghost`):

| Option | Ghost value | Effect |
|---|---|---|
| `BC_VALUE` | the boundary value ($p_\text{bc}$ or $\alpha_\text{bc}$) | uses boundary data, e.g., a fixed outlet pressure |
| `ZERO_GRADIENT` | the value of the adjacent cell | gives $\phi = 0$, so the boundary cell is first order |
| `UPWIND` | adjacent cell value for outflow, boundary value for inflow | switches with the liquid velocity at the boundary edge |

For the edge velocities, the ghost value is linearly extrapolated, $u_{k,W} = 2u_{k,0} - u_{k,1}$.
This makes $f = 1/2$ and $\phi = 1$, i.e., the slope at the boundary edge is the one-sided difference.
For periodic domains, all neighbors simply wrap around.

As an example, the water faucet problem uses a velocity inlet at the top (`ZERO_GRADIENT` for $p$, `BC_VALUE` for
$\alpha$) and a pressure outlet at the bottom (`BC_VALUE` for $p$, `UPWIND` for $\alpha$).

## 1.7 Time integration and the nonlinear system

All spatial terms are evaluated at the new time level (fully implicit). Write the semi-discrete system as

$$
\frac{d \mathbf{X}(\mathbf{U})}{dt} + \mathbf{g}(\mathbf{U}) = 0 ,
\tag{1.16}
$$

where $\mathbf{X}$ contains the time-differentiated quantities. In each cell these are $(1-\alpha)\rho_l$ and
$\alpha \rho_g$. At each edge they are $u_l$ and $u_g$ (weighted by $\alpha_k \rho_k$ in the "full" momentum form).
$\mathbf{g}(\mathbf{U})$ holds all flux and source terms.

**BDF1** (implicit Euler):

$$
\frac{\mathbf{X}^{n+1} - \mathbf{X}^{n}}{\Delta t} + \mathbf{g}(\mathbf{U}^{n+1}) = 0 .
\tag{1.17}
$$

**BDF2** with variable step size, where $r = \Delta t^{n} / \Delta t^{n-1}$:

$$
\frac{1 + 2r}{(1 + r)\,\Delta t}\mathbf{X}^{n+1} - \frac{1 + r}{\Delta t}\mathbf{X}^{n}
+ \frac{r^2}{(1 + r)\,\Delta t}\mathbf{X}^{n-1} + \mathbf{g}(\mathbf{U}^{n+1}) = 0 .
\tag{1.18}
$$

For a constant step ($r = 1$), this reduces to the familiar
$\left(\frac{3}{2}\mathbf{X}^{n+1} - 2\mathbf{X}^{n} + \frac{1}{2}\mathbf{X}^{n-1}\right)/\Delta t$.
The first time step always uses BDF1. The scheme is selected with `scheme = implicit-euler` or `scheme = bdf2`
in the `[Executioner]` block.

> [!WARNING]
> BDF2 is not strongly stability preserving. Combined with the TVD spatial scheme, it can still produce small
> under- and overshoots near discontinuities, e.g., at a void fraction front with phase appearance or disappearance
> [[1](#ref1)]. Reducing the time step controls this.

The discretized equations form one nonlinear system $\mathbf{F}(\mathbf{U}) = 0$ for all unknowns. It is solved
with the Jacobian-free Newton–Krylov (JFNK) method through PETSc SNES, as in [[1](#ref1), [2](#ref2)]. Each residual
evaluation
([PETScAppInterface.C](../../src/base/PETScAppInterface.C)) proceeds as:

1. update cell and edge variables from the current Newton iterate $\mathbf{U}$;
2. reconstruct the cell and edge variables (second order only, Section 1.4);
3. compute the edge mass fluxes;
4. assemble $\mathbf{F} = \text{transient part} + \text{spatial part}$.

In each Newton iteration, the linear system is solved with a Krylov method without ever forming the Jacobian.
The Jacobian–vector products the Krylov method needs are approximated by finite differences of the residual,
$\mathbf{J}\mathbf{v} \approx [\mathbf{F}(\mathbf{U} + \epsilon\mathbf{v}) - \mathbf{F}(\mathbf{U})]/\epsilon$
(PETSc's `MatCreateSNESMF`). For preconditioning, an approximate Jacobian matrix is built by finite differences with
matrix coloring (`MatFDColoring`). Its sparsity pattern comes from the stencils listed by `getConnectedDOFs()`.
This matrix is used only to build the preconditioner, not as the Jacobian itself.

<!-- ## 1.8 Where things are in the code

| Concept | Location |
|---|---|
| Cell (scalar) and edge (velocity) data structures | `Cell4E1P`, `EdgeBase4E1P` in [FourEqnOneP.h](../../include/physics_models/4E1P/FourEqnOneP.h) |
| Mass fluxes, Eqs. (1.4) and (1.8) | `IntEdge4E1P::computeFluxes()`, `computeFluxes2nd()` |
| Momentum terms, Eqs. (1.5), (1.6), (1.9) | `IntEdge4E1P::computeRHS()`, `EdgeBase4E1P::assembleMomentumRHS()` |
| Boundary edges | `vBndryEdge4E1P`, `pWESTBndryEdge4E1P`, `pEASTBndryEdge4E1P` |
| Ghost values, reconstruction loop | `ghostValue()`, `FourEqnOneP::linearReconstruction()` in [FourEqnOneP.C](../../src/physics_models/4E1P/FourEqnOneP.C) |
| Slope limiter, Eq. (1.14); WENO | `UTILS::linearReconstruction()`, `UTILS::WENO*Reconstruction()` in [openPhase_utils.C](../../src/utils/openPhase_utils.C) |
| BDF2, Eq. (1.18) | `UTILS::BDF2_ddt()` in [openPhase_utils.C](../../src/utils/openPhase_utils.C) |
| Residual assembly, Newton solver | [PETScAppInterface.C](../../src/base/PETScAppInterface.C) |
| Scheme comparison on scalar advection | [Advection.C](../../src/physics_models/simple_problems/Advection.C), [tests/numerics/](../../tests/numerics/) | -->

## References

<a id="ref1"></a>[1] L. Zou, H. Zhao, H. Zhang, "Solving phase appearance/disappearance two-phase flow problems with high resolution
staggered grid and fully implicit schemes by the Jacobian-free Newton–Krylov method,"
*Computers & Fluids* 129 (2016) 179–188.

<a id="ref2"></a>[2] L. Zou, H. Zhao, H. Zhang, "Implicitly solving phase appearance and disappearance problems using two-fluid
six-equation model," *Progress in Nuclear Energy* 88 (2016) 198–210.

<a id="ref3"></a>[3] G. S. Stelling, S. P. A. Duinmeijer, "A staggered conservative scheme for every Froude number in rapidly varied
shallow water flows," *International Journal for Numerical Methods in Fluids* 43 (2003) 1329–1354.

<a id="ref4"></a>[4] L. Zou, "Understand slope limiter — graphically," arXiv preprint (2021).

<a id="ref5"></a>[5] M. Berger, M. J. Aftosmis, S. M. Murman, "Analysis of slope limiters on irregular grids,"
AIAA Paper 2005-0490, 43rd AIAA Aerospace Sciences Meeting, Reno, NV, 2005.

<a id="ref6"></a>[6] P. K. Sweby, "High resolution schemes using flux limiters for hyperbolic conservation laws,"
*SIAM Journal on Numerical Analysis* 21 (1984) 995–1011.
