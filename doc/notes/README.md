# openPhase Technical Notes

These notes summarize the numerical methods and physical models implemented in openPhase.
They are not a full theory manual. Each chapter covers one topic, explains how it is implemented in
the code, and points to the publications where it was first developed.

## Contents

1. [Staggered-grid finite volume method](01_staggered_grid_fvm.md)
   — grid arrangement, first-order upwind and high-resolution discretization, slope limiters,
   boundary treatment, time integration
2. [Two-phase flow models](02_two_phase_models.md)
   — fluid properties, 4E1P, 6E1P (isothermal), drift-flux model with the EPRI correlation and wall friction
3. [Example cases](03_example_cases.md)
   — scalar and void fraction advection, water faucet, manometer, sedimentation, single-phase flow with a vanishing
   phase, drift-flux upflow and downflow

## Notation

| Symbol | Meaning |
|---|---|
| $k$ | phase index, $k = l$ (liquid) or $g$ (gas) |
| $\alpha$ | void fraction (gas volume fraction); $\alpha_g = \alpha$, $\alpha_l = 1 - \alpha$ |
| $\rho_k$, $u_k$ | phasic density and velocity |
| $p$ | pressure (single pressure shared by both phases) |
| $g_x$ | gravitational acceleration projected onto the flow direction $x$ |
| $i$, $i \pm 1/2$ | cell-center index and cell-edge index |
| $\Delta x$ | cell size (uniform mesh) |
| $n$, $\Delta t$ | time-step index and time-step size |
| $(\cdot)^-_{i+1/2}$, $(\cdot)^+_{i+1/2}$ | reconstructed value just west (left) and just east (right) of point $i+1/2$ |

## Figures

Figures are kept in [`figures/`](figures/). The scripts that generate them are in [`scripts/`](scripts/).
