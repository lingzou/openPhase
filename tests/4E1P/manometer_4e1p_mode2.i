!include manometer_4e1p.i

[System]
  [manometer]
    momentum_form = full
  []
[]

###############################################################################
# Comments: convergence is not as good as mode 1 (about 2x the nonlinear
#   iterations and some time-step cuts, but all steps complete).
#   The vanished-phase momentum equation in the full form has only the (floored)
#   interfacial drag as a meaningful term, so its rows are tiny and nearly
#   singular, and Newton stalls at times.
#   PETSc options (LU, line search, tolerances) and smoothing the upwind/limiter
#   switches did not help. A larger INT_DRAG_ALPHA_MIN (1e-3) does help, but at
#   some cost to mode 1 and to the single-phase cases.
###############################################################################
