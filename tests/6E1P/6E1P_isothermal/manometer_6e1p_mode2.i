!include manometer_6e1p.i

[System]
  [manometer]
    momentum_form = full
  []
[]

###############################################################################
# Comments: convergence is not as good as mode 1. All 600 steps complete, but
#   with repeated time-step cuts (about 225 failed nonlinear solves, vs. a single
#   cut in mode 1); even the very first step needs several cuts.
#   The vanished-phase momentum equation in the full form has only the (floored)
#   interfacial drag as a meaningful term, so its rows are tiny and nearly
#   singular, and Newton stalls (line search fails). This is the same behavior as
#   in the 4E1P model (see manometer_4e1p_mode2.i). The remedies tried there
#   (PETSc options, smoothing, larger INT_AREA_ALPHA_MIN) have not been tried here.
###############################################################################
