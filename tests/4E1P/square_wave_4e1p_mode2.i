# This problem is intentionally designed to be underdetermined: the vanished phase momentum equation,
# and therefore singular: there is a row of zero for the vanished phase momentum equation.
# See more comments at the end.


!include square_wave_4e1p.i

[System]
  [square_wave]
    momentum_form = full
  []
[]

[Executioner]
  petsc_options_iname = '-pc_factor_shift_type -pc_factor_shift_amount'
  petsc_options_value = 'nonzero 1e-8'
[]

###############################################################################
# Comments: This case sees the most convergence degradation
#   1. Either 1-st or 2-nd order spatial, zero-pivot issue appears, which is
#      resolved by the additional PETSc options.
#      Reason: no interfacial drag in this problem, so all terms of the vanished
#      phase momentum equation are multiplied by alpha (or 1-alpha) = 0, i.e.,
#      the equation is 0 = 0 and its velocity is undetermined.
#   2. 1-st order results are as good.
#   3. 2-nd order results on p and v are questionable (can this be TVD issue?).
###############################################################################
