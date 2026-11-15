!include square_wave_4e1p.i

[System]
  [square_wave]
    momentum_eqn_mode_1 = false # such that using mode 2
  []
[]

[Executioner]
  petsc_options_iname = '-pc_factor_shift_type -pc_factor_shift_amount'
  petsc_options_value = 'nonzero 1e-8'
[]

###############################################################################
# Comments: This case sees the most convergence degradation
#   1. Either 1-st or 2-nd order spatial, zero-pivot issue appears, which is
#      resolved by the additional PETSc options
#      <--- check the interfacial drag term form
#           (v_l - v_g) |v_l - v_g|, maybe should use linear term
#   2. 1-st order results are as good.
#   3. 2-nd order results on p and v are questionable (can this be TVD issue?).
###############################################################################