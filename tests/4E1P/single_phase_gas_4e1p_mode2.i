# By checking the results, one can see the difference between mode 2 (full momentum equation) and mode 1.
# The velocities of this test seems more physical: the gas phase (present phase) velocity is not being affected, i.e., 'dragged' by the absent liquid phase.
# The liquid phase velocity is quickly dragged to the gas phase velocity.
#
# On the contrary, the mode-1 results are less physical. The gas phase velocity is dragged slower with time by the absent liquid phase,
# and the liquid phase velocity is slowly dragged faster.

!include single_phase_gas_4e1p.i

[System]
  [single_phase_gas]
    momentum_eqn_mode_1 = false # such that using mode 2
  []
[]
