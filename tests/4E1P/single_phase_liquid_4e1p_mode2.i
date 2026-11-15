# By checking the results, one can see the subtle difference between mode 2 (full momentum equation) and mode 1.
# The difference is not as drastic as observed in the single-phase-gas cases.
# Both modes predicts reasonalbe physical results, the absent 'bubble' is quickly dragged to be at the same velocity as the liquid phase.

!include single_phase_liquid_4e1p.i

[System]
  [single_phase_liquid]
    momentum_eqn_mode_1 = false # such that using mode 2
  []
[]
