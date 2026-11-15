# Mode 2 (full momentum equation) and mode 1 give similar results; the difference is subtle.
# In both modes the absent gas phase is quickly dragged to v_l: in mode 2 via the algebraic constraint (drag = 0) from
# the zero-weighted equation; in mode 1 because its finite inertia (1e-6 * rho_g) is tiny versus the drag (rho_mix ~ rho_l).
# The liquid velocity is barely affected in either mode.
!include single_phase_liquid_4e1p.i

[System]
  [single_phase_liquid]
    momentum_form = full
  []
[]
