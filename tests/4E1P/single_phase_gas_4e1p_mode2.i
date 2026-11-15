# Mode 2 (full momentum equation) gives more physical results than mode 1.
# The absent liquid phase has zero weights (alpha_l * rho_l) on all terms except the interfacial drag, so its equation
# becomes an algebraic constraint (drag = 0, i.e., v_l = v_g): v_l is quickly 'dragged' to v_g, and v_g is not affected.
#
# In mode 1 (motion mode), the absent phase equations are divided by (clamped) alpha, so the absent phase has a finite inertia
# (1e-6 * rho_l, relatively large) and the drag is small (rho_mix ~ rho_g): v_l is slowly dragged up, while v_g is
# slowed down by the spurious drag from the absent liquid.
!include single_phase_gas_4e1p.i

[System]
  [single_phase_gas]
    momentum_form = full
  []
[]
