[System]
  [square_wave]
    type = SixEqnOneP_ISO2
    problem_type = 2
    length    = 1
    order     = 2
    n_elems = 100
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2

  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-8
  l_tol = 1e-3
  l_max_its = 100

  start_time = 0.0
  end_time = 0.04
  dt = 0.001
  dtmin = 0.001
[]

[Outputs]
  perf_graph = true
  exodus = true
[]