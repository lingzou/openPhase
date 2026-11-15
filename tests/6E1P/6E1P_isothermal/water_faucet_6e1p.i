[System]
  [water_faucet]
    type = SixEqnOneP_ISO2
    problem_type = 5
    length    = 12
    order     = 2
    n_elems = 100
  []
[]

[Executioner]
  # type = Steady
  type = Transient
  scheme = bdf2
  #scheme = implicit-euler

  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-8
  l_tol = 1e-3
  l_max_its = 100

  start_time = 0.0
  end_time = 0.5
  dt = 0.01
  dtmin = 0.001
[]

[Outputs]
  perf_graph = true
  exodus = true
[]