[System]
  [single_phase_liquid]
    type = FourEqnOneP
    problem_type = 6
    length    = 1
    order     = 2
    n_elems = 50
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
  dt = 1e-2
  num_steps = 20
  dtmin = 0.001
[]

[Outputs]
  perf_graph = true
  exodus = true
  time_step_interval = 1
[]
