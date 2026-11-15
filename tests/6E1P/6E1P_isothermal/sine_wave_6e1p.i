[System]
  [sine_wave]
    type = SixEqnOneP_ISO2
    problem_type = 1
    length    = 1
    order     = 2
    n_elems = 96
  []
[]

[Executioner]
  type = Transient
  # scheme = implicit-euler
  scheme = bdf2

  nl_rel_tol = 1e-10
  nl_abs_tol = 1e-8
  l_tol = 1e-6
  l_max_its = 100

  start_time = 0.0
  #end_time = 0.04
  dt = 1e-3
  num_steps = 400
  dtmin = 0.0001
[]

[Outputs]
  perf_graph = true
  exodus = true
  time_step_interval = 10
  # file_base = sine_wave_6e1p
[]