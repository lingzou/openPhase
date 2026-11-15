[System]
  [hc]
    type = Advection
    n_elems = 40 #320
    problem_type = 3
  []
[]

[Executioner]
  # type = Steady
  type = Transient
  scheme = bdf2
  l_tol = 1e-3
  l_max_its = 100
  start_time = 0.0
  end_time = 4
  dt = 0.1
  dtmin = 0.0001
[]

[Outputs]
  perf_graph = true
  exodus = true
[]
