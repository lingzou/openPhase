[System]
  [hc]
    type = Advection
    n_elems = 100 #320
    problem_type = 2
  []
[]

[Executioner]
  # type = Steady
  type = Transient
  # scheme = bdf2
  scheme = implicit-euler
  l_tol = 1e-3
  l_max_its = 100
  start_time = 0.0
  end_time = 0.9
  dt = 0.005
  dtmin = 0.0001
[]

[Outputs]
  perf_graph = true
  exodus = true
[]
