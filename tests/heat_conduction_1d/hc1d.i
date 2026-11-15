[System]
  [hc]
    type = HeatConduction1D
    n_elems = 40
  []
[]

[Executioner]
  # type = Steady
  type = Transient
  scheme = bdf2
  l_tol = 1e-3
  l_max_its = 100
  start_time = 0.0
  end_time = 5
  dt = 0.1
  dtmin = 0.001
[]

[Outputs]
  perf_graph = true
  exodus = true
[]
