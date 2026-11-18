[FluidProperties]
  [water]
    type = LinearizedFluid
    rho_0 = 1000.0
    p_0 = 1e5
    T_0 = 300.0
    drho_dp = 1e-7
    drho_dT = -4e-3
    cp = 1.0e3
    mu = 2.0e-5
    k = 0.03
  []
  [air]
    type = LinearizedFluid
    rho_0 = 0.5
    p_0 = 1e5
    T_0 = 300.0
    drho_dp = 1e-5
    drho_dT = -4e-3
    cp = 1.0e3
    mu = 2.0e-5
    k = 0.03
  []
[]

[System]
  [manometer]
    type = SixEqnOneP_IsoT
    liquid = water
    gas = air
    problem_type = 3
    length    = 20
    order     = 2
    n_elems = 40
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
  #end_time = 0.04
  dt = 5e-2
  num_steps = 600
  dtmin = 0.001
[]

[Outputs]
  perf_graph = true
  exodus = true
  time_step_interval = 10
[]