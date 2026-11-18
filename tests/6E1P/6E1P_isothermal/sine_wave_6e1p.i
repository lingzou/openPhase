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
  [sine_wave]
    type = SixEqnOneP_IsoT
    liquid = water
    gas = air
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