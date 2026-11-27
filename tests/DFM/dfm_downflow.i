[FluidProperties]
  [water]
    type = LinearizedFluid
    rho_0 = 1000.0
    p_0 = 1e5
    T_0 = 300.0
    drho_dp = 5e-7
    drho_dT = -0.3
    cp = 4.0e3
    mu = 1.0e-3
    k = 0.6
  []
  [air]
    type = LinearizedFluid
    rho_0 = 1.2
    p_0 = 1e5
    T_0 = 300.0
    drho_dp = 1.2e-5
    drho_dT = -4e-3
    cp = 1.0e3
    mu = 2.0e-5
    k = 0.03
  []
[]

[System]
  [dfm_downflow]
    type = DriftFluxModel
    liquid = water
    gas = air
    orientation = vertical_down
    length = 1
    n_elems = 20
    dh = 0.05
    initial_v = 1.0
    initial_p = 1e5
    initial_T = 300
    initial_alpha = 0.3
    T_inlet = 300
    j_l_inlet = 0.7
    j_g_inlet = 0.3
    p_outlet = 1e5
  []
[]

[Executioner]
  type = Transient
  scheme = bdf2

  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-8
  l_tol = 1e-4
  l_max_its = 100

  start_time = 0.0
  dt = 0.05
  num_steps = 20
  dtmin = 0.001

  petsc_options_iname = "-mat_fd_type"
  petsc_options_value = "ds"
[]

[Outputs]
  perf_graph = true
  exodus = true
  time_step_interval = 5
[]

