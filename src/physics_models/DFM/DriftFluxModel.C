#include "SystemBase.h"
#include "DriftFluxModel.h"
#include "EPRIDriftFlux.h"
#include "WallFriction.h"

registerMooseObject("openPhaseApp", DriftFluxModel);

InputParameters
DriftFluxModel::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredRangeCheckedParam<Real>("length", "length>0", "pipe length");
  params.addRequiredRangeCheckedParam<unsigned>("n_elems", "n_elems>=2", "# of elements");
  params.addRequiredRangeCheckedParam<Real>("dh", "dh>0", "hydraulic diameter");

  params.addRequiredParam<UserObjectName>("liquid", "Name of the liquid fluid properties object in [FluidProperties]");
  params.addRequiredParam<UserObjectName>("gas", "Name of the gas/vapor fluid properties object in [FluidProperties]");
  params.addParam<MooseEnum>("orientation", MooseEnum("vertical_up vertical_down", "vertical_up"),
                             "Direction of the pipe axis (x) with respect to upward");
  params.addRangeCheckedParam<Real>("gravity", 9.81, "gravity>=0", "gravity acceleration magnitude");

  params.addRequiredParam<Real>("initial_v", "initial mixture velocity");
  params.addRequiredParam<Real>("initial_p", "initial pressure");
  params.addRequiredParam<Real>("initial_T", "initial temperature");
  params.addRequiredRangeCheckedParam<Real>("initial_alpha", "initial_alpha>=0 & initial_alpha<=1", "initial void fraction");

  // inlet conditions
  params.addRequiredParam<Real>("T_inlet", "inlet temperature");
  params.addRequiredParam<Real>("p_outlet", "outlet pressure");
  params.addParam<Real>("G_l_inlet", "inlet liquid phase mass flux, rho_l * alpha_l * v_l, [kg/m^2/s]");
  params.addParam<Real>("G_g_inlet", "inlet vapor/gas phase mass flux, rho_g * alpha_g * v_g, [kg/m^2/s]");
  params.addParam<Real>("j_l_inlet", "inlet liquid phase superficial velocity, alpha_l * v_l, [m/s]");
  params.addParam<Real>("j_g_inlet", "inlet vapor/gas phase superficial velocity, alpha_g * v_g, [m/s]");

  params.addParam<Real>("q_wall", 0, "wall heat flux");
  params.addParam<Real>("a_wall", "wall heating surface area density, default is 4 / dh");

  // closures
  params.addRangeCheckedParam<Real>("roughness", 0, "roughness>=0", "wall roughness");
  params.addRangeCheckedParam<Real>("critical_pressure", 22.064e6, "critical_pressure>0", "critical pressure used by the EPRI correlation");
  params.addRangeCheckedParam<Real>("surface_tension", 0.072, "surface_tension>0", "surface tension (constant) used by the EPRI correlation");
  params.addRangeCheckedParam<Real>("alpha_limit", 1e-2, "alpha_limit>=0 & alpha_limit<0.5",
                                    "The EPRI correlation is evaluated with the void fraction limited to [alpha_limit, 1 - alpha_limit]. "
                                    "The distribution parameter C0 goes to zero for zero void fraction, which would make the gas velocity "
                                    "independent of the liquid velocity.");

  return params;
}

DriftFluxModel::DriftFluxModel(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _liquid_fp_name(getParam<UserObjectName>("liquid")),
  _gas_fp_name(getParam<UserObjectName>("gas")),
  _liquid(nullptr),
  _gas(nullptr),
  _length(getParam<Real>("length")),
  _dh(getParam<Real>("dh")),
  _n_elem(getParam<unsigned>("n_elems")),
  _dx(_length / _n_elem),
  _n_node(_n_elem + 1),
  _roughness(getParam<Real>("roughness")),
  _p_crit(getParam<Real>("critical_pressure")),
  _surf_tension(getParam<Real>("surface_tension")),
  _alpha_limit(getParam<Real>("alpha_limit")),
  _up(getParam<MooseEnum>("orientation") == "vertical_up" ? 1.0 : -1.0),
  _gx(_up * getParam<Real>("gravity")),
  _T_inlet(getParam<Real>("T_inlet")),
  _p_outlet(getParam<Real>("p_outlet")),
  _use_j_inlet(isParamValid("j_l_inlet") || isParamValid("j_g_inlet")),
  _inlet_l(0),
  _inlet_g(0),
  _q_wall(getParam<Real>("q_wall")),
  _aw(isParamValid("a_wall") ? getParam<Real>("a_wall") : 4.0 / _dh),
  _initial_v(getParam<Real>("initial_v")),
  _initial_p(getParam<Real>("initial_p")),
  _initial_T(getParam<Real>("initial_T")),
  _initial_alpha(getParam<Real>("initial_alpha"))
{
  const bool use_G = isParamValid("G_l_inlet") || isParamValid("G_g_inlet");
  if (_use_j_inlet && use_G)
    mooseError("The inlet BC must be given either by 'G_l_inlet' and 'G_g_inlet', or by 'j_l_inlet' and 'j_g_inlet', not both.");

  if (_use_j_inlet)
  {
    if (!isParamValid("j_l_inlet") || !isParamValid("j_g_inlet"))
      mooseError("Both 'j_l_inlet' and 'j_g_inlet' must be given.");
    _inlet_l = getParam<Real>("j_l_inlet");
    _inlet_g = getParam<Real>("j_g_inlet");
  }
  else
  {
    if (!isParamValid("G_l_inlet") || !isParamValid("G_g_inlet"))
      mooseError("The inlet BC must be given either by 'G_l_inlet' and 'G_g_inlet', or by 'j_l_inlet' and 'j_g_inlet'.");
    _inlet_l = getParam<Real>("G_l_inlet");
    _inlet_g = getParam<Real>("G_g_inlet");
  }

  _n_DOFs = 5 * _n_elem + 2;

  for (auto * v : {&_p, &_alpha, &_T, &_rho_l, &_rho_g, &_e_l, &_e_g, &_mu_l, &_mu_g, &_alpha_rhog, &_rho_mix, &_rhoe_mix,
                   &_energy_drift_term, &_dpdx_f, &_alpha_rhog_o, &_alpha_rhog_oo, &_rho_mix_o, &_rho_mix_oo,
                   &_rhoe_mix_o, &_rhoe_mix_oo, &_v_mix_cell, &_v_gj_bar_cell})
    v->assign(_n_elem, 0.0);

  for (auto * v : {&_v_mix, &_v_gj_bar, &_v_l, &_v_g, &_v_gj, &_C0, &_v_mix_o, &_v_mix_oo, &_rho_mix_edge, &_alpha_edge,
                   &_rho_l_edge, &_rho_g_edge, &_p_edge, &_mu_l_edge, &_mu_g_edge, &_rho_mix_flux, &_rho_g_flux,
                   &_energy_mix_flux, &_rho_g_drift_flux, &_energy_drift_flux})
    v->assign(_n_node, 0.0);
}

void
DriftFluxModel::addExternalVariables()
{
  for (const char * name : {"p", "alpha", "T", "rho_l", "rho_g", "rho_mix"})
    _sim.addMooseAuxVar(name, FEType(CONSTANT, MONOMIAL), {_subdomain_name});

  for (const char * name : {"v_mix", "v_gj_bar_edge", "v_l", "v_g", "v_gj_edge", "C0_edge"})
    _sim.addMooseAuxVar(name, FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
DriftFluxModel::addPhysicalModel()
{
  // the [FluidProperties] objects are created after this problem is constructed, so look them up here
  _liquid = &_sim.getUserObject<SinglePhaseFluidProperties>(_liquid_fp_name);
  _gas = &_sim.getUserObject<SinglePhaseFluidProperties>(_gas_fp_name);
}

void
DriftFluxModel::buildMesh()
{
  _subdomain_id = getNextSubdomainId();
  _subdomain_name = name();
  _mesh.setSubdomainName(_subdomain_id, _subdomain_name);

  Point p(0, 0, 0);
  for (unsigned i = 0; i < _n_node; i++)
  {
    Node * nd = _mesh.getMesh().add_point(p);
    _nodes.push_back(nd);
    p(0) += _dx;
  }

  for (unsigned i = 0; i < _n_elem; i++)
  {
    Elem * elem = _mesh.getMesh().add_elem(new Edge2);
    elem->subdomain_id() = _subdomain_id;
    elem->set_node(0) = _nodes[i];
    elem->set_node(1) = _nodes[i + 1];
    _elems.push_back(elem);
  }
}

void
DriftFluxModel::setupIC(double * u)
{
  for (unsigned i = 0; i < _n_node; i++)
  {
    u[5*i] = _initial_v;
    u[5*i+1] = 0.0;
    if (i < _n_elem)
    {
      u[5*i+2] = _initial_p;
      u[5*i+3] = _initial_alpha;
      u[5*i+4] = _initial_T;
    }
  }

  updateSolution(u);
  updateAuxVariables();

  _v_mix_o = _v_mix;      _v_mix_oo = _v_mix;
  _alpha_rhog_o = _alpha_rhog;  _alpha_rhog_oo = _alpha_rhog;
  _rho_mix_o = _rho_mix;        _rho_mix_oo = _rho_mix;
  _rhoe_mix_o = _rhoe_mix;      _rhoe_mix_oo = _rhoe_mix;

  writeSolutions();
}

void
DriftFluxModel::updateSolution(const double * u)
{
  for (unsigned i = 0; i < _n_node; i++)
  {
    _v_mix[i] = u[5*i];
    _v_gj_bar[i] = u[5*i+1];

    if (i < _n_elem)
    {
      _p[i] = u[5*i+2];
      _alpha[i] = u[5*i+3];
      _T[i] = u[5*i+4];

      _rho_l[i] = _liquid->rho_from_p_T(_p[i], _T[i]);
      _rho_g[i] = _gas->rho_from_p_T(_p[i], _T[i]);
      _e_l[i] = _liquid->e_from_p_T(_p[i], _T[i]);
      _e_g[i] = _gas->e_from_p_T(_p[i], _T[i]);
      _mu_l[i] = _liquid->mu_from_p_T(_p[i], _T[i]);
      _mu_g[i] = _gas->mu_from_p_T(_p[i], _T[i]);

      _alpha_rhog[i] = _alpha[i] * _rho_g[i];
      _rho_mix[i] = _alpha_rhog[i] + (1.0 - _alpha[i]) * _rho_l[i];
      _rhoe_mix[i] = _alpha_rhog[i] * _e_g[i] + (1.0 - _alpha[i]) * _rho_l[i] * _e_l[i];

      const Real delta_h_gl = _e_g[i] + _p[i] / _rho_g[i] - _e_l[i] - _p[i] / _rho_l[i];
      _energy_drift_term[i] = _alpha_rhog[i] * _rho_l[i] / _rho_mix[i] * delta_h_gl;
    }
  }
}

Real
DriftFluxModel::nodeAverage(const std::vector<Real> & cell_values, unsigned i) const
{
  if (i == 0)
    return cell_values[0];
  if (i == _n_elem)
    return cell_values[_n_elem - 1];
  return 0.5 * (cell_values[i-1] + cell_values[i]);
}

void
DriftFluxModel::updateAuxVariables()
{
  for (unsigned i = 0; i < _n_elem; i++)
  {
    _v_mix_cell[i] = 0.5 * (_v_mix[i] + _v_mix[i+1]);
    _v_gj_bar_cell[i] = 0.5 * (_v_gj_bar[i] + _v_gj_bar[i+1]);

    // wall friction, from the cell-averaged superficial velocities
    const Real j_l = liquidSuperficialVelocity(_alpha[i], _rho_g[i], _rho_mix[i], _v_mix_cell[i], _v_gj_bar_cell[i]);
    const Real j_g = gasSuperficialVelocity(_alpha[i], _rho_l[i], _rho_mix[i], _v_mix_cell[i], _v_gj_bar_cell[i]);
    _dpdx_f[i] = WallFriction::twoPhasePressureGradient(_rho_l[i], j_l, _rho_g[i], j_g, _mu_l[i], _mu_g[i], _dh, _roughness);
  }

  for (unsigned i = 0; i < _n_node; i++)
  {
    _rho_mix_edge[i] = nodeAverage(_rho_mix, i);
    _alpha_edge[i] = nodeAverage(_alpha, i);
    _rho_l_edge[i] = nodeAverage(_rho_l, i);
    _rho_g_edge[i] = nodeAverage(_rho_g, i);
    _p_edge[i] = nodeAverage(_p, i);
    _mu_l_edge[i] = nodeAverage(_mu_l, i);
    _mu_g_edge[i] = nodeAverage(_mu_g, i);

    const Real j_l = liquidSuperficialVelocity(_alpha_edge[i], _rho_g_edge[i], _rho_mix_edge[i], _v_mix[i], _v_gj_bar[i]);
    const Real j_g = gasSuperficialVelocity(_alpha_edge[i], _rho_l_edge[i], _rho_mix_edge[i], _v_mix[i], _v_gj_bar[i]);

    // phase velocities, output only
    _v_g[i] = _v_mix[i] + _rho_l_edge[i] / _rho_mix_edge[i] * _v_gj_bar[i];
    const Real alpha_max = std::min(_alpha_edge[i], 0.99);
    _v_l[i] = _v_mix[i] - _alpha_edge[i] / (1.0 - alpha_max) * _rho_g_edge[i] / _rho_mix_edge[i] * _v_gj_bar[i];

    // EPRI correlation, in the upward frame
    EPRIDriftFlux::FluidState fluid_state;
    fluid_state.rho_l = _rho_l_edge[i];
    fluid_state.rho_g = _rho_g_edge[i];
    fluid_state.mu_l = _mu_l_edge[i];
    fluid_state.mu_g = _mu_g_edge[i];
    fluid_state.sigma = _surf_tension;
    fluid_state.p = _p_edge[i];
    fluid_state.p_crit = _p_crit;

    const Real alpha_epri = std::min(std::max(_alpha_edge[i], _alpha_limit), 1.0 - _alpha_limit);
    Real v_gj_up;
    EPRIDriftFlux::driftFluxParameters(fluid_state, _dh, alpha_epri, _up * j_l, _up * j_g, _C0[i], v_gj_up);
    _v_gj[i] = _up * v_gj_up;
  }
}

void
DriftFluxModel::computeTranRes(double * res)
{
  const bool bdf1 = (_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1); // bdf1 or step 1 of bdf2
  auto ddt = [&](Real u, Real u_o, Real u_oo)
  { return bdf1 ? (u - u_o) / _sim.dt() : UTILS::BDF2_ddt(u, u_o, u_oo, _sim.dt(), _sim.dtOld()); };

  for (unsigned i = 0; i < _n_node; i++)
  {
    res[5*i] = ddt(_v_mix[i], _v_mix_o[i], _v_mix_oo[i]);
    res[5*i+1] = 0.0;

    if (i < _n_elem)
    {
      res[5*i+2] = ddt(_rho_mix[i], _rho_mix_o[i], _rho_mix_oo[i]);
      res[5*i+3] = ddt(_alpha_rhog[i], _alpha_rhog_o[i], _alpha_rhog_oo[i]);
      res[5*i+4] = ddt(_rhoe_mix[i], _rhoe_mix_o[i], _rhoe_mix_oo[i]) * 1e-6;
    }
  }

  // Dirichlet BC for _v_mix[0]
  res[0] = 0;
}

DriftFluxModel::BndryState
DriftFluxModel::boundaryState(Real p, Real T) const
{
  BndryState s;
  s.rho_l = _liquid->rho_from_p_T(p, T);
  s.rho_g = _gas->rho_from_p_T(p, T);
  s.e_l = _liquid->e_from_p_T(p, T);
  s.e_g = _gas->e_from_p_T(p, T);
  return s;
}

void
DriftFluxModel::updateFluxes()
{
  const unsigned n = _n_elem;

  // inlet
  const Real p_inlet_ghost = 1.5 * _p[0] - 0.5 * _p[1];
  const BndryState in = boundaryState(p_inlet_ghost, _T_inlet);
  const Real h_l_inlet = in.e_l + p_inlet_ghost / in.rho_l;
  const Real h_g_inlet = in.e_g + p_inlet_ghost / in.rho_g;
  const Real G_l_inlet = _use_j_inlet ? in.rho_l * _inlet_l : _inlet_l;
  const Real G_g_inlet = _use_j_inlet ? in.rho_g * _inlet_g : _inlet_g;

  _rho_mix_flux[0] = G_l_inlet + G_g_inlet;
  _rho_g_flux[0] = G_g_inlet;
  _energy_mix_flux[0] = G_l_inlet * h_l_inlet + G_g_inlet * h_g_inlet;
  _rho_g_drift_flux[0] = 0;   // already included in the inlet mass fluxes
  _energy_drift_flux[0] = 0;

  // outlet, fluid entering the domain through the outlet (back flow) has the void fraction of the last cell
  const Real alpha_out = _alpha[n-1];
  const BndryState out = boundaryState(_p_outlet, _T_inlet);
  const Real rho_mix_out = out.rho_mix(alpha_out);
  const Real rhoh_mix_out = alpha_out * out.rho_g * out.e_g + (1.0 - alpha_out) * out.rho_l * out.e_l + _p_outlet;
  const Real delta_h_gl_out = out.e_g + _p_outlet / out.rho_g - out.e_l - _p_outlet / out.rho_l;
  const Real drift_out = alpha_out * out.rho_g * out.rho_l / rho_mix_out;

  if (_v_mix[n] > 0.0)
  {
    _rho_mix_flux[n] = _v_mix[n] * _rho_mix[n-1];
    _rho_g_flux[n] = _v_mix[n] * _alpha_rhog[n-1];
    _energy_mix_flux[n] = _v_mix[n] * (_rhoe_mix[n-1] + _p[n-1]);
  }
  else
  {
    _rho_mix_flux[n] = _v_mix[n] * rho_mix_out;
    _rho_g_flux[n] = _v_mix[n] * alpha_out * out.rho_g;
    _energy_mix_flux[n] = _v_mix[n] * rhoh_mix_out;
  }

  if (_v_gj_bar[n] > 0.0)
  {
    _rho_g_drift_flux[n] = _v_gj_bar[n] * _alpha_rhog[n-1] * _rho_l[n-1] / _rho_mix[n-1];
    _energy_drift_flux[n] = _v_gj_bar[n] * _energy_drift_term[n-1];
  }
  else
  {
    _rho_g_drift_flux[n] = _v_gj_bar[n] * drift_out;
    _energy_drift_flux[n] = _v_gj_bar[n] * drift_out * delta_h_gl_out;
  }

  // interior nodes, first-order upwind
  for (unsigned i = 1; i < n; i++)
  {
    const unsigned up_mix = (_v_mix[i] > 0.0) ? i - 1 : i;
    _rho_mix_flux[i] = _v_mix[i] * _rho_mix[up_mix];
    _rho_g_flux[i] = _v_mix[i] * _alpha_rhog[up_mix];
    _energy_mix_flux[i] = _v_mix[i] * (_rhoe_mix[up_mix] + _p[up_mix]);

    const unsigned up_drift = (_v_gj_bar[i] > 0.0) ? i - 1 : i;
    _rho_g_drift_flux[i] = _v_gj_bar[i] * _alpha_rhog[up_drift] * _rho_l[up_drift] / _rho_mix[up_drift];
    _energy_drift_flux[i] = _v_gj_bar[i] * _energy_drift_term[up_drift];
  }
}

void
DriftFluxModel::computeSpatialRes(double * res)
{
  updateFluxes();

  momentumEquation(res);

  for (unsigned i = 0; i < _n_node; i++)
  {
    // v_gj_bar from the drift-flux relation
    const Real numerator = _rho_mix_edge[i] * (_v_gj[i] + (_C0[i] - 1.0) * _v_mix[i]);
    const Real denominator = _rho_mix_edge[i] - (_C0[i] - 1.0) * _alpha_edge[i] * (_rho_l_edge[i] - _rho_g_edge[i]);
    res[5*i+1] = _v_gj_bar[i] - numerator / denominator;
  }

  for (unsigned i = 0; i < _n_elem; i++)
  {
    // mixture mass
    res[5*i+2] = (_rho_mix_flux[i+1] - _rho_mix_flux[i]) / _dx;
    // gas/vapor mass, no phase change
    res[5*i+3] = (_rho_g_flux[i+1] + _rho_g_drift_flux[i+1] - _rho_g_flux[i] - _rho_g_drift_flux[i]) / _dx;
    // mixture energy
    Real dp_dx = 0;
    if (i == 0)
      dp_dx = (_p[1] - _p[0]) / _dx;
    else if (i == _n_elem - 1)
      dp_dx = (_p_outlet - _p[_n_elem-1]) / _dx * 2;
    else
      dp_dx = (_p[i+1] - _p[i-1]) / (2 * _dx);
    const Real val = _v_mix_cell[i] + _alpha[i] * (_rho_l[i] - _rho_g[i]) / _rho_mix[i] * _v_gj_bar_cell[i];

    res[5*i+4] = (_energy_mix_flux[i+1] + _energy_drift_flux[i+1] - _energy_mix_flux[i] - _energy_drift_flux[i]) / _dx
                 - val * dp_dx - _q_wall * _aw;
    res[5*i+4] *= 1e-6;
  }
}

void
DriftFluxModel::momentumEquation(double * res)
{
  const unsigned n = _n_elem;

  for (unsigned i = 0; i < _n_node; i++)
  {
    // advection term
    const Real v_mix_west = (i == 0) ? _v_mix[0] : _v_mix[i-1];
    const Real v_mix_east = (i == n) ? _v_mix[n] : _v_mix[i+1];
    const Real dv_mix_dx = (_v_mix[i] > 0.) ? (_v_mix[i] - v_mix_west) / _dx : (v_mix_east - _v_mix[i]) / _dx;
    res[5*i] = _v_mix[i] * dv_mix_dx;

    // pressure gradient, friction and gravity
    Real force = 0;
    if (i == 0)
      force = (_p[1] - _p[0]) / _dx + _dpdx_f[0] + _rho_mix[0] * _gx;
    else if (i == n)
      force = (_p_outlet - _p[n-1]) / _dx * 2 + _dpdx_f[n-1] + _rho_mix[n-1] * _gx;
    else
      force = (_p[i] - _p[i-1]) / _dx + 0.5 * (_dpdx_f[i-1] + _dpdx_f[i]) + 0.5 * (_rho_mix[i-1] + _rho_mix[i]) * _gx;
    res[5*i] += force / _rho_mix_edge[i];
  }

  // momentum drift term (nothing for the first and the last node)
  for (unsigned i = 1; i < n; i++)
  {
    const Real val_west = _alpha[i-1] * _rho_g[i-1] * _rho_l[i-1] / (1 - _alpha[i-1]) / _rho_mix[i-1] * _v_gj_bar_cell[i-1] * _v_gj_bar_cell[i-1];
    const Real val_east = _alpha[i] * _rho_g[i] * _rho_l[i] / (1 - _alpha[i]) / _rho_mix[i] * _v_gj_bar_cell[i] * _v_gj_bar_cell[i];

    res[5*i] += (val_east - val_west) / (_dx * _rho_mix_edge[i]);
  }

  // Dirichlet BC
  res[0] = _v_mix[0] - _rho_mix_flux[0] / _rho_mix_edge[0];
}

void
DriftFluxModel::writeSolutions()
{
  writeElemSolution("p", _elems, _p);
  writeElemSolution("alpha", _elems, _alpha);
  writeElemSolution("T", _elems, _T);
  writeElemSolution("rho_l", _elems, _rho_l);
  writeElemSolution("rho_g", _elems, _rho_g);
  writeElemSolution("rho_mix", _elems, _rho_mix);

  writeNodalSolution("v_mix", _nodes, _v_mix);
  writeNodalSolution("v_gj_bar_edge", _nodes, _v_gj_bar);
  writeNodalSolution("v_l", _nodes, _v_l);
  writeNodalSolution("v_g", _nodes, _v_g);
  writeNodalSolution("v_gj_edge", _nodes, _v_gj);
  writeNodalSolution("C0_edge", _nodes, _C0);

  _aux.solution().close();
  _aux.update();
}

void
DriftFluxModel::onTimestepEnd()
{
  // storage and pressure-work terms for the energy balance check, must be evaluated before the old values are shifted
  const bool bdf1 = (_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1);
  Real storage = 0;     // integral of d(rhoe_mix)/dt
  Real p_work = 0;      // integral of val * dp/dx
  for (unsigned i = 0; i < _n_elem; i++)
  {
    const Real ddt = bdf1 ? (_rhoe_mix[i] - _rhoe_mix_o[i]) / _sim.dt()
                          : UTILS::BDF2_ddt(_rhoe_mix[i], _rhoe_mix_o[i], _rhoe_mix_oo[i], _sim.dt(), _sim.dtOld());
    storage += ddt * _dx;

    Real dp_dx = 0;
    if (i == 0)
      dp_dx = (_p[1] - _p[0]) / _dx;
    else if (i == _n_elem - 1)
      dp_dx = (_p_outlet - _p[_n_elem-1]) / _dx * 2;
    else
      dp_dx = (_p[i+1] - _p[i-1]) / (2 * _dx);
    const Real val = _v_mix_cell[i] + _alpha[i] * (_rho_l[i] - _rho_g[i]) / _rho_mix[i] * _v_gj_bar_cell[i];
    p_work += val * dp_dx * _dx;
  }

  _v_mix_oo = _v_mix_o;           _v_mix_o = _v_mix;
  _alpha_rhog_oo = _alpha_rhog_o; _alpha_rhog_o = _alpha_rhog;
  _rho_mix_oo = _rho_mix_o;       _rho_mix_o = _rho_mix;
  _rhoe_mix_oo = _rhoe_mix_o;     _rhoe_mix_o = _rhoe_mix;

  writeSolutions();

  // mass and energy balance check, per unit flow area (fluxes are from the last residual evaluation)
  const unsigned n = _n_elem;
  const Real m_in = _rho_mix_flux[0];
  const Real m_out = _rho_mix_flux[n];
  const Real e_in = _energy_mix_flux[0] + _energy_drift_flux[0];
  const Real e_out = _energy_mix_flux[n] + _energy_drift_flux[n];
  const Real q_wall_total = _q_wall * _aw * _length;
  std::cout << "DFM balance check: mass flux in = " << m_in << ", out = " << m_out
            << ", in - out = " << m_in - m_out << " [kg/m^2/s]; "
            << "energy flux in = " << e_in << ", out = " << e_out << ", wall heat = " << q_wall_total
            << ", in - out + heat = " << e_in - e_out + q_wall_total << " [W/m^2]; "
            << "storage = " << storage << ", pressure work = " << p_work
            << ", residual (in - out + heat + p_work - storage) = "
            << e_in - e_out + q_wall_total + p_work - storage << " [W/m^2]" << std::endl;

  // gas/vapor mass (advective + drift), no phase change
  const Real mg_in = _rho_g_flux[0] + _rho_g_drift_flux[0];
  const Real mg_out = _rho_g_flux[n] + _rho_g_drift_flux[n];
  std::cout << "DFM balance check: gas mass flux in = " << mg_in << ", out = " << mg_out
            << ", in - out = " << mg_in - mg_out << " [kg/m^2/s]" << std::endl;
}

void
DriftFluxModel::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  // every equation couples at most the neighbor nodes (and cells) up to two nodes away
  const int n_var = 5;
  for (int i = 0; i < (int)_n_node; i++)
    for (int var = 0; var < n_var; var++)
    {
      const int i_dof = i * n_var + var;
      for (int j_dof = (i - 2) * n_var; j_dof < (i + 3) * n_var; j_dof++)
        if ((i_dof >= 0) && (i_dof < (int)_n_DOFs) && (j_dof >= 0) && (j_dof < (int)_n_DOFs))
          mnzp->addEntry(i_dof + _DOF_offset, j_dof + _DOF_offset);
    }
}
