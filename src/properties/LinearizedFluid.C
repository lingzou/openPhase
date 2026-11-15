#include "LinearizedFluid.h"

registerMooseObject("openPhaseApp", LinearizedFluid);

InputParameters
LinearizedFluid::validParams()
{
  InputParameters params = SinglePhaseFluidProperties::validParams();
  params.addRequiredParam<Real>("rho_0", "Density at p_0 and T_0");
  params.addRequiredParam<Real>("p_0", "p_0");
  params.addRequiredParam<Real>("T_0", "T_0");
  params.addRequiredParam<Real>("drho_dp", "drho_dp");
  params.addRequiredParam<Real>("drho_dT", "drho_dT");
  params.addRequiredParam<Real>("cp", "Constant value for specific heat");
  params.addRequiredParam<Real>("mu", "Constant value for viscosity");
  params.addRequiredParam<Real>("k", "Constant value for thermal conductivity");

  params.addClassDescription("Linearized fluid properties");
  return params;
}

LinearizedFluid::LinearizedFluid(const InputParameters & parameters)
  : SinglePhaseFluidProperties(parameters),
    _rho_0(getParam<Real>("rho_0")),
    _p_0(getParam<Real>("p_0")),
    _T_0(getParam<Real>("T_0")),
    _drho_dp(getParam<Real>("drho_dp")),
    _drho_dT(getParam<Real>("drho_dT")),
    _cp_const(getParam<Real>("cp")),
    _mu_const(getParam<Real>("mu")),
    _k_const(getParam<Real>("k"))
{
}

Real
LinearizedFluid::rho_from_p_T(Real p, Real T) const
{
  return _rho_0 + (p - _p_0) * _drho_dp + (T - _T_0) * _drho_dT;
}

Real
LinearizedFluid::beta_from_p_T(Real p, Real T) const
{
  return -_drho_dT / rho_from_p_T(p, T);
}

Real
LinearizedFluid::h_from_p_T(Real /*p*/, Real T) const
{
  return _cp_const * T;
}

Real
LinearizedFluid::e_from_p_T(Real p, Real T) const
{
  return h_from_p_T(p, T) - p / rho_from_p_T(p, T);
}

Real
LinearizedFluid::cp_from_p_T(Real /*p*/, Real /*T*/) const
{
  return _cp_const;
}

Real
LinearizedFluid::mu_from_p_T(Real /*p*/, Real /*T*/) const
{
  return _mu_const;
}

Real
LinearizedFluid::k_from_p_T(Real /*p*/, Real /*T*/) const
{
  return _k_const;
}