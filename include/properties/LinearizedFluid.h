#pragma once

#include "SinglePhaseFluidProperties.h"

class LinearizedFluid : public SinglePhaseFluidProperties
{
public:
  static InputParameters validParams();

  LinearizedFluid(const InputParameters & parameters);
  virtual ~LinearizedFluid() {}

  virtual std::string fluidName() const override { return "linearized_fluid"; }

  virtual Real rho_from_p_T(Real p, Real T) const override;
  virtual Real beta_from_p_T(Real p, Real T) const override;
  virtual Real h_from_p_T(Real p, Real T) const override;
  virtual Real e_from_p_T(Real p, Real T) const override;
  virtual Real cp_from_p_T(Real p, Real T) const override;
  virtual Real mu_from_p_T(Real p, Real T) const override;
  virtual Real k_from_p_T(Real p, Real T) const override;

protected:
  Real _rho_0;
  Real _p_0;
  Real _T_0;
  Real _drho_dp;
  Real _drho_dT;

  Real _cp_const;
  Real _mu_const;
  Real _k_const;
};
