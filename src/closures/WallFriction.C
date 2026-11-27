#include "WallFriction.h"

#include <algorithm>
#include <cmath>

namespace WallFriction
{

namespace
{

Real
frictionFactorLaminar(Real Re, Real shape_factor)
{
  // eqn. (3.3-205) of Ref. [1]
  return 64.0 / (std::max(Re, 6.4e-5) * shape_factor);
}

Real
frictionFactorTurbulence(Real Re, Real dh, Real roughness)
{
  // eqn. (3.3-207) of Ref. [1].
  // Note that '-21.25/Re^0.9' clearly is a typo in Ref. [1].
  // This can be confirmed by checking the original source: Zigrang and Sylvester, A Review of Explicit Friction Factor Equations, Transactions of the ASME, Vol. 107, 1985.
  // Eqn. (14), which also has a typo: 1.114 should be 1.14
  const Real rel = roughness / dh;
  const Real term1 = 1.14 - 2.0 * std::log10(rel + 21.25 / std::pow(Re, 0.9));
  const Real term2 = -2.0 * std::log10(rel / 3.7 + 2.51 / Re * term1);
  return 1.0 / (term2 * term2);
}

}

Real
singlePhaseFrictionFactor(Real Re, Real dh, Real roughness, Real shape_factor)
{
  if (Re > 3000.0)
    return frictionFactorTurbulence(Re, dh, roughness);
  if (Re > 2200.0)
  {
    const Real f_turbulence = frictionFactorTurbulence(3000.0, dh, roughness);
    const Real f_laminar = frictionFactorLaminar(2200.0, shape_factor);
    return (3.75 - 8250.0 / Re) * (f_turbulence - f_laminar) + f_laminar;
  }
  return frictionFactorLaminar(Re, shape_factor);
}

Real
twoPhasePressureGradient(Real rho_l, Real j_l, Real rho_g, Real j_g, Real mu_l, Real mu_g, Real dh, Real roughness)
{
  // See Ref. [1]
  const Real Re_l = std::abs(rho_l * j_l * dh / mu_l);  // eqn. (3.3-163, 165)
  const Real Re_g = std::abs(rho_g * j_g * dh / mu_g);  // eqn. (3.3-164, 166)
  const Real f_l = singlePhaseFrictionFactor(Re_l, dh, roughness);
  const Real f_g = singlePhaseFrictionFactor(Re_g, dh, roughness);

  const Real G = rho_l * j_l + rho_g * j_g;
  const Real G_abs = std::abs(G);
  const Real f1 = 28.0 - 0.3 * std::sqrt(G_abs);    // eqn. (3.3-171), clearly, here 'G' in the Ref. means 'G_abs'
  const Real lambda = rho_g / rho_l * std::pow(mu_l / mu_g, 0.2); // eqn. (3.3-173)
  const Real val = std::log10(lambda) + 2.5;
  const Real T1 = std::exp(-val * val / (2.4 - G_abs * 1.0e-4));  // eqn. (3.3-172); clearly there is a '-' sign in the expression; confirmed with Ref. [3] and [4]
  const Real C = std::max(2.0, -2.0 + f1 * T1);    // eqn. (3.3-170)

  const Real term_l = f_l * rho_l * j_l * j_l;
  const Real term_g = f_g * rho_g * j_g * j_g;
  const Real magnitude = (term_l + C * std::sqrt(term_l * term_g) + term_g) / (2.0 * dh);   // eqn. (3.3-174)

  return (G >= 0.0) ? magnitude : -magnitude;
}

}
