#include "EPRIDriftFlux.h"

#include <algorithm>
#include <cmath>

/**
  Page numbers (3-x) refer to Section 3 of EPRI NP-3989-SR Rev. 1. Equations are used as printed there;
  the only additions are the numerical safeguards commented below, and the extension to the flow
  quadrants [1] does not define, see driftFluxParameters().
 */

namespace EPRIDriftFlux
{

namespace
{

// standard gravity
constexpr Real GRAVITY = 9.80665;
// normalizing diameters D1 = 0.125 ft and D2 = 0.3 ft of [1] (page 3-3 and 3-4)
constexpr Real D1 = 0.125 * 0.3048;
constexpr Real D2 = 0.3 * 0.3048;

// exp(x) without overflow; underflow to zero is harmless
Real
safeExp(Real x)
{
  return std::exp(std::min(x, 700.0));
}

// 1 - exp(-x), accurate for small x
Real
oneMinusExpNeg(Real x)
{
  return -std::expm1(-x);
}

// C3 for co-current upflow (page 3-3)
Real
upflowC3(Real Re_l)
{
  return std::max(0.5, 2.0 * safeExp(-std::abs(Re_l) / 6.0e4));
}

/**
 * C3' of [1] (page 3-3): C3 for co-current downflow.
 *
 * Note that C3' is not well behaved as Re_l -> 0: the |Re_l|^0.03 and |Re_l|^0.001 factors have
 * unbounded slope there, so C3' is non-monotone below |Re_l| ~ 1e-6 (it peaks near 2.9) and
 * reaches the value 2 only at Re_l exactly 0. This is the expression as printed in [1]; it is
 * left as is because the affected range corresponds to liquid velocities below ~1e-10 m/s. The
 * dip to C3' ~ 1.2 around |Re_l| ~ 1e2 is, by contrast, genuine low-Reynolds downflow behavior.
 */
Real
C3Prime(Real Re_l, Real dh)
{
  const Real Re = std::abs(Re_l);
  const Real d_ratio = D1 / dh;
  return 2.0 * safeExp(std::pow(Re / 350000.0, 0.4)) -
         1.75 * std::pow(Re, 0.03) * safeExp(-Re / 50000.0 * d_ratio * d_ratio) +
         std::pow(d_ratio, 0.25) * std::pow(Re, 0.001);
}

// [1] as printed, for co-current flow only (both fluxes >= 0, or both <= 0)
void
cocurrentParameters(
    const FluidState & s, Real dh, Real alpha, Real j_l, Real j_g, Real & C0, Real & v_gj)
{
  const Real Re_l = s.rho_l * j_l * dh / s.mu_l;
  const Real Re_g = s.rho_g * j_g * dh / s.mu_g;

  // Re (page 3-1): Re_g if Re_g > Re_l or Re_g < 0, Re_l otherwise
  const Real Re = (Re_g > Re_l || Re_g < 0.0) ? Re_g : Re_l;
  const Real B1 = std::min(0.8, 1.0 / (1.0 + safeExp(-Re / 6.0e4)));
  const Real rho_ratio = std::max(s.rho_g / s.rho_l, 1e-10); // safeguard, not in the original report

  // C0 (page 3-1 and 3-2); C1 is singular at p = 0 and p = p_crit, hence the clamped pressure
  const Real C1 = 4.0 * s.p_crit * s.p_crit / (s.p * (s.p_crit - s.p));
  const Real K0 = B1 + (1.0 - B1) * std::pow(rho_ratio, 0.25);
  const Real r = (1.0 + 1.57 * rho_ratio) / (1.0 - B1);
  const Real L = oneMinusExpNeg(C1 * alpha) / oneMinusExpNeg(C1);
  C0 = L / (K0 + (1.0 - K0) * std::pow(alpha, r));

  // K1 (page 3-2)
  const Real K1 = (Re_g >= 0.0) ? B1 : std::min(0.65, 0.5 * safeExp(std::abs(Re_g) / 4000.0));

  // C2 (page 3-2 and 3-3)
  const Real C5 = std::sqrt(150.0 * rho_ratio);
  const Real C2 = (C5 < 1.0) ? 1.0 / oneMinusExpNeg(C5 / (1.0 - C5)) : 1.0;

  // C4 (page 3-4)
  const Real C7 = std::pow(D2 / dh, 0.6);
  const Real C4 = (C7 < 1.0) ? 1.0 / oneMinusExpNeg(C7 / (1.0 - C7)) : 1.0;

  const Real C3 =
      (flowType(j_l, j_g) == FlowType::COCURRENT_UP) ? upflowC3(Re_l) : C3Prime(Re_l, dh);

  // v_gj (page 3-2). C2, C3' and C4 are each unbounded and compound, so v_gj is limited to a value
  // well above anything physical but low enough to keep the nonlinear solve out of trouble.
  const Real delta_rho = std::max(s.rho_l - s.rho_g, 0.0);
  const Real drift_scale =
      1.41 * std::pow(delta_rho * s.sigma * GRAVITY / (s.rho_l * s.rho_l), 0.25) * C2 * C4;
  v_gj = std::min(drift_scale * std::pow(1.0 - alpha, K1) * C3, MAX_V_GJ);
}

}

FlowType
flowType(Real j_l, Real j_g)
{
  if (j_l >= 0.0 && j_g >= 0.0)
    return FlowType::COCURRENT_UP;
  if (j_l <= 0.0 && j_g <= 0.0)
    return FlowType::COCURRENT_DOWN;
  if (j_g > 0.0)
    return FlowType::COUNTERCURRENT;
  return FlowType::UNDEFINED;
}

void
driftFluxParameters(
    const FluidState & state, Real dh, Real alpha, Real j_l, Real j_g, Real & C0, Real & v_gj)
{
  FluidState s = state;
  s.p = std::min(std::max(s.p, 1.0e-6 * s.p_crit), (1.0 - 1.0e-6) * s.p_crit);
  alpha = std::min(std::max(alpha, 0.0), 1.0);

  const FlowType type = flowType(j_l, j_g);
  if (type == FlowType::COCURRENT_UP || type == FlowType::COCURRENT_DOWN)
  {
    cocurrentParameters(s, dh, alpha, j_l, j_g, C0, v_gj);
    return;
  }

  // Counter-current flow: the two fluxes have opposite signs. Evaluate [1] at the two nearest
  // co-current points, (j_l, 0) and (0, j_g), and blend them with the weight of each projection
  // given by the share of the flux it keeps. Each projection lies on a boundary of a co-current
  // quadrant, so C0, K1, C3 and hence v_gj are continuous there, and the blend recovers
  // the projection when the dropped flux goes to zero.
  const Real w_l = std::abs(j_l) / (std::abs(j_l) + std::abs(j_g));
  const Real w_g = 1.0 - w_l;

  Real C0_l, v_l, C0_g, v_g;
  cocurrentParameters(s, dh, alpha, j_l, 0.0, C0_l, v_l);
  cocurrentParameters(s, dh, alpha, 0.0, j_g, C0_g, v_g);
  C0 = w_l * C0_l + w_g * C0_g;
  v_gj = w_l * v_l + w_g * v_g;
}

}
