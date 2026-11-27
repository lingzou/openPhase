#pragma once

#include "Moose.h"

/**
  EPRI full-range drift-flux correlation (Chexal-Lellouche) for vertical flows.

  Reference:
  [1] B. Chexal et al., A Full-Range Drift-Flux Correlation for Vertical Flows (Revision 1),
      EPRI NP-3989-SR, September 1986. Section 3 (pages 3-1 to 3-4) and Appendix A.

  The drift-flux relation is
    alpha = j_g / (C0 * j + v_gj),   j = j_l + j_g
  where C0 and v_gj are given by Section 3 of [1].

  Conventions:
  - SI units throughout. [1] states (page 3-4) that the model is numerically identical in SI units;
    the two normalizing diameters D1 = 0.125 ft and D2 = 0.3 ft are converted exactly, and g_c = 1.
  - The positive flow direction is up. j_l and j_g are the signed *superficial* velocities,
    j_l = (1 - alpha) * v_l, j_g = alpha * v_g, so the Reynolds numbers of [1] are
    Re_l = rho_l j_l D_h / mu_l and Re_g = rho_g j_g D_h / mu_g (signed, page 3-2).
  - rho_l, rho_g, mu_l, mu_g and sigma are the saturated properties at p.

  [1] defines the correlation for co-current upflow (j_l, j_g >= 0) and co-current downflow
  (j_l, j_g <= 0). It also gives a counter-current branch, which is not implemented here: it has
  two void fraction solutions below the CCFL line and none beyond it, and its C3 is not
  continuous at j_l = 0. Counter-current flow is not expected in the intended range of application;
  if it occurs, e.g., from numerical overshoot, driftFluxParameters() extends the co-current
  correlations continuously instead of failing.

  Known limitation: C3' is not well behaved for |Re_l| below about 1e-6 (see C3Prime() in EPRIDriftFlux.C).
 */

namespace EPRIDriftFlux
{

// upper bound imposed on v_gj, see driftFluxParameters()
constexpr Real MAX_V_GJ = 100.0;

/**
 * Fluid properties needed by the correlation. These are grouped into a struct so that the two
 * densities, and the two viscosities, cannot be transposed silently at a call site.
 */
struct FluidState
{
  Real rho_l = 0.0;  // saturated liquid density (kg/m^3)
  Real rho_g = 0.0;  // saturated gas/vapor density (kg/m^3)
  Real mu_l = 0.0;   // saturated liquid dynamic viscosity (Pa s)
  Real mu_g = 0.0;   // saturated gas/vapor dynamic viscosity (Pa s)
  Real sigma = 0.0;  // surface tension (N/m)
  Real p = 0.0;      // pressure (Pa), limited internally to [1e-6, 1 - 1e-6] * p_crit
  Real p_crit = 0.0; // critical pressure (Pa)
};

enum class FlowType
{
  COCURRENT_UP,   // j_l >= 0 and j_g >= 0
  COCURRENT_DOWN, // j_l <= 0 and j_g <= 0
  COUNTERCURRENT, // j_g > 0 and j_l < 0, handled by projection
  UNDEFINED       // j_g < 0 and j_l > 0, not covered by [1], handled by projection
};

FlowType flowType(Real j_l, Real j_g);

/**
 * Evaluate the drift-flux parameters C0 and v_gj of [1], Section 3.
 *
 * Co-current flow (j_l and j_g of the same sign, zero included) is evaluated as printed in [1]:
 * C3 is the upflow value for j_l, j_g >= 0 and C3' for j_l, j_g <= 0.
 *
 * Counter-current flow (j_l and j_g of opposite signs) is outside the data base of [1]. It is
 * handled by projection onto the co-current quadrants: C0 and v_gj depend on (j_l, j_g) only
 * through Re_l, Re_g and the sign tests in [1], so evaluating the correlation at the two nearest
 * co-current points, (j_l, 0) and (0, j_g), and blending the results is well defined for any
 * state. The weight of each projection is the share of the total flux |j_l| + |j_g| that it
 * keeps. As a result, C0, K1, C3 and v_gj are continuous across all four quadrant boundaries,
 * and reduce to the co-current correlation as the "wrong-signed" flux goes to zero. This is a
 * numerical extension, not physics: the blend weights are not fitted to data, the result has
 * slope discontinuities at the quadrant boundaries, and v_gj is lower than the value implied by
 * the counter-current branch of [1] near the CCFL line.
 *
 * Note that [1] itself is discontinuous across j_g = 0 for j_l > 0 if the quadrant formulas
 * are applied directly (the Reynolds number selecting A1, and so B1, K0, r and K1, switches
 * from Re_l to Re_g as soon as Re_g < 0); the projection avoids evaluating them there.
 *
 * v_gj is limited to MAX_V_GJ. The factors C2, C3' and C4 of [1] are each unbounded and
 * compound multiplicatively, so for a large hydraulic diameter at high |Re_l| the correlation
 * returns drift velocities of O(100 m/s) and above -- far outside the data base [1] was
 * validated against. The limit keeps such states from destabilizing the nonlinear solve; it is
 * not reached anywhere within the intended range of application. A blend of limited values
 * respects the limit as well.
 *
 * @param s fluid properties
 * @param dh hydraulic diameter (m)
 * @param alpha void fraction, limited to [0, 1] (no other limiter is applied)
 * @param C0 (output) distribution parameter, Eq. of page 3-1
 * @param v_gj (output) drift velocity (m/s), Eq. of page 3-2, limited to MAX_V_GJ
 */
void driftFluxParameters(
    const FluidState & s, Real dh, Real alpha, Real j_l, Real j_g, Real & C0, Real & v_gj);

}
