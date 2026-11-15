#include "openPhase_utils.h"

Real
UTILS::BDF2_ddt(Real u, Real u_o, Real u_oo, Real dt, Real dt_o)
{
  Real rr = dt / dt_o;
  Real w0 = (2.0 * rr + 1.0) / ((rr + 1.0) * dt);
  Real w1 = -(rr + 1.0) / dt;
  Real w2 = rr * rr / ((rr + 1.0) * dt);

  return w0 * u + w1 * u_o + w2 * u_oo;
}

void
UTILS::linearReconstruction(Real u_W, Real u_E, Real u_P, Real &u_west, Real &u_east)
{
  // Reference:
  // [1] Berger, M., Aftosmis, M.J., Murman, S.M., 2005. Analysis of slope limiters on irreg- ular grids.
  //     In: AIAA Paper 2005-0490, 43rd AIAA Aerospace Sciences Meeting, Jan. 10e13, Reno, NV, 2005.
  Real wf = 0.0;
  if ((u_E - u_P)*(u_P - u_W) > 0.0)    // u_P is in between u_W and u_E, i.e., not a local extremum
    if (std::fabs(u_E - u_W) > 1.e-10)  // The difference is large enough, so reconstruction is meaningful
    {
      Real f = (u_P - u_W) / (u_E - u_W);
      wf = 2.0 * f * (1.0 - f) / ((1.0 - f) * (1.0 - f) + f * f);   // Eqn. (10) of Ref. [1]
    }
  // Linear reconstructed values
  u_west = u_P - 0.25 * wf * (u_E - u_W);   // Eqn. (5) of Ref. [1]
  u_east = u_P + 0.25 * wf * (u_E - u_W);
}

void
UTILS::WENOReconstruction(Real u_W, Real u_E, Real u_P, Real &u_west, Real &u_east)
{
  // Reference:
  // [2] Shu, C. W., Essentially Non-oscillatory and Weighted Essentially Non-oscillatory Schemes
  //     for Hyperbolic Conservation Laws, NASA/CR-97-206253, ICASE Report No. 97-65, 1997.

  double eps = 1e-6;
  // left side
  double u_cand0 = 1.5 * u_P - 0.5 * u_E;
  double u_cand1 = 0.5 * u_W + 0.5 * u_P;
  double beta0 = (u_P - u_E) * (u_P - u_E);
  double beta1 = (u_W - u_P) * (u_W - u_P);
  double alpha0 = ONE_THIRD / ((eps + beta0) * (eps + beta0));
  double alpha1 = TWO_THIRD / ((eps + beta1) * (eps + beta1));
  double w0 = alpha0 / (alpha0 + alpha1);
  double w1 = alpha1 / (alpha0 + alpha1);
  u_west = w0 * u_cand0 + w1 * u_cand1;

  // right side
  u_cand0 = 1.5 * u_P - 0.5 * u_W;
  u_cand1 = 0.5 * u_P + 0.5 * u_E;
  beta0 = (u_P - u_W) * (u_P - u_W);
  beta1 = (u_E - u_P) * (u_E - u_P);
  alpha0 = ONE_THIRD / ((eps + beta0) * (eps + beta0));
  alpha1 = TWO_THIRD / ((eps + beta1) * (eps + beta1));
  w0 = alpha0 / (alpha0 + alpha1);
  w1 = alpha1 / (alpha0 + alpha1);
  u_east = w0 * u_cand0 + w1 * u_cand1;
}

void
UTILS::WENO5Reconstruction(Real u_WW, Real u_W, Real u_E, Real u_EE, Real u_P, Real &u_west, Real &u_east)
{
  // Reference:
  // [2] Shu, C. W., Essentially Non-oscillatory and Weighted Essentially Non-oscillatory Schemes
  //     for Hyperbolic Conservation Laws, NASA/CR-97-206253, ICASE Report No. 97-65, 1997.

  double eps = 1e-6;
  // left side
  double u_cand0 = (11.0/6.0) * u_P - (7.0/6.0) * u_E + (1.0/3.0) * u_EE; // r = 0
  double u_cand1 = (1.0/3.0) * u_W + (5.0/6.0) * u_P - (1.0/6.0) * u_E; // r = 1
  double u_cand2 = -(1.0/6.0) * u_WW + (5.0/6.0) * u_W + (1.0/3.0) * u_P; // r = 2

  double beta2 = (13.0/12.0) * (u_WW - 2.0 * u_W + u_P) * (u_WW - 2.0 * u_W + u_P)
               + 0.25 * (u_WW - 4.0 * u_W + 3.0 * u_P) * (u_WW - 4.0 * u_W + 3.0 * u_P);
  double beta1 = (13.0/12.0) * (u_W - 2.0 * u_P + u_E) * (u_W - 2.0 * u_P + u_E)
               + 0.25 * (u_W - u_E) * (u_W - u_E);
  double beta0 = (13.0/12.0) * (u_P - 2.0 * u_E + u_EE) * (u_P - 2.0 * u_E + u_EE)
               + 0.25 * (3.0 * u_P - 4.0 * u_E + u_EE) * (3.0 * u_P - 4.0 * u_E + u_EE);

  double alpha0 = 0.1 / ((eps + beta0) * (eps + beta0));
  double alpha1 = 0.6 / ((eps + beta1) * (eps + beta1));
  double alpha2 = 0.3 / ((eps + beta2) * (eps + beta2));

  double alpha_sum = alpha0 + alpha1 + alpha2;

  double w0 = alpha0 / alpha_sum;
  double w1 = alpha1 / alpha_sum;
  double w2 = alpha2 / alpha_sum;

  u_west = w0 * u_cand0 + w1 * u_cand1 + w2 * u_cand2;

  // right side
  u_cand2 = (1.0/3.0) * u_WW - (7.0/6.0) * u_W + (11.0/6.0) * u_P; // r = 2
  u_cand1 = -(1.0/6.0) * u_W + (5.0/6.0) * u_P + (1.0/3.0) * u_E; // r = 1
  u_cand0 = (1.0/3.0) * u_P + (5.0/6.0) * u_E - (1.0/6.0) * u_EE; // r = 0

  // beta2 = (13.0/12.0) * (u_WW - 2.0 * u_W + u_P) * (u_WW - 2.0 * u_W + u_P)
  //       + 0.25 * (u_WW - 4.0 * u_W + 3.0 * u_P) * (u_WW - 4.0 * u_W + 3.0 * u_P);
  // beta1 = (13.0/12.0) * (u_W - 2.0 * u_P + u_E) * (u_W - 2.0 * u_P + u_E)
  //       + 0.25 * (u_W - u_E) * (u_W - u_E);
  // beta0 = (13.0/12.0) * (u_P - 2.0 * u_E + u_EE) * (u_P - 2.0 * u_E + u_EE)
  //       + 0.25 * (3.0 * u_P - 4.0 * u_E + u_EE) * (3.0 * u_P - 4.0 * u_E + u_EE);

  alpha0 = 0.3 / ((eps + beta0) * (eps + beta0));
  alpha1 = 0.6 / ((eps + beta1) * (eps + beta1));
  alpha2 = 0.1 / ((eps + beta2) * (eps + beta2));

  alpha_sum = alpha0 + alpha1 + alpha2;

  w0 = alpha0 / alpha_sum;
  w1 = alpha1 / alpha_sum;
  w2 = alpha2 / alpha_sum;

  u_east = w0 * u_cand0 + w1 * u_cand1 + w2 * u_cand2;
}

Real
UTILS::linear_interpolation(Real x, Real x0, Real y0, Real x1, Real y1)
{
  return y0 + (y1 - y0) / (x1 - x0) * (x - x0);
}

Real
UTILS::bilinear(Real x, Real y, Real x0, Real x1, Real y0, Real y1, Real z00, Real z01, Real z10, Real z11)
{
  return (z00 * (x1-x)*(y1-y) + z10 * (x-x0)*(y1-y) + z01 * (x1-x)*(y-y0) + z11 * (x-x0)*(y-y0))
          / ((x1 - x0) * (y1 - y0));
}
