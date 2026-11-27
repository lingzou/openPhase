#include "gtest/gtest.h"

#include "EPRIDriftFlux.h"

#include <cmath>

/**
  Verification against the eight sample problems of Table A-1 of EPRI NP-3989-SR Rev. 1 (Appendix A).

  The report does not list the fluid properties it used, so the saturated water and steam properties
  below are taken from the NIST Chemistry WebBook instead. The inputs therefore differ from the
  report's, and so do the results: the gold values in TABLE_A1 are what this implementation returns
  for these inputs, and are close to, but not identical with, the values printed in the report
  (C0 within 0.13%, void fraction within 0.2%, v_gj within 2.6%, the largest differences being at
  1000 psia). The gold values guard against regressions; they are not an independent validation.
 */

namespace
{

const Real PSI = 6894.757;
const Real P_CRIT = 22.064e6;

// Saturated properties at 14.7 psia and 1000 psia
// source: NIST Chemistry WebBook, https://webbook.nist.gov/chemistry/, accessed 11/28/2026
const EPRIDriftFlux::FluidState LOW_P = {
    958.35, 0.59781, 2.816400e-4, 1.223200e-5, 0.058915, 14.7 * PSI, P_CRIT};
const EPRIDriftFlux::FluidState HIGH_P = {
    741.61, 35.912, 9.166400e-5, 1.884300e-5, 0.017872, 1000.0 * PSI, P_CRIT};

struct SampleCase
{
  const EPRIDriftFlux::FluidState & fluid;
  Real D, j_l, j_g;     // m, m/s, m/s (0.05 ft or 1 ft, +-5 ft/s, +-10 ft/s)
  Real C0, v_gj, alpha; // gold values, v_gj in m/s
};

// cases 1-4: co-current upflow, cases 5-8: co-current downflow
// fluid is properties from NIST based on input pressure (from report)
// dh, j_f, and j_g are from report
// C_0, V_gj, and alpha are pre-calculated 'gold' values, they are not exactly the same values as reported
// due to uncertainties in fluid properties
const SampleCase TABLE_A1[] = {
    // fluid, dh (m),   j_f(m/s), j_g(m/s), C_0,        V_gj,          alpha
    {LOW_P,   0.01524,  1.524,    3.048,    1.20275374, 0.181034131,   0.536617431},
    {HIGH_P,  0.01524,  1.524,    3.048,    1.11067523, 0.0418661175,  0.595327237},
    {HIGH_P,  0.3048,   1.524,    3.048,    1.11090814, 0.0689698275,  0.592069778},
    {LOW_P,   0.3048,   1.524,    3.048,    1.19221396, 0.276233749,   0.532212476},
    {LOW_P,   0.3048,  -1.524,   -3.048,    1.03969968, 1.55919354,    0.954195665},
    {HIGH_P,  0.3048,  -1.524,   -3.048,    1.04974291, 1.47474573,    0.916780282},
    {HIGH_P,  0.01524, -1.524,   -3.048,    1.29316009, 0.562355187,   0.569722529},
    {LOW_P,   0.01524, -1.524,   -3.048,    1.30237016, 1.42272476,    0.672593552},
};

/**
 * The void fraction of Appendix A, i.e. the root of alpha (C0 j + v_gj) - j_g. This is what the
 * sample problems of Table A-1 actually ask for; the tabulated C0 and v_gj are intermediate
 * results of the same solve.
 *
 * C0 -> 1 and v_gj -> 0 as alpha -> 1, so the residual is -j_g at alpha = 0 and j_l at alpha = 1.
 * For co-current flow those have opposite signs, so [0, 1] always brackets a root; the assertion
 * below also catches a second root sneaking into the interval for one of these cases.
 */
Real
solveVoidFraction(const EPRIDriftFlux::FluidState & f, Real D, Real j_l, Real j_g)
{
  auto residual = [&](Real alpha)
  {
    Real C0, v_gj;
    EPRIDriftFlux::driftFluxParameters(f, D, alpha, j_l, j_g, C0, v_gj);
    return alpha * (C0 * (j_l + j_g) + v_gj) - j_g;
  };

  Real lo = 0.0, hi = 1.0;
  const bool lo_negative = residual(lo) < 0.0;
  EXPECT_NE(lo_negative, residual(hi) < 0.0) << "no root bracketed in [0, 1]";

  for (unsigned int k = 0; k < 60; k++)
  {
    const Real mid = 0.5 * (lo + hi);
    ((residual(mid) < 0.0) == lo_negative ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

}

// Table A-1: solve the drift-flux relation for the void fraction, then compare it, C0 and v_gj
// (evaluated at that void fraction) to the gold values
TEST(EPRIDriftFluxTest, TableA1)
{
  for (const auto & c : TABLE_A1)
  {
    const Real alpha = solveVoidFraction(c.fluid, c.D, c.j_l, c.j_g);
    EXPECT_NEAR(alpha, c.alpha, 1.0e-6 * c.alpha);

    Real C0, v_gj;
    EPRIDriftFlux::driftFluxParameters(c.fluid, c.D, alpha, c.j_l, c.j_g, C0, v_gj);
    EXPECT_NEAR(C0, c.C0, 1.0e-6 * c.C0);
    EXPECT_NEAR(v_gj, c.v_gj, 1.0e-6 * c.v_gj);
  }
}

TEST(EPRIDriftFluxTest, FlowType)
{
  using EPRIDriftFlux::FlowType;
  EXPECT_EQ(EPRIDriftFlux::flowType(1, 2), FlowType::COCURRENT_UP);
  EXPECT_EQ(EPRIDriftFlux::flowType(-1, -2), FlowType::COCURRENT_DOWN);
  EXPECT_EQ(EPRIDriftFlux::flowType(-1, 2), FlowType::COUNTERCURRENT);
  EXPECT_EQ(EPRIDriftFlux::flowType(1, -2), FlowType::UNDEFINED);
}

/**
  Counter-current flow is not covered by Table A-1 (or by [1] in any form we implement); it is
  extended from the co-current quadrants by projection. What can be tested is that the extension is
  continuous with them across all four quadrant boundaries, for both C0 and v_gj: both sides must
  approach the value on the boundary itself.

  The exception is the downflow side of j_l = 0: C3' is continuous at Re_l = 0 but with an
  (effectively) infinite slope -- it is 2.0 at Re_l = 0 and still about 1.7 at Re_l = 0.01 (D = 0.05
  ft) -- so that side cannot be compared at any practical distance from the boundary.
 */
TEST(EPRIDriftFluxTest, ContinuousAcrossQuadrantBoundaries)
{
  const Real eps = 1.0e-7;
  const Real D = 0.01524;

  for (const auto * f : {&LOW_P, &HIGH_P})
    for (Real alpha : {0.1, 0.5, 0.9})
    {
      // {j_l, j_g} on the boundary, and the direction normal to it in (j_l, j_g)
      const struct
      {
        Real j_l, j_g, d_l, d_g;
        bool smooth_below;
        const char * what;
      } boundaries[] = {
          {0.0, 3.0, 1.0, 0.0, true, "j_l = 0, j_g > 0 (Q1 | Q2)"},
          {2.0, 0.0, 0.0, 1.0, true, "j_g = 0, j_l > 0 (Q1 | Q4)"},
          {0.0, -3.0, 1.0, 0.0, false, "j_l = 0, j_g < 0 (Q3 | Q4)"},
          {-2.0, 0.0, 0.0, 1.0, true, "j_g = 0, j_l < 0 (Q3 | Q2)"},
      };

      for (const auto & b : boundaries)
      {
        Real C0_b, v_b, C0_lo, v_lo, C0_hi, v_hi;
        EPRIDriftFlux::driftFluxParameters(*f, D, alpha, b.j_l, b.j_g, C0_b, v_b);
        EPRIDriftFlux::driftFluxParameters(*f, D, alpha, b.j_l - eps * b.d_l, b.j_g - eps * b.d_g, C0_lo, v_lo);
        EPRIDriftFlux::driftFluxParameters(*f, D, alpha, b.j_l + eps * b.d_l, b.j_g + eps * b.d_g, C0_hi, v_hi);

        EXPECT_NEAR(C0_hi, C0_b, 1.0e-4 * C0_b) << b.what << ", alpha = " << alpha;
        EXPECT_NEAR(v_hi, v_b, 1.0e-4 * v_b) << b.what << ", alpha = " << alpha;
        EXPECT_NEAR(C0_lo, C0_b, 1.0e-4 * C0_b) << b.what << ", alpha = " << alpha;
        if (b.smooth_below)
          EXPECT_NEAR(v_lo, v_b, 1.0e-4 * v_b) << b.what << ", alpha = " << alpha;
      }
    }
}

// the extension keeps the co-current correlation exactly where the wrong-signed flux vanishes
TEST(EPRIDriftFluxTest, CountercurrentReducesToProjection)
{
  const Real alpha = 0.5, D = 0.01524;

  Real C0_ref, v_ref, C0, v;
  EPRIDriftFlux::driftFluxParameters(LOW_P, D, alpha, 2.0, 0.0, C0_ref, v_ref); // Q1 boundary
  EPRIDriftFlux::driftFluxParameters(LOW_P, D, alpha, 2.0, -1.0e-12, C0, v);    // Q4
  EXPECT_NEAR(C0, C0_ref, 1.0e-9 * C0_ref);
  EXPECT_NEAR(v, v_ref, 1.0e-9 * v_ref);

  EPRIDriftFlux::driftFluxParameters(LOW_P, D, alpha, 0.0, 3.0, C0_ref, v_ref); // Q1 boundary
  EPRIDriftFlux::driftFluxParameters(LOW_P, D, alpha, -1.0e-12, 3.0, C0, v);    // Q2
  EXPECT_NEAR(C0, C0_ref, 1.0e-9 * C0_ref);
  EXPECT_NEAR(v, v_ref, 1.0e-9 * v_ref);
}

// no NaN/inf at the limits of void fraction and for large |Re|
TEST(EPRIDriftFluxTest, Robustness)
{
  for (Real alpha : {0.0, 1e-12, 0.5, 1.0 - 1e-12, 1.0})
    for (Real j_l : {-100.0, -1.0, 0.0, 1.0, 100.0})
      for (Real j_g : {-100.0, -1.0, 0.0, 1.0, 100.0})
      {
        Real C0, v_gj;
        EPRIDriftFlux::driftFluxParameters(LOW_P, 0.01524, alpha, j_l, j_g, C0, v_gj);
        EXPECT_TRUE(std::isfinite(C0)) << alpha << " " << j_l << " " << j_g;
        EXPECT_TRUE(std::isfinite(v_gj)) << alpha << " " << j_l << " " << j_g;
        EXPECT_LE(v_gj, EPRIDriftFlux::MAX_V_GJ) << alpha << " " << j_l << " " << j_g;
      }
}
