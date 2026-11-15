#pragma once

#include "Moose.h"

namespace UTILS
{
const double ONE_THIRD = 1.0 / 3.0;
const double TWO_THIRD = 2.0 / 3.0;

Real BDF2_ddt(Real u, Real u_o, Real u_oo, Real dt, Real dt_o);
void linearReconstruction(Real u_W, Real u_E, Real u_P, Real &u_west, Real &u_east);
void WENOReconstruction(Real u_W, Real u_E, Real u_P, Real &u_west, Real &u_east);
void WENO5Reconstruction(Real u_WW, Real u_W, Real u_E, Real u_EE, Real u_P, Real &u_west, Real &u_east);

Real linear_interpolation(Real x, Real x0, Real y0, Real x1, Real y1);
Real bilinear(Real x, Real y, Real x0, Real x1, Real y0, Real y1, Real z00, Real z01, Real z10, Real z11);

}