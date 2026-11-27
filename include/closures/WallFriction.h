#pragma once

#include "Moose.h"

/**
  Reference:
  [1] U.S. NRC, RELAP5/MOD3 Code Manual, Code Structure, System Models, and Solution Methods, NUREG/CR-5535, INEL-95/0174, Vol. 1, 1995.
  [2] U.S. NRC, RELAP5/MOD3 Code Manual, Models and Correlations, NUREG/CR-5535, INEL-95/0174, Vol. 4, 1995.

  [3] KAERI, MARS Code Manual, Volume 1: Code Structure, System Models, and Solution Methods, KAERI/TR-2812/2004.
  [4] Joshi, J.B. and Kumar, M. (2022). Multiphase Flows: Flow Regimes, Lower Order Models, and Correlations.
      In Multiphase Flows for Process Industries (eds V.V. Ranade and R.P. Utikar). https://doi.org/10.1002/9783527812066.ch2
 */

namespace WallFriction
{

/**
 * Darcy friction factor: laminar, turbulent (Zigrang-Sylvester approximation of Colebrook-White)
 * and the linear transition in between (2200 < Re < 3000).
 * @param Re Reynolds number (must not be negative)
 */
Real singlePhaseFrictionFactor(Real Re, Real dh, Real roughness, Real shape_factor = 1.0);

/**
 * Two-phase frictional pressure gradient (Pa/m) of [1] (Eqs. 3.3-163 to 3.3-174), written with the
 * signed superficial velocities j_l = (1 - alpha) v_l and j_g = alpha v_g. It reduces continuously to the
 * single-phase result for j_g = 0 (liquid only) and j_l = 0 (gas only), so no flow regime is needed,
 * and it has no singularity for alpha -> 1. The result has the sign of the mixture mass flux.
 */
Real twoPhasePressureGradient(Real rho_l, Real j_l, Real rho_g, Real j_g, Real mu_l, Real mu_g, Real dh, Real roughness);

}
