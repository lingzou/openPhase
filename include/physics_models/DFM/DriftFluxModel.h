#pragma once

#include <vector>
#include "openPhaseProblem.h"
#include "SinglePhaseFluidProperties.h"

/**
  One-dimensional drift-flux model (DFM) without phase change.

  Unknowns, on a staggered grid (see the DOF layout below):
    cells: p, alpha (void fraction), T (temperature, the same for both phases)
    nodes: v_mix (mixture velocity), v_gj_bar (mass-weighted drift velocity)

  Equations: mixture mass, gas mass, mixture energy, mixture momentum (a velocity equation) and the algebraic
  relation between v_gj_bar and the drift velocity v_gj,
    v_gj_bar = rho_m (v_gj + (C0 - 1) v_mix) / (rho_m - (C0 - 1) alpha (rho_l - rho_g)),
  with C0 and v_gj given by the EPRI correlation (EPRIDriftFlux). There is no wall boiling and no interfacial mass
  transfer: the gas mass equation has no source term. The wall heat flux q_wall only heats the mixture.

  The coordinate x is along the pipe, and the pipe is vertical: 'vertical_up' (x pointing upward) or
  'vertical_down'. The EPRI correlation is always evaluated in the upward frame.

  DOF layout (n = n_elems):
    node i: 5*i (v_mix), 5*i+1 (v_gj_bar), cell i: 5*i+2 (p), 5*i+3 (alpha), 5*i+4 (T)
    the last node has only v_mix and v_gj_bar, so there are 5n+2 DOFs.

  Boundary conditions: inlet (node 0) mass fluxes of the two phases, given either by G_l_inlet and G_g_inlet
  (G = rho * alpha * v), or by the superficial velocities j_l_inlet and j_g_inlet (j = alpha * v); outlet (node n)
  pressure p_outlet. Fluid entering the domain through the outlet has the void fraction of the last cell and
  temperature T_inlet.

  The spatial discretization is first-order upwind.
 */
class DriftFluxModel : public openPhaseProblem
{
public:
  DriftFluxModel(const InputParameters & parameters);

  virtual void buildMesh() override final;
  virtual void addExternalVariables() override final;
  virtual void addPhysicalModel() override final;
  virtual void setupIC(double * u) override final;
  virtual void updateSolution(const double * u) override final;
  virtual void updateAuxVariables() override final;

  virtual void computeTranRes(double * res) override final;
  virtual void computeSpatialRes(double * res) override final;
  virtual void onTimestepEnd() override final;
  virtual void writeSolutions() override final;

  virtual void FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp) override final;

protected:
  /// fluid state (rho, e, h) of one phase at the inlet/outlet boundary
  struct BndryState
  {
    Real rho_l, rho_g, e_l, e_g;
    Real rho_mix(Real alpha) const { return alpha * rho_g + (1.0 - alpha) * rho_l; }
  };
  BndryState boundaryState(Real p, Real T) const;

  /// boundary and upwind fluxes at the nodes
  void updateFluxes();
  void momentumEquation(double * res);

  /// value at node i of a cell-centered quantity, linearly extrapolated from the two adjacent cells at the two ends
  Real nodeAverage(const std::vector<Real> & cell_values, unsigned i) const;

  /// superficial velocities, in the direction of x, from the mixture velocity and the drift velocity v_gj_bar
  Real liquidSuperficialVelocity(Real alpha, Real rho_g, Real rho_mix, Real v_mix, Real v_gj_bar) const
  { return (1.0 - alpha) * v_mix - alpha * rho_g / rho_mix * v_gj_bar; }
  Real gasSuperficialVelocity(Real alpha, Real rho_l, Real rho_mix, Real v_mix, Real v_gj_bar) const
  { return alpha * (v_mix + rho_l / rho_mix * v_gj_bar); }

protected:
  const UserObjectName _liquid_fp_name;
  const UserObjectName _gas_fp_name;
  const SinglePhaseFluidProperties * _liquid;
  const SinglePhaseFluidProperties * _gas;

  unsigned _subdomain_id;
  SubdomainName _subdomain_name;
  std::vector<Node *> _nodes;
  std::vector<Elem *> _elems;

  const Real _length;
  const Real _dh;
  const unsigned _n_elem;
  const Real _dx;
  const unsigned _n_node;

  const Real _roughness;
  const Real _p_crit;
  const Real _surf_tension;
  /// the EPRI correlation is evaluated with the void fraction limited to [_alpha_limit, 1 - _alpha_limit]
  const Real _alpha_limit;

  /// +1 (vertical_up) or -1 (vertical_down): the direction of x with respect to upward
  const Real _up;
  /// gravity component along x, positive if gravity decelerates flow in the +x direction
  const Real _gx;

  const Real _T_inlet;
  const Real _p_outlet;
  /// the inlet BC is given by superficial velocities (j) instead of mass fluxes (G)
  const bool _use_j_inlet;
  /// inlet liquid and gas values, either G [kg/m^2/s] or j [m/s]
  Real _inlet_l, _inlet_g;

  const Real _q_wall;
  const Real _aw;

  const Real _initial_v, _initial_p, _initial_T, _initial_alpha;

  // cell values
  std::vector<Real> _p, _alpha, _T;
  std::vector<Real> _rho_l, _rho_g, _e_l, _e_g, _mu_l, _mu_g;
  std::vector<Real> _alpha_rhog, _rho_mix, _rhoe_mix;
  std::vector<Real> _energy_drift_term;       // alpha rho_g rho_l / rho_mix * (h_g - h_l)
  std::vector<Real> _dpdx_f;                  // frictional pressure gradient

  // old values, for the time derivatives
  std::vector<Real> _alpha_rhog_o, _alpha_rhog_oo;
  std::vector<Real> _rho_mix_o, _rho_mix_oo;
  std::vector<Real> _rhoe_mix_o, _rhoe_mix_oo;
  std::vector<Real> _v_mix_o, _v_mix_oo;

  // node values
  std::vector<Real> _v_mix, _v_gj_bar;
  std::vector<Real> _v_l, _v_g;               // phase velocities, output only
  std::vector<Real> _v_gj, _C0;               // EPRI correlation

  // cell-averaged values of the node quantities
  std::vector<Real> _v_mix_cell, _v_gj_bar_cell;

  // node values interpolated from the cells
  std::vector<Real> _rho_mix_edge, _alpha_edge, _rho_l_edge, _rho_g_edge, _p_edge, _mu_l_edge, _mu_g_edge;

  // fluxes at the nodes
  std::vector<Real> _rho_mix_flux, _rho_g_flux, _energy_mix_flux, _rho_g_drift_flux, _energy_drift_flux;

public:
  static InputParameters validParams();
};
