#include "SystemBase.h"
#include "SixEqnOneP_IsoT.h"

// Reference:
//   [1] L. Zou, H. Zhao, and H. Zhang,
//        Solving phase appearance/disappearance two-phase flow problems with high resolution staggered grid and
//        fully implicit schemes by the Jacobian-free Newton–Krylov Method
//        Computers & Fluids, Vol. 129, 179-188
//
//   [2] L. Zou, H. Zhao, and H. Zhang,
//        Implicitly solving phase appearance and disappearance problems using two- uid six-equation model,
//        Progress in Nuclear Energy 88 (2016) 198-210
//
//   There are some difference in expressing the momentum equations in the two papers.
//   They are selected by the input parameter 'momentum_form': 'motion' for (1) and 'full' for (2).
//   In Ref. [1], the phasic momentum equation is expressed as:
//        du/dt + u du/dx + 1/rho dp/dx - g + f_int = 0   ...... (1)
//   while in Ref. [2], it is
//        alpha * rho * du/dt + alpha * rho * u * du/dx + alpha * dp/dx - alpha * rho * g + F_int = 0   ...... (2)
//
//   Comments:
//   It appears that formulation (1) is more stable/robust than (2) for some problems when there is alpha = 0 or 1.
//   More specifically:
//        * square-wave propagation (1-st order spacial seems fine, 2-nd order results on p and v are worse)
//        * manometer (small level of convergence performance worsening)
//        * sedimentation problems (no obvious impact)
//        * sine-wave propagation and water facuet problems (no impact)
//   See also the additional observations in FourEqnOneP.C on the interfacial drag and the vanishing-phase
//   momentum equation. They were made with the 4-equation model and have not been re-checked for this model.
//
//   The two phase temperatures are strongly coupled by a (very large) interfacial heat transfer,
//   see Cell6E1P_IsoT::interfacialHeatTransfer().

/* Staggered-grid mesh arrangement

     cell 0       1         2                            n-1
   |---------|---------|---------|---------|---------|---------|
   0    2    6    8                                            6n
   1    3    7    9                                            6n+1
        4         10
        5         11
  v_l  alpha
  v_g  p
       T_l
       T_g

   (DOFs of edge i: 6i (v_l), 6i+1 (v_g); of cell i: 6i+2 (alpha), 6i+3 (p), 6i+4 (T_l), 6i+5 (T_g))
*/


/**** Data Structure for 6E1P_IsoT problems ****/
EdgeBase6E1P_IsoT*
Cell6E1P_IsoT::getOtherSideEdge(EdgeBase6E1P_IsoT* edge)
{
  return (edge == WEST_EDGE) ? EAST_EDGE : WEST_EDGE;
}

void
Cell6E1P_IsoT::setExtendedNghbrs()
{
  if (WEST_EDGE != nullptr) WEST_CELL = WEST_EDGE->getOtherSideCell(this);
  if (EAST_EDGE != nullptr) EAST_CELL = EAST_EDGE->getOtherSideCell(this);
}

void
Cell6E1P_IsoT::initialize(double alpha, double p, double T_l, double T_g)
{
  _p = p;           _p_o = p;           _p_oo = p;
  _alpha = alpha;   _alpha_o = alpha;   _alpha_oo = alpha;
  _T_l = T_l;       _T_l_o = T_l;       _T_l_oo = T_l;
  _T_g = T_g;       _T_g_o = T_g;       _T_g_oo = T_g;

  _rho_l = _model->rho_l(p, _T_l);
  _rho_l_o = _rho_l; _rho_l_oo = _rho_l;

  _rho_g = _model->rho_g(p, _T_g);
  _rho_g_o = _rho_g; _rho_g_oo = _rho_g;

  _e_l = _model->e_l(p, _T_l);
  _e_l_o = _e_l; _e_l_oo = _e_l;
  _e_g = _model->e_g(p, _T_g);
  _e_g_o = _e_g; _e_g_oo = _e_g;
}

void
Cell6E1P_IsoT::linearReconstruction(const CellValues6E1P_IsoT & west, const CellValues6E1P_IsoT & east)
{
  UTILS::linearReconstruction(west.alpha, east.alpha, _alpha, _alpha_w, _alpha_e);
  UTILS::linearReconstruction(west.p, east.p, _p, _p_w, _p_e);
  UTILS::linearReconstruction(west.T_l, east.T_l, _T_l, _T_l_w, _T_l_e);
  UTILS::linearReconstruction(west.T_g, east.T_g, _T_g, _T_g_w, _T_g_e);

  _rho_l_w = _model->rho_l(_p_w, _T_l_w);
  _rho_l_e = _model->rho_l(_p_e, _T_l_e);
  _rho_g_w = _model->rho_g(_p_w, _T_g_w);
  _rho_g_e = _model->rho_g(_p_e, _T_g_e);

  _e_l_w = _model->e_l(_p_w, _T_l_w);
  _e_l_e = _model->e_l(_p_e, _T_l_e);
  _e_g_w = _model->e_g(_p_w, _T_g_w);
  _e_g_e = _model->e_g(_p_e, _T_g_e);
}

void
Cell6E1P_IsoT::updateSolution(double alpha, double p, double T_l, double T_g)
{
  _alpha = alpha; _p = p; _T_l = T_l; _T_g = T_g;

  _rho_l = _model->rho_l(p, _T_l);
  _rho_g = _model->rho_g(p, _T_g);
  _e_l = _model->e_l(p, _T_l);
  _e_g = _model->e_g(p, _T_g);
}

double
Cell6E1P_IsoT::liquidMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_l() - WEST_EDGE->mass_flux_l()) / dx;
}

double
Cell6E1P_IsoT::gasMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_g() - WEST_EDGE->mass_flux_g()) / dx;
}

double
Cell6E1P_IsoT::interfacialHeatTransfer() const
{
  return Model6E1P_IsoT::INT_HT_COEFF * Model6E1P_IsoT::interfacialAreaDensity(_alpha) * (_T_l - _T_g);
}

double
Cell6E1P_IsoT::liquidEnergyRHS(double dx)
{
  double adv_term = (EAST_EDGE->energy_flux_l() - WEST_EDGE->energy_flux_l()) / dx;
  double alpha_v_term = _p * (EAST_EDGE->alpha_v_l() - WEST_EDGE->alpha_v_l()) / dx;

  return adv_term + alpha_v_term + interfacialHeatTransfer();
}

double
Cell6E1P_IsoT::gasEnergyRHS(double dx)
{
  double adv_term = (EAST_EDGE->energy_flux_g() - WEST_EDGE->energy_flux_g()) / dx;
  double alpha_v_term = _p * (EAST_EDGE->alpha_v_g() - WEST_EDGE->alpha_v_g()) / dx;

  return adv_term + alpha_v_term - interfacialHeatTransfer();
}

void
Cell6E1P_IsoT::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_CELL == nullptr) ? "nullptr" : WEST_CELL->name()) << " -> "
                     << ((WEST_EDGE == nullptr) ? "nullptr" : WEST_EDGE->name()) << " -> "
                     << _name << " -> "
                     << ((EAST_EDGE == nullptr) ? "nullptr" : EAST_EDGE->name()) << " -> "
                     << ((EAST_CELL == nullptr) ? "nullptr" : EAST_CELL->name()) << std::endl;
}

std::vector<unsigned>
Cell6E1P_IsoT::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_aDOF);  dofs.push_back(_pDOF); dofs.push_back(_Tl_DOF);  dofs.push_back(_Tg_DOF);
  if (WEST_CELL != nullptr)
  {
    dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());
    dofs.push_back(WEST_CELL->Tl_DOF());   dofs.push_back(WEST_CELL->Tg_DOF());
    Cell6E1P_IsoT * WW_CELL = WEST_CELL->west_cell();
    if (WW_CELL != nullptr)
    {
      dofs.push_back(WW_CELL->aDOF());   dofs.push_back(WW_CELL->pDOF());
      dofs.push_back(WW_CELL->Tl_DOF());   dofs.push_back(WW_CELL->Tg_DOF());
    }
  }
  if (WEST_EDGE != nullptr) { dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());}
  if (EAST_CELL != nullptr)
  {
    dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());
    dofs.push_back(EAST_CELL->Tl_DOF());   dofs.push_back(EAST_CELL->Tg_DOF());
    Cell6E1P_IsoT * EE_CELL = EAST_CELL->east_cell();
    if (EE_CELL != nullptr)
    {
      dofs.push_back(EE_CELL->aDOF());   dofs.push_back(EE_CELL->pDOF());
      dofs.push_back(EE_CELL->Tl_DOF());   dofs.push_back(EE_CELL->Tg_DOF());
    }
  }
  if (EAST_EDGE != nullptr) { dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());}
  return dofs;
}

void
Cell6E1P_IsoT::saveOldSlns()
{
  // save oldold values
  _p_oo = _p_o; _alpha_oo = _alpha_o; _T_l_oo = _T_l_o; _T_g_oo = _T_g_o;
  _rho_l_oo = _rho_l_o; _rho_g_oo = _rho_g_o;
  _e_l_oo = _e_l_o; _e_g_oo = _e_g_o;

  // save old values
  _p_o = _p; _alpha_o = _alpha; _T_l_o = _T_l; _T_g_o = _T_g;
  _rho_l_o = _rho_l; _rho_g_o  = _rho_g;
  _e_l_o = _e_l; _e_g_o = _e_g;
}

void
EdgeBase6E1P_IsoT::setNghbrCells(Cell6E1P_IsoT * west, Cell6E1P_IsoT * east)
{
  WEST_CELL = west;
  EAST_CELL = east;
}

Cell6E1P_IsoT*
EdgeBase6E1P_IsoT::getOtherSideCell(Cell6E1P_IsoT* cell)
{
  return (cell == WEST_CELL) ? EAST_CELL : WEST_CELL;
}

void
EdgeBase6E1P_IsoT::updateEdgeAvgValues()
{
  if (WEST_CELL && EAST_CELL)
  {
    _alpha_edge = 0.5 * (WEST_CELL->alpha() + EAST_CELL->alpha());
    _rho_l_edge = 0.5 * (WEST_CELL->rho_l() + EAST_CELL->rho_l());
    _rho_g_edge = 0.5 * (WEST_CELL->rho_g() + EAST_CELL->rho_g());
  }
  else if (WEST_CELL)
  {
    _alpha_edge = WEST_CELL->alpha();
    _rho_l_edge = WEST_CELL->rho_l();
    _rho_g_edge = WEST_CELL->rho_g();
  }
  else if (EAST_CELL)
  {
    _alpha_edge = EAST_CELL->alpha();
    _rho_l_edge = EAST_CELL->rho_l();
    _rho_g_edge = EAST_CELL->rho_g();
  }
  else
    mooseError("EdgeBase6E1P_IsoT::updateEdgeAvgValues() missing both side of cells");
}

void
EdgeBase6E1P_IsoT::setExtendedNghbrs()
{
  if (WEST_CELL != nullptr) WEST_EDGE = WEST_CELL->getOtherSideEdge(this);
  if (EAST_CELL != nullptr) EAST_EDGE = EAST_CELL->getOtherSideEdge(this);
}

void
EdgeBase6E1P_IsoT::linearReconstruction(double vl_W, double vl_E, double vg_W, double vg_E)
{
  UTILS::linearReconstruction(vl_W, vl_E, _vl, _vl_w, _vl_e);
  UTILS::linearReconstruction(vg_W, vg_E, _vg, _vg_w, _vg_e);
}

void
EdgeBase6E1P_IsoT::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_EDGE == nullptr) ? "nullptr" : WEST_EDGE->name()) << " -> "
                     << ((WEST_CELL == nullptr) ? "nullptr" : WEST_CELL->name()) << " -> "
                     << _name << " -> "
                     << ((EAST_CELL == nullptr) ? "nullptr" : EAST_CELL->name()) << " -> "
                     << ((EAST_EDGE == nullptr) ? "nullptr" : EAST_EDGE->name()) << std::endl;
}

std::vector<unsigned>
EdgeBase6E1P_IsoT::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_vlDOF); dofs.push_back(_vgDOF);
  if (WEST_CELL != nullptr) { dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());}
  if (WEST_EDGE != nullptr)
  {
    dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());
    EdgeBase6E1P_IsoT * WW_EDGE = WEST_EDGE->west_edge();
    if (WW_EDGE != nullptr ) { dofs.push_back(WW_EDGE->vlDOF());  dofs.push_back(WW_EDGE->vgDOF()); }
  }
  if (EAST_CELL != nullptr) { dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());}
  if (EAST_EDGE != nullptr)
  {
    dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());
    EdgeBase6E1P_IsoT * EE_EDGE = EAST_EDGE->east_edge();
    if (EE_EDGE != nullptr ) { dofs.push_back(EE_EDGE->vlDOF());  dofs.push_back(EE_EDGE->vgDOF()); }
  }
  return dofs;
}

double
EdgeBase6E1P_IsoT::liquidVelTranWeight() const
{
  return _model->isMotionForm() ? 1.0 : (1 - _alpha_edge) * _rho_l_edge;
}

double
EdgeBase6E1P_IsoT::gasVelTranWeight() const
{
  return _model->isMotionForm() ? 1.0 : _alpha_edge * _rho_g_edge;
}

double
EdgeBase6E1P_IsoT::liquidVelTranRes(double dt)
{
  return liquidVelTranWeight() * (_vl - _vl_o) / dt;
}

double
EdgeBase6E1P_IsoT::gasVelTranRes(double dt)
{
  return gasVelTranWeight() * (_vg - _vg_o) / dt;
}

double
EdgeBase6E1P_IsoT::liquidVelTranResBDF2(double dt, double dt_o)
{
  return liquidVelTranWeight() * UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
}

double
EdgeBase6E1P_IsoT::gasVelTranResBDF2(double dt, double dt_o)
{
  return gasVelTranWeight() * UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
}

double
EdgeBase6E1P_IsoT::interfacial_drag(double alpha_edge, double rho_l_edge, double rho_g_edge)
{
  double rho_mix = alpha_edge * rho_g_edge + (1 - alpha_edge) * rho_l_edge;
  double v_diff_sqr = (_vg - _vl) * std::fabs(_vg - _vl);

  return 0.125 * Model6E1P_IsoT::DRAG_COEFF * Model6E1P_IsoT::interfacialAreaDensity(alpha_edge) * rho_mix * v_diff_sqr;
}

void
EdgeBase6E1P_IsoT::assembleMomentumRHS(bool compute_int_drag, double dv_l_dx, double dv_g_dx, double dp_dx,
                                      double gravity_l, double gravity_g, double & rhs_l, double & rhs_g)
{
  double alpha_edge_l = std::max(1 - _alpha_edge, Model6E1P_IsoT::MOMENTUM_ALPHA_MIN);
  double alpha_edge_g = std::max(_alpha_edge, Model6E1P_IsoT::MOMENTUM_ALPHA_MIN);

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (_model->isMotionForm())
  {
    rhs_l = _vl * dv_l_dx + dp_dx / _rho_l_edge - gravity_l / _rho_l_edge / alpha_edge_l - int_drag / alpha_edge_l / _rho_l_edge;
    rhs_g = _vg * dv_g_dx + dp_dx / _rho_g_edge - gravity_g / _rho_g_edge / alpha_edge_g + int_drag / alpha_edge_g / _rho_g_edge;
  }
  else
  {
    rhs_l = (1 - _alpha_edge) * _rho_l_edge * _vl * dv_l_dx + (1 - _alpha_edge) * dp_dx - gravity_l - int_drag;
    rhs_g =      _alpha_edge  * _rho_g_edge * _vg * dv_g_dx +      _alpha_edge  * dp_dx - gravity_g + int_drag;
  }
}

void
EdgeBase6E1P_IsoT::computeUpwindFluxes(const FaceState6E1P_IsoT & west, const FaceState6E1P_IsoT & east)
{
  const FaceState6E1P_IsoT & up_l = (_vl > 0) ? west : east;
  const FaceState6E1P_IsoT & up_g = (_vg > 0) ? west : east;

  _mass_flux_l = _vl * (1 - up_l.alpha) * up_l.rho_l;
  _mass_flux_g = _vg * up_g.alpha * up_g.rho_g;
  _energy_flux_l = _vl * (1 - up_l.alpha) * up_l.rho_l * up_l.e_l;
  _energy_flux_g = _vg * up_g.alpha * up_g.rho_g * up_g.e_g;
  _alpha_v_l = _vl * (1 - up_l.alpha);
  _alpha_v_g = _vg * up_g.alpha;
}

void
vBndryEdge6E1P_IsoT::computeFluxes()
{
  double p_ghost = (WEST_CELL == nullptr) ? EAST_CELL->p() : WEST_CELL->p();
  double rho_l_ghost = _model->rho_l(p_ghost, _T_l_bc);
  double rho_g_ghost = _model->rho_g(p_ghost, _T_g_bc);
  double e_l_ghost = _model->e_l(p_ghost, _T_l_bc);
  double e_g_ghost = _model->e_g(p_ghost, _T_g_bc);

  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
  _energy_flux_l = _mass_flux_l * e_l_ghost;
  _energy_flux_g = _mass_flux_g * e_g_ghost;
  _alpha_v_l = (1 - _alpha_bc) * _vl;
  _alpha_v_g = _alpha_bc * _vg;
}

FaceState6E1P_IsoT
pBndryEdge6E1P_IsoT::bndryState() const
{
  return {_alpha_bc, _model->rho_l(_p_bc, _T_l_bc), _model->rho_g(_p_bc, _T_g_bc),
          _model->e_l(_p_bc, _T_l_bc), _model->e_g(_p_bc, _T_g_bc)};
}

void
pBndryEdge6E1P_IsoT::computeFluxes()
{
  computeUpwindFluxes((WEST_CELL == nullptr) ? bndryState() : WEST_CELL->averageState(),
                      (EAST_CELL == nullptr) ? bndryState() : EAST_CELL->averageState());
}

void
pBndryEdge6E1P_IsoT::computeFluxes2nd()
{
  computeUpwindFluxes((WEST_CELL == nullptr) ? bndryState() : WEST_CELL->eastState(),
                      (EAST_CELL == nullptr) ? bndryState() : EAST_CELL->westState());
}

void
pWESTBndryEdge6E1P_IsoT::computeRHS(bool compute_int_drag, unsigned /*order*/, double dx, double & rhs_l, double & rhs_g)
{
  double dp_dx = 2 * (EAST_CELL->p() - _p_bc) / dx;

  double dv_l_dx = (_vl < 0) ? (EAST_EDGE->v_l() - _vl) / dx : 0;
  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g();

  double dv_g_dx = (_vg < 0) ? (EAST_EDGE->v_g() - _vg) / dx : 0;
  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g();

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}

void
pEASTBndryEdge6E1P_IsoT::computeRHS(bool compute_int_drag, unsigned /*order*/, double dx, double & rhs_l, double & rhs_g)
{
  double dp_dx = 2 * (_p_bc - WEST_CELL->p()) / dx;

  double dv_l_dx = (_vl > 0) ? (_vl - WEST_EDGE->v_l()) / dx : 0;
  double gravity_l = (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();

  double dv_g_dx = (_vg > 0) ? (_vg - WEST_EDGE->v_g()) / dx : 0;
  double gravity_g = WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}

void
IntEdge6E1P_IsoT::computeFluxes()
{
  computeUpwindFluxes(WEST_CELL->averageState(), EAST_CELL->averageState());
}

void
IntEdge6E1P_IsoT::computeFluxes2nd()
{
  computeUpwindFluxes(WEST_CELL->eastState(), EAST_CELL->westState());
}

void
IntEdge6E1P_IsoT::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double dv_l_dx = 0, dv_g_dx = 0;
  if (order == 1)
  {
    dv_l_dx = (_vl > 0) ? (_vl - WEST_EDGE->v_l()) / dx : (EAST_EDGE->v_l() - _vl) / dx;
    dv_g_dx = (_vg > 0) ? (_vg - WEST_EDGE->v_g()) / dx : (EAST_EDGE->v_g() - _vg) / dx;
  }
  else if (order == 2)
  {
    dv_l_dx = (_vl > 0) ? (_vl_e - WEST_EDGE->vl_e()) / dx : (EAST_EDGE->vl_w() - _vl_w) / dx;
    dv_g_dx = (_vg > 0) ? (_vg_e - WEST_EDGE->vg_e()) / dx : (EAST_EDGE->vg_w() - _vg_w) / dx;
  }
  else
    mooseError("order not supported in IntEdge6E1P_IsoT::computeRHS");

  double dp_dx = (EAST_CELL->p() - WEST_CELL->p()) / dx;

  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g()
                   + (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();
  gravity_l *= 0.5;

  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g()
                   + WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();
  gravity_g *= 0.5;

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}
/**** End of Data Structure for 6E1P_IsoT problems ****/

registerMooseObject("openPhaseApp", SixEqnOneP_IsoT);

namespace
{

/// Boundary edge object described by a BndryConfig6E1P_IsoT
std::unique_ptr<EdgeBase6E1P_IsoT>
makeBndryEdge(const BndryConfig6E1P_IsoT & bc, bool is_west)
{
  if (bc.type == BndryConfig6E1P_IsoT::VELOCITY)
    return std::make_unique<vBndryEdge6E1P_IsoT>(bc);
  else if (is_west)
    return std::make_unique<pWESTBndryEdge6E1P_IsoT>(bc);
  else
    return std::make_unique<pEASTBndryEdge6E1P_IsoT>(bc);
}

double
ghostValue(BndryConfig6E1P_IsoT::Ghost ghost, double bc_value, double cell_value, bool outflow)
{
  switch (ghost)
  {
    case BndryConfig6E1P_IsoT::BC_VALUE:       return bc_value;
    case BndryConfig6E1P_IsoT::ZERO_GRADIENT:  return cell_value;
    case BndryConfig6E1P_IsoT::UPWIND:         return outflow ? cell_value : bc_value;
  }
  mooseError("Unknown ghost-cell treatment.");
}

/// Ghost-cell values used by the 2nd-order reconstruction next to a boundary
CellValues6E1P_IsoT
ghostCell(const BndryConfig6E1P_IsoT & bc, const Cell6E1P_IsoT & adjacent_cell, bool outflow)
{
  return {ghostValue(bc.ghost_alpha, bc.alpha, adjacent_cell.alpha(), outflow),
          ghostValue(bc.ghost_p,     bc.p,     adjacent_cell.p(),     outflow),
          ghostValue(bc.ghost_T,     bc.T_l,   adjacent_cell.T_l(),   outflow),
          ghostValue(bc.ghost_T,     bc.T_g,   adjacent_cell.T_g(),   outflow)};
}

BndryConfig6E1P_IsoT
velocityBndry(const std::string & name, double vl, double vg, double alpha, double T,
              BndryConfig6E1P_IsoT::Ghost ghost_p, BndryConfig6E1P_IsoT::Ghost ghost_alpha, BndryConfig6E1P_IsoT::Ghost ghost_T)
{
  BndryConfig6E1P_IsoT bc;
  bc.name = name;  bc.type = BndryConfig6E1P_IsoT::VELOCITY;
  bc.vl = vl;  bc.vg = vg;  bc.alpha = alpha;  bc.T_l = T;  bc.T_g = T;
  bc.ghost_p = ghost_p;  bc.ghost_alpha = ghost_alpha;  bc.ghost_T = ghost_T;
  return bc;
}

BndryConfig6E1P_IsoT
pressureBndry(const std::string & name, double p, double alpha, double T,
              BndryConfig6E1P_IsoT::Ghost ghost_p, BndryConfig6E1P_IsoT::Ghost ghost_alpha, BndryConfig6E1P_IsoT::Ghost ghost_T)
{
  BndryConfig6E1P_IsoT bc;
  bc.name = name;  bc.type = BndryConfig6E1P_IsoT::PRESSURE;
  bc.p = p;  bc.alpha = alpha;  bc.T_l = T;  bc.T_g = T;
  bc.ghost_p = ghost_p;  bc.ghost_alpha = ghost_alpha;  bc.ghost_T = ghost_T;
  return bc;
}

/// All the problem-dependent settings (topology, boundary conditions, initial conditions) live here.
/// T is the temperature of both phases in the initial and boundary conditions.
ProblemConfig6E1P_IsoT
makeProblemConfig(unsigned problem_type, double length, double T)
{
  typedef BndryConfig6E1P_IsoT B;
  ProblemConfig6E1P_IsoT cfg;

  switch (problem_type)
  {
    case SixEqnOneP_IsoT::SINE_WAVE_PERIODIC:
      cfg.periodic = true;
      cfg.int_drag = false;
      cfg.vl_init = 1;  cfg.vg_init = 1;
      cfg.cell_ic = [length, T](double xx)
      { return CellIC6E1P_IsoT{0.5 + 0.2 * std::sin(2 * M_PI * xx / length), 1e5, T, T, 0}; };
    break;

    case SixEqnOneP_IsoT::SQUARE_WAVE_PERIODIC:
      cfg.periodic = true;
      cfg.int_drag = false;
      cfg.vl_init = 1;  cfg.vg_init = 1;
      cfg.cell_ic = [T](double xx) { return CellIC6E1P_IsoT{((xx < 0.2) || (xx > 0.4)) ? 1.0 : 0.0, 1e5, T, T, 0}; };
    break;

    case SixEqnOneP_IsoT::MANOMETER:
      cfg.periodic = false;
      cfg.int_drag = true;
      cfg.west = pressureBndry("INLET",  1e5, 1, T, B::BC_VALUE, B::BC_VALUE, B::BC_VALUE);
      cfg.east = pressureBndry("OUTLET", 1e5, 1, T, B::BC_VALUE, B::BC_VALUE, B::BC_VALUE);
      cfg.vl_init = -1;  cfg.vg_init = -1;
      cfg.cell_ic = [T](double xx)
      {
        const double p_atm = 1e5;
        if (xx < 5)         // left gas column
          return CellIC6E1P_IsoT{1, p_atm + 0.5 * 9.81 * xx, T, T, 9.81};
        else if (xx < 10)   // left water column
          return CellIC6E1P_IsoT{0, p_atm + 0.5 * 9.81 * 5 + 1000 * 9.81 * (xx - 5), T, T, 9.81};
        else if (xx < 15)   // right water column
          return CellIC6E1P_IsoT{0, p_atm + 0.5 * 9.81 * 5 + 1000 * 9.81 * (15 - xx), T, T, -9.81};
        else                // right gas column
          return CellIC6E1P_IsoT{1, p_atm + 0.5 * 9.81 * (20 - xx), T, T, -9.81};
      };
    break;

    case SixEqnOneP_IsoT::SEDIMENTATION:
      cfg.periodic = false;
      cfg.int_drag = true;
      cfg.west = velocityBndry("TOP",    0, 0, 1, T, B::ZERO_GRADIENT, B::ZERO_GRADIENT, B::ZERO_GRADIENT);
      cfg.east = velocityBndry("OUTLET", 0, 0, 1, T, B::ZERO_GRADIENT, B::ZERO_GRADIENT, B::ZERO_GRADIENT);
      cfg.vl_init = 0;  cfg.vg_init = 0;
      cfg.cell_ic = [T](double) { return CellIC6E1P_IsoT{0.5, 1e5, T, T, -9.81}; };
    break;

    case SixEqnOneP_IsoT::WATER_FAUCET:
      cfg.periodic = false;
      cfg.int_drag = false;
      cfg.west = velocityBndry("TOP",    10, 0, 0.2, T,  B::ZERO_GRADIENT, B::BC_VALUE, B::BC_VALUE);
      cfg.east = pressureBndry("OUTLET", 1e5, 0.2, T,    B::BC_VALUE,      B::UPWIND,   B::BC_VALUE);
      cfg.vl_init = 10;  cfg.vg_init = 0;
      cfg.cell_ic = [T](double) { return CellIC6E1P_IsoT{0.2, 1e5, T, T, 9.81}; };
    break;

    default:
      mooseError("Problem type not supported.");
  }

  return cfg;
}

} // namespace

InputParameters
SixEqnOneP_IsoT::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("problem_type", "which problem? see SixEqnOneP_IsoT::ProblemType");
  params.addRangeCheckedParam<unsigned>("order", "order>=1 & order<=2", "spatial order (1 or 2)");
  params.addRangeCheckedParam<Real>("length", "length>0", "length");
  params.addRangeCheckedParam<unsigned>("n_elems", "n_elems>=2", "# of elements");

  params.addRequiredParam<UserObjectName>("liquid", "Name of the liquid fluid properties object in [FluidProperties]");
  params.addRequiredParam<UserObjectName>("gas", "Name of the gas fluid properties object in [FluidProperties]");
  params.addParam<Real>("temperature", 300.0, "Temperature [K] of both phases in the initial and boundary conditions");

  // motion: equation (1) of Ref. [1], full: equation (2) of Ref. [2], see the comments at the top of this file
  params.addParam<MooseEnum>("momentum_form", MooseEnum("motion full", "motion"),
                             "Momentum equation form: 'motion' (velocity equation divided by alpha*rho) or "
                             "'full' (alpha*rho weighted momentum balance)");

  return params;
}

SixEqnOneP_IsoT::SixEqnOneP_IsoT(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _problem_type(getParam<unsigned>("problem_type")),
  _liquid_fp_name(getParam<UserObjectName>("liquid")),
  _gas_fp_name(getParam<UserObjectName>("gas")),
  _order(getParam<unsigned>("order")),
  _length(getParam<Real>("length")),
  _n_elems(getParam<unsigned>("n_elems")),
  _n_nodes(_n_elems+1)
{
  _dx = _length / _n_elems;

  _model.setMotionForm(getParam<MooseEnum>("momentum_form") == "motion");

  if ((_problem_type < SINE_WAVE_PERIODIC) || (_problem_type > WATER_FAUCET))
    paramError("problem_type", "Unknown problem type ", _problem_type, ", it must be between ",
               SINE_WAVE_PERIODIC, " and ", WATER_FAUCET, ".");

  // the initial condition of the manometer problem is built for a 20 m long U-tube,
  // and its mid-point (the bottom of the U-tube) is where results are sampled
  if (_problem_type == MANOMETER)
  {
    if (std::fabs(_length - 20) > 1e-12)
      paramError("length", "The manometer problem is defined for length = 20, but ", _length, " is given.");
    if (_n_elems % 2 != 0)
      paramError("n_elems", "The manometer problem needs an even number of elements, but ", _n_elems, " is given.");
  }

  _cfg = makeProblemConfig(_problem_type, _length, getParam<Real>("temperature"));
  _compute_int_drag = _cfg.int_drag;
  _n_DOFs = _n_elems * 6 + (_cfg.periodic ? 0 : 2);

  buildTopology();
}

void
SixEqnOneP_IsoT::buildTopology()
{
  for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(std::make_unique<Cell6E1P_IsoT>("CELL_"+std::to_string(i)));

  // periodic: n edges; otherwise n+1 edges, with the first and the last being boundary edges
  if (!_cfg.periodic)   _edges.push_back(makeBndryEdge(_cfg.west, true));
  for (unsigned i = 0; i < (_cfg.periodic ? _n_elems : _n_elems - 1); i++)   _edges.push_back(std::make_unique<IntEdge6E1P_IsoT>("EDGE_"+std::to_string(i)));
  if (!_cfg.periodic)   _edges.push_back(makeBndryEdge(_cfg.east, false));

  for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i].get(), _edges[(i + 1) % _edges.size()].get());

  for (unsigned i = 0; i < _edges.size(); i++)
  {
    Cell6E1P_IsoT * west = (i > 0) ? _cells[i-1].get() : (_cfg.periodic ? _cells.back().get() : nullptr);
    Cell6E1P_IsoT * east = (i < _n_elems) ? _cells[i].get() : nullptr;
    _edges[i]->setNghbrCells(west, east);
  }

  for (auto & cell : _cells)   cell->setModel(&_model);
  for (auto & edge : _edges)   edge->setModel(&_model);
}

void
SixEqnOneP_IsoT::addExternalVariables()
{
  _sim.addMooseAuxVar("p", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("alpha", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("T_l", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("T_g", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("vl", FEType(FIRST, LAGRANGE), {_subdomain_name});
  _sim.addMooseAuxVar("vg", FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
SixEqnOneP_IsoT::addPhysicalModel()
{
  // the [FluidProperties] objects are created after this problem is constructed, so look them up here
  _model.setFluidProperties(&_sim.getUserObject<SinglePhaseFluidProperties>(_liquid_fp_name),
                            &_sim.getUserObject<SinglePhaseFluidProperties>(_gas_fp_name));
}

void
SixEqnOneP_IsoT::buildMesh()
{
  _subdomain_id = getNextSubdomainId();
  _subdomain_name = name();
  _mesh.setSubdomainName(_subdomain_id, _subdomain_name);

  // points
  Point p(0, 0, 0);
  for (unsigned i = 0; i < _n_elems + 1; i++)
  {
    Node * nd = _mesh.getMesh().add_point(p);
    _nodes.push_back(nd);
    p(0) += _dx;
  }

  // elems
  for (unsigned i = 0; i < _n_elems; i++)
  {
    Elem * elem = _mesh.getMesh().add_elem(new Edge2);
    elem->subdomain_id() = _subdomain_id;
    elem->set_node(0) = _nodes[i];
    elem->set_node(1) = _nodes[i + 1];
    _elems.push_back(elem);
  }
}

void
SixEqnOneP_IsoT::setDOFoffset(unsigned offset)
{
  _DOF_offset = offset;
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->setDOF(_DOF_offset + 6*i,      _DOF_offset + 6*i + 1);
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->setDOF(_DOF_offset + 6*i + 2,  _DOF_offset + 6*i + 3, _DOF_offset + 6*i + 4, _DOF_offset + 6*i + 5);
}

void
SixEqnOneP_IsoT::setupExtendedConnections()
{
  for(auto& itr : _edges)   itr->setExtendedNghbrs();
  for(auto& itr : _cells)   itr->setExtendedNghbrs();
}

void
SixEqnOneP_IsoT::setupIC(double * u)
{
  for (auto & edge : _edges)   edge->initialize(_cfg.vl_init, _cfg.vg_init);

  for (unsigned i = 0; i < _cells.size(); i++)
  {
    CellIC6E1P_IsoT ic = _cfg.cell_ic((i + 0.5) * _dx);
    _cells[i]->initialize(ic.alpha, ic.p, ic.T_l, ic.T_g);
    _cells[i]->set_g(ic.g);
  }

  // the solution vector is filled from the cell/edge objects so the two never disagree
  for (unsigned i = 0; i < _edges.size(); i++)
  {
    u[6*i]   = _edges[i]->v_l();
    u[6*i+1] = _edges[i]->v_g();
  }
  for (unsigned i = 0; i < _cells.size(); i++)
  {
    u[6*i+2] = _cells[i]->alpha();
    u[6*i+3] = _cells[i]->p();
    u[6*i+4] = _cells[i]->T_l();
    u[6*i+5] = _cells[i]->T_g();
  }

  writeSolutions();
}

void
SixEqnOneP_IsoT::updateSolution(const double * u)
{
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateSolution(u[6*i], u[6*i+1]);    // vl, vg
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->updateSolution(u[6*i+2], u[6*i+3], u[6*i+4], u[6*i+5]);  // alpha, p, T_l, T_g

  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateEdgeAvgValues();
}

void
SixEqnOneP_IsoT::computeTranRes(double * res)
{
  if ((_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1)) // bdf1 or step 1 of bdf2
  {
    for(unsigned i = 0; i < _edges.size(); i++)
    {
      res[6*i] = _edges[i]->liquidVelTranRes(_sim.dt());
      res[6*i+1] = _edges[i]->gasVelTranRes(_sim.dt());
    }
    for(unsigned i = 0; i < _cells.size(); i++)
    {
      res[6*i+2] = _cells[i]->liquidMassTranRes(_sim.dt());
      res[6*i+3] = _cells[i]->gasMassTranRes(_sim.dt());
      res[6*i+4] = _cells[i]->liquidEnergyTranRes(_sim.dt()) * ENERGY_SCALING;
      res[6*i+5] = _cells[i]->gasEnergyTranRes(_sim.dt()) * ENERGY_SCALING;
    }
  }
  else
  {
    for(unsigned i = 0; i < _edges.size(); i++)
    {
      res[6*i] = _edges[i]->liquidVelTranResBDF2(_sim.dt(), _sim.dtOld());
      res[6*i+1] = _edges[i]->gasVelTranResBDF2(_sim.dt(), _sim.dtOld());
    }
    for(unsigned i = 0; i < _cells.size(); i++)
    {
      res[6*i+2] = _cells[i]->liquidMassTranResBDF2(_sim.dt(), _sim.dtOld());
      res[6*i+3] = _cells[i]->gasMassTranResBDF2(_sim.dt(), _sim.dtOld());
      res[6*i+4] = _cells[i]->liquidEnergyTranResBDF2(_sim.dt(), _sim.dtOld()) * ENERGY_SCALING;
      res[6*i+5] = _cells[i]->gasEnergyTranResBDF2(_sim.dt(), _sim.dtOld()) * ENERGY_SCALING;
    }
  }
}

void
SixEqnOneP_IsoT::computeSpatialRes(double * rhs)
{
  for(unsigned i = 0; i < _edges.size(); i++)
    _edges[i]->computeRHS(_compute_int_drag, _order, _dx, rhs[6*i], rhs[6*i+1]);

  for(unsigned i = 0; i < _cells.size(); i++)
  {
    rhs[6*i+2] = _cells[i]->liquidMassRHS(_dx);
    rhs[6*i+3] = _cells[i]->gasMassRHS(_dx);
    rhs[6*i+4] = _cells[i]->liquidEnergyRHS(_dx) * ENERGY_SCALING;
    rhs[6*i+5] = _cells[i]->gasEnergyRHS(_dx) * ENERGY_SCALING;
  }
}

void
SixEqnOneP_IsoT::linearReconstruction()
{
  if (_order != 2)
    return;

  // cells: neighbors across the domain ends are wrapped around (periodic) or taken from the boundary treatment
  const unsigned n_cells = _cells.size();
  for (unsigned i = 0; i < n_cells; i++)
  {
    CellValues6E1P_IsoT west, east;

    if (i > 0)
      west = _cells[i-1]->values();
    else if (_cfg.periodic)
      west = _cells.back()->values();
    else
      west = ghostCell(_cfg.west, *_cells[0], _edges.front()->v_l() < 0);

    if (i < n_cells - 1)
      east = _cells[i+1]->values();
    else if (_cfg.periodic)
      east = _cells.front()->values();
    else
      east = ghostCell(_cfg.east, *_cells[n_cells-1], _edges.back()->v_l() > 0);

    _cells[i]->linearReconstruction(west, east);
  }

  // edges: wrapped around (periodic) or linearly extrapolated beyond the domain ends
  const unsigned n_edges = _edges.size();
  for (unsigned i = 0; i < n_edges; i++)
  {
    double vl_W, vg_W, vl_E, vg_E;

    if (i > 0)
    {
      vl_W = _edges[i-1]->v_l();        vg_W = _edges[i-1]->v_g();
    }
    else if (_cfg.periodic)
    {
      vl_W = _edges.back()->v_l();      vg_W = _edges.back()->v_g();
    }
    else
    {
      vl_W = 2*_edges[0]->v_l() - _edges[1]->v_l();   vg_W = 2*_edges[0]->v_g() - _edges[1]->v_g();
    }

    if (i < n_edges - 1)
    {
      vl_E = _edges[i+1]->v_l();        vg_E = _edges[i+1]->v_g();
    }
    else if (_cfg.periodic)
    {
      vl_E = _edges.front()->v_l();     vg_E = _edges.front()->v_g();
    }
    else
    {
      vl_E = 2*_edges[n_edges-1]->v_l() - _edges[n_edges-2]->v_l();
      vg_E = 2*_edges[n_edges-1]->v_g() - _edges[n_edges-2]->v_g();
    }

    _edges[i]->linearReconstruction(vl_W, vl_E, vg_W, vg_E);
  }
}

void
SixEqnOneP_IsoT::updateAuxVariables()
{
  switch (_order)
  {
    case 1:     for(auto& edge : _edges)   edge->computeFluxes();       break;
    case 2:     for(auto& edge : _edges)   edge->computeFluxes2nd();    break;
    default :   mooseError("Spatial order not implemented.");
  }
}

void
SixEqnOneP_IsoT::onTimestepBegin()
{
}

void
SixEqnOneP_IsoT::onTimestepEnd()
{
  // save old solutions
  for(auto& itr : _cells)   itr->saveOldSlns();
  for(auto& itr : _edges)   itr->saveOldSlns();

  if (_problem_type == MANOMETER)
  {
    time.push_back(_sim.time());
    v_l_bottom.push_back(_edges[_n_elems/2]->v_l());
    p_bottom.push_back(0.5 * (_cells[_n_elems/2-1]->p()+_cells[_n_elems/2]->p()));

    double h_l = 0, h_r = 0;
    for(unsigned i = 0; i < _n_elems/2; i++)
    {
      h_l += (1.0 - _cells[i]->alpha()) * _dx;
      h_r += (1.0 - _cells[_n_elems-1-i]->alpha()) * _dx;
    }
    h_left.push_back(h_l);
    h_right.push_back(h_r);
  }

  writeSolutions();
}

void
SixEqnOneP_IsoT::writeSolutions()
{
  MooseVariableFieldBase & alpha_var = _sim.getVariable(0, "alpha");
  NumericVector<Number> & alpha_sln = alpha_var.sys().solution();
  MooseVariableFieldBase & p_var = _sim.getVariable(0, "p");
  NumericVector<Number> & p_sln = p_var.sys().solution();
  MooseVariableFieldBase & T_l_var = _sim.getVariable(0, "T_l");
  NumericVector<Number> & T_l_sln = T_l_var.sys().solution();
  MooseVariableFieldBase & T_g_var = _sim.getVariable(0, "T_g");
  NumericVector<Number> & T_g_sln = T_g_var.sys().solution();
  for (unsigned i = 0; i < _elems.size(); i++)
  {
    dof_id_type dof = _elems[i]->dof_number(alpha_var.sys().number(), alpha_var.number(), 0);
    alpha_sln.set(dof, _cells[i]->alpha());

    dof = _elems[i]->dof_number(p_var.sys().number(), p_var.number(), 0);
    p_sln.set(dof, _cells[i]->p());

    dof = _elems[i]->dof_number(T_l_var.sys().number(), T_l_var.number(), 0);
    T_l_sln.set(dof, _cells[i]->T_l());

    dof = _elems[i]->dof_number(T_g_var.sys().number(), T_g_var.number(), 0);
    T_g_sln.set(dof, _cells[i]->T_g());
  }

  MooseVariableFieldBase & vl_var = _sim.getVariable(0, "vl");
  NumericVector<Number> & vl_sln = vl_var.sys().solution();
  MooseVariableFieldBase & vg_var = _sim.getVariable(0, "vg");
  NumericVector<Number> & vg_sln = vg_var.sys().solution();
  for (unsigned i = 0; i < _nodes.size(); i++)
  {
    Real vl = 0, vg = 0;
    if (_cfg.periodic)
    {
      vl = (i == _nodes.size()-1) ? _edges[0]->v_l() : _edges[i]->v_l();
      vg = (i == _nodes.size()-1) ? _edges[0]->v_g() : _edges[i]->v_g();
    }
    else
    {
      vl = _edges[i]->v_l();
      vg = _edges[i]->v_g();
    }

    dof_id_type dof = _nodes[i]->dof_number(vl_var.sys().number(), vl_var.number(), 0);
    vl_sln.set(dof, vl);

    dof = _nodes[i]->dof_number(vg_var.sys().number(), vg_var.number(), 0);
    vg_sln.set(dof, vg);
  }

  _aux.solution().close();
  _aux.update();
}

// void
// SixEqnOneP_IsoT::onLastTimestepEnd()
// {
//   if (_problem_type == MANOMETER)
//   {
//     FILE * file;
//     std::string file_name = "output/manometer_results.csv";
//     file = fopen(file_name.c_str(), "w");

//     // Reference analytical solutions see reference:
//     // Section 9.2 of:
//     // H. St\"{a}dtke, Gasdynamic Aspects of Two-Phase Flow, Wiley-VCH, 2006.
//     double L = 10; // length of total water column
//     double T = sqrt(2 * PI * PI * L / 9.81);
//     double h_max = sqrt(L / 2 / 9.81);

//     fprintf(file, "%20s,%20s,%20s,%20s,%20s,%20s,%20s\n", "time", "v_l_bottom", "p_bottom", "h_left", "h_right", "v_ana", "h_left_ana");
//     for (unsigned i = 0; i < time.size(); i++)
//     {
//       double tt = time[i];
//       double v_ana = -cos(2 * PI * tt / T);
//       double h_left_ana = 5 + h_max * sin(2 * PI * tt / T);
//       fprintf(file, "%20.6e,%20.6e,%20.6e,%20.6e,%20.6e,%20.6e,%20.6e\n", tt, v_l_bottom[i], p_bottom[i], h_left[i], h_right[i], v_ana, h_left_ana);
//     }

//     fclose(file);
//   }
// }

void
SixEqnOneP_IsoT::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  for (auto & cell : _cells)
  {
    const std::vector<unsigned> dofs = cell->getConnectedDOFs();
    mnzp->addRow(cell->aDOF(), dofs);
    mnzp->addRow(cell->pDOF(), dofs);
    mnzp->addRow(cell->Tl_DOF(), dofs);
    mnzp->addRow(cell->Tg_DOF(), dofs);
  }
  for (auto & edge : _edges)
  {
    const std::vector<unsigned> dofs = edge->getConnectedDOFs();
    mnzp->addRow(edge->vlDOF(), dofs);
    mnzp->addRow(edge->vgDOF(), dofs);
  }
}
