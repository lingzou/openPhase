#include "SystemBase.h"
#include "FourEqnOneP.h"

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
//   Addtional observations:
//        * Making INT_DRAG_ALPHA_MIN = 1e-3 in the interfacial_drag() function can help the convergence, not the results much.
//          This might be related to the 'scaling' of the disappearing phase momentum equation as interfacial drag is the only term having a residual.
//          Making INT_DRAG_ALPHA_MIN bigger probably gives a more appropriate scaling to the equation, might be equivalent to giving a better scaling factor (not tested).
//        * Regarding the physics/numerics: note that the interfacial drag '0.125 * DRAG_COEFF * a_int * rho_mix * v_diff_sqr' is asymmetric
//          towards [alpha -> 0] and [alpha -> 1], not because of a_int, which is symmetric, but because of rho_mix,
//          which tends to rho_l as [alpha -> 0] and rho_g as [alpha -> 1]. This makes F_int strong as [alpha -> 0] and weak as as [alpha -> 1],
//          in turn, the velocity of a small bubble can be well regulated due to relatively strong drag vs. inertia,
//          while the velocity of a small droplet cannot due to relatively weak drag vs. inertia. This is true for formulation (1). Not true for formulation(2),
//          because of how INT_DRAG_ALPHA_MIN is limited in interfacial_drag() while alpha can go to 0 (or 1), such that interfacial drag dominates.
//          One can refer to the behaviors of SINGLE_PHASE_LIQUID and SINGLE_PHASE_GAS cases using formulation (1) and (2).
//        * The discussions above does not try to explain what's happening physically (well, partially also true), but more on what's happening numerically.

/* Staggered-grid mesh arrangement

     cell 0       1         2                            n-1
   |---------|---------|---------|---------|---------|---------|
   0    2    4    6                                            4n
   1    3    5    7                                            4n+1
  v_l  alpha
  v_g  p

*/


/**** Data Structure for 4E1P problems ****/
namespace
{
// Interfacial drag model, see EdgeBase4E1P::interfacial_drag()
constexpr double BUBBLE_RADIUS = 5e-4;        // characteristic radius of the dispersed phase [m]
constexpr double DRAG_COEFF = 0.44;           // drag coefficient
constexpr double INT_DRAG_ALPHA_MIN = 1e-6;   // lower limit of alpha*(1-alpha) in the interfacial area density

// Lower limit of the phasic volume fraction that scales the 'motion' form momentum equations
constexpr double MOMENTUM_ALPHA_MIN = 1e-6;
}

EdgeBase4E1P*
Cell4E1P::getOtherSideEdge(EdgeBase4E1P* edge)
{
  return (edge == WEST_EDGE) ? EAST_EDGE : WEST_EDGE;
}

void
Cell4E1P::setExtendedNghbrs()
{
  if (WEST_EDGE != nullptr) WEST_CELL = WEST_EDGE->getOtherSideCell(this);
  if (EAST_EDGE != nullptr) EAST_CELL = EAST_EDGE->getOtherSideCell(this);
}

void
Cell4E1P::initialize(double alpha, double p)
{
  _p = p;           _p_o = p;           _p_oo = p;
  _alpha = alpha;   _alpha_o = alpha;   _alpha_oo = alpha;
  _rho_l = _model->rho_l(p);
  _rho_l_o = _rho_l; _rho_l_oo = _rho_l;
  _rho_g = _model->rho_g(p);
  _rho_g_o = _rho_g; _rho_g_oo = _rho_g;
}

void
Cell4E1P::linearReconstruction(double alpha_W, double alpha_E, double p_W, double p_E)
{
  UTILS::linearReconstruction(alpha_W, alpha_E, _alpha, _alpha_w, _alpha_e);
  UTILS::linearReconstruction(p_W, p_E, _p, _p_w, _p_e);

  _rho_l_w = _model->rho_l(_p_w);
  _rho_l_e = _model->rho_l(_p_e);
  _rho_g_w = _model->rho_g(_p_w);
  _rho_g_e = _model->rho_g(_p_e);
}

void
Cell4E1P::updateSolution(double alpha, double p)
{
  _alpha = alpha; _p = p;
  _rho_l = _model->rho_l(p);
  _rho_g = _model->rho_g(p);
}

double
Cell4E1P::liquidMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_l() - WEST_EDGE->mass_flux_l()) / dx;
}

double
Cell4E1P::gasMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_g() - WEST_EDGE->mass_flux_g()) / dx;
}

void
Cell4E1P::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_CELL == nullptr) ? "nullptr" : WEST_CELL->name()) << " -> "
                     << ((WEST_EDGE == nullptr) ? "nullptr" : WEST_EDGE->name()) << " -> "
                     << _name << " -> "
                     << ((EAST_EDGE == nullptr) ? "nullptr" : EAST_EDGE->name()) << " -> "
                     << ((EAST_CELL == nullptr) ? "nullptr" : EAST_CELL->name()) << std::endl;
}

std::vector<unsigned>
Cell4E1P::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_aDOF);  dofs.push_back(_pDOF);
  if (WEST_CELL != nullptr)
  {
    dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());
    Cell4E1P * WW_CELL = WEST_CELL->west_cell();
    if (WW_CELL != nullptr) { dofs.push_back(WW_CELL->aDOF());   dofs.push_back(WW_CELL->pDOF()); }
  }
  if (WEST_EDGE != nullptr) { dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());}
  if (EAST_CELL != nullptr)
  {
    dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());
    Cell4E1P * EE_CELL = EAST_CELL->east_cell();
    if (EE_CELL != nullptr) { dofs.push_back(EE_CELL->aDOF());   dofs.push_back(EE_CELL->pDOF()); }
  }
  if (EAST_EDGE != nullptr) { dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());}
  return dofs;
}

void
Cell4E1P::saveOldSlns()
{
  _p_oo = _p_o; _alpha_oo = _alpha_o; _rho_l_oo = _rho_l_o; _rho_g_oo = _rho_g_o;
  _p_o  = _p;   _alpha_o  = _alpha;   _rho_l_o  = _rho_l;   _rho_g_o  = _rho_g;
}

void
EdgeBase4E1P::setNghbrCells(Cell4E1P * west, Cell4E1P * east)
{
  WEST_CELL = west;
  EAST_CELL = east;
}

Cell4E1P*
EdgeBase4E1P::getOtherSideCell(Cell4E1P* cell)
{
  return (cell == WEST_CELL) ? EAST_CELL : WEST_CELL;
}

void
EdgeBase4E1P::updateEdgeAvgValues()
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
    mooseError("EdgeBase4E1P::updateEdgeAvgValues() missing both side of cells");
}

void
EdgeBase4E1P::setExtendedNghbrs()
{
  if (WEST_CELL != nullptr) WEST_EDGE = WEST_CELL->getOtherSideEdge(this);
  if (EAST_CELL != nullptr) EAST_EDGE = EAST_CELL->getOtherSideEdge(this);
}

void
EdgeBase4E1P::linearReconstruction(double vl_W, double vl_E, double vg_W, double vg_E)
{
  UTILS::linearReconstruction(vl_W, vl_E, _vl, _vl_w, _vl_e);
  UTILS::linearReconstruction(vg_W, vg_E, _vg, _vg_w, _vg_e);
}

void
EdgeBase4E1P::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_EDGE == nullptr) ? "nullptr" : WEST_EDGE->name()) << " -> "
                     << ((WEST_CELL == nullptr) ? "nullptr" : WEST_CELL->name()) << " -> "
                     << _name << " -> "
                     << ((EAST_CELL == nullptr) ? "nullptr" : EAST_CELL->name()) << " -> "
                     << ((EAST_EDGE == nullptr) ? "nullptr" : EAST_EDGE->name()) << std::endl;
}

std::vector<unsigned>
EdgeBase4E1P::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_vlDOF); dofs.push_back(_vgDOF);
  if (WEST_CELL != nullptr) { dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());}
  if (WEST_EDGE != nullptr)
  {
    dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());
    EdgeBase4E1P * WW_EDGE = WEST_EDGE->west_edge();
    if (WW_EDGE != nullptr ) { dofs.push_back(WW_EDGE->vlDOF());  dofs.push_back(WW_EDGE->vgDOF()); }
  }
  if (EAST_CELL != nullptr) { dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());}
  if (EAST_EDGE != nullptr)
  {
    dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());
    EdgeBase4E1P * EE_EDGE = EAST_EDGE->east_edge();
    if (EE_EDGE != nullptr ) { dofs.push_back(EE_EDGE->vlDOF());  dofs.push_back(EE_EDGE->vgDOF()); }
  }
  return dofs;
}

double
EdgeBase4E1P::liquidVelTranWeight() const
{
  return _model->isMotionForm() ? 1.0 : (1 - _alpha_edge) * _rho_l_edge;
}

double
EdgeBase4E1P::gasVelTranWeight() const
{
  return _model->isMotionForm() ? 1.0 : _alpha_edge * _rho_g_edge;
}

double
EdgeBase4E1P::liquidVelTranRes(double dt)
{
  return liquidVelTranWeight() * (_vl - _vl_o) / dt;
}

double
EdgeBase4E1P::gasVelTranRes(double dt)
{
  return gasVelTranWeight() * (_vg - _vg_o) / dt;
}

double
EdgeBase4E1P::liquidVelTranResBDF2(double dt, double dt_o)
{
  return liquidVelTranWeight() * UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
}

double
EdgeBase4E1P::gasVelTranResBDF2(double dt, double dt_o)
{
  return gasVelTranWeight() * UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
}

double
EdgeBase4E1P::interfacial_drag(double alpha_edge, double rho_l_edge, double rho_g_edge)
{
  double a_int = 3 * std::max(alpha_edge * (1 - alpha_edge), INT_DRAG_ALPHA_MIN * (1 - INT_DRAG_ALPHA_MIN)) / BUBBLE_RADIUS;
  double rho_mix = alpha_edge * rho_g_edge + (1 - alpha_edge) * rho_l_edge;
  double v_diff_sqr = (_vg - _vl) * std::fabs(_vg - _vl);

  return 0.125 * DRAG_COEFF * a_int * rho_mix * v_diff_sqr;
}

void
EdgeBase4E1P::assembleMomentumRHS(bool compute_int_drag, double dv_l_dx, double dv_g_dx, double dp_dx,
                                  double gravity_l, double gravity_g, double & rhs_l, double & rhs_g)
{
  double alpha_edge_l = std::max(1 - _alpha_edge, MOMENTUM_ALPHA_MIN);
  double alpha_edge_g = std::max(_alpha_edge, MOMENTUM_ALPHA_MIN);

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
vBndryEdge4E1P::computeFluxes()
{
  double p_ghost = (WEST_CELL == nullptr) ? EAST_CELL->p() : WEST_CELL->p();
  double rho_l_ghost = _model->rho_l(p_ghost);
  double rho_g_ghost = _model->rho_g(p_ghost);
  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
}

void
vBndryEdge4E1P::computeFluxes2nd()
{
  double p_ghost = (WEST_CELL == nullptr) ? EAST_CELL->p_w() : WEST_CELL->p_e();
  double rho_l_ghost = _model->rho_l(p_ghost);
  double rho_g_ghost = _model->rho_g(p_ghost);
  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
}

void
pBndryEdge4E1P::computeFluxes()
{
  double alpha_west = (WEST_CELL == nullptr) ? _alpha_bc : WEST_CELL->alpha();
  double alpha_east = (EAST_CELL == nullptr) ? _alpha_bc : EAST_CELL->alpha();
  double rho_l_west = (WEST_CELL == nullptr) ? _model->rho_l(_p_bc) : WEST_CELL->rho_l();
  double rho_l_east = (EAST_CELL == nullptr) ? _model->rho_l(_p_bc) : EAST_CELL->rho_l();
  double rho_g_west = (WEST_CELL == nullptr) ? _model->rho_g(_p_bc) : WEST_CELL->rho_g();
  double rho_g_east = (EAST_CELL == nullptr) ? _model->rho_g(_p_bc) : EAST_CELL->rho_g();

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
}

void
pBndryEdge4E1P::computeFluxes2nd()
{
  double alpha_west = (WEST_CELL == nullptr) ? _alpha_bc : WEST_CELL->alpha_e();
  double alpha_east = (EAST_CELL == nullptr) ? _alpha_bc : EAST_CELL->alpha_w();
  double rho_l_west = (WEST_CELL == nullptr) ? _model->rho_l(_p_bc) : WEST_CELL->rho_l_e();
  double rho_l_east = (EAST_CELL == nullptr) ? _model->rho_l(_p_bc) : EAST_CELL->rho_l_w();
  double rho_g_west = (WEST_CELL == nullptr) ? _model->rho_g(_p_bc) : WEST_CELL->rho_g_e();
  double rho_g_east = (EAST_CELL == nullptr) ? _model->rho_g(_p_bc) : EAST_CELL->rho_g_w();

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
}

void
pWESTBndryEdge4E1P::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double dp_dx = 2 * (EAST_CELL->p() - _p_bc) / dx;

  double dv_l_dx = (_vl < 0) ? (EAST_EDGE->v_l() - _vl) / dx : 0;
  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g();

  double dv_g_dx = (_vg < 0) ? (EAST_EDGE->v_g() - _vg) / dx : 0;
  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g();

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}

void
pEASTBndryEdge4E1P::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double dp_dx = 2 * (_p_bc - WEST_CELL->p()) / dx;

  /*
  double dv_l_dx = 0;
  if (order == 1)
    dv_l_dx = (_vl > 0) ? (_vl - WEST_EDGE->v_l()) / dx : 0;
  else
    dv_l_dx = (_vl > 0) ? (_vl_e - WEST_EDGE->vl_e()) / dx : (_vl - WEST_EDGE->v_l()) / dx;
  */
  double dv_l_dx = (_vl > 0) ? (_vl - WEST_EDGE->v_l()) / dx : 0;
  double gravity_l = (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();

  double dv_g_dx = (_vg > 0) ? (_vg - WEST_EDGE->v_g()) / dx : 0;
  /*
  double dv_g_dx = 0;
  if (order == 1)
    dv_g_dx = (_vg > 0) ? (_vg - WEST_EDGE->v_g()) / dx : 0;
  else
    dv_g_dx = (_vg > 0) ? (_vg_e - WEST_EDGE->vg_e()) / dx : (_vg - WEST_EDGE->v_g()) / dx;*/
  double gravity_g = WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}

void
IntEdge4E1P::computeFluxes()
{
  _mass_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l()
                           : _vl * (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l();

  _mass_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha() * WEST_CELL->rho_g()
                           : _vg * EAST_CELL->alpha() * EAST_CELL->rho_g();
}

void
IntEdge4E1P::computeFluxes2nd()
{
  _mass_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha_e()) * WEST_CELL->rho_l_e()
                           : _vl * (1 - EAST_CELL->alpha_w()) * EAST_CELL->rho_l_w();

  _mass_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha_e() * WEST_CELL->rho_g_e()
                           : _vg * EAST_CELL->alpha_w() * EAST_CELL->rho_g_w();
}

void
IntEdge4E1P::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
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
    mooseError("order not supported in IntEdge4E1P::computeRHS");

  double dp_dx = (EAST_CELL->p() - WEST_CELL->p()) / dx;

  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g()
                   + (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();
  gravity_l *= 0.5;

  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g()
                   + WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();
  gravity_g *= 0.5;

  assembleMomentumRHS(compute_int_drag, dv_l_dx, dv_g_dx, dp_dx, gravity_l, gravity_g, rhs_l, rhs_g);
}
/**** End of Data Structure for 4E1P problems ****/

registerMooseObject("openPhaseApp", FourEqnOneP);

namespace
{

/// Boundary edge object described by a BndryConfig4E1P
std::unique_ptr<EdgeBase4E1P>
makeBndryEdge(const BndryConfig4E1P & bc, bool is_west)
{
  if (bc.type == BndryConfig4E1P::VELOCITY)
    return std::make_unique<vBndryEdge4E1P>(bc.name, bc.vl, bc.vg, bc.alpha);
  else if (is_west)
    return std::make_unique<pWESTBndryEdge4E1P>(bc.name, bc.p, bc.alpha);
  else
    return std::make_unique<pEASTBndryEdge4E1P>(bc.name, bc.p, bc.alpha);
}

/// Ghost-cell value used by the 2nd-order reconstruction next to a boundary
double
ghostValue(BndryConfig4E1P::Ghost ghost, double bc_value, double cell_value, bool outflow)
{
  switch (ghost)
  {
    case BndryConfig4E1P::BC_VALUE:       return bc_value;
    case BndryConfig4E1P::ZERO_GRADIENT:  return cell_value;
    case BndryConfig4E1P::UPWIND:         return outflow ? cell_value : bc_value;
  }
  mooseError("Unknown ghost-cell treatment.");
}

BndryConfig4E1P
velocityBndry(const std::string & name, double vl, double vg, double alpha,
              BndryConfig4E1P::Ghost ghost_p, BndryConfig4E1P::Ghost ghost_alpha)
{
  BndryConfig4E1P bc;
  bc.name = name;  bc.type = BndryConfig4E1P::VELOCITY;
  bc.vl = vl;  bc.vg = vg;  bc.alpha = alpha;
  bc.ghost_p = ghost_p;  bc.ghost_alpha = ghost_alpha;
  return bc;
}

BndryConfig4E1P
pressureBndry(const std::string & name, double p, double alpha,
              BndryConfig4E1P::Ghost ghost_p, BndryConfig4E1P::Ghost ghost_alpha)
{
  BndryConfig4E1P bc;
  bc.name = name;  bc.type = BndryConfig4E1P::PRESSURE;
  bc.p = p;  bc.alpha = alpha;
  bc.ghost_p = ghost_p;  bc.ghost_alpha = ghost_alpha;
  return bc;
}

/// All the problem-dependent settings (topology, boundary conditions, initial conditions) live here
ProblemConfig4E1P
makeProblemConfig(unsigned problem_type, double length)
{
  typedef BndryConfig4E1P B;
  ProblemConfig4E1P cfg;

  switch (problem_type)
  {
    case FourEqnOneP::SINE_WAVE_PERIODIC:
      cfg.periodic = true;
      cfg.int_drag = false;
      cfg.vl_init = 1;  cfg.vg_init = 1;
      cfg.cell_ic = [length](double xx)
      { return CellIC4E1P{0.5 + 0.2 * std::sin(2 * M_PI * xx / length), 1e5, 0}; };
    break;

    case FourEqnOneP::SQUARE_WAVE_PERIODIC:
      cfg.periodic = true;
      cfg.int_drag = false;
      cfg.vl_init = 1;  cfg.vg_init = 1;
      cfg.cell_ic = [](double xx) { return CellIC4E1P{((xx < 0.2) || (xx > 0.4)) ? 1.0 : 0.0, 1e5, 0}; };
    break;

    case FourEqnOneP::SINGLE_PHASE_LIQUID:
      cfg.periodic = true;
      cfg.int_drag = true;
      // here we intentionally choose gas-phase velocity to be 0, so it will dragged by the liquid phase
      cfg.vl_init = 1;  cfg.vg_init = 0;
      cfg.cell_ic = [](double) { return CellIC4E1P{0, 1e5, 0}; };
    break;

    case FourEqnOneP::SINGLE_PHASE_GAS:
      cfg.periodic = true;
      cfg.int_drag = true;
      // here we intentionally choose liquid-phase velocity to be 0, so it will dragged by the gas phase
      cfg.vl_init = 0;  cfg.vg_init = 1;
      cfg.cell_ic = [](double) { return CellIC4E1P{1, 1e5, 0}; };
    break;

    case FourEqnOneP::MANOMETER:
      cfg.periodic = false;
      cfg.int_drag = true;
      cfg.west = pressureBndry("INLET",  1e5, 1, B::BC_VALUE, B::BC_VALUE);
      cfg.east = pressureBndry("OUTLET", 1e5, 1, B::BC_VALUE, B::BC_VALUE);
      cfg.vl_init = -1;  cfg.vg_init = -1;
      cfg.cell_ic = [](double xx)
      {
        const double p_atm = 1e5;
        if (xx < 5)         // left gas column
          return CellIC4E1P{1, p_atm + 0.5 * 9.81 * xx, 9.81};
        else if (xx < 10)   // left water column
          return CellIC4E1P{0, p_atm + 0.5 * 9.81 * 5 + 1000 * 9.81 * (xx - 5), 9.81};
        else if (xx < 15)   // right water column
          return CellIC4E1P{0, p_atm + 0.5 * 9.81 * 5 + 1000 * 9.81 * (15 - xx), -9.81};
        else                // right gas column
          return CellIC4E1P{1, p_atm + 0.5 * 9.81 * (20 - xx), -9.81};
      };
    break;

    case FourEqnOneP::SEDIMENTATION:
      cfg.periodic = false;
      cfg.int_drag = true;
      cfg.west = velocityBndry("TOP",    0, 0, 1, B::ZERO_GRADIENT, B::ZERO_GRADIENT);
      cfg.east = velocityBndry("OUTLET", 0, 0, 1, B::ZERO_GRADIENT, B::ZERO_GRADIENT);
      cfg.vl_init = 0;  cfg.vg_init = 0;
      cfg.cell_ic = [](double) { return CellIC4E1P{0.5, 1e5, -9.81}; };
    break;

    case FourEqnOneP::WATER_FAUCET:
      cfg.periodic = false;
      cfg.int_drag = false;
      cfg.west = velocityBndry("TOP",    10, 0, 0.2, B::ZERO_GRADIENT, B::BC_VALUE);
      cfg.east = pressureBndry("OUTLET", 1e5, 0.2,   B::BC_VALUE,      B::UPWIND);
      cfg.vl_init = 10;  cfg.vg_init = 0;
      cfg.cell_ic = [](double) { return CellIC4E1P{0.2, 1e5, 9.81}; };
    break;

    default:
      mooseError("Problem type not supported.");
  }

  return cfg;
}

} // namespace

InputParameters
FourEqnOneP::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("problem_type", "which problem? see FourEqnOneP::ProblemType");
  params.addRangeCheckedParam<unsigned>("order", "order>=1 & order<=2", "spatial order (1 or 2)");
  params.addRangeCheckedParam<Real>("length", "length>0", "length");
  params.addRangeCheckedParam<unsigned>("n_elems", "n_elems>=2", "# of elements");

  params.addRequiredParam<UserObjectName>("liquid", "Name of the liquid fluid properties object in [FluidProperties]");
  params.addRequiredParam<UserObjectName>("gas", "Name of the gas fluid properties object in [FluidProperties]");
  params.addParam<Real>("temperature", 300.0, "Constant temperature [K] at which the fluid densities are evaluated (isothermal model)");

  // motion: equation (1) of Ref. [1], full: equation (2) of Ref. [2], see the comments at the top of this file
  params.addParam<MooseEnum>("momentum_form", MooseEnum("motion full", "motion"),
                             "Momentum equation form: 'motion' (velocity equation divided by alpha*rho) or "
                             "'full' (alpha*rho weighted momentum balance)");

  return params;
}

FourEqnOneP::FourEqnOneP(const InputParameters & parameters) :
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
  _model.setTemperature(getParam<Real>("temperature"));

  if ((_problem_type < SINE_WAVE_PERIODIC) || (_problem_type > SINGLE_PHASE_GAS))
    paramError("problem_type", "Unknown problem type ", _problem_type, ", it must be between ",
               SINE_WAVE_PERIODIC, " and ", SINGLE_PHASE_GAS, ".");

  // the initial condition of the manometer problem is built for a 20 m long U-tube,
  // and its mid-point (the bottom of the U-tube) is where results are sampled
  if (_problem_type == MANOMETER)
  {
    if (std::fabs(_length - 20) > 1e-12)
      paramError("length", "The manometer problem is defined for length = 20, but ", _length, " is given.");
    if (_n_elems % 2 != 0)
      paramError("n_elems", "The manometer problem needs an even number of elements, but ", _n_elems, " is given.");
  }

  _cfg = makeProblemConfig(_problem_type, _length);
  _compute_int_drag = _cfg.int_drag;
  _n_DOFs = _n_elems * 4 + (_cfg.periodic ? 0 : 2);

  buildTopology();
}

void
FourEqnOneP::buildTopology()
{
  for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(std::make_unique<Cell4E1P>("CELL_"+std::to_string(i)));

  // periodic: n edges; otherwise n+1 edges, with the first and the last being boundary edges
  if (!_cfg.periodic)   _edges.push_back(makeBndryEdge(_cfg.west, true));
  for (unsigned i = 0; i < (_cfg.periodic ? _n_elems : _n_elems - 1); i++)   _edges.push_back(std::make_unique<IntEdge4E1P>("EDGE_"+std::to_string(i)));
  if (!_cfg.periodic)   _edges.push_back(makeBndryEdge(_cfg.east, false));

  for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i].get(), _edges[(i + 1) % _edges.size()].get());

  for (unsigned i = 0; i < _edges.size(); i++)
  {
    Cell4E1P * west = (i > 0) ? _cells[i-1].get() : (_cfg.periodic ? _cells.back().get() : nullptr);
    Cell4E1P * east = (i < _n_elems) ? _cells[i].get() : nullptr;
    _edges[i]->setNghbrCells(west, east);
  }

  for (auto & cell : _cells)   cell->setModel(&_model);
  for (auto & edge : _edges)   edge->setModel(&_model);
}

void
FourEqnOneP::addExternalVariables()
{
  _sim.addMooseAuxVar("p", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("alpha", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("vl", FEType(FIRST, LAGRANGE), {_subdomain_name});
  _sim.addMooseAuxVar("vg", FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
FourEqnOneP::addPhysicalModel()
{
  // the [FluidProperties] objects are created after this problem is constructed, so look them up here
  _model.setFluidProperties(&_sim.getUserObject<SinglePhaseFluidProperties>(_liquid_fp_name),
                            &_sim.getUserObject<SinglePhaseFluidProperties>(_gas_fp_name));
}

void
FourEqnOneP::buildMesh()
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
FourEqnOneP::setDOFoffset(unsigned offset)
{
  _DOF_offset = offset;
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->setDOF(_DOF_offset + 4*i,      _DOF_offset + 4*i + 1);
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->setDOF(_DOF_offset + 4*i + 2,  _DOF_offset + 4*i + 3);
}

void
FourEqnOneP::setupExtendedConnections()
{
  for(auto& itr : _edges)   itr->setExtendedNghbrs();
  for(auto& itr : _cells)   itr->setExtendedNghbrs();
}

void
FourEqnOneP::setupIC(double * u)
{
  for (auto & edge : _edges)   edge->initialize(_cfg.vl_init, _cfg.vg_init);

  for (unsigned i = 0; i < _cells.size(); i++)
  {
    CellIC4E1P ic = _cfg.cell_ic((i + 0.5) * _dx);
    _cells[i]->initialize(ic.alpha, ic.p);
    _cells[i]->set_g(ic.g);
  }

  // the solution vector is filled from the cell/edge objects so the two never disagree
  for (unsigned i = 0; i < _edges.size(); i++)
  {
    u[4*i]   = _edges[i]->v_l();
    u[4*i+1] = _edges[i]->v_g();
  }
  for (unsigned i = 0; i < _cells.size(); i++)
  {
    u[4*i+2] = _cells[i]->alpha();
    u[4*i+3] = _cells[i]->p();
  }

  writeSolutions();
}

void
FourEqnOneP::updateSolution(const double * u)
{
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateSolution(u[4*i], u[4*i+1]);    // vl, vg
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->updateSolution(u[4*i+2], u[4*i+3]);  // alpha, p

  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateEdgeAvgValues();
}

void
FourEqnOneP::computeTranRes(double * res)
{
  if ((_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1)) // bdf1 or step 1 of bdf2
  {
    for(unsigned i = 0; i < _edges.size(); i++)
    {
      res[4*i] = _edges[i]->liquidVelTranRes(_sim.dt());
      res[4*i+1] = _edges[i]->gasVelTranRes(_sim.dt());
    }
    for(unsigned i = 0; i < _cells.size(); i++)
    {
      res[4*i+2] = _cells[i]->liquidMassTranRes(_sim.dt());
      res[4*i+3] = _cells[i]->gasMassTranRes(_sim.dt());
    }
  }
  else
  {
    for(unsigned i = 0; i < _edges.size(); i++)
    {
      res[4*i] = _edges[i]->liquidVelTranResBDF2(_sim.dt(), _sim.dtOld());
      res[4*i+1] = _edges[i]->gasVelTranResBDF2(_sim.dt(), _sim.dtOld());
    }
    for(unsigned i = 0; i < _cells.size(); i++)
    {
      res[4*i+2] = _cells[i]->liquidMassTranResBDF2(_sim.dt(), _sim.dtOld());
      res[4*i+3] = _cells[i]->gasMassTranResBDF2(_sim.dt(), _sim.dtOld());
    }
  }
}

void
FourEqnOneP::computeSpatialRes(double * rhs)
{
  for(unsigned i = 0; i < _edges.size(); i++)
    _edges[i]->computeRHS(_compute_int_drag, _order, _dx, rhs[4*i], rhs[4*i+1]);

  for(unsigned i = 0; i < _cells.size(); i++)
  {
    rhs[4*i+2] = _cells[i]->liquidMassRHS(_dx);
    rhs[4*i+3] = _cells[i]->gasMassRHS(_dx);
  }
}

void
FourEqnOneP::linearReconstruction()
{
  if (_order != 2)
    return;

  // cells: neighbors across the domain ends are wrapped around (periodic) or taken from the boundary treatment
  const unsigned n_cells = _cells.size();
  for (unsigned i = 0; i < n_cells; i++)
  {
    double alpha_W, p_W, alpha_E, p_E;

    if (i > 0)
    {
      alpha_W = _cells[i-1]->alpha();   p_W = _cells[i-1]->p();
    }
    else if (_cfg.periodic)
    {
      alpha_W = _cells.back()->alpha(); p_W = _cells.back()->p();
    }
    else
    {
      const bool outflow = _edges.front()->v_l() < 0;
      alpha_W = ghostValue(_cfg.west.ghost_alpha, _cfg.west.alpha, _cells[0]->alpha(), outflow);
      p_W     = ghostValue(_cfg.west.ghost_p,     _cfg.west.p,     _cells[0]->p(),     outflow);
    }

    if (i < n_cells - 1)
    {
      alpha_E = _cells[i+1]->alpha();   p_E = _cells[i+1]->p();
    }
    else if (_cfg.periodic)
    {
      alpha_E = _cells.front()->alpha(); p_E = _cells.front()->p();
    }
    else
    {
      const bool outflow = _edges.back()->v_l() > 0;
      alpha_E = ghostValue(_cfg.east.ghost_alpha, _cfg.east.alpha, _cells[n_cells-1]->alpha(), outflow);
      p_E     = ghostValue(_cfg.east.ghost_p,     _cfg.east.p,     _cells[n_cells-1]->p(),     outflow);
    }

    _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E);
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
FourEqnOneP::updateAuxVariables()
{
  switch (_order)
  {
    case 1:     for(auto& edge : _edges)   edge->computeFluxes();       break;
    case 2:     for(auto& edge : _edges)   edge->computeFluxes2nd();    break;
    default :   mooseError("Spatial order not implemented.");
  }
}

void
FourEqnOneP::onTimestepBegin()
{
}

void
FourEqnOneP::onTimestepEnd()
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
FourEqnOneP::writeSolutions()
{
  MooseVariableFieldBase & alpha_var = _sim.getVariable(0, "alpha");
  NumericVector<Number> & alpha_sln = alpha_var.sys().solution();
  MooseVariableFieldBase & p_var = _sim.getVariable(0, "p");
  NumericVector<Number> & p_sln = p_var.sys().solution();
  for (unsigned i = 0; i < _elems.size(); i++)
  {
    dof_id_type dof = _elems[i]->dof_number(alpha_var.sys().number(), alpha_var.number(), 0);
    alpha_sln.set(dof, _cells[i]->alpha());

    dof = _elems[i]->dof_number(p_var.sys().number(), p_var.number(), 0);
    p_sln.set(dof, _cells[i]->p());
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
// FourEqnOneP::onLastTimestepEnd()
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
FourEqnOneP::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  for (auto & cell : _cells)
  {
    const std::vector<unsigned> dofs = cell->getConnectedDOFs();
    mnzp->addRow(cell->aDOF(), dofs);
    mnzp->addRow(cell->pDOF(), dofs);
  }
  for (auto & edge : _edges)
  {
    const std::vector<unsigned> dofs = edge->getConnectedDOFs();
    mnzp->addRow(edge->vlDOF(), dofs);
    mnzp->addRow(edge->vgDOF(), dofs);
  }
}
