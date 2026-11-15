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
//        * Making ALPHA_MIN = 1e-3 in the interfacial_drag() function can help the convergence, not the results much.
//          This might be related to the 'scaling' of the disappearing phase momentum equation as interfacial drag is the only term having a residual.
//          Making ALPHA_MIN bigger probably gives a more appropriate scaling to the equation, might be equivalent to giving a better scaling factor (not tested).
//        * Regarding the physics/numerics: note that the interfacial drag '0.125 * cd * a_int * rho_mix * v_diff_sqr' is asymmetric
//          towards [alpha -> 0] and [alpha -> 1], not because of a_int, which is symmetric, but because of rho_mix,
//          which tends to rho_l as [alpha -> 0] and rho_g as [alpha -> 1]. This makes F_int strong as [alpha -> 0] and weak as as [alpha -> 1],
//          in turn, the velocity of a small bubble can be well regulated due to relatively strong drag vs. inertia,
//          while the velocity of a small droplet cannot due to relatively weak drag vs. inertia. This is true for formulation (1). Not true for formulation(2),
//          because of how ALPHA_MIN is limited in interfacial_drag() while alpha can go to 0 (or 1), such that interfacial drag dominates.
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
double rho_l_func(double p) { return 1000.0 + 1.0e-7 * (p - 1.0e5); }
double rho_g_func(double p) { return    0.5 + 1.0e-5 * (p - 1.0e5); }

// we use this global variable to choose Ref. [1] (true) or Ref. [2] (false) momentum equation formulation
bool GLOBAL_MOMENTUM_MODE_1 = true;

EdgeBase4E1P*
Cell4E1P::getOtherSideEdge(EdgeBase4E1P* edge)
{
  return (edge == WEST_EDGE) ? EAST_EDGE : WEST_EDGE;
}

void
Cell4E1P::setExtendedNghbrs()
{
  if (WEST_EDGE != NULL) WEST_CELL = WEST_EDGE->getOtherSideCell(this);
  if (EAST_EDGE != NULL) EAST_CELL = EAST_EDGE->getOtherSideCell(this);
}

void
Cell4E1P::initialize(double alpha, double p)
{
  _p = p;           _p_o = p;           _p_oo = p;
  _alpha = alpha;   _alpha_o = alpha;   _alpha_oo = alpha;
  _rho_l = rho_l_func(p);
  _rho_l_o = _rho_l; _rho_l_oo = _rho_l;
  _rho_g = rho_g_func(p);
  _rho_g_o = _rho_g; _rho_g_oo = _rho_g;
}

void
Cell4E1P::linearReconstruction(double alpha_W, double alpha_E, double p_W, double p_E)
{
  UTILS::linearReconstruction(alpha_W, alpha_E, _alpha, _alpha_w, _alpha_e);
  UTILS::linearReconstruction(p_W, p_E, _p, _p_w, _p_e);

  _rho_l_w = rho_l_func(_p_w);
  _rho_l_e = rho_l_func(_p_e);
  _rho_g_w = rho_g_func(_p_w);
  _rho_g_e = rho_g_func(_p_e);
}

void
Cell4E1P::updateSolution(double alpha, double p)
{
  _alpha = alpha; _p = p;
  _rho_l = rho_l_func(p);
  _rho_g = rho_g_func(p);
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
  std::cout << "  "  << ((WEST_CELL == NULL) ? "NULL" : WEST_CELL->name()) << " -> "
                     << ((WEST_EDGE == NULL) ? "NULL" : WEST_EDGE->name()) << " -> "
                     << " -> "
                     << ((EAST_EDGE == NULL) ? "NULL" : EAST_EDGE->name()) << " -> "
                     << ((EAST_CELL == NULL) ? "NULL" : EAST_CELL->name()) << std::endl;
}

std::vector<unsigned>
Cell4E1P::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_aDOF);  dofs.push_back(_pDOF);
  if (WEST_CELL != NULL)
  {
    dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());
    Cell4E1P * WW_CELL = WEST_CELL->west_cell();
    if (WW_CELL != NULL) { dofs.push_back(WW_CELL->aDOF());   dofs.push_back(WW_CELL->pDOF()); }
  }
  if (WEST_EDGE != NULL) { dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());}
  if (EAST_CELL != NULL)
  {
    dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());
    Cell4E1P * EE_CELL = EAST_CELL->east_cell();
    if (EE_CELL != NULL) { dofs.push_back(EE_CELL->aDOF());   dofs.push_back(EE_CELL->pDOF()); }
  }
  if (EAST_EDGE != NULL) { dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());}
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
  if (WEST_CELL != NULL) WEST_EDGE = WEST_CELL->getOtherSideEdge(this);
  if (EAST_CELL != NULL) EAST_EDGE = EAST_CELL->getOtherSideEdge(this);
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
  std::cout << "  "  << ((WEST_EDGE == NULL) ? "NULL" : WEST_EDGE->name()) << " -> "
                     << ((WEST_CELL == NULL) ? "NULL" : WEST_CELL->name()) << " -> "
                     << " -> "
                     << ((EAST_CELL == NULL) ? "NULL" : EAST_CELL->name()) << " -> "
                     << ((EAST_EDGE == NULL) ? "NULL" : EAST_EDGE->name()) << std::endl;
}

std::vector<unsigned>
EdgeBase4E1P::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_vlDOF); dofs.push_back(_vgDOF);
  if (WEST_CELL != NULL) { dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());}
  if (WEST_EDGE != NULL)
  {
    dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());
    EdgeBase4E1P * WW_EDGE = WEST_EDGE->west_edge();
    if (WW_EDGE != NULL ) { dofs.push_back(WW_EDGE->vlDOF());  dofs.push_back(WW_EDGE->vgDOF()); }
  }
  if (EAST_CELL != NULL) { dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());}
  if (EAST_EDGE != NULL)
  {
    dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());
    EdgeBase4E1P * EE_EDGE = EAST_EDGE->east_edge();
    if (EE_EDGE != NULL ) { dofs.push_back(EE_EDGE->vlDOF());  dofs.push_back(EE_EDGE->vgDOF()); }
  }
  return dofs;
}

double
EdgeBase4E1P::liquidVelTranRes(double dt)
{
  if (GLOBAL_MOMENTUM_MODE_1)
    return (_vl - _vl_o) / dt;
  else
    return (1 - _alpha_edge) * _rho_l_edge * (_vl - _vl_o) / dt;
}

double
EdgeBase4E1P::gasVelTranRes(double dt)
{
  if (GLOBAL_MOMENTUM_MODE_1)
    return (_vg - _vg_o) / dt;
  else
    return _alpha_edge * _rho_g_edge * (_vg - _vg_o) / dt;
}

double
EdgeBase4E1P::liquidVelTranResBDF2(double dt, double dt_o)
{
  if (GLOBAL_MOMENTUM_MODE_1)
    return UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
  else
    return (1 - _alpha_edge) * _rho_l_edge * UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
}

double
EdgeBase4E1P::gasVelTranResBDF2(double dt, double dt_o)
{
  if (GLOBAL_MOMENTUM_MODE_1)
    return UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
  else
    return _alpha_edge * _rho_g_edge * UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
}

double
EdgeBase4E1P::interfacial_drag(double alpha_edge, double rho_l_edge, double rho_g_edge)
{
  double rp = 5e-4;
  double cd = 0.44;
  double ALPHA_MIN = 1e-6;
  double a_int = 3 * std::max(alpha_edge * (1 - alpha_edge), ALPHA_MIN * (1 - ALPHA_MIN)) / rp;
  double rho_mix = alpha_edge * rho_g_edge + (1 - alpha_edge) * rho_l_edge;
  double v_diff_sqr = (_vg - _vl) * std::fabs(_vg - _vl);

  return 0.125 * cd * a_int * rho_mix * v_diff_sqr;
}

void
vBndryEdge4E1P::computeFluxes()
{
  double p_ghost = (WEST_CELL == NULL) ? EAST_CELL->p() : WEST_CELL->p();
  double rho_l_ghost = rho_l_func(p_ghost);
  double rho_g_ghost = rho_g_func(p_ghost);
  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
}

void
vBndryEdge4E1P::computeFluxes2nd()
{
  double p_ghost = (WEST_CELL == NULL) ? EAST_CELL->p_w() : WEST_CELL->p_e();
  double rho_l_ghost = rho_l_func(p_ghost);
  double rho_g_ghost = rho_g_func(p_ghost);
  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
}

void
pBndryEdge4E1P::computeFluxes()
{
  double alpha_west = (WEST_CELL == NULL) ? _alpha_bc : WEST_CELL->alpha();
  double alpha_east = (EAST_CELL == NULL) ? _alpha_bc : EAST_CELL->alpha();
  double rho_l_west = (WEST_CELL == NULL) ? rho_l_func(_p_bc) : WEST_CELL->rho_l();
  double rho_l_east = (EAST_CELL == NULL) ? rho_l_func(_p_bc) : EAST_CELL->rho_l();
  double rho_g_west = (WEST_CELL == NULL) ? rho_g_func(_p_bc) : WEST_CELL->rho_g();
  double rho_g_east = (EAST_CELL == NULL) ? rho_g_func(_p_bc) : EAST_CELL->rho_g();

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
}

void
pBndryEdge4E1P::computeFluxes2nd()
{
  double alpha_west = (WEST_CELL == NULL) ? _alpha_bc : WEST_CELL->alpha_e();
  double alpha_east = (EAST_CELL == NULL) ? _alpha_bc : EAST_CELL->alpha_w();
  double rho_l_west = (WEST_CELL == NULL) ? rho_l_func(_p_bc) : WEST_CELL->rho_l_e();
  double rho_l_east = (EAST_CELL == NULL) ? rho_l_func(_p_bc) : EAST_CELL->rho_l_w();
  double rho_g_west = (WEST_CELL == NULL) ? rho_g_func(_p_bc) : WEST_CELL->rho_g_e();
  double rho_g_east = (EAST_CELL == NULL) ? rho_g_func(_p_bc) : EAST_CELL->rho_g_w();

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
}

void
pWESTBndryEdge4E1P::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double alpha_edge_l = std::max(1 - _alpha_edge, 1e-6);
  double alpha_edge_g = std::max(_alpha_edge, 1e-6);

  double dp_dx = 2 * (EAST_CELL->p() - _p_bc) / dx;

  double dv_l_dx = (_vl < 0) ? (EAST_EDGE->v_l() - _vl) / dx : 0;
  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g();

  double dv_g_dx = (_vg < 0) ? (EAST_EDGE->v_g() - _vg) / dx : 0;
  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g();

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (GLOBAL_MOMENTUM_MODE_1)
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
pEASTBndryEdge4E1P::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double alpha_edge_l = std::max(1 - _alpha_edge, 1e-6);
  double alpha_edge_g = std::max(_alpha_edge, 1e-6);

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

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (GLOBAL_MOMENTUM_MODE_1)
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
  double alpha_edge_l = std::max(1 - _alpha_edge, 1e-6);
  double alpha_edge_g = std::max(_alpha_edge, 1e-6);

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
    mooseError("order not supported in IntEdge4E1P::computeLiquidRHS");

  double dp_dx = (EAST_CELL->p() - WEST_CELL->p()) / dx;

  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g()
                   + (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();
  gravity_l *= 0.5;

  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g()
                   + WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();
  gravity_g *= 0.5;

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (GLOBAL_MOMENTUM_MODE_1)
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
/**** End of Data Structure for 4E1P problems ****/

registerMooseObject("openPhaseApp", FourEqnOneP);

InputParameters
FourEqnOneP::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("problem_type", "which problem?");
  params.addRequiredParam<unsigned>("order", "spatial order");
  params.addRequiredParam<Real>("length", "length");
  params.addRequiredParam<unsigned>("n_elems", "# of elements");

  params.addParam<bool>("momentum_eqn_mode_1", true, "if using Ref. [1] momentum formulation");

  return params;
}

FourEqnOneP::FourEqnOneP(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _problem_type(getParam<unsigned>("problem_type")),
  _order(getParam<unsigned>("order")),
  _length(getParam<Real>("length")),
  _n_elems(getParam<unsigned>("n_elems")),
  _n_nodes(_n_elems+1)
{
  _dx = _length / _n_elems;

  GLOBAL_MOMENTUM_MODE_1 = getParam<bool>("momentum_eqn_mode_1");

  if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC) || (_problem_type == SINGLE_PHASE_LIQUID) || (_problem_type == SINGLE_PHASE_GAS))
  {
    _n_DOFs = _n_elems * 4;
    _compute_int_drag = (_problem_type == SINGLE_PHASE_LIQUID) || (_problem_type == SINGLE_PHASE_GAS);

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell4E1P("CELL_"+std::to_string(i)));
    for (unsigned i = 0; i < _n_elems; i++)   _edges.push_back(new IntEdge4E1P("EDGE_"+std::to_string(i)));

    for (unsigned i = 0; i < _n_elems-1; i++) _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);
    _cells[_n_elems-1]->setNghbrEdges(_edges[_n_elems-1], _edges[0]);

    _edges[0]->setNghbrCells(_cells[_n_elems-1], _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++) _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
  }
  else if (_problem_type == MANOMETER)
  {
    _n_DOFs = _n_elems * 4 + 2;
    _compute_int_drag = true;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell4E1P("CELL_"+std::to_string(i)));

    _edges.push_back(new pWESTBndryEdge4E1P("INLET", 1e5, 1));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge4E1P("EDGE_"+std::to_string(i)));
    _edges.push_back(new pEASTBndryEdge4E1P("OUTLET", 1e5, 1));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else if (_problem_type == SEDIMENTATION)
  {
    _n_DOFs = _n_elems * 4 + 2;
    _compute_int_drag = true;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell4E1P("CELL_"+std::to_string(i)));

    _edges.push_back(new vBndryEdge4E1P("TOP", 0, 0, 1));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge4E1P("EDGE_"+std::to_string(i)));
    _edges.push_back(new vBndryEdge4E1P("OUTLET", 0, 0, 1));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else if (_problem_type == WATER_FAUCET)
  {
    _n_DOFs = _n_elems * 4 + 2;
    _compute_int_drag = false;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell4E1P("CELL_"+std::to_string(i)));

    _edges.push_back(new vBndryEdge4E1P("TOP", 10, 0, 0.2));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge4E1P("EDGE_"+std::to_string(i)));
    _edges.push_back(new pEASTBndryEdge4E1P("OUTLET", 1e5, 0.2));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else
    mooseError("Problem type not supported.");
}

FourEqnOneP::~FourEqnOneP()
{
  for(auto& itr : _edges)   delete itr;
  for(auto& itr : _cells)   delete itr;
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
  /*
  for(auto& itr : _cells)   itr->printConnection();
  for(auto& itr : _edges)   itr->printConnection();
  */
}

void
FourEqnOneP::setupIC(double * u)
{
  switch (_problem_type)
  {
    case SINE_WAVE_PERIODIC:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(1, 1);
        u[4*i] = 1;
        u[4*i+1] = 1;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        double xx = (i + 0.5) * _dx;
        double val = 0.5 + 0.2 * std::sin(2 * M_PI * xx / _length);
        _cells[i]->initialize(val, 1e5);
        u[4*i+2] = val;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(0);
      }
    break;

    case SQUARE_WAVE_PERIODIC:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(1, 1);
        u[4*i] = 1;
        u[4*i+1] = 1;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        double xx = (i + 0.5) * _dx;
        double val = ((xx < 0.2) || (xx > 0.4)) ? 1 : 0;
        _cells[i]->initialize(val, 1e5);
        u[4*i+2] = val;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(0);
      }
    break;

    case SINGLE_PHASE_LIQUID:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(1, 0);
        u[4*i]   = 1;
        u[4*i+1] = 0;   // here we intentionally choose gas-phase velocity to be 0, so it will dragged by the liquid phase
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(0, 1e5);
        u[4*i+2] = 0;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(0);
      }
    break;

    case SINGLE_PHASE_GAS:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(0, 1);
        u[4*i]   = 0;   // here we intentionally choose liquid-phase velocity to be 0, so it will dragged by the gas phase
        u[4*i+1] = 1;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(1, 1e5);
        u[4*i+2] = 1;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(0);
      }
    break;

    case MANOMETER:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(-1, -1);
        u[4*i] = -1;
        u[4*i+1] = -1;
      }

      for(unsigned i = 0; i < _cells.size(); i++)
      {
        double xx = (i + 0.5) * _dx;
        double alpha_init = 0, p_init = 0, depth = 0;
        if (xx < 5) // left gas column
        {
          _cells[i]->set_g(9.81);
          alpha_init = 1;
          p_init = 1e5 + 0.5 * 9.81 * xx;
        }
        else if (xx < 10) // left water column
        {
          _cells[i]->set_g(9.81);
          depth = xx - 5;
          alpha_init = 0;
          p_init = 1e5 + 0.5 * 9.81 * 5 + 1000 * 9.81 * depth;
        }
        else if (xx < 15) // right water column
        {
          _cells[i]->set_g(-9.81);
          depth = 15 - xx;
          alpha_init = 0;
          p_init = 1e5 + 0.5 * 9.81 * 5 + 1000 * 9.81 * depth;
        }
        else // right gas column
        {
          _cells[i]->set_g(-9.81);
          depth = 20 - xx;
          alpha_init = 1;
          p_init = 1e5 + 0.5 * 9.81 * depth;
        }

        _cells[i]->initialize(alpha_init, p_init);

        u[4*i+2] = alpha_init;
        u[4*i+3] = p_init;
      }
    break;

    case SEDIMENTATION:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(0, 0);
        u[4*i] = 0;
        u[4*i+1] = 0;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(0.5, 1e5);
        u[4*i+2] = 0.5;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(-9.81);
      }
    break;

    case WATER_FAUCET:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(10, 0);
        u[4*i] = 10;
        u[4*i+1] = 0;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(0.2, 1e5);
        u[4*i+2] = 0.2;
        u[4*i+3] = 1e5;

        _cells[i]->set_g(9.81);
      }
    break;

    default: mooseError("Unknown problem_type.");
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
  if (_order == 2)
  {
    if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC) ||
        (_problem_type == SINGLE_PHASE_LIQUID) || (_problem_type == SINGLE_PHASE_GAS))
    {
      for (unsigned i = 0; i < _cells.size(); i++)
      {
        double alpha_W  = (i == 0) ? _cells.back()->alpha() : _cells[i-1]->alpha();
        double p_W      = (i == 0) ? _cells.back()->p()     : _cells[i-1]->p();
        double alpha_E  = (i == _n_elems-1) ? _cells.front()->alpha() : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? _cells.front()->p()     : _cells[i+1]->p();
        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E);
      }
      for (unsigned i = 0; i < _edges.size(); i++)
      {
        double vl_W     = (i == 0) ? _edges.back()->v_l()  : _edges[i-1]->v_l();
        double vg_W     = (i == 0) ? _edges.back()->v_g()  : _edges[i-1]->v_g();
        double vl_E     = (i == _n_elems-1) ? _edges.front()->v_l() : _edges[i+1]->v_l();
        double vg_E     = (i == _n_elems-1) ? _edges.front()->v_g() : _edges[i+1]->v_g();
        _edges[i]->linearReconstruction(vl_W, vl_E, vg_W, vg_E);
      }
    }
    else if (_problem_type == MANOMETER)
    {
      for (unsigned i = 0; i < _cells.size(); i++)
      {
        double alpha_W  = (i == 0) ? 1            : _cells[i-1]->alpha();
        double p_W      = (i == 0) ? 1e5          : _cells[i-1]->p();
        double alpha_E  = (i == _n_elems-1) ? 1     : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? 1e5   : _cells[i+1]->p();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E);
      }
      for (unsigned i = 0; i < _edges.size(); i++)
      {
        double vl_W     = (i == 0) ? 2*_edges[0]->v_l()-_edges[1]->v_l()  : _edges[i-1]->v_l();
        double vg_W     = (i == 0) ? 2*_edges[0]->v_g()-_edges[1]->v_g()  : _edges[i-1]->v_g();
        double vl_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_l()-_edges[_n_elems-1]->v_l() : _edges[i+1]->v_l();
        double vg_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_g()-_edges[_n_elems-1]->v_g() : _edges[i+1]->v_g();
        _edges[i]->linearReconstruction(vl_W, vl_E, vg_W, vg_E);
      }
    }
    else if (_problem_type == SEDIMENTATION)
    {
      for (unsigned i = 0; i < _cells.size(); i++)
      {
        double alpha_W  = (i == 0) ? _cells[0]->alpha()            : _cells[i-1]->alpha();
        double p_W      = (i == 0) ? _cells[0]->p()          : _cells[i-1]->p();
        double alpha_E  = (i == _n_elems-1) ? _cells[_n_elems-1]->alpha()     : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? _cells[_n_elems-1]->p()   : _cells[i+1]->p();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E);
      }
      for (unsigned i = 0; i < _edges.size(); i++)
      {
        double vl_W     = (i == 0) ? 2*_edges[0]->v_l()-_edges[1]->v_l()  : _edges[i-1]->v_l();
        double vg_W     = (i == 0) ? 2*_edges[0]->v_g()-_edges[1]->v_g()  : _edges[i-1]->v_g();
        double vl_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_l()-_edges[_n_elems-1]->v_l() : _edges[i+1]->v_l();
        double vg_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_g()-_edges[_n_elems-1]->v_g() : _edges[i+1]->v_g();
        _edges[i]->linearReconstruction(vl_W, vl_E, vg_W, vg_E);
      }
    }
    else if (_problem_type == WATER_FAUCET)
    {
      for (unsigned i = 0; i < _cells.size(); i++)
      {
        double alpha_W  = (i == 0) ? 0.2            : _cells[i-1]->alpha();
        double p_W      = (i == 0) ? _cells[0]->p()          : _cells[i-1]->p();
        double alpha_E  = 0;
        if (i == _n_elems-1)    alpha_E = (_edges[_n_elems]->v_l() > 0) ? _cells[_n_elems-1]->alpha() : 0.2;
        else                  alpha_E = _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? 1e5   : _cells[i+1]->p();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E);
      }
      for (unsigned i = 0; i < _edges.size(); i++)
      {
        double vl_W     = (i == 0) ? 2*_edges[0]->v_l()-_edges[1]->v_l()  : _edges[i-1]->v_l();
        double vg_W     = (i == 0) ? 2*_edges[0]->v_g()-_edges[1]->v_g()  : _edges[i-1]->v_g();
        double vl_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_l()-_edges[_n_elems-1]->v_l() : _edges[i+1]->v_l();
        double vg_E     = (i == _n_elems) ? 2*_edges[_n_elems]->v_g()-_edges[_n_elems-1]->v_g() : _edges[i+1]->v_g();
        _edges[i]->linearReconstruction(vl_W, vl_E, vg_W, vg_E);
      }
    }
    else
      mooseError("Not implemented");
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
    for(int i = 0; i < _n_elems/2; i++)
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
    if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC) ||
        (_problem_type == SINGLE_PHASE_LIQUID) || (_problem_type == SINGLE_PHASE_GAS))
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
  for(auto& cell : _cells)   { mnzp->addRow(cell->aDOF(), cell->getConnectedDOFs());  mnzp->addRow(cell->pDOF(), cell->getConnectedDOFs());}
  for(auto& edge : _edges)   { mnzp->addRow(edge->vlDOF(), edge->getConnectedDOFs()); mnzp->addRow(edge->vgDOF(), edge->getConnectedDOFs());}
}
