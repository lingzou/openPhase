#include "SystemBase.h"
#include "SixEqnOneP_ISO2.h"
#include "LinearizedFluid.h"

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

/* Staggered-grid mesh arrangement

     cell 0       1         2                            n-1
   |---------|---------|---------|---------|---------|---------|
   0    2    4    6                                            4n
   1    3    5    7                                            4n+1
  v_l  alpha
  v_g  p

*/


/**** Data Structure for 6E1P_ISO problems ****/

// we use this global variable to choose Ref. [1] (true) or Ref. [2] (false) momentum equation formulation
bool GLOBAL_MOMENTUM_MODE_11 = true;

EdgeBase6E1P_ISO*
Cell6E1P_ISO::getOtherSideEdge(EdgeBase6E1P_ISO* edge)
{
  return (edge == WEST_EDGE) ? EAST_EDGE : WEST_EDGE;
}

void
Cell6E1P_ISO::setExtendedNghbrs()
{
  if (WEST_EDGE != NULL) WEST_CELL = WEST_EDGE->getOtherSideCell(this);
  if (EAST_EDGE != NULL) EAST_CELL = EAST_EDGE->getOtherSideCell(this);
}

void
Cell6E1P_ISO::initialize(double alpha, double p, double T_l, double T_g)
{
  _p = p;           _p_o = p;           _p_oo = p;
  _alpha = alpha;   _alpha_o = alpha;   _alpha_oo = alpha;
  _T_l = T_l;       _T_l_o = T_l;       _T_l_oo = T_l;
  _T_g = T_g;       _T_g_o = T_g;       _T_g_oo = T_g;

  _rho_l = _liquid->rho_from_p_T(p, _T_l);
  _rho_l_o = _rho_l; _rho_l_oo = _rho_l;

  _rho_g = _gas->rho_from_p_T(p, _T_g);
  _rho_g_o = _rho_g; _rho_g_oo = _rho_g;

  _e_l = _liquid->e_from_p_T(_p, _T_l);
  _e_l_o = _e_l; _e_l_oo = _e_l;
  _e_g = _gas->e_from_p_T(_p, _T_g);
  _e_g_o = _e_g; _e_g_oo = _e_g;
}

void
Cell6E1P_ISO::linearReconstruction(double alpha_W, double alpha_E, double p_W, double p_E, double T_l_W, double T_l_E, double T_g_W, double T_g_E)
{
  UTILS::linearReconstruction(alpha_W, alpha_E, _alpha, _alpha_w, _alpha_e);
  UTILS::linearReconstruction(p_W, p_E, _p, _p_w, _p_e);
  UTILS::linearReconstruction(T_l_W, T_l_E, _T_l, _T_l_w, _T_l_e);
  UTILS::linearReconstruction(T_g_W, T_g_E, _T_g, _T_g_w, _T_g_e);

  _rho_l_w = _liquid->rho_from_p_T(_p_w, _T_l_w);
  _rho_l_e = _liquid->rho_from_p_T(_p_e, _T_l_e);
  _rho_g_w = _gas->rho_from_p_T(_p_w, _T_g_w);
  _rho_g_e = _gas->rho_from_p_T(_p_e, _T_g_e);

  _e_l_w = _liquid->e_from_p_T(_p_w, _T_l_w);
  _e_l_e = _liquid->e_from_p_T(_p_e, _T_l_e);
  _e_g_w = _gas->e_from_p_T(_p_w, _T_g_w);
  _e_g_e = _gas->e_from_p_T(_p_e, _T_g_e);
}

void
Cell6E1P_ISO::updateSolution(double alpha, double p, double T_l, double T_g)
{
  _alpha = alpha; _p = p; _T_l = T_l; _T_g = T_g;

  _rho_l = _liquid->rho_from_p_T(p, _T_l);
  _rho_g = _gas->rho_from_p_T(p, _T_g);
  _e_l = _liquid->e_from_p_T(_p, _T_l);
  _e_g = _gas->e_from_p_T(_p, _T_g);
}

double
Cell6E1P_ISO::liquidMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_l() - WEST_EDGE->mass_flux_l()) / dx;
}

double
Cell6E1P_ISO::gasMassRHS(double dx)
{
  return (EAST_EDGE->mass_flux_g() - WEST_EDGE->mass_flux_g()) / dx;
}

double
Cell6E1P_ISO::liquidEnergyRHS(double dx)
{
  double adv_term = (EAST_EDGE->energy_flux_l() - WEST_EDGE->energy_flux_l()) / dx;
  double alpha_v_term = _p * (EAST_EDGE->alpha_v_l() - WEST_EDGE->alpha_v_l()) / dx;

  // int HT term
  double rp = 5e-4;
  double ALPHA_MIN = 1e-6;
  double a_int = 3 * std::max(_alpha * (1 - _alpha), ALPHA_MIN * (1 - ALPHA_MIN)) / rp;
  double iht_term = 100000.0 * a_int * (_T_l - _T_g);  // arbitrarily large for the two phase temperatures to stay together

  return adv_term + alpha_v_term + iht_term;
  // return 0;
}

double
Cell6E1P_ISO::gasEnergyRHS(double dx)
{
  double adv_term = (EAST_EDGE->energy_flux_g() - WEST_EDGE->energy_flux_g()) / dx;
  double alpha_v_term = _p * (EAST_EDGE->alpha_v_g() - WEST_EDGE->alpha_v_g()) / dx;

  // int HT term
  double rp = 5e-4;
  double ALPHA_MIN = 1e-6;
  double a_int = 3 * std::max(_alpha * (1 - _alpha), ALPHA_MIN * (1 - ALPHA_MIN)) / rp;
  double iht_term = 100000.0 * a_int * (_T_g - _T_l);  // arbitrarily large for the two phase temperatures to stay together

  return adv_term + alpha_v_term + iht_term;

  // return 0;
}

void
Cell6E1P_ISO::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_CELL == NULL) ? "NULL" : WEST_CELL->name()) << " -> "
                     << ((WEST_EDGE == NULL) ? "NULL" : WEST_EDGE->name()) << " -> "
                     << " -> "
                     << ((EAST_EDGE == NULL) ? "NULL" : EAST_EDGE->name()) << " -> "
                     << ((EAST_CELL == NULL) ? "NULL" : EAST_CELL->name()) << std::endl;
}

std::vector<unsigned>
Cell6E1P_ISO::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_aDOF);  dofs.push_back(_pDOF); dofs.push_back(_Tl_DOF);  dofs.push_back(_Tg_DOF);
  if (WEST_CELL != NULL)
  {
    dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());
    dofs.push_back(WEST_CELL->Tl_DOF());   dofs.push_back(WEST_CELL->Tg_DOF());
    Cell6E1P_ISO * WW_CELL = WEST_CELL->west_cell();
    if (WW_CELL != NULL)
    {
      dofs.push_back(WW_CELL->aDOF());   dofs.push_back(WW_CELL->pDOF());
      dofs.push_back(WW_CELL->Tl_DOF());   dofs.push_back(WW_CELL->Tg_DOF());
    }
  }
  if (WEST_EDGE != NULL) { dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());}
  if (EAST_CELL != NULL)
  {
    dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());
    dofs.push_back(EAST_CELL->Tl_DOF());   dofs.push_back(EAST_CELL->Tg_DOF());
    Cell6E1P_ISO * EE_CELL = EAST_CELL->east_cell();
    if (EE_CELL != NULL)
    {
      dofs.push_back(EE_CELL->aDOF());   dofs.push_back(EE_CELL->pDOF());
      dofs.push_back(EE_CELL->Tl_DOF());   dofs.push_back(EE_CELL->Tg_DOF());
    }
  }
  if (EAST_EDGE != NULL) { dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());}
  return dofs;
}

void
Cell6E1P_ISO::saveOldSlns()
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
EdgeBase6E1P_ISO::setNghbrCells(Cell6E1P_ISO * west, Cell6E1P_ISO * east)
{
  WEST_CELL = west;
  EAST_CELL = east;
}

Cell6E1P_ISO*
EdgeBase6E1P_ISO::getOtherSideCell(Cell6E1P_ISO* cell)
{
  return (cell == WEST_CELL) ? EAST_CELL : WEST_CELL;
}

void
EdgeBase6E1P_ISO::updateEdgeAvgValues()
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
    mooseError("EdgeBase6E1P_ISO::updateEdgeAvgValues() missing both side of cells");
}

void
EdgeBase6E1P_ISO::setExtendedNghbrs()
{
  if (WEST_CELL != NULL) WEST_EDGE = WEST_CELL->getOtherSideEdge(this);
  if (EAST_CELL != NULL) EAST_EDGE = EAST_CELL->getOtherSideEdge(this);
}

void
EdgeBase6E1P_ISO::linearReconstruction(double vl_W, double vl_E, double vg_W, double vg_E)
{
  UTILS::linearReconstruction(vl_W, vl_E, _vl, _vl_w, _vl_e);
  UTILS::linearReconstruction(vg_W, vg_E, _vg, _vg_w, _vg_e);
}

void
EdgeBase6E1P_ISO::printConnection()
{
  std::cout << _name << std::endl;
  std::cout << "  "  << ((WEST_EDGE == NULL) ? "NULL" : WEST_EDGE->name()) << " -> "
                     << ((WEST_CELL == NULL) ? "NULL" : WEST_CELL->name()) << " -> "
                     << " -> "
                     << ((EAST_CELL == NULL) ? "NULL" : EAST_CELL->name()) << " -> "
                     << ((EAST_EDGE == NULL) ? "NULL" : EAST_EDGE->name()) << std::endl;
}

std::vector<unsigned>
EdgeBase6E1P_ISO::getConnectedDOFs()
{
  std::vector<unsigned> dofs;
  dofs.push_back(_vlDOF); dofs.push_back(_vgDOF);
  if (WEST_CELL != NULL) { dofs.push_back(WEST_CELL->aDOF());   dofs.push_back(WEST_CELL->pDOF());}
  if (WEST_EDGE != NULL)
  {
    dofs.push_back(WEST_EDGE->vlDOF());  dofs.push_back(WEST_EDGE->vgDOF());
    EdgeBase6E1P_ISO * WW_EDGE = WEST_EDGE->west_edge();
    if (WW_EDGE != NULL ) { dofs.push_back(WW_EDGE->vlDOF());  dofs.push_back(WW_EDGE->vgDOF()); }
  }
  if (EAST_CELL != NULL) { dofs.push_back(EAST_CELL->aDOF());   dofs.push_back(EAST_CELL->pDOF());}
  if (EAST_EDGE != NULL)
  {
    dofs.push_back(EAST_EDGE->vlDOF());  dofs.push_back(EAST_EDGE->vgDOF());
    EdgeBase6E1P_ISO * EE_EDGE = EAST_EDGE->east_edge();
    if (EE_EDGE != NULL ) { dofs.push_back(EE_EDGE->vlDOF());  dofs.push_back(EE_EDGE->vgDOF()); }
  }
  return dofs;
}

double
EdgeBase6E1P_ISO::liquidVelTranRes(double dt)
{
  if (GLOBAL_MOMENTUM_MODE_11)
    return (_vl - _vl_o) / dt;
  else
    return (1 - _alpha_edge) * _rho_l_edge * (_vl - _vl_o) / dt;
}

double
EdgeBase6E1P_ISO::gasVelTranRes(double dt)
{
  if (GLOBAL_MOMENTUM_MODE_11)
    return (_vg - _vg_o) / dt;
  else
    return _alpha_edge * _rho_g_edge * (_vg - _vg_o) / dt;
}

double
EdgeBase6E1P_ISO::liquidVelTranResBDF2(double dt, double dt_o)
{
  if (GLOBAL_MOMENTUM_MODE_11)
    return UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
  else
    return (1 - _alpha_edge) * _rho_l_edge * UTILS::BDF2_ddt(_vl, _vl_o, _vl_oo, dt, dt_o);
}

double
EdgeBase6E1P_ISO::gasVelTranResBDF2(double dt, double dt_o)
{
  if (GLOBAL_MOMENTUM_MODE_11)
    return UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
  else
    return _alpha_edge * _rho_g_edge * UTILS::BDF2_ddt(_vg, _vg_o, _vg_oo, dt, dt_o);
}

double
EdgeBase6E1P_ISO::interfacial_drag(double alpha_edge, double rho_l_edge, double rho_g_edge)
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
vBndryEdge6E1P_ISO::computeFluxes()
{
  double p_ghost = (WEST_CELL == NULL) ? EAST_CELL->p() : WEST_CELL->p();
  double rho_l_ghost = _liquid->rho_from_p_T(p_ghost, _T_l_bc);
  double rho_g_ghost = _gas->rho_from_p_T(p_ghost, _T_g_bc);
  double e_l_ghost = _liquid->e_from_p_T(p_ghost, _T_l_bc);
  double e_g_ghost = _gas->e_from_p_T(p_ghost, _T_g_bc);

  _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;
  _energy_flux_l = _mass_flux_l * e_l_ghost;
  _energy_flux_g = _mass_flux_g * e_g_ghost;
  _alpha_v_l = (1 - _alpha_bc) * _vl;
  _alpha_v_g = _alpha_bc * _vg;

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
vBndryEdge6E1P_ISO::computeFluxes2nd()
{
  vBndryEdge6E1P_ISO::computeFluxes();
  // double p_ghost = (WEST_CELL == NULL) ? EAST_CELL->p_w() : WEST_CELL->p_e();
  // double rho_l_ghost = _liquid->rho_from_p_T(p_ghost, 300);
  // double rho_g_ghost = _gas->rho_from_p_T(p_ghost, 300);
  // _mass_flux_l = (1 - _alpha_bc) * rho_l_ghost * _vl;
  // _mass_flux_g = _alpha_bc * rho_g_ghost * _vg;

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
pBndryEdge6E1P_ISO::computeFluxes()
{
  // double alpha_west = (WEST_CELL == NULL) ? _alpha_bc : WEST_CELL->alpha();
  // double alpha_east = (EAST_CELL == NULL) ? _alpha_bc : EAST_CELL->alpha();
  // double rho_l_west = (WEST_CELL == NULL) ? _liquid->rho_from_p_T(_p_bc, 300) : WEST_CELL->rho_l();
  // double rho_l_east = (EAST_CELL == NULL) ? _liquid->rho_from_p_T(_p_bc, 300) : EAST_CELL->rho_l();
  // double rho_g_west = (WEST_CELL == NULL) ? _gas->rho_from_p_T(_p_bc, 300) : WEST_CELL->rho_g();
  // double rho_g_east = (EAST_CELL == NULL) ? _gas->rho_from_p_T(_p_bc, 300) : EAST_CELL->rho_g();

  // _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  // _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;

  double alpha_west = 0, alpha_east = 0;
  double rho_l_west = 0, rho_l_east = 0, rho_g_west = 0, rho_g_east = 0;
  double e_l_west = 0, e_l_east = 0, e_g_west = 0, e_g_east = 0;
  if (WEST_CELL == NULL)
  {
    alpha_west = _alpha_bc;
    alpha_east = EAST_CELL->alpha();
    rho_l_west = _liquid->rho_from_p_T(_p_bc, _T_l_bc);
    rho_l_east = EAST_CELL->rho_l();
    rho_g_west = _gas->rho_from_p_T(_p_bc, _T_g_bc);
    rho_g_east = EAST_CELL->rho_g();
    e_l_west = _liquid->e_from_p_T(_p_bc, _T_l_bc);
    e_l_east = EAST_CELL->e_l();
    e_g_west = _gas->e_from_p_T(_p_bc, _T_g_bc);
    e_g_east = EAST_CELL->e_g();
  }
  else
  {
    alpha_west = WEST_CELL->alpha();
    alpha_east = _alpha_bc;
    rho_l_west = WEST_CELL->rho_l();
    rho_l_east = _liquid->rho_from_p_T(_p_bc, _T_l_bc);
    rho_g_west = WEST_CELL->rho_g();
    rho_g_east = _gas->rho_from_p_T(_p_bc, _T_g_bc);
    e_l_west = WEST_CELL->e_l();
    e_l_east = _liquid->e_from_p_T(_p_bc, _T_l_bc);
    e_g_west = WEST_CELL->e_g();
    e_g_east = _gas->e_from_p_T(_p_bc, _T_g_bc);
  }

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
  _energy_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west * e_l_west : _vl * (1 - alpha_east) * rho_l_east * e_l_east;
  _energy_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west * e_g_west : _vg * alpha_east * rho_g_east * e_g_east;
  _alpha_v_l = (_vl > 0) ? _vl * (1 - alpha_west) : _vl * (1 - alpha_east);
  _alpha_v_g = (_vg > 0) ? _vg * alpha_west : _vg * alpha_east;

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
pBndryEdge6E1P_ISO::computeFluxes2nd()
{
  // double alpha_west = (WEST_CELL == NULL) ? _alpha_bc : WEST_CELL->alpha_e();
  // double alpha_east = (EAST_CELL == NULL) ? _alpha_bc : EAST_CELL->alpha_w();
  // double rho_l_west = (WEST_CELL == NULL) ? _liquid->rho_from_p_T(_p_bc, 300) : WEST_CELL->rho_l_e();
  // double rho_l_east = (EAST_CELL == NULL) ? _liquid->rho_from_p_T(_p_bc, 300) : EAST_CELL->rho_l_w();
  // double rho_g_west = (WEST_CELL == NULL) ? _gas->rho_from_p_T(_p_bc, 300) : WEST_CELL->rho_g_e();
  // double rho_g_east = (EAST_CELL == NULL) ? _gas->rho_from_p_T(_p_bc, 300) : EAST_CELL->rho_g_w();

  // _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  // _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;

  double alpha_west = 0, alpha_east = 0;
  double rho_l_west = 0, rho_l_east = 0, rho_g_west = 0, rho_g_east = 0;
  double e_l_west = 0, e_l_east = 0, e_g_west = 0, e_g_east = 0;
  if (WEST_CELL == NULL)
  {
    alpha_west = _alpha_bc;
    alpha_east = EAST_CELL->alpha_w();
    rho_l_west = _liquid->rho_from_p_T(_p_bc, _T_l_bc);
    rho_l_east = EAST_CELL->rho_l_w();
    rho_g_west = _gas->rho_from_p_T(_p_bc, _T_g_bc);
    rho_g_east = EAST_CELL->rho_g_w();
    e_l_west = _liquid->e_from_p_T(_p_bc, _T_l_bc);
    e_l_east = EAST_CELL->e_l_w();
    e_g_west = _gas->e_from_p_T(_p_bc, _T_g_bc);
    e_g_east = EAST_CELL->e_g_w();
  }
  else
  {
    alpha_west = WEST_CELL->alpha_e();
    alpha_east = _alpha_bc;
    rho_l_west = WEST_CELL->rho_l_e();
    rho_l_east = _liquid->rho_from_p_T(_p_bc, _T_l_bc);
    rho_g_west = WEST_CELL->rho_g_e();
    rho_g_east = _gas->rho_from_p_T(_p_bc, _T_g_bc);
    e_l_west = WEST_CELL->e_l_e();
    e_l_east = _liquid->e_from_p_T(_p_bc, _T_l_bc);
    e_g_west = WEST_CELL->e_g_e();
    e_g_east = _gas->e_from_p_T(_p_bc, _T_g_bc);
  }

  _mass_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west : _vl * (1 - alpha_east) * rho_l_east;
  _mass_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west : _vg * alpha_east * rho_g_east;
  _energy_flux_l = (_vl > 0) ? _vl * (1 - alpha_west) * rho_l_west * e_l_west : _vl * (1 - alpha_east) * rho_l_east * e_l_east;
  _energy_flux_g = (_vg > 0) ? _vg * alpha_west * rho_g_west * e_g_west : _vg * alpha_east * rho_g_east * e_g_east;
  _alpha_v_l = (_vl > 0) ? _vl * (1 - alpha_west) : _vl * (1 - alpha_east);
  _alpha_v_g = (_vg > 0) ? _vg * alpha_west : _vg * alpha_east;

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
pWESTBndryEdge6E1P_ISO::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
{
  double alpha_edge_l = std::max(1 - _alpha_edge, 1e-6);
  double alpha_edge_g = std::max(_alpha_edge, 1e-6);

  double dp_dx = 2 * (EAST_CELL->p() - _p_bc) / dx;

  double dv_l_dx = (_vl < 0) ? (EAST_EDGE->v_l() - _vl) / dx : 0;
  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g();

  double dv_g_dx = (_vg < 0) ? (EAST_EDGE->v_g() - _vg) / dx : 0;
  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g();

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (GLOBAL_MOMENTUM_MODE_11)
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
pEASTBndryEdge6E1P_ISO::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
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

  if (GLOBAL_MOMENTUM_MODE_11)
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
IntEdge6E1P_ISO::computeFluxes()
{
  _mass_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l()
                           : _vl * (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l();

  _mass_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha() * WEST_CELL->rho_g()
                           : _vg * EAST_CELL->alpha() * EAST_CELL->rho_g();

  _energy_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->e_l()
                           : _vl * (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->e_l();

  _energy_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->e_g()
                           : _vg * EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->e_g();

  _alpha_v_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha()) : _vl * (1 - EAST_CELL->alpha());

  _alpha_v_g = (_vg > 0) ? _vg * WEST_CELL->alpha() : _vg * EAST_CELL->alpha();

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
IntEdge6E1P_ISO::computeFluxes2nd()
{
  _mass_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha_e()) * WEST_CELL->rho_l_e()
                           : _vl * (1 - EAST_CELL->alpha_w()) * EAST_CELL->rho_l_w();

  _mass_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha_e() * WEST_CELL->rho_g_e()
                           : _vg * EAST_CELL->alpha_w() * EAST_CELL->rho_g_w();

  _energy_flux_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha_e()) * WEST_CELL->rho_l_e() * WEST_CELL->e_l_e()
                             : _vl * (1 - EAST_CELL->alpha_w()) * EAST_CELL->rho_l_w() * EAST_CELL->e_l_w();

  _energy_flux_g = (_vg > 0) ? _vg * WEST_CELL->alpha_e() * WEST_CELL->rho_g_e() * WEST_CELL->e_g_e()
                             : _vg * EAST_CELL->alpha_w() * EAST_CELL->rho_g_w() * EAST_CELL->e_g_w();

  _alpha_v_l = (_vl > 0) ? _vl * (1 - WEST_CELL->alpha_e()) : _vl * (1 - EAST_CELL->alpha_w());

  _alpha_v_g = (_vg > 0) ? _vg * WEST_CELL->alpha_e() : _vg * EAST_CELL->alpha_w();

  // std::cerr << name() << std::endl;
  // std::cerr << "_energy_flux_l = " << _energy_flux_l << std::endl;
  // std::cerr << "_energy_flux_g = " << _energy_flux_g << std::endl;
  // std::cerr << "_alpha_v_l = " << _alpha_v_l << std::endl;
  // std::cerr << "_alpha_v_g = " << _alpha_v_g << std::endl;
}

void
IntEdge6E1P_ISO::computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g)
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
    mooseError("order not supported in IntEdge6E1P_ISO::computeLiquidRHS");

  double dp_dx = (EAST_CELL->p() - WEST_CELL->p()) / dx;

  double gravity_l = (1 - EAST_CELL->alpha()) * EAST_CELL->rho_l() * EAST_CELL->g()
                   + (1 - WEST_CELL->alpha()) * WEST_CELL->rho_l() * WEST_CELL->g();
  gravity_l *= 0.5;

  double gravity_g = EAST_CELL->alpha() * EAST_CELL->rho_g() * EAST_CELL->g()
                   + WEST_CELL->alpha() * WEST_CELL->rho_g() * WEST_CELL->g();
  gravity_g *= 0.5;

  double int_drag = compute_int_drag ? interfacial_drag(_alpha_edge, _rho_l_edge, _rho_g_edge) : 0;

  if (GLOBAL_MOMENTUM_MODE_11)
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
/**** End of Data Structure for 6E1P_ISO problems ****/

registerMooseObject("openPhaseApp", SixEqnOneP_ISO2);

InputParameters
SixEqnOneP_ISO2::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("problem_type", "which problem?");
  params.addRequiredParam<unsigned>("order", "spatial order");
  params.addRequiredParam<Real>("length", "length");
  params.addRequiredParam<unsigned>("n_elems", "# of elements");

  params.addParam<bool>("momentum_eqn_mode_1", true, "if using Ref. [1] momentum formulation");

  return params;
}

SixEqnOneP_ISO2::SixEqnOneP_ISO2(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _problem_type(getParam<unsigned>("problem_type")),
  _order(getParam<unsigned>("order")),
  _length(getParam<Real>("length")),
  _n_elems(getParam<unsigned>("n_elems")),
  _n_nodes(_n_elems+1)
{
  _dx = _length / _n_elems;

  GLOBAL_MOMENTUM_MODE_11 = getParam<bool>("momentum_eqn_mode_1");

  if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC))
  {
    _n_DOFs = _n_elems * 6;
    std::cerr << "_n_DOFs = " << _n_DOFs << std::endl;
    _compute_int_drag = false;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell6E1P_ISO("CELL_"+std::to_string(i)));
    for (unsigned i = 0; i < _n_elems; i++)   _edges.push_back(new IntEdge6E1P_ISO("EDGE_"+std::to_string(i)));

    for (unsigned i = 0; i < _n_elems-1; i++) _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);
    _cells[_n_elems-1]->setNghbrEdges(_edges[_n_elems-1], _edges[0]);

    _edges[0]->setNghbrCells(_cells[_n_elems-1], _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++) _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
  }
  else if (_problem_type == MANOMETER)
  {
    _n_DOFs = _n_elems * 6 + 2;
    _compute_int_drag = true;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell6E1P_ISO("CELL_"+std::to_string(i)));

    _edges.push_back(new pWESTBndryEdge6E1P_ISO("INLET", 1e5, 1));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge6E1P_ISO("EDGE_"+std::to_string(i)));
    _edges.push_back(new pEASTBndryEdge6E1P_ISO("OUTLET", 1e5, 1));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else if (_problem_type == SEDIMENTATION)
  {
    _n_DOFs = _n_elems * 6 + 2;
    _compute_int_drag = true;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell6E1P_ISO("CELL_"+std::to_string(i)));

    _edges.push_back(new vBndryEdge6E1P_ISO("TOP", 0, 0, 1));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge6E1P_ISO("EDGE_"+std::to_string(i)));
    _edges.push_back(new vBndryEdge6E1P_ISO("OUTLET", 0, 0, 1));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else if (_problem_type == WATER_FAUCET)
  {
    _n_DOFs = _n_elems * 6 + 2;
    _compute_int_drag = false;

    for (unsigned i = 0; i < _n_elems; i++)   _cells.push_back(new Cell6E1P_ISO("CELL_"+std::to_string(i)));

    _edges.push_back(new vBndryEdge6E1P_ISO("TOP", 10, 0, 0.2));
    for (unsigned i = 0; i < _n_elems-1; i++)   _edges.push_back(new IntEdge6E1P_ISO("EDGE_"+std::to_string(i)));
    _edges.push_back(new pEASTBndryEdge6E1P_ISO("OUTLET", 1e5, 0.2));

    for (unsigned i = 0; i < _n_elems; i++)   _cells[i]->setNghbrEdges(_edges[i], _edges[i+1]);

    _edges[0]->setNghbrCells(NULL, _cells[0]);
    for (unsigned i = 1; i < _n_elems; i++)   _edges[i]->setNghbrCells(_cells[i-1], _cells[i]);
    _edges[_n_elems]->setNghbrCells(_cells[_n_elems-1], NULL);
  }
  else
    mooseError("Problem type not supported.");

  // EOS
  {
    InputParameters pars_obj = _app.getFactory().getValidParams("LinearizedFluid");
    pars_obj.set<Real>("rho_0") = 1000.0;
    pars_obj.set<Real>("p_0") = 1e5;
    pars_obj.set<Real>("T_0") = 300.0;
    pars_obj.set<Real>("drho_dp") = 1e-7;
    pars_obj.set<Real>("drho_dT") = -4e-3;
    pars_obj.set<Real>("cp") = 1.0e3;
    pars_obj.set<Real>("mu") = 2.0e-5;
    pars_obj.set<Real>("k") = 0.03;
    _sim.addUserObject("LinearizedFluid", name()+":water", pars_obj);
  }
  SinglePhaseFluidProperties * water = &(_sim.getUserObject<LinearizedFluid>(name()+":water"));

  { // based on some quick online rough data for air at 25C and 1 bar
    InputParameters pars_obj = _app.getFactory().getValidParams("LinearizedFluid");
    pars_obj.set<Real>("rho_0") = 0.5; // 1.0;
    pars_obj.set<Real>("p_0") = 1e5;
    pars_obj.set<Real>("T_0") = 300.0;
    pars_obj.set<Real>("drho_dp") = 1e-5;
    pars_obj.set<Real>("drho_dT") = -4e-3;
    pars_obj.set<Real>("cp") = 1.0e3;
    pars_obj.set<Real>("mu") = 2.0e-5;
    pars_obj.set<Real>("k") = 0.03;
    _sim.addUserObject("LinearizedFluid", name()+":air", pars_obj);
  }
  SinglePhaseFluidProperties * air = &(_sim.getUserObject<LinearizedFluid>(name()+":air"));

  for(auto& edge : _edges)   edge->setEOS(water, air);
  for(auto& cell : _cells)   cell->setEOS(water, air);
}

SixEqnOneP_ISO2::~SixEqnOneP_ISO2()
{
  for(auto& itr : _edges)   delete itr;
  for(auto& itr : _cells)   delete itr;
}

void
SixEqnOneP_ISO2::addExternalVariables()
{
  _sim.addMooseAuxVar("p", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("alpha", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("T_l", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("T_g", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("vl", FEType(FIRST, LAGRANGE), {_subdomain_name});
  _sim.addMooseAuxVar("vg", FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
SixEqnOneP_ISO2::buildMesh()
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
SixEqnOneP_ISO2::setDOFoffset(unsigned offset)
{
  _DOF_offset = offset;
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->setDOF(_DOF_offset + 6*i,      _DOF_offset + 6*i + 1);
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->setDOF(_DOF_offset + 6*i + 2,  _DOF_offset + 6*i + 3, _DOF_offset + 6*i + 4, _DOF_offset + 6*i + 5);
}

void
SixEqnOneP_ISO2::setupExtendedConnections()
{
  for(auto& itr : _edges)   itr->setExtendedNghbrs();
  for(auto& itr : _cells)   itr->setExtendedNghbrs();
  /*
  for(auto& itr : _cells)   itr->printConnection();
  for(auto& itr : _edges)   itr->printConnection();
  */
}

void
SixEqnOneP_ISO2::setupIC(double * u)
{
  std::cerr << "SixEqnOneP_ISO2::setupIC begin\n";
  switch (_problem_type)
  {
    case SINE_WAVE_PERIODIC:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(1, 1);
        u[6*i] = 1;
        u[6*i+1] = 1;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        double xx = (i + 0.5) * _dx;
        double val = 0.5 + 0.2 * std::sin(2 * M_PI * xx / _length);
        _cells[i]->initialize(val, 1e5, 300, 300);
        u[6*i+2] = val;
        u[6*i+3] = 1e5;
        u[6*i+4] = 300;
        u[6*i+5] = 300;

        _cells[i]->set_g(0);
      }
    break;

    case SQUARE_WAVE_PERIODIC:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(1, 1);
        u[6*i] = 1;
        u[6*i+1] = 1;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        double xx = (i + 0.5) * _dx;
        double val = ((xx < 0.2) || (xx > 0.4)) ? 1 : 0;
        _cells[i]->initialize(val, 1e5, 300, 300);
        u[6*i+2] = val;
        u[6*i+3] = 1e5;
        u[6*i+4] = 300;
        u[6*i+5] = 300;

        _cells[i]->set_g(0);
      }
    break;

    case MANOMETER:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(-1, -1);
        u[6*i] = -1;
        u[6*i+1] = -1;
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
          p_init = 1e5 + 0.5 * 9.81 * xx;
        }

        _cells[i]->initialize(alpha_init, p_init, 300, 300);

        u[6*i+2] = alpha_init;
        u[6*i+3] = p_init;
        u[6*i+4] = 300;
        u[6*i+5] = 300;
      }
    break;

    case SEDIMENTATION:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(0, 0);
        u[6*i] = 0;
        u[6*i+1] = 0;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(0.5, 1e5, 300, 300);
        u[6*i+2] = 0.5;
        u[6*i+3] = 1e5;
        u[6*i+4] = 300;
        u[6*i+5] = 300;

        _cells[i]->set_g(-9.81);
      }
    break;

    case WATER_FAUCET:
      for(unsigned i = 0; i < _edges.size(); i++)
      {
        _edges[i]->initialize(10, 0);
        u[6*i] = 10;
        u[6*i+1] = 0;
      }
      for(unsigned i = 0; i < _cells.size(); i++)
      {
        _cells[i]->initialize(0.2, 1e5, 300, 300);
        u[6*i+2] = 0.2;
        u[6*i+3] = 1e5;
        u[6*i+4] = 300;
        u[6*i+5] = 300;

        _cells[i]->set_g(9.81);
      }
    break;

    default: mooseError("Unknown problem_type.");
  }

  std::cerr << "SixEqnOneP_ISO2::setupIC end\n";
}

void
SixEqnOneP_ISO2::updateSolution(const double * u)
{
  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateSolution(u[6*i], u[6*i+1]);    // vl, vg
  for(unsigned i = 0; i < _cells.size(); i++)   _cells[i]->updateSolution(u[6*i+2], u[6*i+3], u[6*i+4], u[6*i+5]);  // alpha, p, T_l, T_g

  for(unsigned i = 0; i < _edges.size(); i++)   _edges[i]->updateEdgeAvgValues();
}

void
SixEqnOneP_ISO2::computeTranRes(double * res)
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
      // res[6*i+4] = 0; //_cells[i]->liquidEnergyTranRes(_sim.dt());
      // res[6*i+5] = 0; //_cells[i]->gasEnergyTranRes(_sim.dt());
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
      // res[6*i+4] = 0; //_cells[i]->liquidEnergyTranResBDF2(_sim.dt(), _sim.dtOld());
      // res[6*i+5] = 0; //_cells[i]->gasEnergyTranResBDF2(_sim.dt(), _sim.dtOld());
      res[6*i+4] = _cells[i]->liquidEnergyTranResBDF2(_sim.dt(), _sim.dtOld()) * ENERGY_SCALING;
      res[6*i+5] = _cells[i]->gasEnergyTranResBDF2(_sim.dt(), _sim.dtOld()) * ENERGY_SCALING;
    }
  }
}

void
SixEqnOneP_ISO2::computeSpatialRes(double * rhs)
{
  for(unsigned i = 0; i < _edges.size(); i++)
    _edges[i]->computeRHS(_compute_int_drag, _order, _dx, rhs[6*i], rhs[6*i+1]);

  for(unsigned i = 0; i < _cells.size(); i++)
  {
    rhs[6*i+2] = _cells[i]->liquidMassRHS(_dx);
    rhs[6*i+3] = _cells[i]->gasMassRHS(_dx);
    // rhs[6*i+4] = _cells[i]->T_l() - 300; //_cells[i]->liquidEnergyRHS(_dx);
    // rhs[6*i+5] = _cells[i]->T_g() - 300; //_cells[i]->gasEnergyRHS(_dx);
    rhs[6*i+4] = _cells[i]->liquidEnergyRHS(_dx) * ENERGY_SCALING;
    rhs[6*i+5] = _cells[i]->gasEnergyRHS(_dx) * ENERGY_SCALING;
  }
}

void
SixEqnOneP_ISO2::linearReconstruction()
{
  if (_order == 2)
  {
    if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC))
    {
      for (unsigned i = 0; i < _cells.size(); i++)
      {
        double alpha_W  = (i == 0) ? _cells.back()->alpha() : _cells[i-1]->alpha();
        double p_W      = (i == 0) ? _cells.back()->p()     : _cells[i-1]->p();
        double T_l_W    = (i == 0) ? _cells.back()->T_l()   : _cells[i-1]->T_l();
        double T_g_W    = (i == 0) ? _cells.back()->T_g()   : _cells[i-1]->T_g();
        double alpha_E  = (i == _n_elems-1) ? _cells.front()->alpha() : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? _cells.front()->p()     : _cells[i+1]->p();
        double T_l_E    = (i == _n_elems-1) ? _cells.front()->T_l()   : _cells[i+1]->T_l();
        double T_g_E    = (i == _n_elems-1) ? _cells.front()->T_g()   : _cells[i+1]->T_g();
        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E, T_l_W, T_l_E, T_g_W, T_g_E);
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
        double T_l_W    = (i == 0) ? 300          : _cells[i-1]->T_l();
        double T_g_W    = (i == 0) ? 300          : _cells[i-1]->T_g();
        double alpha_E  = (i == _n_elems-1) ? 1     : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? 1e5   : _cells[i+1]->p();
        double T_l_E    = (i == _n_elems-1) ? 300   : _cells[i+1]->T_l();
        double T_g_E    = (i == _n_elems-1) ? 300   : _cells[i+1]->T_g();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E, T_l_W, T_l_E, T_g_W, T_g_E);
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
        double T_l_W    = (i == 0) ? _cells[0]->T_l()          : _cells[i-1]->T_l();
        double T_g_W    = (i == 0) ? _cells[0]->T_g()          : _cells[i-1]->T_g();
        double alpha_E  = (i == _n_elems-1) ? _cells[_n_elems-1]->alpha()     : _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? _cells[_n_elems-1]->p()   : _cells[i+1]->p();
        double T_l_E    = (i == _n_elems-1) ? _cells[_n_elems-1]->T_l()   : _cells[i+1]->T_l();
        double T_g_E    = (i == _n_elems-1) ? _cells[_n_elems-1]->T_g()   : _cells[i+1]->T_g();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E, T_l_W, T_l_E, T_g_W, T_g_E);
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
        double T_l_W    = (i == 0) ? 300          : _cells[i-1]->T_l();
        double T_g_W    = (i == 0) ? 300          : _cells[i-1]->T_g();
        double alpha_E  = 0;
        if (i == _n_elems-1)    alpha_E = (_edges[_n_elems]->v_l() > 0) ? _cells[_n_elems-1]->alpha() : 0.2;
        else                  alpha_E = _cells[i+1]->alpha();
        double p_E      = (i == _n_elems-1) ? 1e5   : _cells[i+1]->p();
        double T_l_E    = (i == _n_elems-1) ? 300   : _cells[i+1]->T_l();
        double T_g_E    = (i == _n_elems-1) ? 300   : _cells[i+1]->T_g();

        _cells[i]->linearReconstruction(alpha_W, alpha_E, p_W, p_E, T_l_W, T_l_E, T_g_W, T_g_E);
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
SixEqnOneP_ISO2::updateAuxVariables()
{
  switch (_order)
  {
    case 1:     for(auto& edge : _edges)   edge->computeFluxes();       break;
    case 2:     for(auto& edge : _edges)   edge->computeFluxes2nd();    break;
    default :   mooseError("Spatial order not implemented.");
  }
}

void
SixEqnOneP_ISO2::onTimestepBegin()
{
}

void
SixEqnOneP_ISO2::onTimestepEnd()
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

  // output
  MooseVariableFieldBase & alpha_var = _sim.getVariable(0, "alpha");
  NumericVector<Number> & alpha_sln = alpha_var.sys().solution();
  MooseVariableFieldBase & p_var = _sim.getVariable(0, "p");
  NumericVector<Number> & p_sln = p_var.sys().solution();
  MooseVariableFieldBase & T_l_var = _sim.getVariable(0, "T_l");
  NumericVector<Number> & T_l_sln = alpha_var.sys().solution();
  MooseVariableFieldBase & T_g_var = _sim.getVariable(0, "T_g");
  NumericVector<Number> & T_g_sln = p_var.sys().solution();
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
    if ((_problem_type == SINE_WAVE_PERIODIC) || (_problem_type == SQUARE_WAVE_PERIODIC))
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
// SixEqnOneP_ISO2::onLastTimestepEnd()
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
SixEqnOneP_ISO2::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  // for(auto& cell : _cells)   { mnzp->addRow(cell->aDOF(), cell->getConnectedDOFs());  mnzp->addRow(cell->pDOF(), cell->getConnectedDOFs());}
  // for(auto& edge : _edges)   { mnzp->addRow(edge->vlDOF(), edge->getConnectedDOFs()); mnzp->addRow(edge->vgDOF(), edge->getConnectedDOFs());}
  for(auto& cell : _cells)
  {
    mnzp->addRow(cell->aDOF(), cell->getConnectedDOFs());
    mnzp->addRow(cell->pDOF(), cell->getConnectedDOFs());
    mnzp->addRow(cell->Tl_DOF(), cell->getConnectedDOFs());
    mnzp->addRow(cell->Tg_DOF(), cell->getConnectedDOFs());
  }
  for(auto& edge : _edges)
  {
    mnzp->addRow(edge->vlDOF(), edge->getConnectedDOFs());
    mnzp->addRow(edge->vgDOF(), edge->getConnectedDOFs());
  }
}
