#pragma once

#include "openPhaseProblem.h"
#include "SinglePhaseFluidProperties.h"

/**** Data Structure for 6E1P_ISO problems ****/
class EdgeBase6E1P_ISO;
class Cell6E1P_ISO;

class Cell6E1P_ISO
{
public:
  Cell6E1P_ISO(std::string name) : _name(name), WEST_CELL(NULL), EAST_CELL(NULL), WEST_EDGE(NULL), EAST_EDGE(NULL) {}
  virtual ~Cell6E1P_ISO() {}
  virtual std::string name() { return _name; }
  virtual void setEOS(SinglePhaseFluidProperties * liquid, SinglePhaseFluidProperties * gas)
  { _liquid = liquid; _gas = gas; }

  // Data access
  virtual double p()      const { return _p;      }
  virtual double alpha()  const { return _alpha;  }
  virtual double T_l()    const { return _T_l;    }
  virtual double T_g()    const { return _T_g;    }

  virtual double rho_l()  const { return _rho_l;  }
  virtual double rho_g()  const { return _rho_g;  }
  virtual double e_l()    const { return _e_l;    }
  virtual double e_g()    const { return _e_g;    }

  virtual double g()      const { return _g;      }
  void set_g(double g) { _g = g; }
  //   2nd-order related
  virtual double p_w()      const { return _p_w;      }
  virtual double p_e()      const { return _p_e;      }
  virtual double alpha_w()  const { return _alpha_w;  }
  virtual double alpha_e()  const { return _alpha_e;  }
  virtual double rho_l_w()  const { return _rho_l_w;  }
  virtual double rho_l_e()  const { return _rho_l_e;  }
  virtual double rho_g_w()  const { return _rho_g_w;  }
  virtual double rho_g_e()  const { return _rho_g_e;  }
  virtual double e_l_w()    const { return _e_l_w;    }
  virtual double e_l_e()    const { return _e_l_e;    }
  virtual double e_g_w()    const { return _e_g_w;    }
  virtual double e_g_e()    const { return _e_g_e;    }
  virtual void linearReconstruction(double, double, double, double, double, double, double, double);

  // Connection related functions
  virtual EdgeBase6E1P_ISO * getOtherSideEdge(EdgeBase6E1P_ISO* edge);
  virtual void setNghbrEdges(EdgeBase6E1P_ISO * west, EdgeBase6E1P_ISO * east) { WEST_EDGE = west; EAST_EDGE = east; }
  virtual void setExtendedNghbrs();

  virtual Cell6E1P_ISO * west_cell() final { return WEST_CELL; }
  virtual Cell6E1P_ISO * east_cell() final { return EAST_CELL; }

  // Residual related functions
  virtual void setDOF(unsigned aDOF, unsigned pDOF, unsigned Tl_DOF, unsigned Tg_DOF)
  { _aDOF = aDOF; _pDOF = pDOF; _Tl_DOF = Tl_DOF; _Tg_DOF = Tg_DOF; }

  virtual unsigned aDOF() const { return _aDOF; }
  virtual unsigned pDOF() const { return _pDOF; }
  virtual unsigned Tl_DOF() const { return _Tl_DOF; }
  virtual unsigned Tg_DOF() const { return _Tg_DOF; }

  virtual std::vector<unsigned> getConnectedDOFs();
  virtual void initialize(double alpha, double p, double T_l, double T_g);
  virtual void updateSolution(double alpha, double p, double T_l, double T_g);

  virtual double liquidMassTranRes(double dt) { return ((1-_alpha) * _rho_l - (1-_alpha_o) * _rho_l_o) / dt; }
  virtual double liquidEnergyTranRes(double dt)
  { return ((1-_alpha) * _rho_l * _e_l - (1-_alpha_o) * _rho_l_o * _e_l_o) / dt - _p * (_alpha - _alpha_o) / dt; }

  virtual double gasMassTranRes(double dt) { return (_alpha * _rho_g - _alpha_o * _rho_g_o) / dt; }
  virtual double gasEnergyTranRes(double dt)
  { return (_alpha * _rho_g * _e_g - _alpha_o * _rho_g_o * _e_g_o) / dt + _p * (_alpha - _alpha_o) / dt; }

  virtual double liquidMassTranResBDF2(double dt, double dt_o)
  { return UTILS::BDF2_ddt((1-_alpha)*_rho_l, (1-_alpha_o)*_rho_l_o, (1-_alpha_oo)*_rho_l_oo, dt, dt_o); }
  virtual double liquidEnergyTranResBDF2(double dt, double dt_o)
  {
    return UTILS::BDF2_ddt((1-_alpha)*_rho_l*_e_l, (1-_alpha_o)*_rho_l_o*_e_l_o, (1-_alpha_oo)*_rho_l_oo*_e_l_oo, dt, dt_o)
            - _p * UTILS::BDF2_ddt(_alpha, _alpha_o, _alpha_oo, dt, dt_o);
  }

  virtual double gasMassTranResBDF2(double dt, double dt_o)
  { return UTILS::BDF2_ddt(_alpha*_rho_g, _alpha_o*_rho_g_o, _alpha_oo*_rho_g_oo, dt, dt_o); }
  virtual double gasEnergyTranResBDF2(double dt, double dt_o)
  {
    return UTILS::BDF2_ddt(_alpha*_rho_g*_e_g, _alpha_o*_rho_g_o*_e_g_o, _alpha_oo*_rho_g_oo*_e_g_oo, dt, dt_o)
            + _p * UTILS::BDF2_ddt(_alpha, _alpha_o, _alpha_oo, dt, dt_o);
  }

  virtual double liquidMassRHS(double dx);
  virtual double gasMassRHS(double dx);
  virtual double liquidEnergyRHS(double dx);
  virtual double gasEnergyRHS(double dx);

  virtual void saveOldSlns();

  // Debug functions
  virtual void printConnection();

protected:
  std::string _name;

  double _g;

  unsigned _aDOF, _pDOF, _Tl_DOF, _Tg_DOF;

  double _alpha,    _p,     _T_l,       _T_g,     _rho_l,     _rho_g,     _e_l,     _e_g;
  double _alpha_o,  _p_o,   _T_l_o,     _T_g_o,   _rho_l_o,   _rho_g_o,   _e_l_o,   _e_g_o;
  double _alpha_oo, _p_oo,  _T_l_oo,    _T_g_oo,  _rho_l_oo,  _rho_g_oo,  _e_l_oo,  _e_g_oo;

  // second-order related
  double _alpha_w, _alpha_e, _p_w, _p_e, _T_l_w, _T_l_e, _T_g_w, _T_g_e;
  double _rho_l_w, _rho_l_e, _rho_g_w, _rho_g_e, _e_l_w, _e_l_e, _e_g_w, _e_g_e;

  Cell6E1P_ISO *WEST_CELL, *EAST_CELL;
  EdgeBase6E1P_ISO *WEST_EDGE, *EAST_EDGE;

  const SinglePhaseFluidProperties * _liquid;
  const SinglePhaseFluidProperties * _gas;
};

class EdgeBase6E1P_ISO
{
public:
  EdgeBase6E1P_ISO(std::string name) : _name(name), WEST_CELL(NULL), EAST_CELL(NULL), WEST_EDGE(NULL), EAST_EDGE(NULL) {}
  virtual ~EdgeBase6E1P_ISO() {}
  virtual std::string name() final { return _name; }
  virtual void setEOS(SinglePhaseFluidProperties * liquid, SinglePhaseFluidProperties * gas)
  { _liquid = liquid; _gas = gas; }

  // Data access
  virtual double v_l()          const final { return _vl; }
  virtual double v_g()          const final { return _vg; }
  virtual double vl_w()         const final { return _vl_w;  }
  virtual double vl_e()         const final { return _vl_e;  }
  virtual double vg_w()         const final { return _vg_w;  }
  virtual double vg_e()         const final { return _vg_e;  }
  virtual double mass_flux_l()  const final { return _mass_flux_l; }
  virtual double mass_flux_g()  const final { return _mass_flux_g; }
  virtual double energy_flux_l()  const final { return _energy_flux_l; }
  virtual double energy_flux_g()  const final { return _energy_flux_g; }
  virtual double alpha_v_l()  const final { return _alpha_v_l; }
  virtual double alpha_v_g()  const final { return _alpha_v_g; }

  virtual void linearReconstruction(double, double, double, double);

  // Connection related functions
  virtual void setNghbrCells(Cell6E1P_ISO * west, Cell6E1P_ISO * east) final;
  virtual void setExtendedNghbrs() final ;
  virtual Cell6E1P_ISO * getOtherSideCell(Cell6E1P_ISO* cell) final;

  virtual EdgeBase6E1P_ISO * west_edge() final { return WEST_EDGE; }
  virtual EdgeBase6E1P_ISO * east_edge() final { return EAST_EDGE; }

  // Residual related functions
  virtual void setDOF(unsigned vlDOF, unsigned vgDOF) final { _vlDOF = vlDOF; _vgDOF = vgDOF; }
  virtual unsigned vlDOF() const final { return _vlDOF; }
  virtual unsigned vgDOF() const final { return _vgDOF; }
  virtual std::vector<unsigned> getConnectedDOFs() final;
  virtual void initialize(double vl, double vg) final
  { _vl = vl; _vl_o = vl; _vl_oo = vl;
    _vg = vg; _vg_o = vg; _vg_oo = vg; }
  virtual void updateSolution(double vl, double vg) final { _vl = vl; _vg = vg; }
  virtual void updateEdgeAvgValues() final;
  virtual void saveOldSlns() final
  { _vl_oo = _vl_o; _vl_o = _vl;   _vg_oo = _vg_o; _vg_o = _vg;}
  virtual double liquidVelTranRes(double dt);
  virtual double gasVelTranRes(double dt);
  virtual double liquidVelTranResBDF2(double dt, double dt_o);
  virtual double gasVelTranResBDF2(double dt, double dt_o);
  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) = 0;
  virtual void computeFluxes() = 0;
  virtual void computeFluxes2nd() = 0;
  virtual double interfacial_drag(double alpha_edge, double rho_l_edge, double rho_g_edge) final;

  // Debug functions
  virtual void printConnection() final;

protected:
  std::string _name;

  unsigned _vlDOF, _vgDOF;

  double _alpha_edge, _rho_l_edge, _rho_g_edge;
  double _vl, _vl_o, _vl_oo;
  double _vg, _vg_o, _vg_oo;
  double _mass_flux_l, _mass_flux_g, _energy_flux_l, _energy_flux_g, _alpha_v_l, _alpha_v_g;

  // second-order related
  double _vl_w, _vl_e, _vg_w, _vg_e;

  Cell6E1P_ISO *WEST_CELL, *EAST_CELL;
  EdgeBase6E1P_ISO *WEST_EDGE, *EAST_EDGE;

  const SinglePhaseFluidProperties * _liquid;
  const SinglePhaseFluidProperties * _gas;
};

class vBndryEdge6E1P_ISO : public EdgeBase6E1P_ISO
{
public:
  vBndryEdge6E1P_ISO(std::string name, double vl_bc, double vg_bc, double alpha_bc) : EdgeBase6E1P_ISO(name), _vl_bc(vl_bc), _vg_bc(vg_bc), _alpha_bc(alpha_bc) {}
  virtual ~vBndryEdge6E1P_ISO() {}

  virtual void computeFluxes() override final;
  virtual void computeFluxes2nd() override final;
  virtual double liquidVelTranRes(double /*dt*/) override final { return 0; }
  virtual double liquidVelTranResBDF2(double /*dt*/, double /*dt_o*/) override final { return 0; }
  virtual double gasVelTranRes(double /*dt*/) override final { return 0; }
  virtual double gasVelTranResBDF2(double /*dt*/, double /*dt_o*/) override final { return 0; }
  virtual void computeRHS(bool /*compute_int_drag*/, unsigned /*order*/, double /*dx*/, double & rhs_l, double & rhs_g) override final
  { rhs_l = _vl_bc - _vl; rhs_g = _vg_bc - _vg; } // rhs will flip sign

protected:
  double _vl_bc, _vg_bc, _alpha_bc;
  // TODO
  double _T_l_bc = 300;
  double _T_g_bc = 300;
};

class pBndryEdge6E1P_ISO : public EdgeBase6E1P_ISO
{
public:
  pBndryEdge6E1P_ISO(std::string name, double p_bc, double alpha_bc) : EdgeBase6E1P_ISO(name), _p_bc(p_bc), _alpha_bc(alpha_bc) {}
  virtual ~pBndryEdge6E1P_ISO() {}

  virtual void computeFluxes() override final;
  virtual void computeFluxes2nd() override final;

protected:
  double _p_bc, _alpha_bc;
  // TODO
  double _T_l_bc = 300;
  double _T_g_bc = 300;
};

class pWESTBndryEdge6E1P_ISO : public pBndryEdge6E1P_ISO
{
public:
  pWESTBndryEdge6E1P_ISO(std::string name, double p_bc, double alpha_bc) : pBndryEdge6E1P_ISO(name, p_bc, alpha_bc) {}
  virtual ~pWESTBndryEdge6E1P_ISO() {}

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

class pEASTBndryEdge6E1P_ISO : public pBndryEdge6E1P_ISO
{
public:
  pEASTBndryEdge6E1P_ISO(std::string name, double p_bc, double alpha_bc) : pBndryEdge6E1P_ISO(name, p_bc, alpha_bc) {}
  virtual ~pEASTBndryEdge6E1P_ISO() {}

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

class IntEdge6E1P_ISO : public EdgeBase6E1P_ISO
{
public:
  IntEdge6E1P_ISO(std::string name) : EdgeBase6E1P_ISO(name) {}
  ~IntEdge6E1P_ISO() {}
  virtual void computeFluxes() override final;
  virtual void computeFluxes2nd() override final;

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

/**** End of Data Structure for 6E1P_ISO problems ****/

class SixEqnOneP_ISO2 : public openPhaseProblem
{
public:
  SixEqnOneP_ISO2(const InputParameters & parameters);
  ~SixEqnOneP_ISO2();

  virtual void buildMesh() override final;
  virtual void addExternalVariables() override final;
  virtual void setupIC(double * u) override final;
  virtual void updateSolution(const double *u) override final;

  virtual void computeTranRes(double * res) override final;
  virtual void computeSpatialRes(double * rhs) override final;
  virtual void onTimestepBegin() override final;
  virtual void onTimestepEnd() override final;

  virtual void FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp) override final;

  // virtual void onLastTimestepEnd() override final;

  virtual void setupExtendedConnections() override final;
  virtual void updateAuxVariables() override final;
  virtual void setDOFoffset(unsigned) override final;
  virtual void linearReconstruction() override final;

  enum ProblemType
  {
    SINE_WAVE_PERIODIC        = 1,      // A gentel advection problem (sine wave) in a closed loop
    SQUARE_WAVE_PERIODIC      = 2,      // Advection problem with extremely small alpha_l and alpha_g values in a closed loop
    MANOMETER                 = 3,      // Manometer problem
    SEDIMENTATION             = 4,      // Sedimentation problem
    WATER_FAUCET              = 5
  };

protected:
  double gx_vol(unsigned);

protected:
  unsigned _problem_type;
  bool _compute_int_drag;

  unsigned int _order;
  double _length;
  double _dx;
  unsigned _n_elems, _n_nodes;

  unsigned _subdomain_id;
  SubdomainName _subdomain_name;
  std::vector<Node *> _nodes;
  std::vector<Elem *> _elems;

  // Post-processing stuff, e.g., in Manometer problem, v_l_bottom vs. time
  std::vector<double> time;
  std::vector<double> v_l_bottom, p_bottom, h_left, h_right;

  //
  std::vector<EdgeBase6E1P_ISO*> _edges;
  std::vector<Cell6E1P_ISO*> _cells;

  const double ENERGY_SCALING = 1e-6;

public:
  static InputParameters validParams();
};
