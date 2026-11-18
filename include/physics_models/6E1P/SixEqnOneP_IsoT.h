#pragma once

#include <functional>
#include <memory>
#include <string>
#include "openPhaseProblem.h"
#include "SinglePhaseFluidProperties.h"

/**** Data Structure for 6E1P_IsoT problems ****/
class EdgeBase6E1P_IsoT;
class Cell6E1P_IsoT;

/**
 * Model settings shared by all cells and edges of one SixEqnOneP_IsoT problem:
 * the fluid properties (EOS) and the momentum equation form (motion or full).
 * Owned by SixEqnOneP_IsoT; cells and edges only keep a pointer to it.
 */
class Model6E1P_IsoT
{
public:
  void setFluidProperties(const SinglePhaseFluidProperties * liquid, const SinglePhaseFluidProperties * gas)
  { _liquid = liquid; _gas = gas; }
  void setMotionForm(bool is_motion) { _is_motion_form = is_motion; }

  /// true: 'motion' form (Ref. [1]), false: 'full' form (Ref. [2]), see SixEqnOneP_IsoT.C
  bool isMotionForm() const { return _is_motion_form; }
  double rho_l(double p, double T) const { return _liquid->rho_from_p_T(p, T); }
  double rho_g(double p, double T) const { return _gas->rho_from_p_T(p, T); }
  double e_l(double p, double T) const { return _liquid->e_from_p_T(p, T); }
  double e_g(double p, double T) const { return _gas->e_from_p_T(p, T); }

  // Interfacial drag and heat transfer models, see EdgeBase6E1P_IsoT::interfacial_drag() and Cell6E1P_IsoT::interfacialHeatTransfer()
  static constexpr double BUBBLE_RADIUS = 5e-4;        // characteristic radius of the dispersed phase [m]
  static constexpr double DRAG_COEFF = 0.44;           // drag coefficient
  static constexpr double INT_AREA_ALPHA_MIN = 1e-6;   // lower limit of alpha*(1-alpha) in the interfacial area density
  static constexpr double INT_HT_COEFF = 1e5;          // interfacial heat transfer coefficient, arbitrarily large for the two phase temperatures to stay together

  // Lower limit of the phasic volume fraction that scales the 'motion' form momentum equations
  static constexpr double MOMENTUM_ALPHA_MIN = 1e-6;

  /// Interfacial area density [1/m] for a given void fraction
  static double interfacialAreaDensity(double alpha)
  {
    return 3 * std::max(alpha * (1 - alpha), INT_AREA_ALPHA_MIN * (1 - INT_AREA_ALPHA_MIN)) / BUBBLE_RADIUS;
  }

protected:
  const SinglePhaseFluidProperties * _liquid = nullptr;
  const SinglePhaseFluidProperties * _gas = nullptr;
  bool _is_motion_form = true;
};

/// Phasic state on one side of an edge, used for upwinding the fluxes
struct FaceState6E1P_IsoT
{
  double alpha, rho_l, rho_g, e_l, e_g;
};

/// Primary (cell) variables, e.g., of a neighbor cell or a ghost cell used by the 2nd-order reconstruction
struct CellValues6E1P_IsoT
{
  double alpha, p, T_l, T_g;
};

class Cell6E1P_IsoT
{
public:
  Cell6E1P_IsoT(std::string name) : _name(name), WEST_CELL(nullptr), EAST_CELL(nullptr), WEST_EDGE(nullptr), EAST_EDGE(nullptr), _model(nullptr) {}
  virtual ~Cell6E1P_IsoT() {}
  virtual std::string name() { return _name; }

  void setModel(const Model6E1P_IsoT * model) { _model = model; }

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

  /// cell-average state (1st order), and the reconstructed states at the west/east faces (2nd order)
  FaceState6E1P_IsoT averageState() const { return {_alpha,   _rho_l,   _rho_g,   _e_l,   _e_g};   }
  FaceState6E1P_IsoT westState()    const { return {_alpha_w, _rho_l_w, _rho_g_w, _e_l_w, _e_g_w}; }
  FaceState6E1P_IsoT eastState()    const { return {_alpha_e, _rho_l_e, _rho_g_e, _e_l_e, _e_g_e}; }

  //   2nd-order related
  virtual double p_w()      const { return _p_w;      }
  virtual double p_e()      const { return _p_e;      }
  virtual void linearReconstruction(const CellValues6E1P_IsoT & west, const CellValues6E1P_IsoT & east);
  CellValues6E1P_IsoT values() const { return {_alpha, _p, _T_l, _T_g}; }

  // Connection related functions
  virtual EdgeBase6E1P_IsoT * getOtherSideEdge(EdgeBase6E1P_IsoT* edge);
  virtual void setNghbrEdges(EdgeBase6E1P_IsoT * west, EdgeBase6E1P_IsoT * east) { WEST_EDGE = west; EAST_EDGE = east; }
  virtual void setExtendedNghbrs();

  virtual Cell6E1P_IsoT * west_cell() final { return WEST_CELL; }
  virtual Cell6E1P_IsoT * east_cell() final { return EAST_CELL; }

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
  /// interfacial heat transfer into the liquid phase, - (that into the gas phase)
  double interfacialHeatTransfer() const;

  std::string _name;

  double _g;

  unsigned _aDOF, _pDOF, _Tl_DOF, _Tg_DOF;

  double _alpha,    _p,     _T_l,       _T_g,     _rho_l,     _rho_g,     _e_l,     _e_g;
  double _alpha_o,  _p_o,   _T_l_o,     _T_g_o,   _rho_l_o,   _rho_g_o,   _e_l_o,   _e_g_o;
  double _alpha_oo, _p_oo,  _T_l_oo,    _T_g_oo,  _rho_l_oo,  _rho_g_oo,  _e_l_oo,  _e_g_oo;

  // second-order related
  double _alpha_w, _alpha_e, _p_w, _p_e, _T_l_w, _T_l_e, _T_g_w, _T_g_e;
  double _rho_l_w, _rho_l_e, _rho_g_w, _rho_g_e, _e_l_w, _e_l_e, _e_g_w, _e_g_e;

  Cell6E1P_IsoT *WEST_CELL, *EAST_CELL;
  EdgeBase6E1P_IsoT *WEST_EDGE, *EAST_EDGE;

  const Model6E1P_IsoT * _model;
};

/// Treatment of one end of the 1-D domain
struct BndryConfig6E1P_IsoT
{
  enum Type { VELOCITY, PRESSURE };
  /// how the ghost-cell value used by the 2nd-order reconstruction is obtained:
  ///   BC_VALUE: the boundary value, ZERO_GRADIENT: the value of the adjacent cell,
  ///   UPWIND: the adjacent cell value for outflow, the boundary value otherwise
  enum Ghost { BC_VALUE, ZERO_GRADIENT, UPWIND };

  std::string name;
  Type type = VELOCITY;
  double vl = 0, vg = 0;    // used by VELOCITY boundaries
  double p = 0;             // used by PRESSURE boundaries
  double alpha = 0;
  double T_l = 300, T_g = 300;
  Ghost ghost_p = ZERO_GRADIENT;
  Ghost ghost_alpha = ZERO_GRADIENT;
  Ghost ghost_T = ZERO_GRADIENT;
};

class EdgeBase6E1P_IsoT
{
public:
  EdgeBase6E1P_IsoT(std::string name) : _name(name), WEST_CELL(nullptr), EAST_CELL(nullptr), WEST_EDGE(nullptr), EAST_EDGE(nullptr), _model(nullptr) {}
  virtual ~EdgeBase6E1P_IsoT() {}
  virtual std::string name() final { return _name; }

  void setModel(const Model6E1P_IsoT * model) { _model = model; }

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
  virtual void setNghbrCells(Cell6E1P_IsoT * west, Cell6E1P_IsoT * east) final;
  virtual void setExtendedNghbrs() final ;
  virtual Cell6E1P_IsoT * getOtherSideCell(Cell6E1P_IsoT* cell) final;

  virtual EdgeBase6E1P_IsoT * west_edge() final { return WEST_EDGE; }
  virtual EdgeBase6E1P_IsoT * east_edge() final { return EAST_EDGE; }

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
  /// factors multiplying dv/dt in the momentum equations: 1 ('motion' form) or alpha*rho ('full' form)
  double liquidVelTranWeight() const;
  double gasVelTranWeight() const;

  /// assemble the liquid/gas momentum RHS (spatial terms) of the selected momentum form
  void assembleMomentumRHS(bool compute_int_drag, double dv_l_dx, double dv_g_dx, double dp_dx,
                           double gravity_l, double gravity_g, double & rhs_l, double & rhs_g);

  /// upwind the mass/energy/alpha*v fluxes using the phasic states on the west and east side of this edge
  void computeUpwindFluxes(const FaceState6E1P_IsoT & west, const FaceState6E1P_IsoT & east);

  std::string _name;

  unsigned _vlDOF, _vgDOF;

  double _alpha_edge, _rho_l_edge, _rho_g_edge;
  double _vl, _vl_o, _vl_oo;
  double _vg, _vg_o, _vg_oo;
  double _mass_flux_l, _mass_flux_g, _energy_flux_l, _energy_flux_g, _alpha_v_l, _alpha_v_g;

  // second-order related
  double _vl_w, _vl_e, _vg_w, _vg_e;

  Cell6E1P_IsoT *WEST_CELL, *EAST_CELL;
  EdgeBase6E1P_IsoT *WEST_EDGE, *EAST_EDGE;

  const Model6E1P_IsoT * _model;
};

class vBndryEdge6E1P_IsoT : public EdgeBase6E1P_IsoT
{
public:
  vBndryEdge6E1P_IsoT(const BndryConfig6E1P_IsoT & bc) : EdgeBase6E1P_IsoT(bc.name), _vl_bc(bc.vl), _vg_bc(bc.vg), _alpha_bc(bc.alpha), _T_l_bc(bc.T_l), _T_g_bc(bc.T_g) {}
  virtual ~vBndryEdge6E1P_IsoT() {}

  virtual void computeFluxes() override final;
  /// the boundary fluxes are not reconstructed, they are the same as those of 1st order
  virtual void computeFluxes2nd() override final { computeFluxes(); }
  virtual double liquidVelTranRes(double /*dt*/) override final { return 0; }
  virtual double liquidVelTranResBDF2(double /*dt*/, double /*dt_o*/) override final { return 0; }
  virtual double gasVelTranRes(double /*dt*/) override final { return 0; }
  virtual double gasVelTranResBDF2(double /*dt*/, double /*dt_o*/) override final { return 0; }
  virtual void computeRHS(bool /*compute_int_drag*/, unsigned /*order*/, double /*dx*/, double & rhs_l, double & rhs_g) override final
  { rhs_l = _vl_bc - _vl; rhs_g = _vg_bc - _vg; } // rhs will flip sign

protected:
  double _vl_bc, _vg_bc, _alpha_bc, _T_l_bc, _T_g_bc;
};

class pBndryEdge6E1P_IsoT : public EdgeBase6E1P_IsoT
{
public:
  pBndryEdge6E1P_IsoT(const BndryConfig6E1P_IsoT & bc) : EdgeBase6E1P_IsoT(bc.name), _p_bc(bc.p), _alpha_bc(bc.alpha), _T_l_bc(bc.T_l), _T_g_bc(bc.T_g) {}
  virtual ~pBndryEdge6E1P_IsoT() {}

  virtual void computeFluxes() override final;
  virtual void computeFluxes2nd() override final;

protected:
  /// phasic state at the boundary (the 'ghost' side of this edge)
  FaceState6E1P_IsoT bndryState() const;

  double _p_bc, _alpha_bc, _T_l_bc, _T_g_bc;
};

class pWESTBndryEdge6E1P_IsoT : public pBndryEdge6E1P_IsoT
{
public:
  pWESTBndryEdge6E1P_IsoT(const BndryConfig6E1P_IsoT & bc) : pBndryEdge6E1P_IsoT(bc) {}
  virtual ~pWESTBndryEdge6E1P_IsoT() {}

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

class pEASTBndryEdge6E1P_IsoT : public pBndryEdge6E1P_IsoT
{
public:
  pEASTBndryEdge6E1P_IsoT(const BndryConfig6E1P_IsoT & bc) : pBndryEdge6E1P_IsoT(bc) {}
  virtual ~pEASTBndryEdge6E1P_IsoT() {}

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

class IntEdge6E1P_IsoT : public EdgeBase6E1P_IsoT
{
public:
  IntEdge6E1P_IsoT(std::string name) : EdgeBase6E1P_IsoT(name) {}
  ~IntEdge6E1P_IsoT() {}
  virtual void computeFluxes() override final;
  virtual void computeFluxes2nd() override final;

  virtual void computeRHS(bool compute_int_drag, unsigned order, double dx, double & rhs_l, double & rhs_g) override final;
};

/**** End of Data Structure for 6E1P_IsoT problems ****/

/// Initial condition of one cell
struct CellIC6E1P_IsoT
{
  double alpha, p, T_l, T_g, g;
};

/// Everything that depends on the problem type: topology, boundary and initial conditions
struct ProblemConfig6E1P_IsoT
{
  bool periodic = false;
  bool int_drag = false;                  // if interfacial drag is computed
  BndryConfig6E1P_IsoT west, east;         // not used if periodic
  double vl_init = 0, vg_init = 0;        // initial edge velocities
  std::function<CellIC6E1P_IsoT(double)> cell_ic;    // initial cell values as a function of the cell center position
};

class SixEqnOneP_IsoT : public openPhaseProblem
{
public:
  SixEqnOneP_IsoT(const InputParameters & parameters);

  virtual void buildMesh() override final;
  virtual void addExternalVariables() override final;
  virtual void addPhysicalModel() override final;
  virtual void setupIC(double * u) override final;
  virtual void updateSolution(const double *u) override final;

  virtual void computeTranRes(double * res) override final;
  virtual void computeSpatialRes(double * rhs) override final;
  virtual void onTimestepBegin() override final;
  virtual void onTimestepEnd() override final;
  virtual void writeSolutions() override final;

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
  /// create cells and edges and connect them according to _cfg
  void buildTopology();

protected:
  unsigned _problem_type;
  ProblemConfig6E1P_IsoT _cfg;
  bool _compute_int_drag;

  /// names of the liquid/gas fluid properties objects given in the [FluidProperties] block
  const UserObjectName _liquid_fp_name;
  const UserObjectName _gas_fp_name;
  /// EOS and momentum formulation, shared with cells and edges
  Model6E1P_IsoT _model;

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
  std::vector<std::unique_ptr<EdgeBase6E1P_IsoT>> _edges;
  std::vector<std::unique_ptr<Cell6E1P_IsoT>> _cells;

  /// the energy equations are scaled by this factor, so their residuals are comparable to those of the other equations
  const double ENERGY_SCALING = 1e-6;

public:
  static InputParameters validParams();
};
