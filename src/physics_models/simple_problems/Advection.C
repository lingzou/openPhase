#include "SystemBase.h"
#include "Advection.h"

/**
 * This file is used to test and compare a few spatial schemes for advection problems, including
 *   - first-order upwind (UP1)
 *   - second-order TVD (TVD2)
 *   - third-order WENO (WENO3)
 *   - fifth-order WENO (WENO5)
 *
 * Overall, WENO3 does not show much better performance than TVD2 for all problems tested.
 *   This has been observed and discussed as a result of "accuracy loss near smooth extrema." [Ref. 1]
 *
 * WENO5 showed superb accuracy compared with other lower-order methods, but with drawbacks.
 *   - for sine-wave problem, it is excellent
 *   - for square-wave problem, BDF2 + larger time step size lead to spatial oscillation, with other methods are fine
 *   - for the advection + source term problem, it behaves the same as other methods for the last heated element
 *
 *
 * Ref.
 * 1. Baeza, Antonio, et al. "An efficient third-order WENO scheme with unconditionally optimal accuracy."
 *    SIAM Journal on Scientific Computing 42.2 (2020): A1028-A1051.
 */

registerMooseObject("openPhaseApp", Advection);

InputParameters
Advection::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("n_elems", "# of elements");
  // 1 - sine wave, 2 - square wave, 3 - advection with source
  params.addRequiredParam<unsigned>("problem_type", "which problem?");
  return params;
}

Advection::Advection(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _problem_type(getParam<unsigned>("problem_type")),
  _n_elem(getParam<unsigned>("n_elems"))
{
  _length = 1.0;
  _n_DOFs = _n_elem * 4;

  _dx = _length / _n_elem;

  _x.resize(_n_elem);
  _phi_UP.resize(_n_elem, 0);
  _phi_UP_o.resize(_n_elem, 0);
  _phi_UP_oo.resize(_n_elem, 0);
  _flux_UP.resize(_n_elem + 1, 0);

  _phi_TVD = _phi_UP;
  _phi_TVD_o = _phi_UP_o;
  _phi_TVD_oo = _phi_UP_oo;
  _phi_TVD_w = _phi_TVD;
  _phi_TVD_e = _phi_TVD;
  _flux_TVD = _flux_UP;

  _phi_WENO = _phi_UP;
  _phi_WENO_o = _phi_UP_o;
  _phi_WENO_oo = _phi_UP_oo;
  _phi_WENO_w = _phi_TVD;
  _phi_WENO_e = _phi_TVD;
  _flux_WENO = _flux_UP;

  _phi_WENO5 = _phi_UP;
  _phi_WENO5_o = _phi_UP_o;
  _phi_WENO5_oo = _phi_UP_oo;
  _phi_WENO5_w = _phi_TVD;
  _phi_WENO5_e = _phi_TVD;
  _flux_WENO5 = _flux_UP;

  // locations of cell center
  for(unsigned i = 0; i < _x.size(); i++)
    _x[i] = _dx * (i + 0.5);
}

Advection::~Advection() {}

void
Advection::addExternalVariables()
{
  _sim.addMooseAuxVar("phi_UP", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("phi_TVD", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("phi_WENO", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("phi_WENO5", FEType(CONSTANT, MONOMIAL), {_subdomain_name});
  _sim.addMooseAuxVar("phi_ana", FEType(CONSTANT, MONOMIAL), {_subdomain_name});

  if (_problem_type == 3) // for problem 3, advection with source
    _sim.addMooseAuxVar("phi_ana_w_src", FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
Advection::buildMesh()
{
  _subdomain_id = getNextSubdomainId();
  _subdomain_name = name();
  _mesh.setSubdomainName(_subdomain_id, _subdomain_name);

  // points
  Point p(0, 0, 0);
  for (unsigned i = 0; i < _n_elem + 1; i++)
  {
    Node * nd = _mesh.getMesh().add_point(p);
    _nodes.push_back(nd);
    p(0) += _dx;
  }

  // elems
  for (unsigned i = 0; i < _n_elem; i++)
  {
    Elem * elem = _mesh.getMesh().add_elem(new Edge2);
    elem->subdomain_id() = _subdomain_id;
    elem->set_node(0) = _nodes[i];
    elem->set_node(1) = _nodes[i + 1];
    _elems.push_back(elem);
  }
}

void
Advection::setupIC(double * u)
{
  for(unsigned i = 0; i < _x.size(); i++)
  {
    double val = 0;
    if (_problem_type == 1)
      val = std::sin(2 * M_PI * _x[i] / _length);
    else if (_problem_type == 2)
      val = ((_x[i] < 0.6) && (_x[i] > 0.2)) ? 1.0 : 0.0;
    else if (_problem_type == 3)
      val = 0;
    else
      mooseError("unknow problem type.");

    u[i] = val;
    u[i + _n_elem] = val;
    u[i + 2*_n_elem] = val;
    u[i + 3*_n_elem] = val;

    _phi_UP[i] = val;
    _phi_TVD[i] = val;
    _phi_WENO[i] = val;
    _phi_WENO5[i] = val;
  }

  _phi_UP_o = _phi_UP;  _phi_UP_oo = _phi_UP;
  _phi_TVD_o = _phi_TVD;  _phi_TVD_oo = _phi_TVD;
  _phi_WENO_o = _phi_WENO;  _phi_WENO_oo = _phi_WENO;
  _phi_WENO5_o = _phi_WENO5;  _phi_WENO5_oo = _phi_WENO5;

  writeSolutions();
}

void
Advection::updateSolution(const double * u)
{
  for(int i = 0; i < _phi_UP.size(); i++)
  {
    _phi_UP[i] = u[i];
    _phi_TVD[i] = u[i + _n_elem];
    _phi_WENO[i] = u[i + 2*_n_elem];
    _phi_WENO5[i] = u[i + 3*_n_elem];
  }

  if ((_problem_type == 1) || (_problem_type == 2))
    solutionReconstructionPeriodic();
  else if (_problem_type == 3)
    solutionReconstruction();
  else
    mooseError("unknow problem type.");
}

void
Advection::solutionReconstructionPeriodic()
{
  for(int i = 0; i < _phi_TVD.size(); i++)
  {
    double phi_WEST = (i == 0) ? _phi_TVD[_n_elem-1] : _phi_TVD[i-1];
    double phi_EAST = (i == _n_elem - 1) ? _phi_TVD[0] : _phi_TVD[i+1];
    UTILS::linearReconstruction(phi_WEST, phi_EAST, _phi_TVD[i], _phi_TVD_w[i], _phi_TVD_e[i]);
  }

  for(int i = 0; i < _phi_WENO.size(); i++)
  {
    double phi_WEST = (i == 0) ? _phi_WENO[_n_elem-1] : _phi_WENO[i-1];
    double phi_EAST = (i == _n_elem - 1) ? _phi_WENO[0] : _phi_WENO[i+1];

    UTILS::WENOReconstruction(phi_WEST, phi_EAST, _phi_WENO[i], _phi_WENO_w[i], _phi_WENO_e[i]);
  }

  for(int i = 0; i < _phi_WENO5.size(); i++)
  {
    int i_WW = (i - 2) < 0 ? (i - 2 + _n_elem) : (i - 2);
    int i_W = (i - 1) < 0 ? (i - 1 + _n_elem) : (i - 1);
    int i_E = (i + 1) > (_n_elem - 1) ? (i + 1 - _n_elem) : (i + 1);
    int i_EE = (i + 2) > (_n_elem - 1) ? (i + 2 - _n_elem) : (i + 2);

    UTILS::WENO5Reconstruction(_phi_WENO5[i_WW], _phi_WENO5[i_W], _phi_WENO5[i_E], _phi_WENO5[i_EE], _phi_WENO5[i], _phi_WENO5_w[i], _phi_WENO5_e[i]);
  }

  _flux_UP[0] = _phi_UP.back(); // periodic BC
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_UP[i] = _phi_UP[i-1];
  }

  _flux_TVD[0] = _phi_TVD_e.back(); // periodic BC
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_TVD[i] = _phi_TVD_e[i-1];
  }

  _flux_WENO[0] = _phi_WENO_e.back(); // periodic BC
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_WENO[i] = _phi_WENO_e[i-1];
  }

  _flux_WENO5[0] = _phi_WENO5_e.back(); // periodic BC
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_WENO5[i] = _phi_WENO5_e[i-1];
  }
}

void
Advection::solutionReconstruction()
{
  // for this problem, inlet condition is phi = 0
  for(int i = 0; i < _phi_TVD.size(); i++)
  {
    double phi_WEST = (i == 0) ? 0 : _phi_TVD[i-1];
    double phi_EAST = (i == _n_elem - 1) ? _phi_TVD[_n_elem - 1] : _phi_TVD[i+1];
    UTILS::linearReconstruction(phi_WEST, phi_EAST, _phi_TVD[i], _phi_TVD_w[i], _phi_TVD_e[i]);
  }

  for(int i = 0; i < _phi_WENO.size(); i++)
  {
    double phi_WEST = (i == 0) ? 0 : _phi_WENO[i-1];
    double phi_EAST = (i == _n_elem - 1) ? _phi_WENO[_n_elem - 1] : _phi_WENO[i+1];

    UTILS::WENOReconstruction(phi_WEST, phi_EAST, _phi_WENO[i], _phi_WENO_w[i], _phi_WENO_e[i]);
  }

  for(int i = 0; i < _phi_WENO5.size(); i++)
  {
    double phi_WW = (i - 2) < 0 ? 0 : _phi_WENO5[i - 2]; // possible out of bound error
    double phi_W  = (i - 1) < 0 ? 0 : _phi_WENO5[i - 1]; // possible out of bound error
    double phi_E  = (i + 1) > (_n_elem - 1) ? _phi_WENO5[_n_elem - 1] : _phi_WENO5[i+1]; // possible out of bound error
    double phi_EE = (i + 2) > (_n_elem - 1) ? _phi_WENO5[_n_elem - 1] : _phi_WENO5[i+2]; // possible out of bound error

    UTILS::WENO5Reconstruction(phi_WW, phi_W, phi_E, phi_EE, _phi_WENO5[i], _phi_WENO5_w[i], _phi_WENO5_e[i]);
  }

  _flux_UP[0] = 0;
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_UP[i] = _phi_UP[i-1];
  }

  _flux_TVD[0] = 0;
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_TVD[i] = _phi_TVD_e[i-1];
  }

  _flux_WENO[0] = 0;
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_WENO[i] = _phi_WENO_e[i-1];
  }

  _flux_WENO5[0] = 0;
  for (unsigned i = 1; i < _n_elem + 1; i++)
  {
    _flux_WENO5[i] = _phi_WENO5_e[i-1];
  }
}

void
Advection::computeTranRes(double * res)
{
  if ((_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1)) // bdf1 or step 1 of bdf2
  {
    for (unsigned i = 0; i < _phi_UP.size(); i++)
    {
      res[i] = (_phi_UP[i] - _phi_UP_o[i]) / _sim.dt();
      res[i+_n_elem] = (_phi_TVD[i] - _phi_TVD_o[i]) / _sim.dt();
      res[i+2*_n_elem] = (_phi_WENO[i] - _phi_WENO_o[i]) / _sim.dt();
      res[i+3*_n_elem] = (_phi_WENO5[i] - _phi_WENO5_o[i]) / _sim.dt();
    }
  }
  else
  {
    for (unsigned i = 0; i < _phi_UP.size(); i++)
    {
      res[i] = UTILS::BDF2_ddt(_phi_UP[i], _phi_UP_o[i], _phi_UP_oo[i], _sim.dt(), _sim.dtOld());
      res[i+_n_elem] = UTILS::BDF2_ddt(_phi_TVD[i], _phi_TVD_o[i], _phi_TVD_oo[i], _sim.dt(), _sim.dtOld());
      res[i+2*_n_elem] = UTILS::BDF2_ddt(_phi_WENO[i], _phi_WENO_o[i], _phi_WENO_oo[i], _sim.dt(), _sim.dtOld());
      res[i+3*_n_elem] = UTILS::BDF2_ddt(_phi_WENO5[i], _phi_WENO5_o[i], _phi_WENO5_oo[i], _sim.dt(), _sim.dtOld());
    }
  }
}

void
Advection::computeSpatialRes(double * res)
{
  // advection eqn with constant speed a = 1
  // d(phi)/dt + d(phi)/dx = 0

  for (unsigned i = 0; i < _n_elem; i++)
  {
    res[i] = (_flux_UP[i+1] - _flux_UP[i]) / _dx;
    res[i+_n_elem] = (_flux_TVD[i+1] - _flux_TVD[i]) / _dx;
    res[i+2*_n_elem] = (_flux_WENO[i+1] - _flux_WENO[i]) / _dx;
    res[i+3*_n_elem] = (_flux_WENO5[i+1] - _flux_WENO5[i]) / _dx;
  }

  // problem 3 has a source term between 0.2 and 0.6
  // d(phi)/dt + d(phi)/dx - 1.0 = 0
  if (_problem_type == 3)
  {
    for (unsigned i = 0; i < _n_elem; i++)
    {
      if ((_x[i] < 0.6) && (_x[i] > 0.2))
      {
        res[i] -= 1.0;
        res[i+_n_elem] -= 1.0;
        res[i+2*_n_elem] -= 1.0;
        res[i+3*_n_elem] -= 1.0;
      }
    }
  }
}

void
Advection::onTimestepBegin()
{
}

void
Advection::onTimestepEnd()
{
  // Save old solutions
  _phi_UP_oo = _phi_UP_o; _phi_UP_o = _phi_UP;
  _phi_TVD_oo = _phi_TVD_o; _phi_TVD_o = _phi_TVD;
  _phi_WENO_oo = _phi_WENO_o; _phi_WENO_o = _phi_WENO;
  _phi_WENO5_oo = _phi_WENO5_o; _phi_WENO5_o = _phi_WENO5;

  writeSolutions();
}

void
Advection::writeSolutions()
{
  // output (element/cell value)
  MooseVariableFieldBase & phi_UP_var = _sim.getVariable(0, "phi_UP");
  NumericVector<Number> & phi_UP_sln = phi_UP_var.sys().solution();
  MooseVariableFieldBase & phi_TVD_var = _sim.getVariable(0, "phi_TVD");
  NumericVector<Number> & phi_TVD_sln = phi_TVD_var.sys().solution();
  MooseVariableFieldBase & phi_WENO_var = _sim.getVariable(0, "phi_WENO");
  NumericVector<Number> & phi_WENO_sln = phi_WENO_var.sys().solution();
  MooseVariableFieldBase & phi_WENO5_var = _sim.getVariable(0, "phi_WENO5");
  NumericVector<Number> & phi_WENO5_sln = phi_WENO5_var.sys().solution();
  MooseVariableFieldBase & phi_ana_var = _sim.getVariable(0, "phi_ana");
  NumericVector<Number> & phi_ana_sln = phi_ana_var.sys().solution();

  double e_UP = 0, e_TVD = 0, e_WENO = 0, e_WENO5 = 0;

  for (unsigned i = 0; i < _elems.size(); i++)
  {
    dof_id_type dof = _elems[i]->dof_number(phi_UP_var.sys().number(), phi_UP_var.number(), 0);
    phi_UP_sln.set(dof, _phi_UP[i]);

    dof = _elems[i]->dof_number(phi_TVD_var.sys().number(), phi_TVD_var.number(), 0);
    phi_TVD_sln.set(dof, _phi_TVD[i]);

    dof = _elems[i]->dof_number(phi_WENO_var.sys().number(), phi_WENO_var.number(), 0);
    phi_WENO_sln.set(dof, _phi_WENO[i]);

    dof = _elems[i]->dof_number(phi_WENO5_var.sys().number(), phi_WENO5_var.number(), 0);
    phi_WENO5_sln.set(dof, _phi_WENO5[i]);

    dof = _elems[i]->dof_number(phi_ana_var.sys().number(), phi_ana_var.number(), 0);
    double phi_ana = 0;
    if (_problem_type == 1)
      phi_ana = std::sin(2 * M_PI * (_x[i] - _sim.time()) / _length); // velocity = 1.0
    else if (_problem_type == 2)
    {
      double dummy;
      double wave_front = modf(0.6 + _sim.time(), &dummy);
      double wave_back = modf(0.2 + _sim.time(), &dummy);
      if (wave_front > wave_back)
        phi_ana = ((_x[i] < wave_front) && (_x[i] > wave_back)) ? 1.0 : 0.0;
      else
        phi_ana = ((_x[i] < wave_back) && (_x[i] > wave_front)) ? 0.0 : 1.0;
    }
    else if (_problem_type == 3)
    {
      phi_ana = 0;
    }
    else
      mooseError("unknow problem type.");

    phi_ana_sln.set(dof, phi_ana);

    e_UP += _dx * std::abs(_phi_UP[i] - phi_ana);
    e_TVD += _dx * std::abs(_phi_TVD[i] - phi_ana);
    e_WENO += _dx * std::abs(_phi_WENO[i] - phi_ana);
    e_WENO5 += _dx * std::abs(_phi_WENO5[i] - phi_ana);
  }

  std::cerr << "e_UP = " << e_UP << std::endl;
  std::cerr << "e_TVD = " << e_TVD << std::endl;
  std::cerr << "e_WENO = " << e_WENO << std::endl;
  std::cerr << "e_WENO5 = " << e_WENO5 << std::endl;

  // phi ana for problem 3
  if (_problem_type == 3)
  {
    MooseVariableFieldBase & phi_ana_w_src_var = _sim.getVariable(0, "phi_ana_w_src");
    NumericVector<Number> & phi_ana_w_src_sln = phi_ana_w_src_var.sys().solution();
    for (unsigned i = 0; i < _nodes.size(); i++)
    {
      dof_id_type dof = _nodes[i]->dof_number(phi_ana_w_src_var.sys().number(), phi_ana_w_src_var.number(), 0);

      double xx = _dx * i;
      double phi_ana = 0;
      if (xx < 0.2)
        phi_ana = 0;
      else if (xx > 0.6)
        phi_ana = 0.4;
      else
        phi_ana = 0.4 * (xx - 0.2) / (0.6 - 0.2);

      phi_ana_w_src_sln.set(dof, phi_ana);
    }
  }

  _aux.solution().close();
  _aux.update();
}

void
Advection::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  // the matrix has been setup for problem 1 and 2 with periodic BCs but is fine for problem 3 to use
  for (int i = 0; i < _n_elem; i++)
  {
    int i_WEST = (i == 0) ? _n_elem - 1 : i - 1;
    int i_EAST = (i == _n_elem - 1) ? 0 : i + 1;

    mnzp->addEntry(i + _DOF_offset, i + _DOF_offset);
    mnzp->addEntry(i + _DOF_offset, i_WEST + _DOF_offset);
    mnzp->addEntry(i + _DOF_offset, i_EAST + _DOF_offset);
  }

  unsigned off = _n_elem;
  for (int i = 0; i < _n_elem; i++)
  {
    int i_WW = (i - 2) < 0 ? (i - 2 + _n_elem) : (i - 2);
    int i_W = (i - 1) < 0 ? (i - 1 + _n_elem) : (i - 1);
    int i_E = (i + 1) > (_n_elem - 1) ? (i + 1 - _n_elem) : (i + 1);
    int i_EE = (i + 2) > (_n_elem - 1) ? (i + 2 - _n_elem) : (i + 2);

    mnzp->addEntry(i + off, i + off);
    mnzp->addEntry(i + off, i_W + off);
    mnzp->addEntry(i + off, i_WW + off);
    mnzp->addEntry(i + off, i_E + off);
    mnzp->addEntry(i + off, i_EE + off);
  }

  off = _n_elem * 2;
  for (int i = 0; i < _n_elem; i++)
  {
    int i_WW = (i - 2) < 0 ? (i - 2 + _n_elem) : (i - 2);
    int i_W = (i - 1) < 0 ? (i - 1 + _n_elem) : (i - 1);
    int i_E = (i + 1) > (_n_elem - 1) ? (i + 1 - _n_elem) : (i + 1);
    int i_EE = (i + 2) > (_n_elem - 1) ? (i + 2 - _n_elem) : (i + 2);

    mnzp->addEntry(i + off, i + off);
    mnzp->addEntry(i + off, i_W + off);
    mnzp->addEntry(i + off, i_WW + off);
    mnzp->addEntry(i + off, i_E + off);
    mnzp->addEntry(i + off, i_EE + off);
  }

  off = _n_elem * 3;
  for (int i = 0; i < _n_elem; i++)
  {
    int i_WWW = (i - 3) < 0 ? (i - 3 + _n_elem) : (i - 3);
    int i_WW = (i - 2) < 0 ? (i - 2 + _n_elem) : (i - 2);
    int i_W = (i - 1) < 0 ? (i - 1 + _n_elem) : (i - 1);
    int i_E = (i + 1) > (_n_elem - 1) ? (i + 1 - _n_elem) : (i + 1);
    int i_EE = (i + 2) > (_n_elem - 1) ? (i + 2 - _n_elem) : (i + 2);
    int i_EEE = (i + 3) > (_n_elem - 1) ? (i + 3 - _n_elem) : (i + 3);

    mnzp->addEntry(i + off, i + off);
    mnzp->addEntry(i + off, i_W + off);
    mnzp->addEntry(i + off, i_WW + off);
    mnzp->addEntry(i + off, i_WWW + off);
    mnzp->addEntry(i + off, i_E + off);
    mnzp->addEntry(i + off, i_EE + off);
    mnzp->addEntry(i + off, i_EEE + off);
  }
}
