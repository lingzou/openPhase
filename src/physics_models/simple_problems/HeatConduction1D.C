#include "SystemBase.h"
#include "HeatConduction1D.h"

registerMooseObject("openPhaseApp", HeatConduction1D);

InputParameters
HeatConduction1D::validParams()
{
  InputParameters params = openPhaseProblem::validParams();
  params.addRequiredParam<unsigned>("n_elems", "# of elements");
  return params;
}

HeatConduction1D::HeatConduction1D(const InputParameters & parameters) :
  openPhaseProblem(parameters),
  _n_elem(getParam<unsigned>("n_elems"))
{
  // Using Finite Difference Method for heat conduction problem
  // 1/alpha * dT/dt = Laplacian(T) + q/k

  // 0 <= x <= 1
  // At steady state, let T(x) = sin(pi * x)
  // such that: q(x) = k * pi * pi * sin(pi * x)

  // This problem also has time-dependent analytical solutions:
  // T(x, t) = (1-exp(-alpha*pi*pi*t))*sin(pi*x)

  _length = 1.0;
  _k = 1.0;
  _alpha = 1.0;

  _n_node = _n_elem + 1;
  _n_DOFs = _n_node;

  _dx = _length / _n_elem;
  _dx2 = _dx * _dx;

  _x.resize(_n_DOFs);
  _T.resize(_n_DOFs);
  _T_o.resize(_n_DOFs);
  _T_oo.resize(_n_DOFs);

  // locations of nodes
  for(unsigned i = 0; i < _x.size(); i++)
    _x[i] = _dx * i;
}

HeatConduction1D::~HeatConduction1D() {}

void
HeatConduction1D::addExternalVariables()
{
  _sim.addMooseAuxVar("T", FEType(FIRST, LAGRANGE), {_subdomain_name});
  _sim.addMooseAuxVar("T_ana", FEType(FIRST, LAGRANGE), {_subdomain_name});
}

void
HeatConduction1D::buildMesh()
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
HeatConduction1D::setupIC(double * u)
{
  for(unsigned i = 0; i < _n_DOFs; i++)
  { u[i] = 0.0; _T[i] = 0.0; }

  _T_o = _T;  _T_oo = _T;
}

void
HeatConduction1D::updateSolution(const double * u)
{
  for(unsigned i = 0; i < _T.size(); i++)  _T[i] = u[i];
}

void
HeatConduction1D::computeTranRes(double * res)
{
  if ((_sim.TS() == Moose::TI_IMPLICIT_EULER) || (_sim.timeStep() == 1)) // bdf1 or step 1 of bdf2
    for (unsigned i = 0; i < _n_DOFs; i++)
      res[i] = (_T[i] - _T_o[i]) / _sim.dt() / _alpha;
  else
    for (unsigned i = 0; i < _n_DOFs; i++)
      res[i] = UTILS::BDF2_ddt(_T[i], _T_o[i], _T_oo[i], _sim.dt(), _sim.dtOld()) / _alpha;
}

void
HeatConduction1D::computeSpatialRes(double * res)
{
  // hard-coded BC; T_left = 0; T_right = 0
  res[0] = _T[0] - 0;
  res[_n_node-1] = _T[_n_DOFs-1] - 0;

  for (unsigned i = 1; i < _n_DOFs-1; i++)
  {
    double qx = _k * M_PI * M_PI * sin(M_PI * _x[i]);
    // spatial term = -Laplacian(T) - q/k
    res[i] = (-_T[i-1] + 2*_T[i] - _T[i+1]) / _dx2 - qx / _k;
  }
}

void
HeatConduction1D::onTimestepBegin()
{
}

void
HeatConduction1D::onTimestepEnd()
{
  // Save old solutions
  _T_oo = _T_o; _T_o = _T;

  // output (element/cell value)
  MooseVariableFieldBase & T_var = _sim.getVariable(0, "T");
  NumericVector<Number> & T_sln = T_var.sys().solution();
  MooseVariableFieldBase & T_ana_var = _sim.getVariable(0, "T_ana");
  NumericVector<Number> & T_ana_sln = T_ana_var.sys().solution();

  for (unsigned i = 0; i < _nodes.size(); i++)
  {
    dof_id_type dof = _nodes[i]->dof_number(T_var.sys().number(), T_var.number(), 0);
    T_sln.set(dof, _T[i]);

    dof = _nodes[i]->dof_number(T_ana_var.sys().number(), T_ana_var.number(), 0);
    double T_ana = (1.0 - exp(-_alpha * M_PI * M_PI * _sim.time())) * sin(M_PI * _x[i]);
    T_ana_sln.set(dof, T_ana);
  }
  T_sln.close();
  T_ana_sln.close();

  auto & sys = T_var.sys().system();
  sys.update();
}

void
HeatConduction1D::FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp)
{
  mnzp->addEntry(0, 0); mnzp->addEntry(0, 1);// (0, 1) not needed because of Direchlet BC, otherwise needed
  mnzp->addEntry(_n_DOFs-1, _n_DOFs-1); mnzp->addEntry(_n_DOFs-1, _n_DOFs-2);
  for (unsigned row = 1; row < _n_DOFs-1; row++)
    for (unsigned col = row-1; col <= row+1; col++)
      mnzp->addEntry(row + _DOF_offset, col + _DOF_offset);
}
