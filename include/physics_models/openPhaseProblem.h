#pragma once

#include "MooseObject.h"
#include "AuxiliarySystem.h"

#include "openPhaseSimulation.h"
#include "openPhase_utils.h"

class openPhaseProblem : public MooseObject
{
public:
  openPhaseProblem(const InputParameters & parameters);
  virtual ~openPhaseProblem() {}

  virtual void buildMesh()              {}
  virtual void addExternalVariables()   {}
  virtual void addPhysicalModel()       {}
  virtual void setupIC(double * /*u*/)  {}
  virtual void onTimestepBegin()        {}
  virtual void onTimestepEnd()          {}
  virtual void writeSolutions()         {}

  virtual void setDOFoffset(unsigned offset) { _DOF_offset = offset; }
  virtual unsigned getNDOF() const final { return _n_DOFs; }
  virtual unsigned getDOFoffset() const final { return _DOF_offset; }

  // Residual-related functions
  virtual void updateSolution(const double * /*u*/)
  {
  }
  virtual void setupExtendedConnections()
  {
  }
  virtual void linearReconstruction()
  {
  }
  virtual void updateAuxVariables()
  {
  }
  virtual void computeTranRes(double * /*r*/)
  {
  }
  virtual void computeSpatialRes(double * /*r*/)
  {
  }
  virtual void FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * /*mnzp*/)
  {
  }

  // output
  template <typename T> // double, int, enum, etc.
  void writeElemSolution(std::string var_name, std::vector<Elem *> & elems, std::vector<T> & solution);
  template <typename T>
  void writeNodalSolution(std::string var_name, std::vector<Node *> & nodes, std::vector<T> & solution);

protected:
  Factory & _factory;
  openPhaseSimulation & _sim;
  OPMesh & _mesh;
  // a copy of aux system from FEProblemBase for I/O
  AuxiliarySystem & _aux;

protected:
  // a counter to get the current subdomain_id
  static unsigned subdomain_id;
  // SubdomainName _subdomain_name;
  unsigned getNextSubdomainId() { return subdomain_id++; }

  // number of DOF this problem owns
  unsigned _n_DOFs;
  // the offset in the global problem setting
  unsigned _DOF_offset;

public:
  static InputParameters validParams();
};

template <typename T>
void
openPhaseProblem::writeElemSolution(std::string var_name, std::vector<Elem *> & elems, std::vector<T> & solution)
{
  MooseVariableFieldBase & var = _sim.getVariable(0, var_name);
  NumericVector<Number> & sln = var.sys().solution();

  if (elems.size() != solution.size())
    mooseError("Size of elements vector and solution vector is not the same.");

  for (unsigned i = 0; i < elems.size(); i++)
  {
    dof_id_type dof = elems[i]->dof_number(var.sys().number(), var.number(), 0);
    sln.set(dof, solution[i]);
  }
}

template <typename T>
void
openPhaseProblem::writeNodalSolution(std::string var_name, std::vector<Node *> & nodes, std::vector<T> & solution)
{
  MooseVariableFieldBase & var = _sim.getVariable(0, var_name);
  NumericVector<Number> & sln = var.sys().solution();

  if (nodes.size() != solution.size())
    mooseError("Size of nodes vector and solution vector is not the same.");

  for (unsigned i = 0; i < nodes.size(); i++)
  {
    dof_id_type dof = nodes[i]->dof_number(var.sys().number(), var.number(), 0);
    sln.set(dof, solution[i]);
  }
}