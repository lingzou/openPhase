#pragma once

#include "ExternalProblem.h"
#include "openPhaseApp.h"
#include "OPMesh.h"
#include "PETScAppInterface.h"

class openPhaseProblem;

class openPhaseSimulation : public ExternalProblem
{
public:
  openPhaseSimulation(const InputParameters & params);
  virtual ~openPhaseSimulation();

  // Functions inherited from ExternalProblem
  virtual void externalSolve() override;
  virtual void syncSolutions(Direction /*direction*/) override {}
  // virtual bool nlConverged(const unsigned int nl_sys_num) override;
  virtual bool solverSystemConverged(const unsigned int) override;
  virtual void addExternalVariables() override;
  // Functions inherited from FEProblemBase
  virtual void onTimestepBegin() override;
  virtual void onTimestepEnd() override;

  virtual void initSimulation();
  virtual void buildMesh();
  virtual void addPhysicalModel();

  // Residual functions - related to PETSc
  virtual void setupPETScIC(double * u);
  virtual void updateSolutions(const double * u);
  virtual void updateAuxVariables();
  virtual void computeTranRes(double * r);
  virtual void computeSpatialRes(double * r);
  // Jacobian non-zero entries - related to PETSc
  virtual void FillJacobianMatrixNonZeroEntry(Mat & P_Mat);

  virtual OPMesh & op_mesh() { return _op_mesh; }

  virtual void
  addProblem(const std::string & type, const std::string & name, InputParameters & params);

  // Helper API functions
  virtual void addMooseAuxVar(const std::string & name,
                              const FEType & type,
                              const std::vector<SubdomainName> & subdomain_names);
  virtual Moose::TimeIntegratorType TS() const { return _ts; }

protected:
  /// PETSc interface
  PETScApp * _p_PETScApp;
  /// number of DOFs of this simulation
  unsigned _n_DOFs;

protected:
  struct VariableInfo
  {
    FEType _type;
    std::set<SubdomainName> _subdomain;
  };

protected:
  OPMesh & _op_mesh;
  /// time integration scheme
  Moose::TimeIntegratorType _ts;

  /// Map of components by their names, [name, comp_ptr]
  std::map<std::string, MooseSharedPointer<openPhaseProblem>> _problems;
  /// Variables for output purpose <var_name, sub_domain_set>
  std::map<std::string, VariableInfo> _vars;

public:
  static InputParameters validParams();
};
