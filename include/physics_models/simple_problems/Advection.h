#pragma once

#include "openPhaseProblem.h"

class Advection : public openPhaseProblem
{
public:
  Advection(const InputParameters & parameters);
  virtual ~Advection();

  virtual void buildMesh() override final;
  virtual void addExternalVariables() override final;
  virtual void setupIC(double * u) override final;
  virtual void updateSolution(const double *u) override final;

  virtual void computeTranRes(double * res) override final;
  virtual void computeSpatialRes(double * rhs) override final;
  virtual void onTimestepBegin() override final;
  virtual void onTimestepEnd() override final;
  virtual void writeSolutions() override final;

  virtual void FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp) override final;

protected:
  virtual void solutionReconstructionPeriodic();
  virtual void solutionReconstruction();

  unsigned _problem_type;

  unsigned _subdomain_id;
  SubdomainName _subdomain_name;
  std::vector<Node *> _nodes;
  std::vector<Elem *> _elems;

  double _length;
  double _dx;
  unsigned int _n_elem;

  // x position
  std::vector<double> _x;
  // first-order upwind method
  std::vector<double> _phi_UP, _phi_UP_o, _phi_UP_oo, _flux_UP;
  // second-order TVD method
  std::vector<double> _phi_TVD, _phi_TVD_o, _phi_TVD_oo, _flux_TVD;
  std::vector<double> _phi_TVD_w, _phi_TVD_e;
  // third-order WENO method
  std::vector<double> _phi_WENO, _phi_WENO_o, _phi_WENO_oo, _flux_WENO;
  std::vector<double> _phi_WENO_w, _phi_WENO_e;
  // fifth-order WENO method
  std::vector<double> _phi_WENO5, _phi_WENO5_o, _phi_WENO5_oo, _flux_WENO5;
  std::vector<double> _phi_WENO5_w, _phi_WENO5_e;
public:
  static InputParameters validParams();
};