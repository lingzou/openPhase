#pragma once

#include "openPhaseProblem.h"

class HeatConduction1D : public openPhaseProblem
{
public:
  HeatConduction1D(const InputParameters & parameters);
  virtual ~HeatConduction1D();

  virtual void buildMesh() override final;
  virtual void addExternalVariables() override final;
  virtual void setupIC(double * u) override final;
  virtual void updateSolution(const double *u) override final;

  virtual void computeTranRes(double * res) override final;
  virtual void computeSpatialRes(double * rhs) override final;
  virtual void onTimestepBegin() override final;
  virtual void onTimestepEnd() override final;

  virtual void FillJacobianMatrixNonZeroEntry(MatrixNonZeroPattern * mnzp) override final;

protected:
  unsigned _subdomain_id;
  SubdomainName _subdomain_name;
  std::vector<Node *> _nodes;
  std::vector<Elem *> _elems;

  double _length;
  double _dx, _dx2;
  unsigned int _n_elem;
  unsigned int _n_node;

  std::vector<double> _x;          // x position
  std::vector<double> _T;          // Temperature
  std::vector<double> _T_o;        // Old Temperature
  std::vector<double> _T_oo;       // OldOld Temperature

  double _k;
  double _alpha;

public:
  static InputParameters validParams();
};