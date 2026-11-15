#pragma once

#include <vector>
#include <set>
#include <petsc.h>

class openPhaseSimulation;

PETSC_EXTERN PetscErrorCode snesFormFunction(SNES, Vec, Vec, void *);
PETSC_EXTERN PetscErrorCode snesMonitor(SNES, PetscInt, PetscReal, void *);
PETSC_EXTERN PetscErrorCode kspMonitor(KSP, PetscInt, PetscReal, void *);
PETSC_EXTERN PetscErrorCode formJacobian(SNES, Vec, Mat, Mat, void *);

class MatrixNonZeroPattern
{
public:
  MatrixNonZeroPattern(unsigned size) { _non_zero_entries.resize(size); }
  virtual ~MatrixNonZeroPattern() {}
  virtual void addEntry(unsigned row, unsigned col) { _non_zero_entries[row].insert(col); }
  // virtual void addRow(unsigned row, std::set<unsigned> & cols)
  virtual void addRow(unsigned row, const std::vector<unsigned> & cols)
  {
    for (auto & col : cols)
      addEntry(row, col);
  }
  std::vector<std::set<unsigned>> & getNonZeroPattern() { return _non_zero_entries; }

protected:
  std::vector<std::set<unsigned>> _non_zero_entries;
};

struct PETScApp
{
  PETScApp(openPhaseSimulation * sim) : _sim(sim) {}

  /// A pointer to the Simulation
  openPhaseSimulation * _sim;
  /// Total number of degrees of freedoms (DOFs)
  PetscInt n_dofs;

  SNES snes;
  KSP ksp;
  MatFDColoring fdcoloring;
  /// Jacobian matrix
  Mat J_Mat;
  /// Preconditioning matrix
  Mat P_Mat;
  /// Jacobian-free matrix context
  Mat J_MatrixFree;
  /// Unknown vector
  Vec u;
  /// Unknown vector old
  Vec u_old;
  /// A backup copy for the unknown vector
  Vec u_backup;
  /// Total residual (r = res_transient + res_spatial)
  Vec r;
  /// Residual contribution from transient terms
  Vec res_tran;
  /// Residual contribution from non-transient spatial terms
  Vec res_spatial;

  // backup and restore solutions if solver failed
  PetscErrorCode backupSolution();
  PetscErrorCode restoreSolutionFromBackup();

  PetscErrorCode setupPETScWorkSpace();
  PetscErrorCode setupPETScIC();
  PetscErrorCode setupMatrices();
  PetscErrorCode freePETScWorkSpace();
};
