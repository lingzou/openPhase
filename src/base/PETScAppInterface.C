#include <iostream>
#include "PETScAppInterface.h"
#include "openPhaseSimulation.h"

PetscErrorCode
PETScApp::setupPETScWorkSpace()
{
  // Prepare NULL matrix
  J_Mat = NULL;
  J_MatrixFree = NULL;
  P_Mat = NULL;

  // Prepare NULL MatFDColoring
  fdcoloring = NULL;

  PetscFunctionBeginUser;

  // Prepare PETSc vectors
  PetscCall(VecCreate(PETSC_COMM_WORLD, &u));
  PetscCall(VecSetSizes(u, PETSC_DECIDE, n_dofs));
  PetscCall(VecSetFromOptions(u));
  PetscCall(VecDuplicate(u, &u_old));
  PetscCall(VecDuplicate(u, &u_backup));
  PetscCall(VecDuplicate(u, &r));
  PetscCall(VecDuplicate(u, &res_tran));
  PetscCall(VecDuplicate(u, &res_spatial));

  // Setup SNES
  PetscCall(SNESCreate(PETSC_COMM_WORLD, &snes));
  PetscCall(SNESSetFunction(snes, r, snesFormFunction, (void *)(this)));
  PetscCall(SNESMonitorSet(snes, snesMonitor, (void *)(this), NULL));

  // Setup Matrix
  PetscCall(setupMatrices());

  // Setup KSP/PC
  PetscCall(SNESGetKSP(snes, &ksp));
  PetscCall(KSPSetFromOptions(ksp));
  PC pc;
  PetscCall(KSPGetPC(ksp, &pc));
  // comment: this line does not seem to work
  PetscCall(PCFactorSetMatOrderingType(pc, MATORDERINGRCM));
  PetscCall(SNESSetFromOptions(snes));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
PETScApp::setupPETScIC()
{
  PetscFunctionBeginUser;

  PetscScalar *uu;
  PetscCall(VecGetArray(u, &uu));
  _sim->setupPETScIC(uu);
  PetscCall(VecRestoreArray(u, &uu));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
PETScApp::backupSolution()
{
  PetscFunctionBeginUser;
  PetscCall(VecCopy(u, u_backup));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
PETScApp::restoreSolutionFromBackup()
{
  PetscFunctionBeginUser;
  PetscCall(VecCopy(u_backup, u));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
PETScApp::setupMatrices()
{
  unsigned solver_option = 2;

  PetscFunctionBeginUser;

  if (solver_option == 0) // Newton's method + Hand-coded "(hopefully) exact" Jacobian
  {
    mooseError("Hand-calculated Jacobian is not implemented.");
    /*
    // Let the simulation setup Jacobian matrix sparsity
    _sim->fillJacobianMatrixNonZeroPattern(P_Mat);

    // See PETSc example:
    // https://petsc.org/release/src/snes/tutorials/ex1.c.html
    // Use hand-calculated Jacobian as both the Jacobian and Preconditioning Jacobian
    SNESSetJacobian(snes, P_Mat, P_Mat, formJacobian, this);*/
  }
  else if (solver_option == 1) // Matrix-free + Hand-coded Jacobian as the Preconditioning Jacobian
  {
    mooseError("Hand-calculated Jacobian is not implemented.");
    /*
    // Create Matrix-free context
    MatCreateSNESMF(snes, &J_MatrixFree);

    // Let the simulation setup Jacobian matrix sparsity
    _sim->fillJacobianMatrixNonZeroPattern(P_Mat);

    // See PETSc example:
    // https://petsc.org/release/src/ts/tutorials/ex15.c.html
    // Use hand-calculated Jacobian as the Preconditioning Jacobian
    SNESSetJacobian(snes, J_MatrixFree, P_Mat, formJacobian, this);*/
  }
  else if (solver_option == 2) // Matrix-free + Finite-differencing Preconditioning Jacobian (using coloring)
  {
    // Create Matrix-free context
    PetscCall(MatCreateSNESMF(snes, &J_MatrixFree));

    // Let the problem setup Jacobian matrix sparsity
    _sim->FillJacobianMatrixNonZeroEntry(P_Mat);

    // See PETSc examples:
    // https://petsc.org/release/src/snes/tutorials/ex14.c.html
    // https://petsc.org/release/src/mat/tutorials/ex16.c.html
    ISColoring iscoloring;
    MatColoring mc;
    PetscCall(MatColoringCreate(P_Mat, &mc));
    PetscCall(MatColoringSetType(mc, MATCOLORINGSL));
    PetscCall(MatColoringSetFromOptions(mc));
    PetscCall(MatColoringApply(mc, &iscoloring));
    PetscCall(MatColoringDestroy(&mc));
    PetscCall(MatFDColoringCreate(P_Mat, iscoloring, &fdcoloring));
    PetscCall(MatFDColoringSetFunction(fdcoloring, (MatFDColoringFn *)snesFormFunction, this));
    PetscCall(MatFDColoringSetFromOptions(fdcoloring));
    PetscCall(MatFDColoringSetUp(P_Mat, iscoloring, fdcoloring));
    PetscCall(ISColoringDestroy(&iscoloring));

    PetscCall(SNESSetJacobian(snes,                            // snes
                              J_MatrixFree,                    // Jacobian-free
                              P_Mat,                           // Preconditioning matrix
                              SNESComputeJacobianDefaultColor, // Use finite differencing and coloring
                              fdcoloring));                    // fdcoloring
  }
  else if (solver_option == 3) // Finite-differencing, no coloring, slowest
  {
    // See PETSc example:
    // https://petsc.org/release/src/ts/tutorials/ex10.c.html
    PetscCall(MatCreateSeqAIJ(PETSC_COMM_SELF, n_dofs, n_dofs, PETSC_DEFAULT, PETSC_NULLPTR, &J_Mat));
    PetscCall(SNESSetJacobian(snes,  // snes
                              J_Mat, // Jacobian matrix
                              J_Mat, // Preconditioning mat, use the same Jacobian mat
                              SNESComputeJacobianDefault,
                              PETSC_NULLPTR));
  }
  else
    mooseError("Unknown Solver option.");

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
PETScApp::freePETScWorkSpace()
{
  PetscFunctionBeginUser;

  // Destroy PETSc vectors
  PetscCall(VecDestroy(&u));
  PetscCall(VecDestroy(&u_old));
  PetscCall(VecDestroy(&r));
  PetscCall(VecDestroy(&res_tran));
  PetscCall(VecDestroy(&res_spatial));

  // Destroy PETSc matrix
  if (J_Mat != NULL)
    PetscCall(MatDestroy(&J_Mat));
  if (J_MatrixFree != NULL)
    PetscCall(MatDestroy(&J_MatrixFree));
  if (P_Mat != NULL)
    PetscCall(MatDestroy(&P_Mat));

  // Destroy SNES
  PetscCall(SNESDestroy(&snes));

  // Destroy MatFDColoring
  if (fdcoloring != NULL)
    PetscCall(MatFDColoringDestroy(&fdcoloring));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
snesFormFunction(SNES snes, Vec u, Vec f, void * appCtx)
{
  PETScApp * petscApp = (PETScApp *)appCtx;

  PetscFunctionBeginUser;

  // zero out residuals
  PetscCall(VecZeroEntries(petscApp->res_tran));
  PetscCall(VecZeroEntries(petscApp->res_spatial));

  // get vectors
  const PetscScalar *uu;
  PetscScalar *res_tran, *res_spatial;
  PetscCall(VecGetArrayRead(u, &uu));
  PetscCall(VecGetArray(petscApp->res_tran, &res_tran));
  PetscCall(VecGetArray(petscApp->res_spatial, &res_spatial));

  // use the most updated solution vector to update solution, to compute RHS and transient residuals
  try
  {
    petscApp->_sim->updateSolutions(uu);
    petscApp->_sim->updateAuxVariables();
    petscApp->_sim->computeTranRes(res_tran);
    petscApp->_sim->computeSpatialRes(res_spatial);
  }
  catch (int err)
  {
    std::cerr << "exeception = " << err << std::endl;
    // restore vectors
    PetscCall(VecRestoreArrayRead(u, &uu));
    PetscCall(VecRestoreArray(petscApp->res_tran, &res_tran));
    PetscCall(VecRestoreArray(petscApp->res_spatial, &res_spatial));
    // see discussion at https://lists.mcs.anl.gov/pipermail/petsc-users/2025-October/052341.html
    SNESSetFunctionDomainError(snes);
    return PETSC_SUCCESS;
  }

  // restore vectors
  PetscCall(VecRestoreArrayRead(u, &uu));
  PetscCall(VecRestoreArray(petscApp->res_tran, &res_tran));
  PetscCall(VecRestoreArray(petscApp->res_spatial, &res_spatial));

  // assemble final residuals: f = transient + spatial
  PetscCall(VecWAXPY(f, 1.0, petscApp->res_tran, petscApp->res_spatial));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
formJacobian(SNES /*snes*/, Vec /*u*/, Mat /*jac*/, Mat /*B*/, void * /*appCtx*/)
{
  mooseError("Hand-calculated Jacobian is not implemented.");
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
snesMonitor(SNES /*snes*/, PetscInt its, PetscReal fnorm, void * /*AppCtx*/)
{
  PetscFunctionBeginUser;
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "    NL Step = %2llD, fnorm = %12.5E\n", its, fnorm));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode
kspMonitor(KSP /*ksp*/, PetscInt its, PetscReal rnorm, void * /*AppCtx*/)
{
  PetscFunctionBeginUser;
  PetscCall(PetscPrintf(PETSC_COMM_WORLD, "      Linear step = %2llD, rnorm = %12.5E\n", its, rnorm));
  PetscFunctionReturn(PETSC_SUCCESS);
}
