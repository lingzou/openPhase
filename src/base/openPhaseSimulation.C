// libmesh include
#include "libmesh/string_to_enum.h"

// moose include
#include "Executioner.h"
#include "Transient.h"
#include "Steady.h"

#include "openPhaseSimulation.h"
#include "openPhaseProblem.h"

registerMooseObject("openPhaseApp", openPhaseSimulation);

InputParameters
openPhaseSimulation::validParams()
{
  InputParameters params = ExternalProblem::validParams();
  return params;
}

openPhaseSimulation::openPhaseSimulation(const InputParameters & params)
  : ExternalProblem(params), _n_DOFs(0), _op_mesh(dynamic_cast<OPMesh &>(_mesh))
{
  _p_PETScApp = new PETScApp(this);
}

openPhaseSimulation::~openPhaseSimulation()
{
  _p_PETScApp->freePETScWorkSpace(); // move this call to somewhere else
  delete _p_PETScApp;
}

void
openPhaseSimulation::addProblem(const std::string & type,
                                const std::string & name,
                                InputParameters & params)
{
  params.set<openPhaseSimulation *>("_sim") = this;

  MooseSharedPointer<openPhaseProblem> prob = _factory.create<openPhaseProblem>(type, name, params);
  if (_problems.find(name) == _problems.end())
    _problems[name] = prob;
  else
    mooseError("Problem with name '", name, "' already exists.");
}

void
openPhaseSimulation::initSimulation()
{
  Executioner * exec = _app.getExecutioner();
  Transient * transient = dynamic_cast<Transient *>(exec);
  Steady * steady = dynamic_cast<Steady *>(exec);

  // before going into solving the problem, we make sure that it is a 'transient' simulation
  // using implicit-euler (BDF1) and bdf2
  if (transient)
  {
    _ts = dynamic_cast<Transient *>(exec)->getTimeScheme();
    if ((_ts != Moose::TI_IMPLICIT_EULER) && (_ts != Moose::TI_BDF2))
      mooseError("Only 'implicit-euler(aka BDF1)' and 'bdf2' schemes are supported.");
  }
  else if (steady)
  {
    // do nothing
  }
  else
    mooseError("Only 'Transiet' and 'Steady' simulations are supported.");

  // Translate solver settings related parameters from 'Transient', which is inherited from 'FEProblemSolve' into PETSc options
  // ksp: linear solver
  std::stringstream ss;
  ss << exec->getParam<Real>("l_tol");
  _petsc_options.pairs.push_back(std::make_pair("-ksp_rtol", ss.str()));

  ss.str("");
  ss << exec->getParam<Real>("l_abs_tol");
  _petsc_options.pairs.push_back(std::make_pair("-ksp_atol", ss.str()));

  ss.str("");
  ss << exec->getParam<unsigned>("l_max_its");
  _petsc_options.pairs.push_back(std::make_pair("-ksp_max_it", ss.str()));
  // snes: nonlinear solver
  ss.str("");
  ss << exec->getParam<Real>("nl_abs_tol");
  _petsc_options.pairs.push_back(std::make_pair("-snes_atol", ss.str()));

  ss.str("");
  ss << exec->getParam<Real>("nl_rel_tol");
  _petsc_options.pairs.push_back(std::make_pair("-snes_rtol", ss.str()));

  ss.str("");
  ss << exec->getParam<unsigned>("nl_max_its");
  _petsc_options.pairs.push_back(std::make_pair("-snes_max_it", ss.str()));

  Moose::PetscSupport::petscSetOptions(_petsc_options, _solver_params, this);
}

void
openPhaseSimulation::buildMesh()
{
  for (auto & it : _problems)
    it.second->buildMesh();
}

void
openPhaseSimulation::addExternalVariables()
{
  for (auto & it : _problems)
    it.second->addExternalVariables();

  // After collecting all variables info, let FEProblemBase add them
  for (auto & var : _vars)
  {
    VariableName name = var.first;
    VariableInfo & vi = var.second;
    auto order = libMesh::Utility::enum_to_string<Order>(vi._type.order);
    auto family = libMesh::Utility::enum_to_string(vi._type.family);
    std::vector<SubdomainName> subdomains(vi._subdomain.begin(), vi._subdomain.end());

    InputParameters var_params = _factory.getValidParams("MooseVariable");
    var_params.set<MooseEnum>("family") = family;
    var_params.set<MooseEnum>("order") = order;
    var_params.set<std::vector<SubdomainName>>("block") = subdomains;
    FEProblemBase::addAuxVariable("MooseVariable", name, var_params);
  }
}

void
openPhaseSimulation::addPhysicalModel()
{
  std::cerr << "openPhaseSimulation::addPhysicalModel() 1\n";
  for (auto & it : _problems)
  {
    it.second->setDOFoffset(_n_DOFs);
    it.second->addPhysicalModel();
    _n_DOFs += it.second->getNDOF();
  }
  std::cerr << "openPhaseSimulation::addPhysicalModel() 2\n";
  _p_PETScApp->n_dofs = _n_DOFs;

  for (auto & it : _problems)
    it.second->setupExtendedConnections();
  std::cerr << "openPhaseSimulation::addPhysicalModel() 3\n";
  _p_PETScApp->setupPETScWorkSpace();
  std::cerr << "openPhaseSimulation::addPhysicalModel() 3.5\n";
  _p_PETScApp->setupPETScIC();
  std::cerr << "openPhaseSimulation::addPhysicalModel() 4\n";
  Moose::out << "  Total number of nonlinear DOFs: " << _n_DOFs << std::endl;
}

void
openPhaseSimulation::addMooseAuxVar(const std::string & name,
                                  const FEType & type,
                                  const std::vector<SubdomainName> & subdomain_names)
{
  if (_vars.find(name) == _vars.end())
  {
    VariableInfo vi;
    vi._type = type;
    for (auto && subdomain : subdomain_names)
      vi._subdomain.insert(subdomain);

    _vars[name] = vi;
  }
  else
  {
    VariableInfo & vi = _vars[name];
    if (vi._type != type)
      mooseError(
          "A component is trying to add variable of the same name but with different order/type");
    for (auto && subdomain : subdomain_names)
      vi._subdomain.insert(subdomain);
  }
}

void
openPhaseSimulation::setupPETScIC(double * u)
{
  for (auto & it : _problems)
  {
    unsigned offset = it.second->getDOFoffset();
    it.second->setupIC(u + offset);
  }
  _p_PETScApp->backupSolution();
}

void
openPhaseSimulation::updateAuxVariables()
{
  for (auto & it : _problems)
    it.second->linearReconstruction();

  for (auto & it : _problems)
    it.second->updateAuxVariables();
}

void
openPhaseSimulation::updateSolutions(const double * u)
{
  for (auto & it : _problems)
  {
    unsigned offset = it.second->getDOFoffset();
    it.second->updateSolution(u + offset);
  }
}

void
openPhaseSimulation::computeTranRes(double * r)
{
  Executioner * exec = _app.getExecutioner();
  Steady * steady = dynamic_cast<Steady *>(exec);
  if (steady)
    return;

  for (auto & it : _problems)
  {
    unsigned offset = it.second->getDOFoffset();
    it.second->computeTranRes(r + offset);
  }
}

void
openPhaseSimulation::computeSpatialRes(double * r)
{
  for (auto & it : _problems)
  {
    unsigned offset = it.second->getDOFoffset();
    it.second->computeSpatialRes(r + offset);
  }
}

void
openPhaseSimulation::externalSolve()
{
  SNESSolve(_p_PETScApp->snes, NULL, _p_PETScApp->u);
}

void
openPhaseSimulation::onTimestepBegin()
{
  // onTimestepBegin() happens at the beginning of a time step before it steps into solving the time step.
  // however, sometimes a time step fails and MOOSE will try the same time step with typically a reduced time step size
  // however, onTimestepBegin() does not know if this is a fresh new time step or retry of a failed one.
  // It is safe to always get the 'good' copy of solution which stored at the end of previous successful time step
  // or initial condition if time step 0
  _p_PETScApp->restoreSolutionFromBackup();

  for (auto & it : _problems)
    it.second->onTimestepBegin();
}

void
openPhaseSimulation::onTimestepEnd()
{
  // onTimestepEnd() happens at the end of a time step and ONLY when a time step succeeds,
  // so it is a good time to keep a 'good' copy of the solution in case next time step struggles to converge and need
  // this 'good' copy to retry the time step with changes such as reduced time step size
  _p_PETScApp->backupSolution();

  // loop over components for them to handle necessary operations such as save solutions to 'old time step solutions'
  for (auto & it : _problems)
    it.second->onTimestepEnd();
}

// bool
// openPhaseSimulation::nlConverged(const unsigned int /*nl_sys_num*/)
// {
//   // See ref: https://petsc.org/main/docs/manualpages/SNES/SNESGetConvergedReason.html
//   SNESConvergedReason snes_converged_reason;
//   SNESGetConvergedReason(_p_PETScApp->snes, &snes_converged_reason);

//   std::cerr << "snes_converged_reason = " << snes_converged_reason << std::endl;
//   // See ref:
//   // https://petsc.org/main/docs/manualpages/SNES/SNESConvergedReason.html#SNESConvergedReason
//   return (snes_converged_reason > 0);
// }

bool
openPhaseSimulation::solverSystemConverged(const unsigned int)
{
  // See ref: https://petsc.org/main/docs/manualpages/SNES/SNESGetConvergedReason.html
  SNESConvergedReason snes_converged_reason;
  SNESGetConvergedReason(_p_PETScApp->snes, &snes_converged_reason);
  // See ref:
  // https://petsc.org/main/docs/manualpages/SNES/SNESConvergedReason.html#SNESConvergedReason
  return (snes_converged_reason > 0);
}

void
openPhaseSimulation::FillJacobianMatrixNonZeroEntry(Mat & P_Mat)
{
  MatrixNonZeroPattern * mnzp = new MatrixNonZeroPattern(_n_DOFs);

  for (auto & it : _problems)
    it.second->FillJacobianMatrixNonZeroEntry(mnzp);

  std::vector<std::set<unsigned int>> & nzp = mnzp->getNonZeroPattern();
  PetscInt * nnz;
  PetscMalloc(_n_DOFs * sizeof(PetscInt), &nnz);
  for (unsigned i = 0; i < nzp.size(); i++)
    nnz[i] = nzp[i].size();

  MatCreateSeqAIJ(PETSC_COMM_SELF, _n_DOFs, _n_DOFs, 0, nnz, &P_Mat);

  PetscReal zero = 0.0;
  for (unsigned i = 0; i < nzp.size(); i++) // loop on rows
  {
    PetscInt row = i;
    for (auto j : nzp[i]) // for each row, loop on its columns
    {
      PetscInt col = j;
      MatSetValues(P_Mat, 1, &row, 1, &col, &zero, INSERT_VALUES);
    }
  }
  MatAssemblyBegin(P_Mat, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(P_Mat, MAT_FINAL_ASSEMBLY);

  // MatView(P_Mat, PETSC_VIEWER_STDOUT_SELF);
  // MatView(P_Mat, PETSC_VIEWER_DRAW_WORLD);

  delete mnzp;
  PetscFree(nnz);
}
