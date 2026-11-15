#include "CreateSimulation.h"
#include "OPMesh.h"
#include "FEProblemBase.h"
#include "CreateProblemAction.h"
#include "Factory.h"
#include "MooseApp.h"
#include "ActionWarehouse.h"

registerMooseAction("openPhaseApp", CreateSimulation, "create_simulation");

InputParameters
CreateSimulation::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription("Action that creates a simulation.");
  return params;
}

CreateSimulation::CreateSimulation(const InputParameters & params)
  : Action(params)
{
}

void
CreateSimulation::act()
{
  // create mesh object, it is now still an empty one
  if (!_mesh)
  {
    InputParameters params = _factory.getValidParams("OPMesh");
    _mesh = _factory.create<OPMesh>("OPMesh", "mesh", params);
  }

  if (!_mesh->hasMeshBase())
    _mesh->setMeshBase(_mesh->buildMeshBaseObject());

  if (!_problem)
  {
    InputParameters params = _factory.getValidParams("openPhaseSimulation");
    _app.builder().extractParams("", params); // extract global params
    // apply common parameters of the object held by CreateProblemAction to honor user inputs in
    // [Problem]
    auto p = _awh.getActionByTask<CreateProblemAction>("create_problem");
    if (p)
      params.applyParameters(p->getObjectParams());
    params.set<MooseMesh *>("mesh") = _mesh.get();
    params.set<bool>("use_nonlinear") = _app.useNonlinear();
    params.set<MooseApp *>("_moose_app") = &_app;
    _problem = _factory.create<FEProblemBase>("openPhaseSimulation", "openPhaseSimulation", params);
  }
}
