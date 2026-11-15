#include "SetupSimulation.h"

registerMooseAction("openPhaseApp", SetupSimulation, "init_simulation");
registerMooseAction("openPhaseApp", SetupSimulation, "build_mesh");
registerMooseAction("openPhaseApp", SetupSimulation, "add_physical_model");

InputParameters
SetupSimulation::validParams()
{
  InputParameters params = Action::validParams();
  params.addClassDescription("Actions associated with setting up openPhaseSimulation.");
  return params;
}

SetupSimulation::SetupSimulation(const InputParameters & params) : Action(params) {}

void
SetupSimulation::act()
{
  openPhaseSimulation * sim = dynamic_cast<openPhaseSimulation *>(_problem.get());
  if (sim == NULL) // This is not an openPhaseSimulation
    return;

  if (_current_task == "init_simulation")
  {
    Moose::out << "Initialize Simulation:" << std::endl;
    sim->initSimulation();
  }
  else if (_current_task == "build_mesh")
  {
    Moose::out << "Create mesh... ";
    sim->buildMesh();
    Moose::out << "OK" << std::endl;
  }
  else if (_current_task == "add_physical_model")
  {
    Moose::out << "Add physical model..." << std::endl;
    sim->addPhysicalModel();
    Moose::out << "Add physical model...OK" << std::endl;
  }
  else
    mooseError("Unknown task associated with SetupSimulation: " + _current_task);
}
