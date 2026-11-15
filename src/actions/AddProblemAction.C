#include "AddProblemAction.h"
#include "openPhaseSimulation.h"

registerMooseAction("openPhaseApp", AddProblemAction, "add_system_problem");

InputParameters
AddProblemAction::validParams()
{
  InputParameters params = MooseObjectAction::validParams();
  return params;
}

AddProblemAction::AddProblemAction(const InputParameters & params)
  : MooseObjectAction(params)
{
}

void
AddProblemAction::act()
{
  openPhaseSimulation * sim = dynamic_cast<openPhaseSimulation *>(_problem.get());

  Moose::out << "Add Problem: " << _type << " " << name() << std::endl;
  sim->addProblem(_type, name(), getObjectParams());
}
