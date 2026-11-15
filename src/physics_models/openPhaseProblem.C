#include "openPhaseProblem.h"
#include "openPhaseSimulation.h"

unsigned openPhaseProblem::subdomain_id = 0;

InputParameters
openPhaseProblem::validParams()
{
  InputParameters params = MooseObject::validParams();
  params.addPrivateParam<openPhaseSimulation *>("_sim");
  params.registerBase("SystemProblem");

  return params;
}

openPhaseProblem::openPhaseProblem(const InputParameters & parameters)
  : MooseObject(parameters),
    _factory(_app.getFactory()),
    _sim(*getParam<openPhaseSimulation *>("_sim")),
    _mesh(_sim.op_mesh()),
    _aux(_sim.getAuxiliarySystem()),
    _n_DOFs(0),
    _DOF_offset(0)
{
}
