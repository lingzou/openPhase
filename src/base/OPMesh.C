#include "OPMesh.h"

registerMooseObject("openPhaseApp", OPMesh);

InputParameters
OPMesh::validParams()
{
  InputParameters params = MooseMesh::validParams();
  MooseEnum dims("1=1 2 3", "3");
  params.addParam<MooseEnum>("dim", dims, "Dimension of the mesh");
  return params;
}

OPMesh::OPMesh(const InputParameters & parameters)
  : MooseMesh(parameters)
{
}

std::unique_ptr<MooseMesh>
OPMesh::safeClone() const
{
  return _app.getFactory().copyConstruct(*this);
}
