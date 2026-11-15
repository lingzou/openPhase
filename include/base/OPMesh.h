#pragma once

#include "MooseMesh.h"
#include "libmesh/edge_edge2.h"

class OPMesh : public MooseMesh
{
public:
  static InputParameters validParams();

  OPMesh(const InputParameters & parameters);
  virtual ~OPMesh() {}

  virtual std::unique_ptr<MooseMesh> safeClone() const override;
  virtual void buildMesh() override {}
};
