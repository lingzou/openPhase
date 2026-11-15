#pragma once

#include "Action.h"

class CreateSimulation : public Action
{
public:
  CreateSimulation(const InputParameters & params);
  virtual ~CreateSimulation() {}

  virtual void act() override;

public:
  static InputParameters validParams();
};
