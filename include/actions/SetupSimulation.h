#pragma once

#include "Action.h"

class SetupSimulation : public Action
{
public:
  SetupSimulation(const InputParameters & params);
  virtual ~SetupSimulation() {}

  virtual void act() override;

public:
  static InputParameters validParams();
};
