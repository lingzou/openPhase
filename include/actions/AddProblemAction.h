#pragma once

#include "MooseObjectAction.h"

class AddProblemAction : public MooseObjectAction
{
public:
  static InputParameters validParams();

  AddProblemAction(const InputParameters & params);
  virtual ~AddProblemAction() {}

  virtual void act() override;
};
