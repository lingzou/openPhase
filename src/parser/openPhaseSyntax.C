#include "openPhaseSyntax.h"
#include "ActionFactory.h"
#include "Syntax.h"

namespace OPENPHASE
{

void
associateSyntax(Syntax & syntax, ActionFactory & /*action_factory*/)
{
  syntax.registerActionSyntax("CreateSimulation", "System", "create_simulation");
  registerTask("create_simulation", false);

  registerSyntaxTask("AddProblemAction", "System/*", "add_system_problem");
  registerMooseObjectTask("add_system_problem", SystemProblem, false);

  registerTask("init_simulation", true);
  registerTask("build_mesh", true);
  registerTask("add_physical_model", true);
  registerTask("setup_system_ics", true);

  // physical models look up their [FluidProperties] objects when they are added
  syntax.addDependency("add_physical_model", "add_fluid_properties");

  try
  {
    // clang-format off
    // order of execution: top to bottom
    syntax.addDependencySets("(create_simulation)"
                             "(setup_mesh)"
                             "(add_system_problem)"
                             "(build_mesh)"
                             "(init_mesh)"
                             "(setup_executioner)"
                             "(add_physical_model)");
    // clang-format on
  }
  catch (CyclicDependencyException<std::string> & e)
  {
    mooseError("Cyclic Dependency Detected during addDependency() calls");
  }
}

}