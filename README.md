openPhase
=====

An open-source project on (one-dimensional) two-phase flow modeling and simulations.

# Setup

openPhase is built as a [MOOSE](https://mooseframework.inl.gov) application. MOOSE provides the input file
parsing, the `[FluidProperties]` objects (fluid properties module), the `[Executioner]` time stepping, the Exodus
output, and the test harness. The physical models and the spatial discretization are implemented in openPhase
itself, and the nonlinear system is solved through openPhase's own interface to PETSc (Jacobian-free Newton–Krylov).
In MOOSE terms, the simulation is an `ExternalProblem`, and the models are added through the `[System]` block of the
input file.

1. Install MOOSE following its [installation guide](https://mooseframework.inl.gov/getting_started/installation/index.html).
   This sets up the `moose` conda environment and a MOOSE checkout. By default, openPhase looks for MOOSE in a
   `moose` directory next to it (`../moose`). Set `MOOSE_DIR` to use a MOOSE checkout elsewhere.

   ```
   projects/
   ├── moose/
   └── open_phase/
   ```

2. Build openPhase (the fluid properties module of MOOSE is compiled along with it):

   ```bash
   conda activate moose
   cd open_phase
   make -j 8
   ```

   This creates the executable `open_phase-opt`.

3. Run the regression tests, or a single input file:

   ```bash
   ./run_tests -j 8
   cd tests/4E1P && ../../open_phase-opt -i water_faucet_4e1p.i
   ```

   Unit tests are in `unit/` (`cd unit && make -j 8 && ./run_tests`).

# Notes

[Technical notes](doc/notes/README.md) on the methods and models implemented in openPhase:

1. [Staggered-grid finite volume method](doc/notes/01_staggered_grid_fvm.md): grid arrangement, upwind and
   high-resolution discretization, slope limiters, boundary treatment, time integration
2. [Two-phase flow models](doc/notes/02_two_phase_models.md): four-equation and six-equation two-fluid models,
   drift-flux model with the EPRI correlation
3. [Example cases](doc/notes/03_example_cases.md): advection, water faucet, manometer, sedimentation, drift-flux
   upflow and downflow, with reference solutions
