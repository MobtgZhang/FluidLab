# Developer Guide

`cases/fluidlab_case.m` is the case registry. Each `case_<id>.m` handles `configure`, `initialize`, and `analyze`; cases with analytical references also implement `exact`, and explicit one-dimensional models implement `rhs`. Reuse the registry for short smoke tests of all cases in `tests/integration/test_experiments.m`.

For each new boundary condition, first define the normal velocity, tangential ghost values, pressure boundary condition, and corrected outlet flux. Update the velocity constraints and boundary treatment for `D G` together, then verify them with operator tests using rectangular grids and random fields.

Octave is the only numerical dependency. Run research experiments with separate configurations and output paths under `results/`. When publishing benchmark tables, use the same residual target, grid, threading environment, and right-hand side; record rows that fail to converge. The Ubuntu 26.04 container CI records the image digest and Octave package version.
