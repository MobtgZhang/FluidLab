# Contributing to FluidLab

Use GNU Octave 11.1 on Ubuntu 26.04. Run `make doctor test demo` from the repository root. Run `make verify` for changes to numerical behavior and `make gallery` for changes to publication figures. Report the configuration, actual version and the command used for any comparison.

When changing a stencil, record the discrete equation, variable placement, boundary elimination and supported time integrator. Add an analytic, manufactured or algebraic check in the appropriate test group. Describe both measured error and the study conditions for any new convergence claim.

Preserve the physical/numerical separation between the solver and plotting. Keep large data and trial output in `results/`. Include source, acquisition and reuse information for reference data, and the command and configuration for any committed plot.
