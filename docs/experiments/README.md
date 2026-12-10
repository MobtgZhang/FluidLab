# Experiment Catalog

Run any case with `run_fluidlab('<id>')`. Defaults are intended for relatively low-cost demonstrations. Claims at higher resolution should be supported by sensitivity studies of grid spacing, time step, and pressure-solver tolerance.

| ID | Case | Output or verification |
|---|---|---|
| FL01 | [linear_advection](../../cases/linear_advection/README.md) | Multi-scale and square-wave translation, mass, phase error, and overshoot |
| FL02 | [heat_diffusion](../../cases/heat_diffusion/README.md) | Single- or multimode decay and temporal/spatial convergence orders |
| FL03 | [burgers_equation](../../cases/burgers_equation/README.md) | Cole–Hopf analytical solution |
| FL04 | [poiseuille_flow](../../cases/poiseuille_flow/README.md) | Steady parabolic profile or start-up transient, flow rate, and shear |
| FL05 | [taylor_green](../../cases/taylor_green/README.md) | Velocity, pressure, vorticity, and energy |
| FL06 | [lid_driven_cavity](../../cases/lid_driven_cavity/README.md) | Ghia centerlines and steady-state residual |
| FL07 | [cylinder_wake](../../cases/cylinder_wake/README.md) | Qualitative wake and grid-based stress estimate |
| FL08 | [double_shear_layer](../../cases/double_shear_layer/README.md) | Transverse perturbation and vorticity evolution |
| FL09 | [vortex_merging](../../cases/vortex_merging/README.md) | Zero-mean vorticity and vortex-pair interaction |
| FL10 | [smoke_transport](../../cases/smoke_transport/README.md) | Dye mass, deformation, centroid, covariance, and particles in uniform/vortex flow |
| FL11 | [rayleigh_benard](../../cases/rayleigh_benard/README.md) | Conductive state and three Nusselt-number estimates |
| FL12 | [decaying_turbulence](../../cases/decaying_turbulence/README.md) | Dealiased energy spectrum and high-wavenumber fraction |
