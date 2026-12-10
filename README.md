# FluidLab

FluidLab is a two-dimensional computational fluid dynamics laboratory written in GNU Octave. The source includes a MAC staggered grid, pressure projection, scalar transport, a periodic vorticity-spectral method, diagnostics, scientific visualizations, and an optional desktop studio.

Run `make gallery` to generate the Taylor–Green vortex analytical comparison, energy plot, and grid-convergence figure at `gallery/scientific_figures/taylor_green.png`. The simulation uses a `64 × 64` periodic grid, `Re=10`, MUSCL, RK2, and a discrete FFT pressure solver. The convergence panel comes from separate `16² / 32² / 64²` runs. Configurations, diagnostics, and snapshots are written to `results/gallery/`.

## Quick Start

```sh
sudo apt install octave make git
make doctor test demo
make verify
```

No Octave Forge packages are required. The baseline environment is Ubuntu 26.04 and GNU Octave 11.1. By default, `make demo` runs the Taylor–Green case and writes to a unique `results/taylor_green/<run-id>/` directory. Each run saves its configuration, diagnostics, checkpoint, snapshots, and environment record.

```octave
startup;
disp(fluidlab_case());
cfg = fluidlab_case('taylor_green');
cfg.grid.Nx = 64;
cfg.grid.Ny = 64;
cfg.solver.advection = 'muscl';
cfg.solver.integrator = 'rk2';
result = run_fluidlab(cfg);
```

| Command | Output |
|---|---|
| `make test` | Grid, operator, solver, and transport-format tests; smoke tests for 12 cases; checkpoint and regression tests |
| `make verify` | Analytical errors, convergence orders, a staged acceptance table, and 128² Taylor–Green energy results |
| `make benchmark` | Seven Poisson algorithms, transport formats, cavity flow, qualitative cylinder flow, and grid convergence |
| `make gallery` | PNG scientific figures, animation frames, and corresponding numerical data |
| `make studio` | Qt studio supporting run, pause, resume, single-step, stop, reset, and export |

The gallery requires a working Qt display environment or `gnuplot-nox ghostscript`. FFmpeg can optionally encode animation frames. The studio requires Octave's Qt toolkit; use `xvfb-run -a octave --no-gui` for automated graphics tests.

## Implementation and Verification Status

| Status | Description |
|---|---|
| Verified | Discrete gradient/divergence/Poisson consistency, periodic pressure projection, analytical comparisons for FL01–03, Taylor–Green, periodic dye conservation, the conductive state, and checkpoint recovery |
| Implemented | Wall and inflow/outflow boundaries, seven pressure solvers, five transport methods, Euler incremental pressure correction, spectral backend, POD/DMD, particles, LIC, studio, and 12 cases |
| Experimental | Stair-step cylinder and drag/lift estimates, finite-duration thermal convection, double-shear-layer, and two-dimensional decay experiments |
| Planned | Quantitative DFG 2D-2 verification, refined immersed boundaries, and higher-order time integration with coupled pressure |

The measured RMS convergence order for periodic-sine MUSCL is 1.7544; the measured order for the semi-discrete flux in a smooth monotone region is 1.9527. See the [verification record](docs/verification/README.md) for applicability conditions and measured errors.

[Theory](docs/theory/README.md) · [Numerical Methods](docs/numerical_methods/README.md) · [Experiments](docs/experiments/README.md) · [API](docs/api/README.md) · [Gallery](gallery/scientific_figures/README.md) · [Contributing](CONTRIBUTING.md) · [Citation](CITATION.cff) · [MIT License](LICENSE)
