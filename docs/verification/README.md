# Verification Record

The local environment is Ubuntu 26.04.1 LTS with GNU Octave 11.1.0. `make doctor` writes runtime information to `results/doctor.txt`. `make verify` generates `results/verification/summary.md`, convergence CSV files, and reproducible MAT data. `make benchmark` writes outputs under `results/benchmarks/`.

| Check | Local measurement |
|---|---|
| V01, V02 | Random non-square grids verify `A=-DG`, the discrete adjoint, and the projection identity. All seven Poisson methods meet the manufactured-solution residual target on small problems. Some smooth iterative methods reach their iteration limit in larger benchmarks; each outcome is marked in the CSV. |
| V03 | Maximum RMS divergence for the 128² Taylor–Green case: `3.70e-15`. |
| V04, V05 | Observed orders: `0.9718` for smooth advection with upwind, `1.9998` for heat diffusion, and `1.9527` for MUSCL in a smooth monotone interior region. Periodic-sine MUSCL gives `1.7544`, below the `1.8` target. The flux limiter changes the stencil near extrema. |
| V06 | Against the semi-discrete heat equation, observed orders for Euler, RK2, and SSPRK3 are `1.0032`, `2.0040`, and `3.0042`. |
| V07, V11 | Periodic conservation tests and checkpoint recovery pass. Dye, particles, and state after restart agree with uninterrupted execution. |
| V08 | For Taylor–Green at 128² with MUSCL + RK2, `ν=0.1`, and `t=1`, the relative error in the energy-decay ratio is `6.10e-5`. |
| V09, Re 100 | At 48² and `t=35`, RMS errors in `u/v` at the original Ghia coordinates are `0.0018752 / 0.0039999`; the maximum steady momentum residual is `9.28e-10`. Both centerlines meet the `0.02` target. |
| V09, Re 400 | At 64² and `t=50`, RMS errors in `u/v` are `0.0030463 / 0.03428`, and the steady momentum residual is `1.09e-6`. A sensitivity run omitting the original table point at `x=0.9063` gives a `v` RMS error of `0.0022007`; the full-table `v` result remains above target. |
| V09, Re 1000 | At 64² and `t=80`, RMS errors in `u/v` are `0.0094064 / 0.0062445`, and the steady momentum residual is `5.42e-6`. The single-grid result still requires a resolution study. |
| V10 | Quantitative DFG 2D-2 acceptance remains pending. The current cylinder report provides force-coefficient estimates and transient spectra for the stair-step geometry. |
| V12 | `make gallery` generates figures and frames from Octave results; `results/gallery/` stores the configuration and data needed to reproduce them. |

Re 400 and Re 1000 can be reproduced with `benchmark_cavity(64,400,50)` and `benchmark_cavity(64,1000,80)`, respectively. The GUI's single-step, export, and resume actions were tested with the Qt toolkit under Xvfb; static gallery figures were exported with gnuplot. DNS resolution for the local Docker mirror failed, and direct connections to Docker Hub timed out. The GitHub Actions container workflow is configured in the project workflow directory.
