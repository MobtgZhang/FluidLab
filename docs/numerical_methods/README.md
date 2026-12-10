# Numerical Methods and Applicability

This is the implementation-oriented summary. Mathematical derivations are in
the [theory guide](../theory/README.md).

| Method | Implementation | Applicability and caveats |
|---|---|---|
| MAC projection | Staggered face velocities, cell pressure, `A = -D G` | Closed/periodic pressure needs compatibility and a gauge. Open x uses a zero-pressure outlet half-cell. |
| Momentum advection | Conservative fluxes with upwind, MC MUSCL, or WENO5-JS | Upwind is first order; MUSCL limits near extrema; WENO requires periodic axes and at least five cells. |
| Scalar transport | Conservative flux, midpoint semi-Lagrangian, or BFECC | Flux methods telescope conservatively. Interpolation methods diffuse and may drift in mass; BFECC may overshoot. |
| Diffusion | Centred second differences and reflected/periodic ghosts | Explicit diffusion restricts `dt`; periodic 1D heat also provides a Crank--Nicolson update. |
| Time integration | Forward Euler, Heun RK2, SSPRK3 | Every MAC stage is projected. Explicit viscosity remains time-step limited. |
| Pressure solve | Direct, Jacobi, Gauss--Seidel, SOR, PCG, multigrid, FFT | FFT requires unmasked doubly periodic grid. Inspect the recomputed true residual. |
| Boundary and geometry | Periodic, no-slip, prescribed inflow, extrapolated outflow, cell mask | Open outflow and stair-step obstacles are modelling approximations; forces need grid studies. |
| Spectral backend | Fourier vorticity, stream-function recovery, two-thirds mask | Fully periodic and unmasked only; pressure is not evolved and viscosity is explicit. |

## Stability and resolution checklist

1. Choose `dt` from both advection and diffusion estimates, then repeat with a
   smaller step for sensitivity.
2. Make pressure error small relative to truncation error and inspect divergence.
3. Refine before interpreting wakes, wall layers, force coefficients, or
   high-wave-number spectra.
4. Report range violations for WENO, BFECC, and limiter-based transport.
5. Use analytic cases to isolate spatial, temporal, and pressure-solver errors.

## Cost model

Local stencils cost work proportional to active cells per stage. A periodic FFT
solve costs approximately \(O(N\log N)\), where \(N=N_xN_y\). Iterative
solvers require roughly one sparse matrix-vector product per iteration, so
cost depends on conditioning, preconditioning, and tolerance. Direct
factorisation is reliable for repeated small systems but can become
memory-bound as the grid grows.
