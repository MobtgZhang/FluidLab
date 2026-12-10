# Mathematical Theory of FluidLab

This section is the mathematical reference for FluidLab. It documents the
continuous equations, the staggered finite-volume MAC discretisation, pressure
projection, transport and diffusion schemes, the periodic pseudo-spectral
backend, diagnostics, and the assumptions behind verification cases. Formulas
are paired with the implementation convention, especially for pressure signs,
boundary half-cells, periodic face duplication, and masked solid cells.

## Reading map

| Chapter | Main question |
|---|---|
| [Governing equations](governing_equations.md) | Which equations are solved and how are parameters scaled? |
| [MAC grid and projection](mac_projection.md) | Where are variables stored and how is incompressibility enforced? |
| [Transport and time integration](transport_and_time_integration.md) | How are fluxes, diffusion, and explicit stages formed? |
| [Poisson solvers](poisson_solvers.md) | Why is pressure a global solve and what do its solvers compute? |
| [Spectral and reduced-order methods](spectral_and_reduced_order.md) | How do Fourier, POD, DMD, and particle methods work? |
| [Diagnostics and verification](diagnostics_and_verification.md) | How are conservation, accuracy, and convergence assessed? |

## Notation

The domain is \(\Omega=[0,L_x]\times[0,L_y]\), with `Nx` by `Ny` uniform
pressure cells and spacings \(\Delta x=L_x/N_x\),
\(\Delta y=L_y/N_y\). The velocity components are \(u,v\), kinematic
pressure is \(p\) (density is scaled to one), an optional advected scalar is
\(\phi\), momentum diffusivity is \(\nu\), and scalar diffusivity is
\(\kappa\). A superscript \(*\) means predicted velocity before pressure
correction; \(i,j\) identify cells unless a face is specified.

## Core algorithm

For each MAC time step, FluidLab forms conservative momentum fluxes, adds
viscous and body forces, advances a predicted velocity, reapplies velocity
boundary conditions, solves

\[
  Ap=b,\qquad A=-DG,\qquad b=-\frac{1}{\Delta t}Du^*,
\]

and corrects the face velocities by

\[
  u^{n+1}=u^*-\Delta t Gp.
\]

Since \(A=-DG\), this yields
\[
  Du^{n+1}=Du^*+\Delta t Ap=0
\]
up to the linear-solver residual. Optional scalar and particle states are then
advanced and diagnostics are recorded. The pressure is a Lagrange multiplier
for the discrete incompressibility constraint, not an equation-of-state
variable.

For closed or doubly periodic domains, pressure is defined only up to a
constant. The implementation checks RHS compatibility, removes only
round-off-level mean, and fixes the pressure mean to zero. The open outlet
pressure condition removes the null space.

## Interpretation limits

- Explicit advection and diffusion are time-step limited; the adaptive step is
  an estimate rather than a universal nonlinear stability guarantee.
- Upwind is robust but first order. MUSCL is high-resolution only where its
  limiter is inactive; WENO5 requires periodic axes and extrema checks.
- Semi-Lagrangian and BFECC scalar transport use interpolation and are not
  strictly conservative flux updates.
- Circular obstacles use a cell mask, so the stair-step boundary requires grid
  refinement before interpreting force coefficients.
- Pressure differences and gradients are physical; the absolute level in a
  singular closed-domain solve is a gauge choice.
- A convergence rate is meaningful only when spatial grid, time step, pressure
  tolerance, and boundary representation are refined consistently.

See [numerical methods](../numerical_methods/README.md) for a compact method
selection and applicability table.
