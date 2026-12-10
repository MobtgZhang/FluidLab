# Diagnostics, Conservation, and Verification

## 1. Kinetic energy

The continuous kinetic energy is

\[
 E(t)=\frac12\int_\Omega(u^2+v^2)\,d\Omega.
\]

Because MAC velocities lie on faces, FluidLab uses face quadrature:

\[
 E_h=\frac{\Delta x\Delta y}{2}
 \left(\sum_{f\in U}w_fU_f^2+\sum_{f\in V}w_fV_f^2\right).
\]

Periodic duplicate end faces receive half weight so they represent one
physical face. Upwind and limiter dissipation can remove energy even without
physical viscosity; a centred compatible convective operator would have a
different discrete energy balance.

## 2. Enstrophy and vorticity

Two-dimensional enstrophy is

\[
 Z(t)=\frac12\int_\Omega\omega^2\,d\Omega,\qquad
 \omega=v_x-u_y.
\]

FluidLab forms grid vorticity from face-velocity circulation; a spectral state
uses its native Fourier vorticity. Enstrophy is sensitive to small scales and
helps distinguish physical viscosity from numerical filtering.

## 3. Divergence, flux, and pressure residual

For \(d=D\boldsymbol u\), FluidLab reports

\[
 d_{RMS}=\left(\frac1{N_f}\sum_{c\in fluid}d_c^2\right)^{1/2},\quad
 d_{max}=\max_{c\in fluid}|d_c|,
\]

and integrated flux \(\Phi_h=\Delta x\Delta y\sum_cd_c\). Closed and
periodic domains should have near-zero net flux. If \(r_p=Ap-b\), then

\[
 D u^{n+1}=\Delta t r_p,
\]

so the true pressure residual predicts the post-projection divergence.
Acceptance requires

\[
 \|r_p\|_2\le\max(\texttt{atol},\texttt{rtol}\|b\|_2).
\]

The compatibility correction should be round-off sized for a compatible
closed-domain step. A large correction indicates a boundary/flux inconsistency,
not merely a solver detail.

## 4. Scalar conservation

For periodic finite-volume transport, scalar mass is

\[
 M_h=\Delta x\Delta y\sum_{i,j}\phi_{i,j}.
\]

Without sources, conservative flux differences telescope, preserving this sum
up to floating-point and time-integration error. Periodic diffusion also
preserves the mean because the discrete Laplacian sums to zero. Semi-Lagrangian
and BFECC methods lack this exact flux cancellation, so mass drift must be
measured. Reproducible particle studies must record seed, count, interpolation,
grid, and time step.

## 5. Observed convergence order

For errors \(e_h,e_{h/2}\) at refinement ratio two,

\[
 p_{obs}=\frac{\log(e_h/e_{h/2})}{\log 2}.
\]

A credible study uses the same final physical time and compatible initial and
boundary data; decreases `dt` when measuring spatial order; tightens pressure
tolerance until it is not dominant; compares norms on a common physical grid;
and accounts for limiter activation near extrema. An observed order belongs to
the whole experiment, not just the nominal stencil.

## 6. Reference comparisons

Taylor--Green provides analytic velocity, pressure, vorticity, and energy
decay. Lid-driven cavity compares centreline profiles and steady momentum
residual with Ghia reference data. Cylinder results are currently qualitative
and use a grid-dependent stair-step force estimate. Rayleigh--Bénard compares
multiple Nusselt estimates because wall-gradient estimates are more sensitive
than bulk averages.

## 7. Minimum report metadata

Every quantitative result should state grid and domain, boundary and obstacle
representation, `Re`, `nu`, `kappa`, forcing, initial state, advection and
integrator choices, pressure backend and tolerances, time-step policy, final
time, divergence and residual, conservation drift, and grid/time refinement
evidence. This turns a plausible plot into a reproducible numerical experiment.
