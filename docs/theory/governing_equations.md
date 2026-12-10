# Governing Equations and Scaling

## 1. Incompressible Navier--Stokes equations

FluidLab assumes a constant-density Newtonian fluid. After dividing by density
and absorbing a reference pressure into `p`, the two-dimensional equations are

\[
\begin{aligned}
 u_t+u u_x+v u_y&=-p_x+\nu(u_{xx}+u_{yy})+f_x+b_x,\\
 v_t+u v_x+v v_y&=-p_y+\nu(v_{xx}+v_{yy})+f_y+b_y,\\
 u_x+v_y&=0.
\end{aligned}
\]

Here `f` is the configured body force and `b` is an optional buoyancy force.
The vector form used for discretisation is

\[
 \boldsymbol u_t+\nabla\!\cdot(\boldsymbol u\otimes\boldsymbol u)
 =-\nabla p+\nu\nabla^2\boldsymbol u+\boldsymbol f+\boldsymbol b,
 \qquad \nabla\!\cdot\boldsymbol u=0.
\]

For constant-density incompressible flow,
\(\nabla\!\cdot(\boldsymbol u\otimes\boldsymbol u)
=(\boldsymbol u\cdot\nabla)\boldsymbol u\). FluidLab uses the conservative
form in the finite-volume update because shared-face fluxes cancel exactly.

## 2. Scalar transport

An optional scalar \(\phi\), such as dye or temperature, satisfies

\[
 \phi_t+\nabla\!\cdot(\boldsymbol u\phi)
 =\kappa\nabla^2\phi+s_\phi.
\]

The present implementation supplies advection and diffusion. A configured
temperature boundary is imposed through reflected ghost values. In the
Rayleigh--Bénard case, the scalar also drives vertical buoyancy. The scalar is
advanced explicitly and therefore shares the velocity's CFL and diffusion
constraints.

## 3. Nondimensional form

Choose characteristic length \(L\), velocity \(U\), and time \(L/U\). With
\(\boldsymbol x=L\boldsymbol x'\), \(t=(L/U)t'\),
\(\boldsymbol u=U\boldsymbol u'\), and \(p=U^2p'\), the equations become

\[
 \boldsymbol u_t+\nabla\!\cdot(\boldsymbol u\otimes\boldsymbol u)
 =-\nabla p+\frac{1}{Re}\nabla^2\boldsymbol u+\boldsymbol f',
 \qquad \nabla\!\cdot\boldsymbol u=0,
\]

where

\[
 Re=\frac{UL}{\nu},\qquad Pe=\frac{UL}{\kappa},\qquad
 Pr=\frac{\nu}{\kappa}.
\]

For thermal convection, the Rayleigh number is

\[
 Ra=\frac{g\beta\Delta T L^3}{\nu\kappa}.
\]

`validate_config` treats `Re`, `Pr`, and `Ra` as configuration descriptors and
derives the coefficients actually used by the discrete equations: `nu`,
`kappa`, and the buoyancy strength.

## 4. Two-dimensional vorticity form

Define scalar vorticity by

\[
 \omega=v_x-u_y.
\]

Taking the curl removes pressure:

\[
 \omega_t+u\omega_x+v\omega_y
 =\nu\nabla^2\omega+(\nabla\times\boldsymbol f)_z
  +(\nabla\times\boldsymbol b)_z.
\]

For periodic, force-free flow, this is the equation advanced by the spectral
backend. Recover velocity from a stream function:

\[
 u=\psi_y,\qquad v=-\psi_x,\qquad -\nabla^2\psi=\omega.
\]

The representation is analytically divergence-free because mixed derivatives
cancel.

## 5. Continuous energy and enstrophy balances

Dot the momentum equation with \(\boldsymbol u\), integrate over the domain,
and use incompressibility. For an impermeable domain with no moving-wall work
and no body force, the transport and pressure terms reduce to boundary fluxes
and the kinetic energy obeys

\[
 \frac{d}{dt}\left(\frac12\int_\Omega|\boldsymbol u|^2d\Omega\right)
 =-\nu\int_\Omega|\nabla\boldsymbol u|^2d\Omega.
\]

Moving walls, inflow/outflow, body force, and buoyancy contribute work and
boundary flux terms. Thus energy need not decay monotonically in a driven
cavity, channel, or convection case. For a periodic, unforced two-dimensional
flow, the vorticity equation gives the enstrophy balance

\[
 \frac{d}{dt}\left(\frac12\int_\Omega\omega^2d\Omega\right)
 =-\nu\int_\Omega|\nabla\omega|^2d\Omega.
\]

In the inviscid smooth periodic limit, both kinetic energy and enstrophy are
conserved by the continuous equations. A numerical scheme may add or remove
them through truncation, limiters, filtering, and time integration; this is why
both are useful diagnostics rather than automatic invariants of every backend.

For periodic scalar transport without sources,

\[
 \frac{d}{dt}\int_\Omega\phi\,d\Omega=0,
\]

and with diffusion,

\[
 \frac{d}{dt}\left(\frac12\int_\Omega\phi^2d\Omega\right)
 =-\kappa\int_\Omega|\nabla\phi|^2d\Omega.
\]

The scalar mean is conserved by periodic diffusion, while scalar variance
decays. These identities give independent checks for transport and diffusion.

## 6. Exact reference problems

The verification cases isolate different terms:

- Linear advection solves \(\phi_t+a\phi_x=0\), whose periodic solution is
  \(\phi(x,t)=\phi_0(x-at)\).
- Heat diffusion uses a sinusoidal mode,
  \(\phi(x,t)=\sin(kx)\exp(-\kappa k^2t)\).
- Burgers compares \(u_t+uu_x=\nu u_{xx}\) with a Cole--Hopf reference.
- Taylor--Green flow has exponentially decaying velocity amplitude and
  \(E(t)/E(0)=\exp(-4\nu k^2t)\) for the configured mode.

These cases separate spatial truncation, time integration, projection, and
long-time conservation errors rather than only producing visual output.
