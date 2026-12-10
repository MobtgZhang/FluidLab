# Transport, Diffusion, and Time Integration

## 1. Conservative finite-volume form

For \(q_t+\nabla\cdot(\boldsymbol a q)=S\), integration over a cell gives

\[
 \frac{dq_{i,j}}{dt}=-\frac{F^x_{i+1/2,j}-F^x_{i-1/2,j}}{\Delta x}
 -\frac{F^y_{i,j+1/2}-F^y_{i,j-1/2}}{\Delta y}+S_{i,j}.
\]

FluidLab uses this flux difference for momentum and conservative scalar
transport. Momentum fluxes transport a velocity component using face speeds
averaged from the staggered MAC field. The conservative form makes shared
interior fluxes cancel in a domain sum.

## 2. Upwind flux

At a face with normal speed \(a_f\), let \(q_L,q_R\) be the left and right
states. The first-order upwind flux is

\[
 F_f=a_f^+q_L+a_f^-q_R,\qquad
 a^+=\max(a,0),\quad a^-=\min(a,0).
\]

It selects the upstream state and is robust for linear advection under its CFL
restriction. Its leading numerical diffusion is proportional to
\(|a|\Delta x\), so it is a baseline rather than a high-order method.

## 3. MUSCL with monotonized-central limiter

For cell values \(q_i\), define \(\delta_i^-=q_i-q_{i-1}\) and
\(\delta_i^+=q_{i+1}-q_i\). The MC slope used by `advect_muscl` is

\[
 \sigma_i=\begin{cases}
 \operatorname{sgn}(\delta_i^-)
 \min\left(\left|\frac{\delta_i^-+\delta_i^+}{2}\right|,
 2|\delta_i^-|,2|\delta_i^+|\right),&\delta_i^-\delta_i^+>0,\\
 0,&\text{otherwise}.
 \end{cases}
\]

The reconstructed states are \(q_i^L=q_i+\sigma_i/2\) and
\(q_i^R=q_i-\sigma_i/2\), and the upwind state forms the flux. In smooth
monotone regions the method is second order. At local extrema, the limiter
reduces the slope to avoid creating new extrema; this can reduce observed
convergence order near smooth extrema too.

## 4. WENO5-JS

For positive flux, the three quadratic face candidates are

\[
 q_0=(2q_{i-2}-7q_{i-1}+11q_i)/6,\quad
 q_1=(-q_{i-1}+5q_i+2q_{i+1})/6,\quad
 q_2=(2q_i+5q_{i+1}-q_{i+2})/6.
\]

Their Jiang--Shu smoothness indicators are

\[
\begin{aligned}
 \beta_0&=\tfrac{13}{12}(q_{i-2}-2q_{i-1}+q_i)^2
          +\tfrac14(q_{i-2}-4q_{i-1}+3q_i)^2,\\
 \beta_1&=\tfrac{13}{12}(q_{i-1}-2q_i+q_{i+1})^2
          +\tfrac14(q_{i-1}-q_{i+1})^2,\\
 \beta_2&=\tfrac{13}{12}(q_i-2q_{i+1}+q_{i+2})^2
          +\tfrac14(3q_i-4q_{i+1}+q_{i+2})^2.
\end{aligned}
\]

With \(d=(0.1,0.6,0.3)\), the nonlinear weights are

\[
 \alpha_r=\frac{d_r}{(10^{-6}+\beta_r)^2},\quad
 w_r=\frac{\alpha_r}{\sum_s\alpha_s},\quad
 q^-_{i+1/2}=\sum_rw_rq_r.
\]

Negative flux reverses the stencil. The implementation requires at least five
cells and periodicity along the reconstructed axis. It has no positivity or
monotonicity clipping, so extrema and undershoots should be reported.

## 5. Semi-Lagrangian and BFECC scalar transport

The characteristic satisfies \(dX/dt=u(X,t)\). To update a cell-centred
scalar, the semi-Lagrangian path estimates the midpoint and departure location:

\[
 x_{mid}=x_i-\tfrac12\Delta t\,u(x_i),\qquad
 X_i=x_i-\Delta t\,u(x_{mid}),\qquad
 q_i^{n+1}\approx q^n(X_i).
\]

Velocity and scalar values are bilinearly interpolated. This method avoids a
usual explicit advective CFL restriction but interpolation is dissipative and
the update is not a conservative flux difference.

BFECC estimates the error by reversing a forward transport:

\[
 q^F=A_{\Delta t}q^n,\quad q^B=A_{-\Delta t}q^F,\quad
 q^{corr}=q^n+\tfrac12(q^n-q^B),\quad q^{n+1}=A_{\Delta t}q^{corr}.
\]

This can reduce smooth-field diffusion but may amplify oscillations. FluidLab
does not clip the result.

## 6. Diffusion and boundary ghosts

The regular-grid five-point Laplacian is

\[
 (\nabla_h^2q)_{i,j}=
 \frac{q_{i+1,j}-2q_{i,j}+q_{i-1,j}}{\Delta x^2}
 +\frac{q_{i,j+1}-2q_{i,j}+q_{i,j-1}}{\Delta y^2}.
\]

For a Dirichlet wall value \(q_w\), the reflected ghost is
\(q_g=2q_w-q_i\), placing the face value at \(q_w\). Periodic neighbours
wrap. The periodic 1D Crank--Nicolson heat method uses the discrete eigenvalue

\[
 \lambda_k=\frac4{\Delta x^2}\sin^2(\pi k/N),\qquad
 \widehat q_k^{n+1}=\frac{1-\Delta t\kappa\lambda_k/2}
                         {1+\Delta t\kappa\lambda_k/2}\widehat q_k^n.
\]

## 7. Explicit integrators and stability

For a semi-discrete right-hand side \(L(q)\), the implementation provides
Forward Euler

\[
 q^{n+1}=q^n+\Delta tL(q^n),
\]

Heun RK2

\[
 q^{(1)}=q^n+\Delta tL(q^n),\qquad
 q^{n+1}=\tfrac12q^n+\tfrac12[q^{(1)}+\Delta tL(q^{(1)})],
\]

and SSPRK3

\[
\begin{aligned}
 q^{(1)}&=q^n+\Delta tL(q^n),\\
 q^{(2)}&=\tfrac34q^n+\tfrac14[q^{(1)}+\Delta tL(q^{(1)})],\\
 q^{n+1}&=\tfrac13q^n+\tfrac23[q^{(2)}+\tfrac12\Delta tL(q^{(2)})].
\end{aligned}
\]

Every MAC Euler substage applies boundary conditions and a pressure projection;
the convex RK blends therefore combine projected velocities. Pressure stored
after a stage is not automatically a high-order pressure approximation.

The adaptive controller estimates

\[
 r=\frac{\|U\|_\infty}{\Delta x}+\frac{\|V\|_\infty}{\Delta y}
 +2\max(\nu,\kappa)(\Delta x^{-2}+\Delta y^{-2}),\qquad
 \Delta t=\min(C_{FL}/r,\Delta t_{max},t_{target}-t).
\]

This combines advective and diffusive estimates. The precise stability limit
depends on stencil, dimensionality, boundary treatment, and integrator;
repeat high-resolution runs with smaller steps.
