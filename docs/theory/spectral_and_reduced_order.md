# Spectral, Modal, and Particle Methods

## 1. Fourier grid and derivatives

The spectral backend requires a fully periodic, unmasked Cartesian grid. A
sampled periodic field is represented as

\[
 q(x,y)=\sum_{m_x,m_y}\widehat q_{m_x,m_y}
        e^{\mathrm i(k_xx+k_yy)},\qquad
 k_x=2\pi m_x/L_x,\quad k_y=2\pi m_y/L_y.
\]

For the represented trigonometric polynomial, derivatives are exact:

\[
 \widehat{q_x}=\mathrm i k_x\widehat q,\quad
 \widehat{q_y}=\mathrm i k_y\widehat q,\quad
 \widehat{\nabla^2q}=-|k|^2\widehat q.
\]

## 2. Vorticity--stream-function formulation

The evolved state is Fourier vorticity \(\widehat\omega\). The stream
function and velocity are recovered by

\[
 \widehat\psi=\widehat\omega/|k|^2,\quad \widehat\psi_{0,0}=0,
\]

\[
 \widehat u=\mathrm i k_y\widehat\psi+\widehat U_0,\qquad
 \widehat v=-\mathrm i k_x\widehat\psi+\widehat V_0.
\]

The mean translation \((U_0,V_0)\) is stored separately. The vorticity RHS is

\[
 \frac{d\widehat\omega}{dt}
 =-\mathcal F(u\omega_x+v\omega_y)-\nu|k|^2\widehat\omega.
\]

The zero vorticity mode is suppressed; it does not represent the separately
stored uniform translation. Display velocities are constructed on the staggered
layout from a vertex stream function. Pressure is zero because it is not needed
to evolve the curl equation.

## 3. Aliasing and de-aliasing

The nonlinear product is evaluated in physical space and transformed back.
Multiplication is convolution in Fourier space, so unresolved high modes can
fold into low modes (aliasing). FluidLab applies the component-wise strict
two-thirds mask

\[
 |m_x|<N_x/3,\qquad |m_y|<N_y/3,
\]

both during and after nonlinear operations. This removes unresolved modes; it
is a numerical filter rather than physical viscosity and affects the
high-wavenumber spectrum.

## 4. Time integration and limitations

Spectral vorticity is advanced with RK2 or SSPRK3. The Fourier derivative
reduces spatial truncation error for smooth periodic solutions, but explicit
viscosity still imposes a diffusive time-step limit. The backend is not a
drop-in replacement for the MAC solver: it assumes periodicity, has no masked
obstacles, and does not evolve pressure.

## 5. Passive particle paths

A tracer position obeys

\[
 \frac{dX}{dt}=u(X,t).
\]

FluidLab bilinearly interpolates the staggered velocity and supports Euler,
midpoint RK2, and classical RK4. In normal simulation advancement, particles
use midpoint RK2 and the velocity averaged between the beginning and end of a
step. Periodic coordinates wrap; non-periodic coordinates are clipped. A
particle that enters a masked solid cell is returned to its preceding position.
Particles are diagnostic only and do not feed back into the Eulerian flow.

## 6. Proper Orthogonal Decomposition (POD)

Let \(X\in\mathbb R^{n\times m}\) contain spatial degrees of freedom by
snapshots. A positive diagonal quadrature matrix \(W\) defines
\(\langle a,b\rangle_W=a^TWb\). After optional centring,

\[
 X_c=X-\bar X\mathbf 1^T,\qquad W^{1/2}X_c=U\Sigma V^T.
\]

The physical modes are \(\Phi=W^{-1/2}U_r\), satisfying
\(\Phi^TW\Phi=I\); coefficients are \(A_r=\Sigma_rV_r^T\), and

\[
 X_r=\bar X\mathbf 1^T+\Phi A_r.
\]

The captured snapshot energy is
\(\sum_{k=1}^r\sigma_k^2/\sum_k\sigma_k^2\). For periodic MAC velocity
snapshots, duplicated periodic faces must be removed before concatenation to
avoid double weighting a physical face.

## 7. Dynamic Mode Decomposition (DMD)

For equally spaced snapshots define

\[
 X_1=[x_1,\ldots,x_{m-1}],\qquad X_2=[x_2,\ldots,x_m].
\]

DMD fits \(X_2\approx AX_1\). With the rank-`r` SVD
\(X_1=U_r\Sigma_rV_r^T\),

\[
 \widetilde A=U_r^TX_2V_r\Sigma_r^{-1}.
\]

If \(\widetilde AW=W\Lambda\), the modes are
\[
 \Phi=X_2V_r\Sigma_r^{-1}W.
\]
Each eigenvalue gives growth and frequency
\[
 \mu_j=\log(\lambda_j)/\Delta t,\qquad
 f_j=\operatorname{Im}(\mu_j)/(2\pi).
\]
At sample index `n`, reconstruction is
\(x_n=\Phi(b\odot\lambda^n)\), where `b` fits the first snapshot. DMD is a
data model rather than a replacement for the nonlinear solver; report rank and
test withheld snapshots.
