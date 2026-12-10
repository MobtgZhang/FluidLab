# MAC Grid, Discrete Operators, and Pressure Projection

## 1. Staggered storage

FluidLab uses a Marker-and-Cell layout. Pressure and cell-centred scalar values
occupy `Ny` by `Nx` cells. The x velocity is stored on vertical faces and the y
velocity on horizontal faces:

\[
 U_{j,i}=u(x_i,y_{j+1/2}),\qquad
 V_{j,i}=v(x_{i+1/2},y_j),\qquad
 P_{j,i}=p(x_{i+1/2},y_{j+1/2}).
\]

| Quantity | Location | Shape |
|---|---|---|
| `P`, `scalar` | cell centres | `Ny × Nx` |
| `U` | x-faces | `Ny × (Nx+1)` |
| `V` | y-faces | `(Ny+1) × Nx` |

On a periodic axis the last face duplicates the first. The arrays retain this
face for simple indexing and `periodic` enforces equality after updates.

## 2. Finite-volume divergence

Integrating incompressibility over cell \(C_{i,j}\) gives the outward flux
divided by cell volume:

\[
 (D\boldsymbol u)_{i,j}
 =\frac{U_{j,i+1}-U_{j,i}}{\Delta x}
  +\frac{V_{j+1,i}-V_{j,i}}{\Delta y}.
\]

This is the `diff`-based `divergence_operator`. Summing over cells telescopes
shared faces. Periodic faces cancel pairwise; impermeable walls contribute zero.

## 3. Pressure gradient

At an interior x face and y face,

\[
 (G_xp)_{j,i}=\frac{p_{j,i}-p_{j,i-1}}{\Delta x},\qquad
 (G_yp)_{j,i}=\frac{p_{j,i}-p_{j-1,i}}{\Delta y}.
\]

Periodic seams wrap from the last pressure cell to the first. The open x
outlet uses the half-cell difference

\[
 (G_xp)_{j,N_x+1}=-\frac{2p_{j,N_x}}{\Delta x},
\]

which corresponds to zero pressure at a point half a cell beyond the last
centre. Wall normal gradients use the natural Neumann value associated with the
prescribed normal velocity.

## 4. Discrete Laplacian and sign convention

The composition `D*G` has the usual negative-semidefinite Laplacian sign:

\[
 (DGp)_{i,j}=\frac{p_{i+1,j}-2p_{i,j}+p_{i-1,j}}{\Delta x^2}
 +\frac{p_{i,j+1}-2p_{i,j}+p_{i,j-1}}{\Delta y^2}.
\]

FluidLab assembles

\[
 A=-DG,
\]

so the matrix has positive diagonal and non-positive neighbour entries. For
the interior five-point stencil,

\[
 (Ap)_{i,j}=\left(\frac2{\Delta x^2}+\frac2{\Delta y^2}\right)p_{i,j}
 -\frac{p_{i+1,j}+p_{i-1,j}}{\Delta x^2}
 -\frac{p_{i,j+1}+p_{i,j-1}}{\Delta y^2}.
\]

With half weights on duplicated periodic faces, the discrete operators obey the
weighted adjoint relation

\[
 \langle q,Gp\rangle_F=-\langle Dq,p\rangle_C
\]

up to boundary flux terms. Therefore `A` is symmetric positive semidefinite
before pressure gauge fixing.

## 5. Projection derivation

Let \(R(u)\) contain non-pressure momentum terms. The predicted velocity is

\[
 u^*=u^n+\Delta tR(u^n),
\]

and the corrected velocity is

\[
 u^{n+1}=u^*-\Delta tGp.
\]

Imposing \(Du^{n+1}=0\) yields

\[
 Du^*-\Delta tDGp=0,
 \qquad
 Ap=-\frac1{\Delta t}Du^*.
\]

If the linear solve has residual \(r=Ap-b\), then the actual post-projection
divergence obeys the exact discrete identity

\[
 Du^{n+1}=\Delta t r.
\]

This connects the pressure residual directly to the divergence diagnostic.

## 6. Chorin and incremental formulations

In the Chorin form, the predictor omits the old pressure and the Poisson
solution supplies the correction. In the incremental form,

\[
 u^*=u^n+\Delta t[R(u^n)-Gp^n],
\]

the solve returns \(\delta p\), and the stored pressure is updated by
\(p^{n+1}=p^n+\delta p\). Both enforce the same velocity constraint, but their
pressure boundary and temporal errors differ. FluidLab projects every Euler
substage, so RK2 and SSPRK3 blend already projected states.

## 7. Compatibility, gauge, and solid masks

For a closed or periodic singular operator, solvability requires

\[
 \sum_{i,j}b_{i,j}=0.
\]

FluidLab checks net flux, removes only round-off-level RHS mean, and subtracts
the pressure mean after solving. Direct and iterative methods remove one free
pressure degree of freedom; FFT sets the zero Fourier coefficient to zero.

An obstacle is represented by a cell mask. A face is active only when both
adjacent cells are fluid. Inactive velocities are zeroed and fluid--solid
pressure connections are omitted. This is a stair-step no-penetration/no-slip
model, not a body-fitted cut-cell method; force coefficients require mesh
refinement.
