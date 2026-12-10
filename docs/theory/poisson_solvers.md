# Pressure Poisson Problem and Linear Solvers

## 1. Why pressure is global

Pressure is determined by the requirement that velocity remain divergence-free,
not by an equation of state. In a projection method this becomes

\[
 Ap=-\frac{1}{\Delta t}Du^*,\qquad A=-DG.
\]

Although the momentum stencil is local, this elliptic equation couples the
entire domain.

## 2. Matrix structure and null space

For a uniform interior cell, the positive five-point matrix has

\[
 A_{i,j;i,j}=2/\Delta x^2+2/\Delta y^2,
\quad A_{i,j;i\pm1,j}=-1/\Delta x^2,
\quad A_{i,j;i,j\pm1}=-1/\Delta y^2.
\]

Periodic neighbours wrap. Wall faces supply homogeneous Neumann flux; the open
x outlet contributes the zero-pressure half-cell term. Only fluid cells are
included in a masked geometry. For closed/periodic boundaries,
\(A\boldsymbol 1=0\); after fixing a gauge, the reduced connected system is
symmetric positive definite.

## 3. Direct factorisation

The direct solver factors the reduced SPD matrix as \(A_r=LL^T\), then solves
two triangular systems. The factor may be cached for repeated time steps. This
is reliable for small and medium grids, but sparse fill-in increases memory
requirements as the grid grows.

## 4. Stationary iterations

Write \(A=D+L+U\). Jacobi uses

\[
 p^{k+1}=D^{-1}[b-(L+U)p^k].
\]

Gauss--Seidel uses new lower-triangular values:

\[
 p^{k+1}=-(D+L)^{-1}Up^k+(D+L)^{-1}b.
\]

SOR relaxes the Gauss--Seidel update:

\[
 p^{k+1}=(1-\omega)p^k+\omega p_{GS},\qquad 0<\omega<2.
\]

These methods are transparent and inexpensive per iteration, but smooth
short-wave error more rapidly than long-wave error; iteration counts commonly
grow with resolution.

## 5. Preconditioned conjugate gradients

For SPD `A`, conjugate gradients minimize
\(J(p)=\tfrac12p^TAp-b^Tp\). With a preconditioner \(M\approx A\), the
residual \(r_k=b-Ap_k\) is preconditioned to \(z_k=M^{-1}r_k\), and search
directions are conjugate in the `A` inner product. FluidLab uses diagonal
preconditioning, which is cheap but does not remove all grid-dependent
conditioning.

The reported residual is recomputed from the original matrix and accepted only
if

\[
 \|Ap-b\|_2\le\max(\texttt{atol},\texttt{rtol}\|b\|_2).
\]

## 6. Periodic FFT solve

For a fully fluid doubly periodic grid, Fourier modes diagonalise the discrete
operator. Its positive symbol is

\[
 \lambda_{k_x,k_y}=\frac4{\Delta x^2}\sin^2(\pi k_x/N_x)
 +\frac4{\Delta y^2}\sin^2(\pi k_y/N_y).
\]

Thus \(\widehat p=\widehat b/\lambda\) for nonzero modes and
\(\widehat p_{0,0}=0\). The RHS mean must be zero. The algorithm costs
\(O(N\log N)\) for \(N=N_xN_y\), and is restricted to unmasked doubly
periodic grids.

## 7. Geometric multigrid

A multigrid V-cycle performs a few weighted-Jacobi pre-sweeps, restricts the
residual, solves a coarse correction, prolongs it, and post-smooths. FluidLab
uses bilinear prolongation, transposed/scaled restriction, and Galerkin coarse
operators:

\[
 A_c=R A_fP.
\]

Odd or already small dimensions are retained; the coarsest system is solved
directly after fixing the constant mode. Multigrid attacks low-frequency error
on coarse grids and can achieve nearly grid-independent iteration counts on
well-behaved regular grids.

## 8. Practical choice

| Situation | Choice | Reason |
|---|---|---|
| Small masked/open domain | `direct` | Robust factorisation and predictable residual |
| Large doubly periodic regular grid | `fft` | Exact diagonalisation of this discrete operator |
| Large regular closed/periodic grid | `multigrid` | Coarse correction removes long-wave error |
| General sparse SPD system | `pcg` | Low memory and residual-based stopping |
| Teaching/debugging | `jacobi`, `gauss_seidel`, `sor` | Expose iteration behaviour |

The solver changes computational cost, not the target equation. Comparisons
must keep the matrix, RHS, tolerance, and stopping rule fixed.
