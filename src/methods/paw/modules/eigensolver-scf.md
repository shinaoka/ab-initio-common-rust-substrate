# Eigensolver and SCF

## Block Davidson [Public]

Lowest \\( N\_b \\) solutions of \\( H\Psi=S\Psi\varepsilon \\). The structure follows SIRIUS (`hamiltonian/davidson.hpp`), which may be ported.

1. Start with \\( \Phi=\Psi \\) from the last SCF step (first step: atomic orbitals of the datasets, if any, plus random vectors). Compute \\( H\Phi \\), \\( S\Phi \\).
   When states are carried over to a changed H, exact eigenvectors of the old symmetry can have zero residuals although a lower state exists. Therefore add bands above the wanted ones and a few random
   vectors, and iterate them as well: convergence is accepted only when the added bands have converged too, to a looser tolerance. Putting them only into the first projection is not enough: for
   H = diag(0, 1, 100), carried state \\( e\_2 \\) and added vector \\( (e\_1+e\_3)/\sqrt2 \\), the lowest Ritz vector is \\( e\_2 \\) with zero residual. This is a test case; the answer is 0.
   No iterative method can guarantee that no state is missed; the check at the end of the SCF is a run with new random vectors, on request.
2. S-orthonormalize Φ (Cholesky of \\( \Phi^\dagger S\Phi \\)); solve the subspace problem \\( (\Phi^\dagger H\Phi)Z=Z\varepsilon \\).
3. Residuals \\( R=H\Phi Z-S\Phi Z\varepsilon \\), only for bands that are not converged.
4. Precondition, normalize:

$$
R\_{\mathbf G}\leftarrow R\_{\mathbf G}\Big/\tfrac12\Big(1+p+\sqrt{1+(p-1)^2}\Big),\qquad p=h\_{\mathbf G}-\varepsilon\\,o\_{\mathbf G}
$$

   where \\( h\_{\mathbf G},o\_{\mathbf G} \\) are the diagonals of H and S.

5. Project out Φ from R, orthonormalize, append; extend the subspace matrices only by the new rows and columns.
6. If the subspace is full, restart with the current Ψ; lock converged bands.

| Parameter | SIRIUS default |
|---|---|
| Maximum subspace | 2 \\( N\_b \\) |
| Steps | 20 |
| Convergence | change of the eigenvalue, \\( 10^{-2} \\) Ha at the start, tightened during the SCF |
| Early restart | when more than 5 bands can be locked and unconverged/lockable < 0.5 |

- Orthonormalization falls back to an eigenvalue-based one when Cholesky fails, and reports how many vectors were dropped.
- After a loss of rank the block is filled up with new independent vectors, orthogonalized with S, and H and S are applied to them. Otherwise start vectors that span an
  invariant subspace of too small dimension give zero residuals and the missing bands are never found. More bands than plane waves is an error.
- H Φ and S Φ are rotated together with Φ, never recomputed. This is why H and S are applied only to the new vectors.
- The solver returns the residual norm per band and never reports an unconverged band as converged.
- Later: a solver without a growing subspace (Chebyshev filter or RMM-DIIS) for large cells.

## Occupations

Fixed, Gaussian, Fermi–Dirac, Methfessel–Paxton and Marzari–Vanderbilt smearing. The chemical potential is found by bisection over a bracket; the
nonmonotonic schemes need a check for the right root. The energy contains \\( -TS \\), and forces are derivatives of this free energy.
At fixed eigenvalues and width, \\( \partial F/\partial N=\mu \\) with \\( F=\sum f\varepsilon-TS \\) for smeared occupations. For fixed occupations of an insulator μ is any value in the gap.

With smearing the number of bands must cover the tail of the occupations. If the electron number equals or exceeds the capacity of the bands there is no root: an error. If the highest band is still
occupied beyond a small threshold, bands are added or a warning is given.

## Total energy in the loop

For the augmented form, from the band sum:

$$
E=\sum\_nf\_n\varepsilon\_n-\int(V\_H+V\_{xc})\\,n-\sum\_{a,ij}\rho^a\_{ij}\frac{\partial\Delta E\_a}{\partial\rho^a\_{ij}}
{}+E\_H+E\_{xc}+\sum\_a\Delta E\_a+E\_{Ewald}-TS
$$

The potentials and the derivative of \\( \Delta E\_a \\) are those used in H, i.e. of the input density. The densities must be used consistently:

| Estimator | n and \\( \rho\_{ij} \\) in the subtraction | n and \\( \rho\_{ij} \\) in the energies | Error |
|---|---|---|---|
| Direct functional of the output states | output | output | second order |
| Harris type | input | input | second order |
| Mixed choice | output | input (or reverse) | **first order: wrong** |

Report the direct functional; the difference of the two consistent estimators is a diagnostic of the remaining error, not a stopping criterion (see Mixing).
The direct functional is an upper bound of the **minimum** (not of any other stationary state) only for occupations that are variational and admissible (fixed, Fermi–Dirac); with Methfessel–Paxton smearing its sign means nothing. With spin, the sums run over \\( \sigma \\) with \\( V^\sigma \\) and \\( \rho^\sigma \\).
Test both away from self-consistency; at convergence even the wrong combination agrees.

## Mixing

The mixed vector is \\( (n\_{\mathbf G},\ m\_{\mathbf G},\ \rho^a\_{ij}) \\). SIRIUS also mixes the on-site densities on the radial mesh. They are linear functions of
\\( \rho^a\_{ij} \\), so this carries no extra information and is left out.

- Anderson/Pulay mixing with a history of 8, solved by a stable least-squares method. SIRIUS default: Anderson, β = 0.7.
- Metric: Hartree-like \\( 4\pi/G^2 \\) for the charge, constant for the magnetization, and a weight for \\( \rho\_{ij} \\). [Open]: value of that weight.
- Kerker preconditioning for metals, off for insulators.
- Convergence is judged by the residual \\( \delta=\text{out}-\text{in} \\) in a **positive** norm: \\( 4\pi/G^2 \\) without \\( \mathbf G=0 \\) for the charge, a constant weight for the magnetization **including** its
  \\( \mathbf G=0 \\) component, and a positive weight for each spin of \\( \rho^a\_{ij} \\). In Hartree units this is comparable to QE's `conv_thr`. The difference of two energy estimators can vanish
  while the magnetization still changes, because its charge and spin parts have opposite signs.

## Loop

```text
n, ρ_ij  →  V_eff, D_ij  →  Davidson for all k  →  μ, f  →  n', ρ'_ij  →  symmetrize  →  energies  →  mix  ─┐
   ▲                                                                                                       │
   └───────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

The state of the iteration is the mixed vector, the wavefunctions and the history of the mixer. A restart from a saved state must reproduce the
uninterrupted run. After a structure step the density is extrapolated by the change of the superposed atomic densities.

Non-self-consistent runs (bands, dense meshes for Wannier functions) use the same solver at fixed \\( V\_{eff} \\) and D.

## Tests

- Davidson against dense diagonalization: random Hermitian pencils, clustered and degenerate eigenvalues, exact eigenvectors duplicated in the start block.
- Energy from the band sum equals the direct sum at convergence.
- An iteration with a small difference of the energy estimators and a large residual of the magnetization is not accepted as converged.
- The converged energy does not depend on mixing, start vectors or a single-precision start, for a system with one solution. Magnetic systems have several; compare only runs with the same
  moments.
- Si, Al, Fe (magnetic), MgO: energies against QE.
