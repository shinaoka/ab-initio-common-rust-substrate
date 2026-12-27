# Eigensolver and SCF

## Block Davidson [Public]

Lowest \\( N\_b \\) solutions of \\( H\Psi=S\Psi\varepsilon \\). The structure follows SIRIUS (`hamiltonian/davidson.hpp`), which may be ported.

1. Start with \\( \Phi=\Psi \\) from the last SCF step (first step: atomic orbitals plus random vectors). Compute \\( H\Phi \\), \\( S\Phi \\).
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
| Early restart | when unconverged/lockable < 0.5 |

- Orthonormalization falls back to an eigenvalue-based one when Cholesky fails, and reports how many vectors were dropped.
- H Φ and S Φ are rotated together with Φ, never recomputed. This is why H and S are applied only to the new vectors.
- The solver returns the residual norm per band and never reports an unconverged band as converged.
- Later: a solver without a growing subspace (Chebyshev filter or RMM-DIIS) for large cells, behind the same operator trait.

## Occupations

Fixed, Gaussian, Fermi–Dirac, Methfessel–Paxton and Marzari–Vanderbilt smearing. The chemical potential is found by bisection over a bracket; the
nonmonotonic schemes need a check for the right root. The energy contains \\( -TS \\), and forces are derivatives of this free energy.

## Total energy in the loop

For the augmented form, from the band sum:

$$
E=\sum\_nf\_n\varepsilon\_n-\int(V\_H+V\_{xc})\\,n-\sum\_{a,ij}\rho^a\_{ij}\frac{\partial\Delta E\_a}{\partial\rho^a\_{ij}}
{}+E\_H+E\_{xc}+\sum\_a\Delta E\_a+E\_{Ewald}-TS
$$

Here n and \\( \rho\_{ij} \\) are the output of the diagonalization and the subtracted potentials are those used in H; the energies are evaluated at the mixed input or at the output.
The two choices differ in second order of the density error. Print the direct sum of terms as well; at convergence both agree.

## Mixing

The mixed vector is \\( (n\_{\mathbf G},\ m\_{\mathbf G},\ \rho^a\_{ij}) \\). SIRIUS also mixes the on-site densities on the radial mesh. They are linear functions of
\\( \rho^a\_{ij} \\), so this carries no extra information and is left out.

- Anderson/Pulay mixing with a history of 8, solved by a stable least-squares method. SIRIUS default: Anderson, β = 0.7.
- Metric: Hartree-like \\( 4\pi/G^2 \\) for the charge, constant for the magnetization, and a weight for \\( \rho\_{ij} \\). [Open]: value of that weight.
- Kerker preconditioning for metals, off for insulators.
- Convergence is judged by the estimated energy error, comparable to QE's `conv_thr`.

## Loop

```text
n, ρ_ij  →  V_eff, D_ij  →  Davidson for all k  →  μ, f  →  n', ρ'_ij  →  symmetrize  →  energies  →  mix  ─┐
   ▲                                                                                                       │
   └───────────────────────────────────────────────────────────────────────────────────────────────────────┘
```

`scf::step(state) -> (state, report)` is a function without hidden state, so a caller can drive the loop, change the mixing or stop. The state can be
written and read back; a restart reproduces the uninterrupted run. After a structure step the density is extrapolated by the change of the superposed atomic densities.

Non-self-consistent runs (bands, dense meshes for Wannier functions) use the same solver at fixed \\( V\_{eff} \\) and D.

## Tests

- Davidson against dense diagonalization: random Hermitian pencils, clustered and degenerate eigenvalues, more bands than independent start vectors.
- Energy from the band sum equals the direct sum at convergence.
- The converged energy does not depend on mixing, start vectors, number of ranks or f32 start.
- Si, Al, Fe (magnetic), MgO: energies against QE.
