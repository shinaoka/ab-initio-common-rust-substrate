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

   where \\( h\_{\mathbf G},o\_{\mathbf G} \\) are the diagonals of H and S. (With real
   wavefunctions at Γ the cosine and the sine of one G have different diagonals, ±v for a potential 2v cos 2Gx. One common value, that of the full sphere, is used; it is only a preconditioner.)

5. Project out Φ from R, orthonormalize, append; extend the subspace matrices only by the new rows and columns.
6. If the subspace is full, restart with the current Ψ; lock converged bands.

| Parameter | SIRIUS default |
|---|---|
| Maximum subspace | 2 \\( N\_b \\), where \\( N\_b \\) counts **all** bands of the block including the added ones; at least one block of residuals must fit, up to the dimension of the problem |
| Steps | 20 |
| Convergence (first screening) | change of the eigenvalue, \\( 10^{-2} \\) Ha at the start, tightened during the SCF |
| Early restart | when more than 5 bands can be locked and unconverged/lockable < 0.5 |

- Orthonormalization falls back to an eigenvalue-based one when Cholesky fails, when its smallest pivot is small relative to the largest, or when the result is not orthonormal. Two nearly parallel vectors can pass Cholesky
  and still give a bad basis (test case). Directions with eigenvalues near zero, relative to the largest one, are dropped and counted. A clearly negative eigenvalue means that S is not
  positive (bad dataset or bug) and is an error of its own.
- After a loss of rank the block is filled up with new independent vectors, orthogonalized with S, and H and S are applied to them. Otherwise start vectors that span an
  invariant subspace of too small dimension give zero residuals and the missing bands are never found. More bands than the dimension is an error.
- H Φ and S Φ are rotated together with Φ, never recomputed. This is why H and S are applied only to the new vectors.
- The projected matrices are \\( \Phi^\dagger(H\Phi) \\) and \\( \Phi^\dagger(S\Phi) \\) in the plain inner product of the coefficients (at Γ the real one of [Operations on divided wavefunctions](distributed-operations.md)): S enters once, through \\( S\Phi \\). If \\( S=1 \\),
  \\( S\Phi=\Phi \\). The projected overlap may be replaced by the unit matrix only while \\( \lVert\Phi^\dagger S\Phi-1\rVert \\) is below the tolerance of the orthonormalization; otherwise the generalized problem is solved.
- Four numbers are kept apart: occupied states, requested bands, bands with corrections in this step, and the dimension of the subspace.
- Locking must not block another band. If v is kept orthogonal to a locked u, the part of its residual along u is \\( [(H-\varepsilon\_uS)u]^\dagger v \\), and no correction outside u removes it. Added bands with a loose tolerance are
  therefore only locked softly: they get no corrections but stay in the subspace of the Rayleigh–Ritz step. The same holds for any locked band whose residual limits a wanted one. Test: three states, start in
  span(e₂, e₃), weak coupling H₁₃, stronger H₁₂.
- A locked band is not always one of the lowest: an added band can fall below it later. Before the result is returned and at each restart, locked and active Ritz pairs are sorted together; a band
  that moves into the requested set must reach the tolerance of the requested bands. Test: a restart before the lower state is found.
- The dimension of the problem per k point is the number of independent coefficients over all ranks: \\( N\_G \\); \\( 2N\_G^{half}-1 \\) real ones for the half sphere at Γ; \\( 2N\_G \\) for spinors. Added vectors are limited by
  what remains.
- Before a band is called converged, its residual is computed from the stored HΦ and SΦ, also after a restart or a change of its position. A small change of the eigenvalue alone proves nothing: it is zero for an
  unchanged block. Test: an unchanged block that is not invariant.
- The solver returns the residual norm per band and never reports an unconverged band as converged.
- Later: a solver without a growing subspace (Chebyshev filter or RMM-DIIS) for large cells. For PAW the filter needs \\( S^{-1} \\) ([arXiv:1406.4350](https://arxiv.org/abs/1406.4350)); Davidson does not.

## Occupations

Fixed, Gaussian, Fermi–Dirac, Methfessel–Paxton and Marzari–Vanderbilt smearing. The chemical potential is found by bisection over a bracket; the
nonmonotonic schemes can have several roots. Rule: the root nearest to the μ of Gaussian smearing with the same width; two equally near roots are an error. Finding it needs, in a neighbourhood of that μ: the value at that μ itself, all sign changes, and the extrema of N(μ), where two roots merge
without a sign change (accepted if N agrees within the tolerance). One bisection from an arbitrary bracket is not enough: for two levels at ±2w and one electron, first-order Methfessel–Paxton has roots at 0 and on both sides. The result must not depend on the bracket.
In a wide gap the electron number is constant to rounding, so it does not fix the Gaussian μ: there the electrons above and the holes below are compared, each computed as a small number (`erfc`), and roots are located to a
tolerance in μ. Test: two levels at 0 and 40w with one electron, two brackets; the reference is 20w.

Where roots merge or the selected root changes, F is not differentiable: the energies of two roots differ by \\( \int\_{\mu\_1}^{\mu\_2}[N\_\*-N(\mu)]d\mu \\). There \\( \partial F/\partial N=\mu \\) and forces do not hold. The solver reports
when \\( dN/d\mu \\) at the root is small or negative, or when a second root is almost equally far from the Gaussian μ; a relaxation does not treat a step across such a point as one smooth surface. Derivative tests use spectra away from it. The energy contains \\( -TS \\), and forces are derivatives of this free energy.
Occupation and entropy term must be derived as a pair for each scheme. For Methfessel–Paxton SIRIUS (`dft/smearing.cpp`) is no reference: its entropy lacks the factor of the width and its
occupations are cut off at zero. Test: scaling all
energies and the width by a factor scales F by the same factor.
At fixed eigenvalues and width, \\( \partial F/\partial N=\mu \\) with \\( F=\sum f\varepsilon-TS \\) for smeared occupations. For fixed occupations of an insulator μ is any value in the gap.

With smearing the number of bands must cover the tail of the occupations. If the electron number equals or exceeds the nominal capacity of the bands the program stops: too few bands. (With
Methfessel–Paxton or cold smearing μ may still exist, since occupations can exceed one; it would be meaningless.) Otherwise the distance
\\( (\varepsilon\_{top}-\mu)/w \\) of the highest band at **every** k point and spin is compared with a bound for the remaining occupation and entropy; bands are added or a warning is given. The value of the
occupation itself is no test: with Methfessel–Paxton it changes sign and can vanish. Occupations above one or below zero are normal there.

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

Both sides cost something: D needs XC at the input, the direct functional a second evaluation of XC (dense grid and atoms) at the output. During the iteration the Harris value may be reported instead, labelled as such; at
convergence report the direct functional; the difference of the two consistent estimators is a diagnostic of the remaining error, not a stopping criterion (see Mixing).
The direct functional is an upper bound of the **minimum** (not of any other stationary state) only for occupations that are variational and admissible (fixed, Fermi–Dirac); with Methfessel–Paxton smearing its sign means nothing. With spin, the sums run over \\( \sigma \\) with \\( V^\sigma \\) and \\( \rho^\sigma \\).
Test both away from self-consistency; at convergence even the wrong combination agrees.

## Mixing

The mixed vector is \\( (n\_{\mathbf G},\ m\_{\mathbf G},\ \rho^a\_{ij}) \\), with \\( \rho^a\_{ij} \\) of PAW atoms only: for the others the next H depends on the augmented density alone, and their \\( \rho^a\_{ij} \\) take part neither in the
mixing nor in the norm. SIRIUS also mixes the on-site densities on the radial mesh. They are linear functions of
\\( \rho^a\_{ij} \\), so this carries no extra information and is left out.

- Anderson/Pulay mixing with a history of 8, solved by a stable least-squares method. SIRIUS default: Anderson, β = 0.7.
- Metric: Hartree-like \\( 4\pi/G^2 \\) for the charge, constant for the magnetization, and a weight for \\( \rho\_{ij} \\). [Open]: value of that weight.
- The preconditioner K acts on the residual before the mixing of the history, \\( \delta\to K\delta \\). First choices: \\( K=1 \\), and Kerker for the charge, \\( K\_{\mathbf G}=G^2/(G^2+q\_0^2) \\) for \\( \mathbf G\ne0 \\).
  The component \\( \mathbf G=0 \\) of the charge, the magnetization and \\( \rho\_{ij} \\) keep \\( K=1 \\). This preserves the electron number in both forms: input and output are admissible, so the residual obeys \\( \delta n\_{\mathbf G=0}=0 \\)
  in the augmented form and \\( \Omega\\,\delta n\_{v,\mathbf G=0}+\sum\_{a,ij}q^a\_{ij}\\,\delta\rho^a\_{ij}=0 \\) in the separate form, where the smooth part alone need not vanish at \\( \mathbf G=0 \\); K leaves both terms as they are. A preconditioner that changes
  \\( \rho\_{ij} \\) has to change \\( n\_{v,\mathbf G=0} \\) with it. On the residuals that obey the constraint K is invertible, so it changes the path and not the solution. Tests: the constraint after K for a PAW case with \\( \delta n\_{v,\mathbf G=0}\ne0 \\);
  a metal, an insulator and a slab of a metal with vacuum reach the same energy with both choices, and convergence is judged by the residual without K. A preconditioner from the local density of states for cells that mix them
  ([arXiv:2009.01665](https://arxiv.org/abs/2009.01665)) is [Open].
- Kerker preconditioning of the **charge** for metals, off for insulators. The \\( \mathbf G=0 \\) component of the magnetization is mixed like the others; a factor 0 there would freeze the total moment.
- The charge is a constraint, not a result of mixing. At the start, after a restart, after a change of the cell and after mixing: augmented form \\( \Omega n\_{\mathbf G=0}=N\_{el} \\); separate form
  \\( \int n\_v+\sum\rho\_{ij}q\_{ij}=N\_{el} \\) and \\( \int\tilde\rho=0 \\). The norm below does not see a violation.
- Convergence is judged by the residual \\( \delta=\text{out}-\text{in} \\) in a **positive** norm: \\( 4\pi/G^2 \\) without \\( \mathbf G=0 \\) for the charge, a constant weight for the magnetization **including** its
  \\( \mathbf G=0 \\) component, and a positive weight for each spin of \\( \rho^a\_{ij} \\). The quantity compared with the threshold is the **square** of the norm, an extensive energy:
  \\( \frac\Omega2\sum\_{\mathbf G\ne0}4\pi|\delta n\_{\mathbf G}|^2/G^2 \\) plus the other parts. It has the unit of QE's `conv_thr` (Ry there), but is not the same estimator. Test: it doubles for a doubled cell. The difference of two energy estimators can vanish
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
- Si, Al, Fe (magnetic), TiO₂: energies against QE.
