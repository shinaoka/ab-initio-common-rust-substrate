# Operations on divided wavefunctions

What each operation computes when the coefficients of the wavefunctions are divided over processes, and how its correctness is tested.
Memory layout, communication, threads and tuning are not described here; they belong to the implementation.

## Division [Design]

At one k point and spin, let \\( \Psi\_{\mathbf G\sigma n} \\) be the coefficients of band \\( n \\) and spinor component \\( \sigma \\). The G vectors are divided into disjoint sets \\( \mathcal G\_p \\), the bands into disjoint sets
\\( \mathcal B\_q \\); each pair \\( (\mathbf G,n) \\) belongs to exactly one \\( (p,q) \\). Both components of a spinor belong to the same part. A division over G only or over bands only is the case with one \\( \mathcal B\_q \\) or one \\( \mathcal G\_p \\).
No equation below depends on the sizes of the sets, and a set may be empty.

That a plane-wave code can divide both indices at the same time is published for Qbox and ABINIT [Public]: see [Sources](#sources).

## Which sums cross the division (derived)

$$
\begin{aligned}
P\_{in}&=\sum\_p\sum\_{\mathbf G\in\mathcal G\_p}\sum\_\sigma \beta\_{i,\mathbf G\sigma}^\*\Psi\_{\mathbf G\sigma n},\\\\
(A^\dagger B)\_{nm}&=\sum\_p\sum\_{\mathbf G\in\mathcal G\_p}\sum\_\sigma A\_{\mathbf G\sigma n}^\*B\_{\mathbf G\sigma m},\\\\
(AZ)\_{\mathbf G\sigma m}&=\sum\_q\sum\_{n\in\mathcal B\_q}A\_{\mathbf G\sigma n}Z\_{nm},\\\\
\tilde\rho(\mathbf r)&=\sum\_q\sum\_{n\in\mathcal B\_q}F\_n\sum\_\sigma\lvert\psi\_{n\sigma}(\mathbf r)\rvert^2,\qquad
\rho\_{ij}=\sum\_q\sum\_{n\in\mathcal B\_q}F\_nP\_{in}^\*P\_{jn}.
\end{aligned}
$$

| Operation | Sum over G parts | Bands of other parts needed |
|---|---|---|
| Local potential, \\( \psi\_n(\mathbf r) \\) | the Fourier transform of each band | no |
| Projections \\( P \\) | yes | no |
| Nonlocal part \\( \beta DP \\), \\( \beta qP \\), once P is complete | no | no |
| Matrices \\( A^\dagger B \\), S-orthonormalization | yes | yes |
| Rotation \\( AZ \\), also of \\( H\Phi \\) and \\( S\Phi \\) | no | yes |
| Residual \\( H\Phi Z-S\Phi Z\varepsilon \\), once both are rotated | no | no |
| Norms | yes | no |
| Density and \\( \rho\_{ij} \\) | the transform; P complete | only as a sum over all bands |

Two consequences:

- With bands divided, a product of the coefficients inside one part gives only the diagonal blocks of \\( A^\dagger B \\) and only a part of \\( AZ \\). The off-diagonal blocks need the bands of two parts at the same G vectors.
- The sum for P is completed before D and q are applied, and each band contributes once to \\( \rho\_{ij} \\), however many processes hold a copy of its P.

**Real wavefunctions at Γ.** With one of each pair ±G stored, the matrix elements are \\( 2\\,\mathrm{Re}\sum\_{\mathbf G\ne0}A^\*B+A\_0B\_0 \\). The term G = 0 is counted once, in the part that holds it. If two bands are transformed together as
\\( \psi\_1+i\psi\_2 \\), both must belong to the same part during the transform; with an odd number of bands the last one goes alone.

## Decisions [Design]

Convergence, locking, restart, loss of rank and the number of added vectors are decided from complete sums, and the decision is the same everywhere. No part decides from its own G vectors or bands. In exact arithmetic the iteration is then
the same for every division.

The eigenvalues and eigenvectors of the subspace problem do not refer to the division of the wavefunctions; the subspace problem may be divided in another way.

## Tests

- Matrices, rotations, projections, norms, residuals, density and \\( \rho\_{ij} \\) agree to rounding with the undivided calculation for: one part; G only; bands only; both.
- The same with sets of unequal size, with empty sets, with bands dealt out in turn instead of in contiguous parts, and with the G vectors permuted.
- Rows or columns that only fill an array to a common length do not enter: replacing them by NaN changes nothing.
- Half sphere at Γ: G = 0 in the first and in the last part; an even and an odd number of bands; agreement with the full sphere.
- Spinors: a block with both components nonzero.
- Rotation by a random unitary matrix that mixes bands of different parts leaves \\( \Psi\Psi^\dagger \\) and, for equal occupations, the density unchanged. A product of local parts only fails this test.
- The complete solver: same eigenvalues and number of steps to rounding on a problem without near-degeneracies at a decision threshold. For degenerate states the projector onto the degenerate space is compared, not the vectors.
- Locking that leaves one part without active bands.
- Repeating a run with the same division gives bitwise the same result if sums are taken in a fixed order. Between different divisions only agreement to rounding is required.

The identities are checked in `tools/check_distributed_operations.py`.

## Sources

| Source | Licence of the code | Used |
|---|---|---|
| F. Gygi, IBM J. Res. Dev. 52, 137 (2008), p. 4 of the [PDF](https://qboxcode.org/ibmr-52-01-Gygi.pdf#page=4); Qbox section of [arXiv:2209.12747](https://arxiv.org/abs/2209.12747) | GPL-2.0 | papers: coefficients divided over G and bands |
| F. Bottin et al., [arXiv:0707.3405](https://arxiv.org/abs/0707.3405); ABINIT [tutorial](https://docs.abinit.org/tutorial/paral_bandpw/) | GPL-3.0 | paper and manual: division over bands and G for a block eigensolver |
| W. Jia et al., [arXiv:1905.01348](https://arxiv.org/abs/1905.01348) | - | paper: which operations need whole bands or all bands |
| [SPLA](https://github.com/eth-cscs/spla), [COSTA](https://github.com/eth-cscs/COSTA), [SIRIUS](https://github.com/electronic-structure/SIRIUS) | BSD-3-Clause | may be read and ported by implementers: products of divided matrices, change of division, plane-wave example |

The source of Qbox and ABINIT was not read for this chapter.
