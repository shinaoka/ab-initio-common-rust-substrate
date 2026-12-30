# Operations on divided wavefunctions

What each operation computes when the coefficients of the wavefunctions are divided over processes, and how its correctness is tested.
Memory layout, communication, threads and tuning are not described here; they belong to the implementation.

## Division [Design]

At one k point and one spin channel (collinear spin: up and down are two separate channels; spinors: one channel), let \\( \Psi\_{\mathbf G\sigma n} \\) be the coefficients of band \\( n \\) and spinor component \\( \sigma \\), which takes one value without spinors. The G vectors are divided into disjoint sets \\( \mathcal G\_p \\), the bands into disjoint sets
\\( \mathcal B\_q \\); each pair \\( (\mathbf G,n) \\) belongs to exactly one \\( (p,q) \\). Both components of a spinor belong to the same part. A division over G only or over bands only is the case with one \\( \mathcal B\_q \\) or one \\( \mathcal G\_p \\).
No equation below depends on the sizes of the sets, and a set may be empty.

That a plane-wave code can divide both indices at the same time is published for Qbox and ABINIT [Public]: see [Sources](#sources).

## Which sums cross the division (derived)

$$
\begin{aligned}
P\_{in}&=\sum\_p\sum\_{\mathbf G\in\mathcal G\_p}\sum\_\sigma \beta\_{i,\mathbf G\sigma}^\*\Psi\_{\mathbf G\sigma n},\\\\
(A^\dagger B)\_{nm}&=\sum\_p\sum\_{\mathbf G\in\mathcal G\_p}\sum\_\sigma A\_{\mathbf G\sigma n}^\*B\_{\mathbf G\sigma m},\\\\
(AZ)\_{\mathbf G\sigma m}&=\sum\_q\sum\_{n\in\mathcal B\_q}A\_{\mathbf G\sigma n}Z\_{nm},\\\\
n\_v(\mathbf r)&=\sum\_q\sum\_{n\in\mathcal B\_q}f\_n\sum\_\sigma\lvert\psi\_{n\sigma}(\mathbf r)\rvert^2,\qquad
\rho\_{ij}=\sum\_q\sum\_{n\in\mathcal B\_q}f\_nP\_{in}^\*P\_{jn}.
\end{aligned}
$$

All sums are within one k point and channel. \\( f\_n \\) are the occupations of the [functional](functional-onsite.md#notation), which already contain the k weight and the spin multiplicity; the results for \\( n\_v \\) and \\( \rho\_{ij} \\) are then
added over k points and, where the total is wanted, over channels, once for each k point and channel and not once for each copy. \\( n\_v \\) is the smooth valence density without core and augmentation. The index i of a
projector counts atom, radial channel, l and m; for spinors also the spin component in which the projector is nonzero, so that D and q may couple the components. \\( \rho\_{ij} \\) is then also a matrix in spin. The charge part is the sum of its diagonal spin blocks, with both projector
indices (atom, channel, l, m) kept; the other combinations of the spin blocks give the magnetization. \\( n\_v \\) above is the charge; the magnetization density needs the products of the two components at each point in the same way.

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

**Real wavefunctions at Γ.** If both operands belong to real functions, \\( A\_{-\mathbf G}=A\_{\mathbf G}^\* \\) and \\( A\_0 \\) real, one of each pair ±G is stored and the matrix elements are
\\( 2\\,\mathrm{Re}\sum\_{\mathbf G\ne0}A^\*B+A\_0B\_0 \\). The term G = 0 is counted once, in the part that holds it. This does not hold for general complex states or spinors at Γ. A rotation keeps this form only if Z is real.
Two real functions may be transformed together as \\( \psi\_1+i\psi\_2 \\); then both coefficients must be available to that transform. This is an option, not a requirement.

## Decisions [Design]

Within a k point and channel, convergence, locking, restart, loss of rank and the number of added vectors are decided from complete sums, and the decision is the same for all parts. Decisions of the SCF loop (chemical potential, mixing, end of
the loop) use sums over all k points and channels. No part decides from its own G vectors or bands. In exact arithmetic the iteration is then the same for every division, provided that start vectors and vectors added later are the same
functions of the global indices, and ties and degenerate spaces are treated by the same rule.

A locked band is not a missing band: it gets no corrections, but it stays in the Rayleigh–Ritz step ([soft locking](eigensolver-scf.md)) and, if occupied, in the density.

The eigenvalues and eigenvectors of the subspace problem do not refer to the division of the wavefunctions; the subspace problem may be divided in another way.

## Tests

**Tolerance.** For a result X with reference X₀, \\( \lVert X-X\_0\rVert\_F\le c\\,\epsilon\\,n\\,\lVert A\rVert\_F\lVert B\rVert\_F \\), with the two factors of the product (for sums over bands with the weights included), the machine precision
\\( \epsilon \\), the number n of terms in the sum and c = 10. For a difference of two products (residual) the two bounds are added. For \\( \rho\_{ij} \\) both factors are \\( \sqrt{f\_n}P\_{in} \\); for \\( n\_v \\) they are \\( \sqrt{f\_n}\\,\psi\_{n\sigma}(\mathbf r) \\) in real space, and n also counts the levels \\( \log\_2N \\) of the transform. Divisions compared: one part; G only; bands only; both.

Identities, checked in `tools/check_distributed_operations.py`:

- Matrices, rotations, projections, norms, residuals, \\( n\_v \\) with unequal occupations and \\( \rho\_{ij} \\) agree with the undivided calculation, with both spinor components nonzero.
- The same with sets of unequal size, with empty sets, with bands dealt out in turn instead of in contiguous parts, and with the G vectors permuted.
- Rows and columns that only fill an array to a common length do not enter: with NaN in them nothing changes.
- Half sphere at Γ for real functions: G = 0 in the first and in the last part; an even and an odd number of bands; agreement with the full sphere.
- A unitary rotation that mixes bands of different parts leaves \\( \Psi\Psi^\dagger \\) unchanged. Products formed only inside the parts fail both the test of \\( A^\dagger B \\) and this invariant.

Tests of an implementation:

- Coupled spin components: H and S with D and q that mix the components.
- The complete solver on a problem where every decision is far from its threshold: the same number of steps, exactly, and the same eigenvalues within the tolerance of the solver. For a degenerate cluster, separated from the rest of the spectrum,
  the projectors \\( S^{1/2}\Psi\Psi^\dagger S^{1/2} \\) onto the cluster are compared, with \\( \Psi^\dagger S\Psi=1 \\), not the vectors.
- Locking that leaves one part without active bands: a small dense problem in which the bands of one part start as exact eigenvectors; reference is the dense diagonalization.
- Two runs with the same division, input, random numbers and numerical libraries give bitwise the same result if every sum has a fixed order. Between different divisions only agreement within the tolerance is required.

## Sources

| Source | Licence of the code | Used |
|---|---|---|
| F. Gygi, IBM J. Res. Dev. 52, 137 (2008), p. 4 of the [PDF](https://qboxcode.org/ibmr-52-01-Gygi.pdf#page=4); Qbox section of [arXiv:2209.12747](https://arxiv.org/abs/2209.12747) | GPL-2.0 | papers: coefficients divided over G and bands |
| F. Bottin et al., [arXiv:0707.3405](https://arxiv.org/abs/0707.3405); ABINIT [tutorial](https://docs.abinit.org/tutorial/paral_bandpw/) | GPL-3.0 | paper and manual: division over bands and G for a block eigensolver |
| W. Jia et al., [arXiv:1905.01348](https://arxiv.org/abs/1905.01348) | - | paper: which operations need whole bands or all bands |
| [SPLA](https://github.com/eth-cscs/spla), [COSTA](https://github.com/eth-cscs/COSTA), [SIRIUS](https://github.com/electronic-structure/SIRIUS) | BSD-3-Clause | may be read and ported by implementers: products of divided matrices, change of division, plane-wave example |

The source of Qbox and ABINIT was not read for this chapter.
