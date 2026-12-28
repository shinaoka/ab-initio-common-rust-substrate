# Wannier functions

Maximally localized Wannier functions (MLWF) from PAW states. The localization itself does not depend on the basis and is specified in the
[LCAO chapter](../../lcao-openmx/modules/wannier-unfolding.md). This chapter adds what
plane waves and PAW need.

## Steps

1. SCF, then a non-self-consistent run on a uniform mesh of k points with enough empty bands.
2. Overlaps \\( M(\mathbf k,\mathbf b) \\) and initial projections \\( A(\mathbf k) \\).
3. Disentanglement and localization: M, A, ε → U.
4. Hamiltonian in the Wannier basis, interpolated bands, centers and spreads, files.

With collinear spin there is **one coupled SCF** for both spins. From its fixed potentials, the bands and all later steps are done for each spin alone: own M, A, ε, windows, number of bands and files. Overlaps between the spins are zero and are never
computed from the spatial parts.

## Overlaps with PAW [Public]

The all-electron Bloch functions are needed, not the smooth ones. With \\( \mathbf k'=\mathbf k+\mathbf b \\):

$$
M\_{mn}(\mathbf k,\mathbf b)=\sum\_{\mathbf G}c^{\*}\_{m\mathbf k,\mathbf G}\\,c\_{n\mathbf k',\mathbf G}
{}+\sum\_a e^{-i\mathbf b\cdot\mathbf R\_a}\sum\_{ij}P^{a\*}\_{im\mathbf k}\\,Q^a\_{ij}(\mathbf b)\\,P^a\_{jn\mathbf k'}
$$

$$
Q\_{ij}(\mathbf b)=4\pi\sum\_L(-i)^lY\_L(\hat{\mathbf b})\\,G\_{ijL}\int r^2\\,j\_l(br)\left[\phi\_i\phi\_j-\tilde\phi\_i\tilde\phi\_j\right]dr
$$

- The projectors in P must carry the full phase \\( e^{-i(\mathbf k+\mathbf G)\cdot\mathbf R\_a} \\), as in [the Hamiltonian](hamiltonian-density.md). The factor
  \\( e^{-i\mathbf b\cdot\mathbf R\_a} \\) belongs to this convention.
- Links are complex, also between states at Γ: with \\( \mathbf b=\mathbf G\_0 \\) the shifted coefficients have no symmetry under \\( \mathbf G\to-\mathbf G \\). They are computed on the full sphere.
- If \\( \mathbf k+\mathbf b \\) leaves the mesh by a reciprocal vector \\( \mathbf G\_0 \\), shift the coefficients:
  \\( c\_{\mathbf k'+\mathbf G\_0,\mathbf G}=c\_{\mathbf k',\mathbf G+\mathbf G\_0} \\). P does not change.
- \\( Q\_{ij}(\mathbf 0)=q\_{ij} \\). For ultrasoft data use the transform of the augmentation function, also when the file happens to contain partial waves.
- For PAW data the overlap transform is **not** the \\( Q\_{ij}(\mathbf G) \\) of the SCF. The SCF uses the augmentation function of the file, which has the same moments but a different shape; the two transforms
  agree at \\( \mathbf b=0 \\) only. [Open]: which of the two QE uses for PAW in its interface to Wannier90; settle it by a black-box run before comparing spreads: read the smooth states and the overlaps of the **same** QE run, compute M with both transforms from these states, and see which agrees. First check that the two predictions differ by more than twice the tolerance on at least one link; then exactly one of them must agree with QE. If none does although gauge, origin, zone boundary and smooth part were checked, that is the result: the numbers are kept, and M is judged by the identities below alone. Compare the complex matrices, with the same bands, gauge and origin: singular values and spreads do not see a phase \\( e^{-i\mathbf b\cdot\mathbf t} \\), which displaces the centres.
- One matrix product per pair (k, b). No FFT is needed.

The partial-wave expansion, the limit \\( \mathbf b\to0 \\) and the change of M by \\( e^{-i\mathbf b\cdot\mathbf t} \\) under a translation of the crystal by t are checked in
`tools/check_paw_design.py`.

## Initial projections

$$
A\_{mn}(\mathbf k)=\langle\tilde\psi\_{m\mathbf k}|g\_n\rangle+\sum\_{a,i}P^{a\*}\_{im\mathbf k}\left(\langle\phi^a\_i|g\_n\rangle-\langle\tilde\phi^a\_i|g\_n\rangle\right)
$$

This formula is for all-electron trial orbitals \\( g\_n \\) and needs the partial waves. For ultrasoft data without them, or when the trial is a pseudo-orbital such as `PP_CHI`, use
\\( A\_{mn}(\mathbf k)=\langle\tilde\psi\_{m\mathbf k}|\tilde S|\tilde g\_{n\mathbf k}\rangle \\) with \\( \tilde g \\) normalized in the same metric. For PAW, with \\( \tilde g \\) the smooth partner of g, the two agree only as far as the partial
waves are complete; they are two definitions, each tested against itself, each with its own overlap matrix O.

| Choice | Use |
|---|---|
| Atomic orbitals of the dataset (`PP_CHI`) or hydrogen-like orbitals | default when the user knows the orbitals |
| SCDM (Damle, Lin, Ying): columns selected by pivoted QR of the density matrix | no user input |
| Projectability disentanglement (Qiao, Pizzi, Marzari) | automatic high-throughput runs, entangled bands |

Projectability disentanglement is more than a start: from the projectabilities, bands are frozen, excluded or left free at each k point, and the disentanglement keeps these sets in every iteration.
A large A only favours a band in the first iteration. Test: a frozen state stays and an excluded state stays out, also when the spread prefers otherwise.

The projectability of a band is \\( p\_m=(A\\,O^{+}A^\dagger)\_{mm} \\) with the overlaps O of the trial orbitals in the same metric at each k (pseudo-inverse, dependent directions removed). \\( \sum\_n|A\_{mn}|^2 \\) is wrong for overlapping
trials. Test: a duplicated trial changes nothing.
Within a group of degenerate bands single values depend on the arbitrary basis chosen by the eigensolver. There the matrix \\( AO^+A^\dagger \\) of the group is diagonalized first, the states (rows of A, both ends of M) are
rotated accordingly, and then the limits are applied. Test: a rotated doublet gives the same subspace.
Energy windows and projectabilities are combined first; then at every k and spin no band may be both frozen and excluded, and \\( N\_{frozen}\le N\_W\le N\_{allowed} \\). The start must supply the missing
\\( N\_W-N\_{frozen} \\) independent directions among the allowed bands. Violations are errors with k and spin. Test: two conditions that are possible alone and impossible together.
The band limit must not cut such a group: one more converged band is computed (unless the bands already exhaust the basis at that k), and if the last exported band is degenerate with it, the run stops with a message, or the number of bands is raised for **all** k points of the spin (the files have one band count) and checked again.

The points of SCDM are selected once per spin, at one k point, and used for all others. At every k the smallest singular value of the selected columns is checked; a state can have no weight at points selected elsewhere. If it is too small, the run stops with spin, k and rank, and asks for
another start.

For freezing and excluding bands only this pseudo form is used (smooth trials, metric S): there \\( AO^+A^\dagger \\) is the projector on the trial space, restricted to the computed bands. Its eigenvalues and every \\( p\_m \\) lie in [0, 1]; it is itself a projector exactly if the projector
on the trial space maps the space of the bands into itself, so this is no test for missing bands. With all-electron trials and an incomplete set of partial
waves it is not one, because the states are normalized with S and not with the reconstructed functions; \\( p\_m \\) can exceed 1. Such an A may be exported as a start. Tests, with an incomplete set of partial waves too: the projector in the full
basis is idempotent; the restricted matrix lies between 0 and 1 and does not change when a trial is duplicated; one band \\( e\_1 \\) and one trial \\( (e\_1+e\_2)/\sqrt2 \\) with S = 1 give 1/2.

The choice follows the **kind** of the dataset, not the presence of partial waves: an ultrasoft file may contain partial waves, but nothing guarantees that they reconstruct the state, so the all-electron form is for PAW only,
and only if all atoms of the cell are PAW: a trial function reaches into neighbouring spheres. Mixed cells use smooth trials with the S of the whole cell.

SCDM selects real-space points from the smooth functions; the phases are only a start, so the on-site part may be left out there.

## Localization

- Disentanglement by Souza–Marzari–Vanderbilt, then minimization of the gauge-dependent spread by conjugate gradients or L-BFGS on unitary matrices.
  Wannier.jl (MIT) may be read and ported; Wannier90 (LGPL-2.1) serves as a black-box reference.
- Convergence is judged by the gradient norm, not only by the change of the spread.

## Symmetry

First version: a full k mesh without symmetry reduction. Later: rotate the states of the irreducible points, where P needs the rotation matrices of the
real harmonics and the shift of atoms to other cells.

## After localization

On a shifted mesh \\( \mathbf k=\mathbf k\_0+\mathbf q \\), moving a hopping to an equivalent image \\( \mathbf L+\mathbf T \\) (T a translation of the mesh supercell) multiplies it by \\( e^{-i\mathbf k\_0\cdot\mathbf T} \\). After the choice of images \\( t\_{mn}(\mathbf L)=t\_{nm}(-\mathbf L)^\* \\) must hold, so ties are
split evenly (test at a point off the mesh). Test: the interpolated
Hamiltonian reproduces \\( U^\dagger\varepsilon U \\) at all input points, also for a half-shifted mesh.

Hamiltonian \\( t\_{mn}(\mathbf L) \\), interpolated bands and velocities, density of states, `hr.dat`. Berry-phase quantities, electron–phonon coupling and constrained RPA
are later modules that start from the same data.

## Tests

- Solver alone: a tight-binding model with known centers and spreads; invariance of \\( \Omega\_I \\) under random gauges.
- \\( M(\mathbf k,\mathbf b)^\dagger = M(\mathbf k+\mathbf b,-\mathbf b) \\).
- Si valence bands: four equal spreads, centers on the bonds.
- The same M, A, ε given to Wannier90: same spreads. M and A against those from QE states, compared by gauge-invariant quantities (\\( \Omega\_I \\), singular values).
- Interpolated bands against direct diagonalization between mesh points.
- [Open]: spin–orbit coupling with projectors labelled by j.

The spread needs \\( \ln M\_{nn} \\), and its gradient divides by \\( M\_{nn} \\). A start of full rank does not exclude \\( M\_{nn}=0 \\) (one band whose states at neighbouring k are orthogonal). The magnitudes are checked first; if a small one
remains after another gauge was tried, the run stops with spin, link and band and asks for a finer mesh or another subspace. The one-band example is a test.
