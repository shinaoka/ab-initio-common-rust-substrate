# Hamiltonian and density

## Fourier conventions

$$
\tilde\psi\_{n\mathbf k}(\mathbf r)=\frac{1}{\sqrt\Omega}\sum\_{\mathbf G}c\_{n\mathbf G}e^{i(\mathbf k+\mathbf G)\cdot\mathbf r},\qquad
f(\mathbf r)=\sum\_{\mathbf G}f\_{\mathbf G}e^{i\mathbf G\cdot\mathbf r}
$$

- Wavefunction sphere: \\( |\mathbf k+\mathbf G|^2/2\le E\_{wfc} \\). Density sphere: \\( |\mathbf G|^2/2\le E\_{\rho} \\), at least \\( 4E\_{wfc} \\); more for augmentation charges.
- Two FFT boxes. The coarse box holds products of two wavefunctions, the dense box holds the density sphere. \\( V\_{eff} \\) is brought to the coarse
  box by dropping Fourier components, and the smooth density goes to the dense box by zero padding. The two steps are adjoint to each other.
- The coarse box is large enough if every **difference** of two retained wavefunction components lies strictly inside it (index below N/2 in absolute value); the dense box if the density sphere does. A grid
  chosen by the program satisfies this; a smaller explicit grid is rejected. Setting components in the Nyquist planes to zero is no substitute: with retained components at ±N/4 the matrix element of H for
  their difference N/2 would be lost, and the adjointness test would not notice. Test: this case against a matrix built from the dense components of \\( V\_{eff} \\).
- In the dense box, components in the Nyquist planes (any index equal to N/2) lie outside the sphere and are zero, in fields and adjoints: (N/2, 1, 0) and (N/2, −1, 0) get the same phase under a translation and the field is no longer real.

## Atomic quantities in reciprocal space [Public]

With \\( \mathbf q=\mathbf k+\mathbf G \\):

$$
\tilde p^a\_i(\mathbf q)=\frac{4\pi}{\sqrt\Omega}(-i)^{l}Y\_{lm}(\hat{\mathbf q})\\,e^{-i\mathbf q\cdot\mathbf R\_a}\int r^2\tilde p\_i(r)j\_l(qr)dr
$$

$$
Q\_{ij}(\mathbf G)=4\pi\sum\_L(-i)^lG\_{ijL}Y\_L(\hat{\mathbf G})\int r^2Q^l\_{ij}(r)j\_l(Gr)dr
$$

$$
V\_{loc}(\mathbf G)=\frac{4\pi}{\Omega}\left[\int r^2\Big(V\_{loc}(r)+\frac{Z\_v\\,\mathrm{erf}(r)}{r}\Big)\frac{\sin Gr}{Gr}dr-\frac{Z\_ve^{-G^2/4}}{G^2}\right],\quad
V\_{loc}(0)=\frac{4\pi}{\Omega}\int r^2\Big(V\_{loc}(r)+\frac{Z\_v}{r}\Big)dr
$$

Radial integrals are tabulated on a fine q mesh once per species and interpolated by splines, so that a change of the cell needs no new integrals.
Each table knows its range of q and leaves room for strain: with fixed G lists a compressed cell has larger \\( |\mathbf G| \\). Beyond the range the table is extended; it never extrapolates.
For \\( V\_{loc} \\) the spline holds the regular short-range transform with its own limit at zero; the special value \\( V\_{loc}(0) \\) above is stored apart. SIRIUS puts it into the first knot of a spline of a function
that vanishes there, so its interpolated values are wrong near zero; the error decays over the following intervals. It is compared at nonzero knots only, with the same last radial point: SIRIUS cuts the integral at `pseudo_grid_cutoff` (10 bohr by default). Test: a small nonzero q against direct quadrature.
The sum over atoms multiplies by \\( e^{-i\mathbf G\cdot\mathbf R\_a} \\). [Open]: upper limit of the \\( V\_{loc} \\) integral used by QE; the result depends on
it at the level of the target accuracy.

## Applying H and S

For a block of bands Ψ (matrix `[G, band]`), with projector matrix B:

1. \\( P=B^\dagger\Psi \\) (matrix product).
2. \\( H\Psi \mathrel{+}= B(DP) \\), \\( S\Psi=\Psi+B(qP) \\). D and q are block diagonal in atoms.
3. For each band: scatter to the coarse box, inverse FFT, multiply by \\( V\_{eff} \\), FFT, gather. Add \\( \tfrac12|\mathbf k+\mathbf G|^2\Psi \\).

P is computed once and used for both H and S, as in `apply_non_local_D_Q` of SIRIUS. For spinors D is a 2 × 2 block in spin and \\( V\_{eff} \\) has four components.

## Density

$$
\rho^a\_{ij}=\sum\_{n\mathbf k}f\_{n\mathbf k}P^{a\*}\_{in\mathbf k}P^a\_{jn\mathbf k},\qquad
n\_{\mathbf G}=\tilde n\_{\mathbf G}+\frac1\Omega\sum\_a e^{-i\mathbf G\cdot\mathbf R\_a}\sum\_{ij}\rho^a\_{ij}Q\_{ij}(\mathbf G)
$$

- The smooth part is accumulated in real space on the coarse box.
- The augmentation part: for each species first the matrix product \\( \sum\_a\rho^a\_{ij}e^{-i\mathbf G\cdot\mathbf R\_a} \\) over atoms, then the contraction with \\( Q\_{ij}(\mathbf G) \\)
  (as in `generate_rho_aug`). With shape functions the pair index is first reduced to L.
- The adjoint operation gives the D matrix: \\( \int V Q^a\_{ij}=\sum\_{\mathbf G}V^{\*}\_{\mathbf G}Q\_{ij}(\mathbf G)e^{-i\mathbf G\cdot\mathbf R\_a} \\).
- Symmetrize both \\( n\_{\mathbf G} \\) and \\( \rho^a\_{ij} \\) when only the irreducible k points are used.
- The k points of a calculation are one of three kinds: a **full** mesh, a list of **representatives** with the weights of their stars, or a path (no density). The rule below is applied to the full mesh. A list of
  representatives is first expanded to its stars. An explicit list whose kind cannot be established is used as a full list without symmetrization only if the user says so; otherwise it is rejected.
- Only operations that map the actual k mesh, with its shift and weights, onto itself (modulo reciprocal lattice vectors) and that are compatible with the FFT grid may be used, for the reduction
  and for the symmetrization alike. A cubic crystal with a 4×6×4 mesh has fewer of them than the crystal.
- With magnetic moments, the irreducible mesh and the symmetrization use the same subgroup: operations that map an atom to one with a different moment are dropped. Otherwise
  opposite moments of equivalent atoms average to zero.

### Start density [Design]

The first density is the superposition of the atomic valence densities of the datasets,

$$
n^{start}\_{\mathbf G}=\frac{c}{\Omega}\sum\_a e^{-i\mathbf G\cdot\mathbf R\_a}\int\_0^\infty 4\pi r^2\rho^a\_{at}(r)\\,j\_0(Gr)\\,dr ,\qquad \Omega\\,n^{start}\_{\mathbf G=0}=N\_{el},
$$

with \\( 4\pi r^2\rho\_{at} \\) from the dataset (`PP_RHOATOM` in UPF) and one factor c that sets the electron number. If \\( \lvert c-1\rvert \\) is above 0.05 for a neutral cell, the program says so: the dataset or the electron count is then doubtful. The density
goes through the same dense sphere as every other density. It can be slightly negative in space; the rule for inadmissible densities below applies. A dataset without an atomic density is an error for this start. Spin and the start of
\\( \rho\_{ij} \\) for PAW atoms are not covered here [Open]. For a system with one self-consistent solution the converged energy does not depend on the start density; with several solutions, the start can decide which one is found (see the tests of [Eigensolver and SCF](eigensolver-scf.md)).

## Potentials

$$
V\_H(\mathbf G)=\frac{4\pi n\_{\mathbf G}}{G^2}\ (\mathbf G\ne0),\qquad E\_H=\frac{\Omega}{2}\sum\_{\mathbf G\ne0}\frac{4\pi|n\_{\mathbf G}|^2}{G^2}
$$

The following holds for the augmented form; in the separate form \\( \tilde\rho \\) is neutral by itself and there is no Ewald sum. The cell is neutral. Dropping \\( \mathbf G=0 \\) in \\( E\_H \\), using \\( V\_{loc}(0) \\) above and the Ewald sum with background belong together. Charged cells need a stated
convention for all three and are not covered. [Open]

XC on the dense box with functionals from xcx. **Inadmissible densities.** After mixing, or with negative occupations, n or one spin density can be negative at a point. The rule must be one function of the input, on the dense grid and on the atoms alike: XC is evaluated
at \\( g(n\_\sigma) \\) with \\( g(x)=x \\) for \\( x\ge\delta \\), \\( 2x^2/\delta-x^3/\delta^2 \\) for \\( 0<x<\delta \\) and 0 for \\( x\le0 \\), a continuously differentiable cut with a small fixed δ. Vacuum stays
vacuum: \\( g(0)=0 \\), so empty space has no energy and no stress (test: the energy of an atom does not change with the size of the vacuum through XC). A sharp \\( \max(x,0) \\) would have two
different derivatives at full polarization. The potential is the derivative of **this** energy, with the factor \\( g'(n\_\sigma) \\) (for GGA the derivative of the cut is applied after the adjoint of
the gradient). The charge itself is not changed. If mixing produces a cut charge above a threshold, the step is repeated with less mixing, a limited number of times. If the input or the converged density itself
exceeds it, less mixing cannot help: the run stops with an error that states the cut charge. SIRIUS cuts the densities but returns the uncut derivative: no reference for any field in which the cut is active anywhere, since gradients and projections spread the
difference to other points. Replays of GGA on the dense grid use whole fields with both spin densities above δ and, for the magnetic part, |m| above the SIRIUS threshold.
On an atom (LDA) this cannot be asked everywhere: beyond the range of the partial waves the all-electron density of a file can be exactly zero. There it is enough that the pair functions are zero, so that the points do
not contribute to D; the energy of the core alone is compared separately. For a magnetic replay the points with \\( 0<|m|\le10^{-8} \\), where SIRIUS drops the
field, must not contribute to D within the tolerance; otherwise use equal spins.

With collinear spin the field \\( (V\_{xc}^\uparrow-V\_{xc}^\downarrow)/2 \\) is used directly. It is not zero where the magnetization is zero: gradient terms contribute there. SIRIUS sets it to zero for \\( |m|<10^{-8} \\)
(`potential/xc.cpp`), so its values at such points are no reference. Test: constant n and \\( m=a(1-\cos Gx) \\), derivative of the discrete energy with respect to a component of m.
For GGA use the discrete adjoint of the gradient, so that the potential is the exact derivative
of the discrete energy. [Open]: density and gradient thresholds that match QE.

## Tests

- Dense H and S matrices of a small cell equal the block application; both are Hermitian; S is positive.
- Electron number in both forms: \\( \int n\_v+\sum\_{a,ij}\rho^a\_{ij}q^a\_{ij}=N\_{el} \\). Augmented: \\( \int n=N\_{el} \\). Separate: \\( \int\tilde\rho=0 \\).
- Translation of all atoms leaves the energy unchanged up to the XC grid error.
- Adjointness to rounding for the part of the charge that is linear in \\( \rho\_{ij} \\): \\( \langle V,\hat n(\rho+\delta\rho)-\hat n(\rho)\rangle=\langle\text{adjoint}(V),\delta\rho\rangle \\). The separate form also has a fixed monopole, which has no adjoint.
