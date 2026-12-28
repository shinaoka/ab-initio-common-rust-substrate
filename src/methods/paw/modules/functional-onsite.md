# Energy functional and on-site terms

The equations are the standard ones of Blöchl (PRB **50**, 17953) and Kresse–Joubert (PRB **59**, 1758) [Public].
Checked by `tools/check_paw_design.py`.

## One formulation

All three kinds of datasets use the same energy, H and S. Terms that a dataset does not have are absent:

| Kind | q (overlap) | Augmentation charge | \\( \Delta E\_a \\) |
|---|---|---|---|
| Norm-conserving | 0, so S = 1 | none | none |
| Ultrasoft | yes | yes | none |
| PAW | yes | yes | yes |

Species of different kinds may be mixed in one calculation, as long as all of them use the same convention below. A cell that mixes the augmented and
the separate convention is rejected: the Coulomb interaction between a neutral compensated atom and an ion with an Ewald sum is contained in neither formula. If all species are norm-conserving, the eigenproblem is an ordinary one.

## Notation

\\( \tilde\psi\_n \\): smooth wavefunctions, \\( f\_n \\): occupations including k weights. \\( \tilde p^a\_i \\): projector i of atom a, with
radial channel, l and m. Quantities per atom:

$$
P^a\_{in} = \langle\tilde p^a\_i|\tilde\psi\_n\rangle,\qquad
\rho^a\_{ij} = \sum\_n f\_n\\, P^{a\*}\_{in}P^a\_{jn} .
$$

With real harmonics and collinear spin only the real symmetric part of \\( \rho\_{ij} \\) enters.
In all chapters of the PAW part \\( Y\_L \\) means the **real** harmonics, called \\( S\_{lm} \\) in [Notation](../../../conventions/notation.md); the letter S is the overlap here.
Order and signs are those of the notation chapter (\\( l=1 \\): +x, +y, +z). SIRIUS uses other signs, e.g. for \\( p\_x \\): its projectors, D, q and \\( \rho \\) are converted before a comparison; test an s–p element.
\\( G\_{ijL} \\) are real Gaunt coefficients; \\( L \\) stands for \\( (l,m) \\).

## Two conventions

Files differ in how the compensation charge \\( \hat n \\) enters. This is a property of the dataset, not an option of the user.

| | Augmented | Separate |
|---|---|---|
| Used by | UPF (ultrasoft, PAW), Kresse–Joubert potentials | PAW-XML with zero potential |
| \\( \hat n \\) in Hartree | yes | yes |
| \\( \hat n \\) in XC and in the local potential | yes | no |
| Core and nucleus | in \\( V\_{loc} \\) and \\( D^{ion} \\); ion–ion by Ewald sum | in the compensated density; no Ewald sum |
| Augmentation functions | \\( Q^{l}\_{ij}(r) \\) for each pair | \\( \Delta\_{ijL}\\, g\_l(r) \\) |

### Augmented form

$$
n(\mathbf r) = \sum\_n f\_n|\tilde\psi\_n|^2 + \sum\_{a,ij}\rho^a\_{ij}Q^a\_{ij}(\mathbf r-\mathbf R\_a),\qquad
Q\_{ij}(\mathbf r) = \sum\_L G\_{ijL}\\,Q^{l}\_{ij}(r)\\,Y\_L(\hat{\mathbf r})
$$

$$
E = \sum\_n f\_n\langle\tilde\psi\_n|{-\tfrac12\nabla^2}|\tilde\psi\_n\rangle + E\_H[n] + \int V\_{loc}\\,n + E\_{xc}[n+\tilde n\_c]
 {}+ \sum\_{a,ij}\rho^a\_{ij}D^{ion,a}\_{ij} + E\_{Ewald} + \sum\_a\Delta E\_a
$$

$$
\Delta E\_a = \Big(E\_H[n^1]+E\_{xc}[n^1+n\_c]\Big) - \Big(E\_H[\tilde n^1+\hat n^1]+E\_{xc}[\tilde n^1+\hat n^1+\tilde n\_c]\Big)
$$

with \\( n^1=\sum\rho\_{ij}\phi\_i\phi\_j \\), \\( \tilde n^1=\sum\rho\_{ij}\tilde\phi\_i\tilde\phi\_j \\), \\( \hat n^1=\sum\rho\_{ij}Q\_{ij} \\) (valence only), integrated
up to the cutoff radius. For ultrasoft data \\( \Delta E\_a=0 \\); for norm-conserving data also \\( Q=0 \\).

### Separate form

$$
\tilde n = \sum\_n f\_n|\tilde\psi\_n|^2+\sum\_a\tilde n^a\_c,\qquad
\tilde\rho = \tilde n+\sum\_{aL}Q^a\_L\\,g\_l Y\_L,\qquad
Q^a\_L=\sum\_{ij}\Delta^a\_{ijL}\rho^a\_{ij}+\Delta^a\delta\_{L0}
$$

$$
\Delta\_{ijL}=G\_{ijL}\int r^{l}\left(\phi\_i\phi\_j-\tilde\phi\_i\tilde\phi\_j\right)r^2dr,\qquad
\Delta = -Z\\,Y\_{00}+Y\_{00}\int (n\_c-\tilde n\_c)\\,r^2dr\cdot 4\pi
$$

(\\( n\_c \\) here is the true core density, and \\( \int g\_l\\, r^{l+2}dr=1 \\)). The total \\( \tilde\rho \\) is neutral, and

$$
E = \sum\_n f\_n\langle\tilde\psi\_n|{-\tfrac12\nabla^2}|\tilde\psi\_n\rangle + E\_H[\tilde\rho] + \int\bar v\\,\tilde n + E\_{xc}[\tilde n]+\sum\_a\Delta E\_a .
$$

\\( \Delta E\_a \\) is the same expression with the all-electron quantities (kinetic, Coulomb with nucleus and core, XC) minus the
one-center expansion of the smooth ones.

## H and S

For both conventions

$$
\tilde H = -\tfrac12\nabla^2+V\_{eff}(\mathbf r)+\sum\_{a,ij}|\tilde p^a\_i\rangle D^a\_{ij}\langle\tilde p^a\_j|,\qquad
\tilde S = 1+\sum\_{a,ij}|\tilde p^a\_i\rangle q^a\_{ij}\langle\tilde p^a\_j|,\qquad \tilde H\tilde\psi\_n=\varepsilon\_n\tilde S\tilde\psi\_n
$$

$$
D^a\_{ij} = \int V\_Q(\mathbf r)\\,Q^a\_{ij}(\mathbf r-\mathbf R\_a)\\,d\mathbf r + D^{0,a}\_{ij} + \frac{\partial\Delta E\_a}{\partial\rho^a\_{ij}}
$$

| | Augmented | Separate |
|---|---|---|
| \\( V\_{eff} \\) | \\( V\_{loc}+V\_H[n]+V\_{xc}[n+\tilde n\_c] \\) | \\( \bar v+V\_H[\tilde\rho]+V\_{xc}[\tilde n] \\) |
| \\( V\_Q \\) | \\( V\_{eff} \\) | \\( V\_H[\tilde\rho] \\) |
| \\( D^0\_{ij} \\) | \\( D^{ion}\_{ij} \\) | 0 |

The derivative is that of the whole \\( \Delta E\_a \\). It does not vanish at \\( \rho=0 \\): the all-electron and the pseudo XC terms are evaluated on different
frozen cores. In the separate form \\( \Delta E\_a \\) also contains the linear terms \\( \Delta T\_{ij} \\) and \\( -\int\bar v\tilde\phi\_i\tilde\phi\_j \\), which are added to B below. Using \\( V\_{eff} \\) where \\( V\_Q=V\_H \\) is needed, or the reverse, gives a
Hamiltonian that is not the derivative of the energy. Test it with finite differences for each convention.

## Collinear spin

Everything that comes from the wavefunctions carries a spin index \\( \sigma \\): the valence density of the
smooth functions \\( n\_v^\sigma=\sum\_nf\_{n\sigma}|\tilde\psi\_{n\sigma}|^2 \\) (without core), \\( \rho^{a\sigma}\_{ij} \\) and \\( \hat n^\sigma \\).

- Hartree, the local potential and the on-site Coulomb tensors use the sums over spin.
- XC takes, for each spin, \\( n\_v^\sigma+\hat n^\sigma+\tilde n\_c/2 \\) in the augmented form and \\( n\_v^\sigma+\tilde n\_c/2 \\) in the separate form (their sum is \\( \tilde n \\) above, which already contains the core).
  On the atoms \\( n\_c/2 \\) is added to each spin. GGA needs \\( \nabla n^\uparrow\cdot\nabla n^\uparrow \\),
  \\( \nabla n^\uparrow\cdot\nabla n^\downarrow \\) and \\( \nabla n^\downarrow\cdot\nabla n^\downarrow \\), each including the core.
- \\( V\_{eff} \\), \\( V\_Q \\) and D depend on spin; q does not:

$$
D^{a\sigma}\_{ij}=\int V^\sigma\_Q\\,Q^a\_{ij}(\mathbf r-\mathbf R\_a)\\,d\mathbf r+D^{0,a}\_{ij}+\frac{\partial\Delta E\_a}{\partial\rho^{a\sigma}\_{ij}}
$$

## On-site evaluation

SIRIUS builds \\( n^1 \\) and \\( \tilde n^1 \\) on the radial mesh and solves the radial Poisson equation for each atom in each step. The Coulomb part is
quadratic in \\( \rho\_{ij} \\), so compute its coefficients once per species:

$$
\Delta E^{Coul} = A+\sum\_{ij}B\_{ij}\rho\_{ij}+\sum\_{ijkl}\rho\_{ij}C\_{ijkl}\rho\_{kl},\qquad
\frac{\partial\Delta E^{Coul}}{\partial\rho\_{ij}} = B\_{ij}+2\sum\_{kl}C\_{ijkl}\rho\_{kl}
$$

$$
C\_{ijkl}=\frac12\sum\_L\frac{4\pi}{2l+1}\Big[R^l(p\_{ijL},p\_{klL})-R^l(\tilde p\_{ijL},\tilde p\_{klL})\Big],\qquad
p\_{ijL}=G\_{ijL}\\,\phi\_i\phi\_j
$$

$$
\tilde p\_{ijL}=\begin{cases}G\_{ijL}\\,(\tilde\phi\_i\tilde\phi\_j+Q^l\_{ij})&\text{augmented}\\\\ G\_{ijL}\\,\tilde\phi\_i\tilde\phi\_j+\Delta\_{ijL}\\,g\_l&\text{separate}\end{cases}
$$

(\\( \Delta\_{ijL} \\) already contains \\( G\_{ijL} \\).)

$$
R^l(f,g)=\iint\frac{r\_<^{l}}{r\_>^{l+1}}f(r)g(r')\\,r^2r'^2\\,dr\\,dr'
$$

- With packed pairs (off-diagonal pairs counted twice) C is a symmetric matrix. For 18 projectors it is 171 × 171, shared by all atoms of the
  species, so the Coulomb part for all atoms is one matrix product.
- In the augmented form \\( A=0 \\) and \\( B=0 \\), because the Coulomb terms of core and nucleus are in \\( D^{ion} \\). XC keeps its core terms.
- In the separate form a program may store \\( B^{Coul}\_{ij}+\Delta T\_{ij}-\int\bar v\tilde\phi\_i\tilde\phi\_j \\) in place of B, because all three are linear. The comparison with the Poisson solution uses \\( B^{Coul} \\) alone.
- For magnetic systems the Coulomb part uses the total \\( \rho\_{ij} \\) only.

**Symmetry.** An angular grid need not be invariant under the operations of the crystal. Then D of equivalent atoms are not rotations of each other, and the reduction of the k mesh is not exact for the discrete H.
Therefore the angular grid of an atom is the union of the rotated grids (weights divided by their number) over the operations of the **start structure**. This grid is part of the definition of the discrete
energy: it is the same with and without reduction of the k mesh, and it is kept during displacements and strains, also when they remove the symmetry. It puts no constraint on the density.
When the cell changes, an operation W in fractional coordinates acts in space as \\( AWA^{-1} \\), which can differ from its action at the start. For the reduction of the k mesh an operation is kept only if this current
rotation also maps the angular grids (points and weights) onto each other; otherwise the full mesh is used. Test: a rigidly rotated cell with a nonspherical on-site density, H from reduced and full mesh. Lebedev grids are already
invariant for cubic axes, so only the missing rotations add points. If \\( \rho\_{ij} \\) of the atoms is symmetric under **all** operations that generated the grid, the same values follow with less work (after a loss of symmetry it is not, and the full grid is used): evaluate on one grid, then average D over equivalent atoms and rotations.
The energy is defined as the mean of the energies of the rotated grids, each with its own angular gradient; then the average of the derivatives is the derivative of this mean, also where the density is cut.
Tests, with a rotation that does not map the original grid onto itself: D and single applications of H agree between reduced and full mesh; forces by differences for a displacement that breaks the symmetry.

XC is not polynomial. Evaluate \\( n\_L(r) \\), sum over L at the points of a Lebedev grid, call the functional on all points of all atoms
of a species at once, and project the potential back:

$$
\frac{\partial E\_{xc}}{\partial\rho\_{ij}}=\sum\_L G\_{ijL}\int r^2dr\Big[\phi\_i\phi\_j\\,v^{AE}\_L(r)-(\tilde\phi\_i\tilde\phi\_j+\hat Q^l\_{ij})\\,v^{PS}\_L(r)\Big],
\qquad v\_L(r)=\sum\_\Omega w\_\Omega Y\_L(\Omega)v(r,\Omega)
$$

(\\( \hat Q=Q \\) in the augmented form and 0 in the separate form). For GGA the gradient has a radial and an angular part. The gradient of a term L contains L + 1 and L − 1: for a density up to \\( L\_{max} \\) the gradient needs \\( L\_{max}+1 \\), or it is evaluated directly at the
quadrature points. SIRIUS drops the part above \\( L\_{max} \\) (`spheric_function.hpp`), so that a species with only s channels has no gradient at all; its on-site GGA values are no reference, those of
Coulomb and LDA are. Test: an s-only density against radial quadrature. Furthermore derive the potential from
the discrete energy sum, so that energy and D agree to rounding and not only to grid error.

## Tests

- Coulomb energy from A, B, C against a direct radial Poisson solution, with pairs of l > 0. Derivatives alone do not detect a wrong angular factor.
- Finite differences: \\( \partial E/\partial\rho\_{ij} \\) for Coulomb and XC, every functional, both conventions, spin-polarized; also near \\( \rho=0 \\) with different
  all-electron and pseudo cores.
- \\( \tilde H\tilde\psi \\) is the derivative of the full energy (done for synthetic data in the script).
- For \\( \rho\_{ij} \\) of the reference atom (from `PP_OCCUPATIONS`), the on-site energies agree with those of the generator, where the file has them.
- A rotation in space, applied to \\( \rho\_{ij} \\) by the rotation matrices of the real harmonics within each l and without mixing radial channels, leaves \\( \Delta E \\) unchanged (up to the
  angular grid for XC).
- D and on-site energies against SIRIUS for one Si, one O and one transition-metal dataset.
