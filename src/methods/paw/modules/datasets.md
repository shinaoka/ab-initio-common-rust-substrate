# Datasets

What the standard pseudopotential files contain and how it maps to the quantities of the formulation. After this step nothing depends on
the file format.

## Formats [Design]

| Format | Kind | Examples | Priority |
|---|---|---|---|
| UPF v2 | norm-conserving, ultrasoft, PAW | pslibrary, SSSP selection, GBRV, SG15, PseudoDojo | first |
| PAW-XML | PAW | GPAW setups, JTH tables | second |
| psp8 | norm-conserving (ONCV) | PseudoDojo | second |
| UPF v1 | the same as v2, older syntax | old QE files | third |

## UPF conventions [Convention]

Lengths in bohr, energies in Ry. The items marked ✓ were checked on
`Si.pbe-n-kjpaw_psl.1.0.0.UPF` with `tools/check_upf_conventions.py`; the others follow the SIRIUS reader.

| Element | Content | To internal form |
|---|---|---|
| `PP_R`, `PP_RAB` | \\( r\_i \\), \\( dr/di \\) ✓ | — |
| `PP_LOCAL` | \\( V\_{loc}(r) \\), tail \\( -2Z\_v/r \\) ✓ | × 1/2 |
| `PP_BETA.i` | \\( r\\,\tilde p\_i(r) \\) ✓, valid up to `cutoff_radius_index` | divide by r |
| `PP_DIJ` | \\( D^{ion}\_{ij} \\) in Ry, for pairs of radial projectors a, b | × 1/2; between (a l m) and (b l' m') times \\( \delta\_{ll'}\delta\_{mm'} \\) |
| `PP_Q` | \\( q\_{ij} = \int r^2 Q^{0}\_{ij} dr \\) ✓ | recompute and compare; the same δ in l and m, no factor |
| `PP_QIJL.i.j.l` | \\( r^2 Q^{l}\_{ij}(r) \\) ✓, for \\( i \le j \\) | divide by \\( r^2 \\) |
| `PP_AEWFC.i`, `PP_PSWFC.i` in `PP_FULL_WFC` | \\( r\phi\_i \\), \\( r\tilde\phi\_i \\) ✓ | divide by r |
| `PP_NLCC`, `PP_AE_NLCC` | core densities \\( \tilde n\_c \\), \\( n\_c \\) (true densities, no \\( 4\pi r^2 \\)) ✓ | — |
| `PP_RHOATOM` | \\( 4\pi r^2 \rho\_{at}(r) \\) ✓ | divide by \\( 4\pi r^2 \\) |
| `PP_CHI.k` | \\( r\chi\_k(r) \\), start wavefunctions | divide by r |
| `PP_PAW core_energy` | core energy in Ry | × 1/2 |
| `PP_OCCUPATIONS` in `PP_PAW` | occupation of each projector channel in the reference atom, summed over m; not the occupations of `PP_CHI` | divide by 2l+1 for each m |

Checked relations. They hold for PAW files, which contain the partial waves:

$$
\langle\tilde p\_i|\tilde\phi\_j\rangle = \delta\_{ij},\qquad
\int\_0^{r\_c} r^{l}\left[\phi\_i\phi\_j - \tilde\phi\_i\tilde\phi\_j - Q^{l}\_{ij}\right] r^2 dr = 0,\qquad
q\_{ij} = \langle\phi\_i|\phi\_j\rangle-\langle\tilde\phi\_i|\tilde\phi\_j\rangle .
$$

The checks a reader can make depend on the kind. For ultrasoft files, which may lack the partial waves, only the integral of \\( Q^0\_{ij} \\) against `PP_Q`, for \\( l\_i=l\_j \\).
For norm-conserving files neither; `PP_CHI` is a trial orbital and not dual to the projectors. Channels l of \\( Q^l\_{ij} \\) exist only for \\( |l\_i-l\_j|\le l\le l\_i+l\_j \\), \\( l+l\_i+l\_j \\) even.

[Design] Tail check for `PP_LOCAL`: with \\( \delta = |r V\_{loc}(r) + 2Z\_v| \\) in Ry·bohr, evaluated at the first radial grid point with \\( r \ge 8 \\) bohr, or at the last grid point if the grid ends earlier:

| \\( \delta \\) (Ry·bohr) | Reader |
|---|---|
| \\( \delta > 10^{-3} \\) | error: wrong unit, wrong valence charge or no Coulomb tail |
| \\( 10^{-6} < \delta \le 10^{-3} \\) | warning stating \\( \delta \\), the radius and the file; the file is read |
| \\( \delta \le 10^{-6} \\) | accepted |

A file in the wrong unit gives \\( \delta \ge 1 \\), so \\( 10^{-3} \\) catches unit mistakes while accepting files whose tail has not reached \\( 10^{-6} \\) at the check radius (for example grids ending before 8 bohr); how much a remaining tail changes the energy is determined by comparison with the reference programs on the same file, not by this check. The stricter \\( 10^{-6} \\) bound in `tools/check_upf_conventions.py` is specific to `Si.pbe-n-kjpaw_psl.1.0.0.UPF` to verify its Ry unit, not a requirement on datasets.

`PP_NLCC` is used only if the header has `core_correction="true"`. Some files contain a nonzero array with the flag off; the flag wins, with a warning.

A `cutoff_radius_index` of 0 for a projector means "not given", not "empty": the whole array is used, without trailing zeros (as in SIRIUS).

A radial grid may start at exactly r = 0. The divisions by r and r² in the table then use the limit from the points with r > 0, or the integrals are done directly with the stored weighted functions.
Test: a file with zero origin.

The cutoff index of the projectors and `cutoff_r_index` of `PP_AUGMENTATION` can differ. The second one bounds the one-center integrals; the first only the projectors.

Fully relativistic files: the occupations of `PP_OCCUPATIONS` are totals of a channel (l, j) with 2j + 1 states, and duality is checked within a block (l, j) only. The rule with 2l + 1 is for scalar data. The scalar
solver rejects such files.

Points where files differ: `PP_BETA` arrays have a cutoff index that may be 0; `PP_QIJL` exists only with
`q_with_l="true"`, older ultrasoft files store `PP_QIJ` with polynomial coefficients near the origin; numbers may use the
Fortran exponent `D`; attributes contain padding blanks; the element name may be padded.

## PAW-XML conventions [Public]

From the [public specification](https://esl.cecam.org/en/data/paw-xml/) (version 0.7). Hartree and bohr.

- Densities and the zero potential are stored as the coefficient of \\( Y\_{00} \\): multiply by \\( 1/\sqrt{4\pi} \\).
- Radial grids are given by a formula (`eq`) and an index range; each function names its grid.
- The compensation charge is \\( g\_l(r) \propto r^l k(r) \\) with `shape_function` type `gauss`, `sinc`, `exp`, `bessel`, or numeric.
- `kinetic_energy_differences` are \\( \Delta T\_{ij} = \langle\phi\_i|T|\phi\_j\rangle-\langle\tilde\phi\_i|T|\tilde\phi\_j\rangle \\).
- The local potential is the `zero_potential` \\( \bar v \\); optionally the ionic potential of Kresse–Joubert type.
- [Open]: the text does not say whether partial waves are stored as \\( \phi \\) or \\( r\phi \\). Decide with
  \\( \langle\tilde p\_i|\tilde\phi\_j\rangle=\delta\_{ij} \\) when reading.

## Quantities needed by the formulation

| Quantity | Norm-conserving | Ultrasoft | PAW |
|---|---|---|---|
| Projectors | any number, also none (purely local) | yes | yes |
| \\( D^{ion}\_{ij} \\), ionic local potential | yes (\\( D^{ion} \\) empty without projectors) | yes | augmented convention only |
| Zero potential \\( \bar v \\), kinetic differences \\( \Delta T\_{ij} \\) | — | — | separate convention only |
| Smooth core | if present | if present | yes |
| \\( Q^l\_{ij}(r) \\) or \\( g\_l(r),\Delta\_{ijL} \\) | — | yes | yes |
| \\( \phi\_i,\tilde\phi\_i \\), all-electron core | — | — | yes |
| Convention (augmented or separate) | — | augmented | from the format |
| Label of the functional, start density | yes | yes | yes |
| Start orbitals | optional | optional | optional |

- Hartree units, true radial functions (not multiplied by r), real spherical harmonics in the [common order](../../../conventions/notation.md).
- The functional of the file must be the one used in the calculation; a difference is an error unless the user overrides it.
- Results carry the identity (hash) of the file.

## Licences

pslibrary is GPL-2.0 (GitHub repository, December 2026). Reading a file at run time does not affect the licence of the code, but the
files are not bundled or used as committed fixtures without a decision. Tests download them by URL and hash, or
use synthetic datasets. [Open]: terms of PseudoDojo, JTH, GBRV and GPAW files. Generating our own datasets with a radial
solver remains an alternative.

The factors \\( \delta\_{ll'}\delta\_{mm'} \\) belong to the ionic part and to q of a scalar dataset only. The complete D has elements between different m from the potential. Test: two radial p channels with an off-diagonal
`PP_DIJ`, first with the ionic part alone, then with a nonspherical potential.
