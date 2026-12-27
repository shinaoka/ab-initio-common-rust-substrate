# Datasets

Reads standard pseudopotential files into one internal form. Everything after this module is independent of
the file format.

## Formats [Design]

| Format | Kind | Examples | Priority |
|---|---|---|---|
| UPF v2 | norm-conserving, ultrasoft, PAW | pslibrary, SSSP selection, GBRV, SG15, PseudoDojo | first |
| PAW-XML | PAW | GPAW setups, JTH tables | second |
| psp8 | norm-conserving (ONCV) | PseudoDojo | second |
| UPF v1 | the same as v2, older syntax | old QE files | third |

The crate [`upf`](https://crates.io/crates/upf) (0.1.1, MIT/Apache-2.0) already parses UPF text into typed structures.
[Open]: test it on pslibrary files before writing a parser of our own.

## UPF conventions [Convention]

Lengths in bohr, energies in Ry. The items marked ✓ were checked on
`Si.pbe-n-kjpaw_psl.1.0.0.UPF` with `tools/check_upf_conventions.py`; the others follow the SIRIUS reader.

| Element | Content | To internal form |
|---|---|---|
| `PP_R`, `PP_RAB` | \\( r\_i \\), \\( dr/di \\) ✓ | — |
| `PP_LOCAL` | \\( V\_{loc}(r) \\), tail \\( -2Z\_v/r \\) ✓ | × 1/2 |
| `PP_BETA.i` | \\( r\\,\tilde p\_i(r) \\) ✓, valid up to `cutoff_radius_index` | divide by r |
| `PP_DIJ` | \\( D^{ion}\_{ij} \\) in Ry | × 1/2 |
| `PP_Q` | \\( q\_{ij} = \int r^2 Q^{0}\_{ij} dr \\) ✓ | recompute and compare |
| `PP_QIJL.i.j.l` | \\( r^2 Q^{l}\_{ij}(r) \\) ✓, for \\( i \le j \\) | divide by \\( r^2 \\) |
| `PP_AEWFC.i`, `PP_PSWFC.i` in `PP_FULL_WFC` | \\( r\phi\_i \\), \\( r\tilde\phi\_i \\) ✓ | divide by r |
| `PP_NLCC`, `PP_AE_NLCC` | core densities \\( \tilde n\_c \\), \\( n\_c \\) (true densities, no \\( 4\pi r^2 \\)) ✓ | — |
| `PP_RHOATOM` | \\( 4\pi r^2 \rho\_{at}(r) \\) ✓ | divide by \\( 4\pi r^2 \\) |
| `PP_CHI.k` | \\( r\chi\_k(r) \\), start wavefunctions | divide by r |
| `PP_PAW core_energy` | core energy in Ry | × 1/2 |

Checked relations, which the reader also verifies for every file:

$$
\langle\tilde p\_i|\tilde\phi\_j\rangle = \delta\_{ij},\qquad
\int\_0^{r\_c} r^{l}\left[\phi\_i\phi\_j - \tilde\phi\_i\tilde\phi\_j - Q^{l}\_{ij}\right] r^2 dr = 0,\qquad
q\_{ij} = \langle\phi\_i|\phi\_j\rangle-\langle\tilde\phi\_i|\tilde\phi\_j\rangle .
$$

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

## Internal form [Design]

```rust
pub struct Species {
    pub symbol: String, pub z: f64, pub z_valence: f64,
    pub grid: RadialGrid,               // r and dr/di, no assumption on the formula
    pub projectors: Vec<Channel>,       // l, optional j, radial function
    pub local: LocalPart,               // Ionic { v_loc } | Zero { v_bar }
    pub core: CoreDensity,              // smooth, and all-electron for PAW
    pub augmentation: Augmentation,     // None | Pairwise { q_ijl } | Shape { g_l, delta_ijl }
    pub paw: Option<PartialWaves>,      // phi, phi~, bare matrix, constants
    pub convention: Convention,         // Augmented | Separate (functional-onsite.md)
    pub xc: XcLabel, pub atomic_guess: AtomicGuess, pub provenance: Provenance,
}
```

- Hartree units, true radial functions, real spherical harmonics in the [common order](../../../conventions/notation.md).
- `Shape` is kept separate from `Pairwise` for speed: one function per L instead of one per projector pair.
- The functional of the file is compared with the requested one; a difference is an error unless overridden.
- `provenance` holds the file hash, and goes into every output.

## Licences

pslibrary is GPL-2.0 (GitHub repository, December 2026). Reading a file at run time does not affect the licence of the code, but the
files are not bundled or used as committed fixtures without a decision. Tests download them by URL and hash, or
use synthetic datasets. [Open]: terms of PseudoDojo, JTH, GBRV and GPAW files. Generating our own datasets with a radial
solver remains an alternative.
