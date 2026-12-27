# Module structure [Design]

## What SIRIUS offers and what it does not

SIRIUS contains almost every algorithm needed here, under a permissive licence. Its module structure
cannot be taken over. Counting `#include` lines between the directories of `src` at commit 035af6f:

- 19 directories (`beta_projectors`, `context`, `core/fft`, `core/sf`, `core/sht`, `core/wf`, `density`,
  `dft`, `function3d`, `geometry`, `hamiltonian`, `hubbard`, `k_point`, `lapw`, `mixer`, `potential`,
  `radial`, `symmetry`, `unit_cell`) include each other in cycles. They hold about 71,000 of 110,000 lines
  (without the bundled JSON library).
- `Simulation_context` is the hub. `hamiltonian`, `potential` and `density` access it about 500 times each;
  options are read from it deep inside kernels.
- Outside the cycle: `core/la`, `core/mpi`, `core/acc`, `core/gpu_kernels`, `vcsqnm`. `radial`, `core/sf` and
  `core/sht` do not use the context, but are tied into the cycle by includes (`radial` and `unit_cell` include each other).

Cargo does not allow cyclic dependencies between crates, so a module-by-module port is not possible.
**Port functions and kernels; design the modules anew.** A ported function receives the numbers it needs
as arguments instead of a context.

| Taken from SIRIUS | Source | Change |
|---|---|---|
| G-vector columns and their distribution | `core/fft/gvec` | plain data; no FFT library handle |
| Real harmonics, Gaunt coefficients, derivatives | `core/sht`, `core/sf` | pure functions |
| Splines, radial integrals | `radial` | pure functions |
| Q(G) and its G-derivative; augmentation charge | `density/augmentation_operator`, `density/density.cpp` | on-site data passed in |
| Projectors, gradient, strain derivative | `beta_projectors` | one generator for value and derivatives |
| Davidson, residuals, preconditioner | `hamiltonian` | generic over a block operator; no context |
| On-site PAW potential | `potential/paw_potential.cpp` | Coulomb part replaced by precomputed tensors |
| Stabilized Anderson mixing | `mixer` | one flat vector with a metric |
| Force and stress terms | `geometry` | one function per term |
| Variable-cell optimizer | `vcsqnm` | check its own notice before porting |

The LAPW parts, the Fortran API and the Hubbard terms are not ported now.

## Crates

```text
 application      cli (pw.x-style input, output files)
                      │
 drivers          scf ─── bands ─── relax/md ─── wannier-pw (overlaps M, A)
                      │                                   │
 physics          hamiltonian  density  potential  forces │        wannier  (M, A, ε → U)
                      │           │        │         │    │           │
 PAW              onsite ── augmentation ── projectors ───┘           │
                      │                                               │
 data             dataset (UPF, PAW-XML, psp8)   radial   lattice (cell, k, symmetry)
                      │                                               │
 numerics         pw-grid (spheres, columns, layouts)   eigen   mixing│
                      │                                               │
 external         tenferro   pencil-rs   dlinalg-rs   threadteam   rsmpi-rt   xcx   moyo
```

| Crate | Contents | MPI | GPU |
|---|---|---|---|
| `radial` | grids, integrals, splines, Bessel transforms, harmonics, Gaunt | no | no |
| `dataset` | readers and one validated internal form | no | no |
| `lattice` | cell, k mesh, symmetry (on moyo), Ewald sum | no | no |
| `pw-grid` | G spheres, columns, maps to FFT boxes, distributions | yes | yes |
| `onsite` | on-site energies, D, q, tensors; batched over atoms of a species | no | yes |
| `projectors` | tabulated radial functions, projector blocks and derivatives | no | yes |
| `hamiltonian` | block application of H and S | yes | yes |
| `density` | valence density, occupation matrices, augmentation, symmetrization | yes | yes |
| `potential` | Hartree, local, XC (on xcx) | yes | yes |
| `eigen` | block Davidson and orthogonalization over an operator trait | yes | yes |
| `mixing` | Anderson/Pulay with a metric; preconditioners | yes | no |
| `forces` | force and stress terms | yes | yes |
| `scf` | loop, occupations, energies, state for restart | yes | yes |
| `wannier` | localization and interpolation from M, A, ε | no | no |
| `wannier-pw` | M and A from plane-wave PAW states | yes | yes |
| `cli` | input, output, scheduling of steps | yes | yes |

`radial`, `dataset`, `onsite` and `wannier` are useful to other codes. In particular `wannier` takes only
matrices, so an LCAO code can use the same solver with its own M and A
([LCAO formulas](../../lcao-openmx/modules/wannier-unfolding.md)).

## Rules

1. No global state and no context object. Options are read in `cli`/`scf` and passed as small structs.
2. Dependencies point down only. `onsite` does not know plane waves; `eigen` does not know PAW.
3. Data that depend only on the species, only on the structure, and on the SCF step are three different types.
   A structure step rebuilds the second, never the first.
4. Kernels take blocks (many bands, many atoms). There is no per-band or per-atom virtual call.
5. Work buffers are created by a `plan` step and reused. A kernel does not allocate.
6. Each crate is tested alone, with synthetic data where possible
   ([Testing strategy](../../../testing/strategy.md)).

## Main interfaces

```rust
/// Per-species data after reading; independent of the file format.
pub struct Species { /* datasets.md */ }

/// Precomputed on-site data of one species.
pub struct OnsiteKernel { /* a, b, c tensors, XC tables */ }
impl OnsiteKernel {
    /// Energies and dE/drho for a batch of atoms; rho is [pairs, spin, atoms].
    pub fn evaluate(&self, rho: BatchRef, xc: &XcSpec, out: &mut OnsiteOut, ws: &mut Workspace) -> Result<()>;
}

/// The only thing the eigensolver knows about the physics.
pub trait BlockOperator {
    /// hpsi = H psi and spsi = S psi for a block of bands of one or more k points.
    fn apply(&mut self, psi: BandBlock, hpsi: BandBlockMut, spsi: BandBlockMut) -> Result<()>;
    fn precondition(&self, eps: &[f64], res: BandBlockMut) -> Result<()>;
}

/// Method-independent Wannier input.
pub struct WannierInput { /* k mesh, b vectors, M(k,b), A(k), eigenvalues */ }
```

`BlockOperator` is used through a generic parameter. Its granularity is a block, so dynamic dispatch would
also cost nothing measurable, but the generic form keeps scalar types (f32/f64, real/complex) static.

## Order of work

The dependency graph gives the order. All crates of a wave can be written in parallel.

| Wave | Crates | Done when |
|---|---|---|
| 0 | FFT and projector prototype, CPU first, then one GPU | FFT variants and the time per H application measured; layouts fixed |
| 1 | `radial`, `dataset`, `lattice`, `pw-grid`, `eigen`, `mixing`, `wannier` | unit tests and synthetic checks pass |
| 2 | `onsite`, `projectors`, `potential`, `density`, `hamiltonian` | component values agree with SIRIUS |
| 3 | `scf`, `forces`, `cli` | energies agree with QE; forces and stress agree with finite differences |
| 4 | `bands`, `wannier-pw`, `relax` | spreads agree with Wannier90 run on QE output |
| 5 | spin-orbit, DFT+U, hybrids | gates of [Performance](performance.md) |
| Last, if needed | several GPUs: pencil-rs on device buffers | scaling measured against one GPU |

Waves 0 and 1 start together: the crates of wave 1 do not depend on the wavefunction layout, except `pw-grid` and `eigen`, which wait for it.
The CPU version of each kernel comes first and is the reference for the GPU version.
