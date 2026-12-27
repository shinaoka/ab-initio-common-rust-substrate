# PAW family (plane waves)

Implementation notes for a plane-wave PAW code in Rust: SCF, forces, stress, bands and
maximally localized Wannier functions, on CPUs (threads and MPI) and on one GPU. The code also covers ultrasoft and
norm-conserving pseudopotentials, which are special cases of the same equations.

## Goals

- **Speed first.** The code must not be slower than SIRIUS on the same hardware and input.
  The rules and the gates are in [Performance](design/performance.md).
- **QE compatible.** UPF datasets (pslibrary and others), a subset of `pw.x` input, and numbers that
  agree with Quantum ESPRESSO; see [QE compatibility](design/qe-compatibility.md).
- **Usable in parts.** Dataset readers, the on-site terms and the Wannier solver are libraries of their own.
- MIT/Apache-2.0 for new code. Crates that contain code ported from SIRIUS also carry BSD-3-Clause.

The main use is high-throughput total energies, forces and stress, e.g. training data for
machine-learned interatomic potentials.

## Chapters

| Chapter | Content | Status |
|---|---|---|
| [Module structure](design/architecture.md) | Why SIRIUS is ported by function and not by module; crates; interfaces | First draft |
| [Performance](design/performance.md) | Layouts, distribution, FFT, GPU, gates | First draft |
| [QE compatibility](design/qe-compatibility.md) | What is compatible, and how it is tested without reading QE | First draft |
| [Datasets](modules/datasets.md) | UPF, PAW-XML, psp8; one internal form | First draft; UPF checked on one pslibrary file |
| [Energy functional and on-site terms](modules/functional-onsite.md) | Two conventions, D and q, on-site tensors | First draft; checked numerically |
| [Hamiltonian and density](modules/hamiltonian-density.md) | Plane waves, H and S, augmentation charge, potentials | First draft |
| [Eigensolver and SCF](modules/eigensolver-scf.md) | Block Davidson, occupations, mixing, loop | First draft |
| [Forces and stress](modules/forces-stress.md) | Force formula, stress terms | Forces checked numerically; stress terms only listed |
| [Wannier functions](modules/wannier.md) | PAW overlaps, MLWF, interpolation | First draft; overlaps checked numerically |

Checks: `tools/check_paw_design.py` (equations, synthetic data) and
`tools/check_upf_conventions.py` (UPF conventions on a real file).

## References

- SIRIUS (BSD-3-Clause), commit 035af6f: source of ported kernels, and component-level oracle.
- DFTK.jl, Wannier.jl (MIT); NWChem `nwpw/paw` (ECL-2.0): may be read.
- Quantum ESPRESSO, ABINIT, GPAW, libPAW, atompaw (GPL) and Wannier90 (LGPL-2.1): papers, manuals and
  black-box runs only. Their source is not read by implementers.

See [Prior art](../../substrate/prior-art.md) and [Licensing](../../process/license.md).

## [Open]

- Name and repository of the implementation.
- Which datasets may be redistributed as test fixtures ([Datasets](modules/datasets.md)).
