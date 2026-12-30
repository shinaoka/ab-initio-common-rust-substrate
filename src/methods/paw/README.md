# PAW family (plane waves)

Formulation of a plane-wave method for PAW, ultrasoft and norm-conserving pseudopotentials: energy functional, Hamiltonian,
SCF algorithms, forces, stress and maximally localized Wannier functions. The three kinds of data are **one set of equations**; norm-conserving and
ultrasoft data are the cases in which terms are absent ([table](modules/functional-onsite.md)).

The chapters contain equations, conventions, algorithms and the tests that decide correctness. This includes what an operation computes when the
wavefunctions are divided over processes. They do not contain the design of a program: crates, memory layouts, communication, threads, tuning and
plans belong to the implementation. The implementation built from these chapters is tenro (tenro-rs).

## Chapters

| Chapter | Content | Status |
|---|---|---|
| [Datasets](modules/datasets.md) | UPF, PAW-XML, psp8; one internal form | First draft; UPF checked on one pslibrary file |
| [Energy functional and on-site terms](modules/functional-onsite.md) | Two conventions, D and q, on-site tensors | First draft; checked numerically with two spins and a local model functional |
| [Hamiltonian and density](modules/hamiltonian-density.md) | Plane waves, H and S, augmentation charge, potentials | First draft |
| [Eigensolver and SCF](modules/eigensolver-scf.md) | Block Davidson, occupations, mixing, loop | First draft |
| [Operations on divided wavefunctions](modules/distributed-operations.md) | Which sums cross a division over G vectors and bands; tests | First draft; identities checked numerically |
| [Forces and stress](modules/forces-stress.md) | Force formula, stress terms | Forces checked numerically with two spins; stress terms only listed |
| [Wannier functions](modules/wannier.md) | PAW overlaps, MLWF, interpolation | First draft; overlaps checked numerically |
| [Comparison with QE](modules/qe-conventions.md) | Conventions that must agree, targets, how it is tested without reading QE | First draft |

Checks: `tools/check_paw_design.py` (equations, synthetic data), `tools/check_distributed_operations.py` (divided wavefunctions) and
`tools/check_upf_conventions.py` (UPF conventions on a real file).

## References

- SIRIUS (BSD-3-Clause), commit 035af6f: source of ported kernels, and component-level oracle.
- SpFFT, SPLA, COSTA (BSD-3-Clause): sphere FFT, products and change of division of distributed matrices; may be read and ported.
- DFTK.jl, Wannier.jl (MIT); NWChem `nwpw/paw` (ECL-2.0): may be read.
- Qbox (GPL-2.0): papers and manuals only.
- Quantum ESPRESSO, ABINIT, GPAW, libPAW, atompaw (GPL) and Wannier90 (LGPL-2.1): papers, manuals and
  black-box runs only. Their source is not read by implementers.

See [Prior art](../../substrate/prior-art.md) and [Licensing](../../process/license.md).

## [Open]

- Which datasets may be redistributed as test fixtures ([Datasets](modules/datasets.md)).
