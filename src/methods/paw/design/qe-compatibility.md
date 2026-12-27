# QE compatibility [Design]

Quantum ESPRESSO (QE) is the code most users of UPF datasets know. Compatibility means four things, in this order.

| Level | Meaning |
|---|---|
| 1. Data | Reads the UPF files QE reads: norm-conserving, ultrasoft and PAW, scalar and fully relativistic |
| 2. Numbers | Same functional and definitions, so that energies, forces, stress and eigenvalues can be compared directly |
| 3. Input | Reads a documented subset of `pw.x` input; an unsupported keyword is an error, never ignored |
| 4. Files | Writes what common downstream tools need |

It does not mean a copy of the program: internal algorithms, parallel options and text output are our own.

## Clean room

QE is GPL. Implementers use its input documentation (`INPUT_PW`), the UPF documentation and papers, and run the
program as a black box. They do not read its source. SIRIUS is a backend of QE and follows its conventions
for UPF data, so most conventions can be read there (BSD-3).

## Numbers

- The [augmented form](../modules/functional-onsite.md) of the functional is the default for UPF data.
- Units at the interface follow QE: Ry for cutoffs and energies in the input. Internally Hartree.
- The total energy uses the same zero as QE. [Open]: which constant (core energy) QE adds for PAW datasets; settle it
  by comparing one isolated atom.
- Same cutoffs, FFT grid sizes and k mesh must be selectable explicitly, so that differences are not hidden in defaults.

| Quantity | Target difference at equal settings |
|---|---|
| Total energy | 0.01 mRy/atom |
| Energy differences (equation of state) | 0.001 mRy/atom |
| Forces | 0.01 mRy/bohr |
| Stress | 0.05 kbar |
| Eigenvalues (relative to the Fermi level) | 0.1 meV |

These are first targets. [Open]: whether density thresholds in GGA and radial integration rules allow them for all species.

## Input subset

| Part | First version |
|---|---|
| `&CONTROL` | `calculation` = `scf`, `nscf`, `bands`, `relax`, `vc-relax`; `prefix`, `outdir`, `pseudo_dir`, `tprnfor`, `tstress` |
| `&SYSTEM` | `ibrav` = 0 first; `nat`, `ntyp`, `ecutwfc`, `ecutrho`, `nbnd`, `occupations`, `smearing`, `degauss`, `nspin`, `starting_magnetization`, `tot_charge`, `nosym`, `noinv`, `nr1`–`nr3` |
| `&ELECTRONS` | `conv_thr`, `electron_maxstep`, `mixing_beta`, `mixing_ndim`, `diagonalization` = `david` |
| Cards | `ATOMIC_SPECIES`, `ATOMIC_POSITIONS`, `K_POINTS`, `CELL_PARAMETERS` |
| Later | `noncolin`, `lspinorb`, Hubbard card, hybrid functionals, the other `ibrav` values |

The library itself takes typed structures. The parser lives in `cli` and only fills them.

## Files

- `.mmn`, `.amn`, `.eig` and `.nnkp` files of Wannier90, read and written; `hr.dat` written.
- [Open]: whether to write the QE save directory (XML plus HDF5), which would open EPW and other post-processing codes.
