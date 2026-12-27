# Conventions for comparison with Quantum ESPRESSO

Quantum ESPRESSO (QE) is the code most users of UPF datasets know. With the same dataset and settings, energies, forces, stress and eigenvalues
should be directly comparable. This chapter lists what must agree for that.

QE is GPL. The conventions come from its input documentation (`INPUT_PW`), the UPF documentation, papers and black-box runs, not from its source.
SIRIUS is a backend of QE and follows its conventions for UPF data, so most of them can be read there (BSD-3).

## Numbers

- The [augmented form](functional-onsite.md) of the functional is the default for UPF data.
- QE uses Ry for cutoffs and energies; this book uses Hartree.
- The total energy uses the same zero as QE. [Open]: which constant (core energy) QE adds for PAW datasets; settle it
  by comparing one isolated atom before absolute PAW energies are compared. Forces and energy differences do not see this constant.
- Compare at the same cutoffs, FFT grid sizes and k mesh, set explicitly, so that differences are not hidden in defaults.

| Quantity | Target difference at equal settings |
|---|---|
| Total energy | 0.01 mRy/atom |
| Energy differences (equation of state) | 0.001 mRy/atom |
| Forces | 0.01 mRy/bohr |
| Stress | 0.05 kbar |
| Eigenvalues (metals: relative to the Fermi level of the SCF mesh; insulators: relative to the highest occupied level of that mesh) | 0.1 meV |

These are first targets. [Open]: whether density thresholds in GGA and radial integration rules allow them for all species.
