# Forces and stress

## Forces

At fixed coefficients and orthonormality with S, the force is the derivative of the Lagrangian
\\( E-\sum\_nf\_n\varepsilon\_n(\langle\tilde\psi\_n|\tilde S|\tilde\psi\_n\rangle-1) \\). Because the basis does not move there is no Pulay force.

$$
\mathbf F\_a = -\mathrm{Re}\sum\_{\mathbf G}(-i\mathbf G)e^{-i\mathbf G\cdot\mathbf R\_a}\Big[V\_Q^{\*}(\mathbf G)\\,\hat n\_a(\mathbf G)+V\_c^{\*}(\mathbf G)\\,\tilde n\_{c,a}(\mathbf G)+n\_X^{\*}(\mathbf G)\\,v\_a(\mathbf G)\Big]
$$

$$
\qquad-2\\,\mathrm{Re}\sum\_nf\_n\sum\_{ij}\frac{\partial P^{a\*}\_{in}}{\partial\mathbf R\_a}\left(D^a\_{ij}-\varepsilon\_nq^a\_{ij}\right)P^a\_{jn}\\;+\\;\mathbf F^{Ewald}\_a
$$

The atomic functions are the transforms without the phase, not divided by the cell volume.

| Symbol | Augmented | Separate |
|---|---|---|
| \\( \hat n\_a \\) | \\( \sum\_{ij}\rho^a\_{ij}Q\_{ij}(\mathbf G) \\) | \\( \sum\_LQ^a\_L\\,g\_L(\mathbf G) \\) |
| \\( V\_Q \\) | \\( V\_{eff} \\) | \\( V\_H[\tilde\rho] \\) |
| \\( V\_c \\) (acts on the smooth core) | \\( V\_{xc} \\) | \\( V\_{eff} \\) |
| \\( n\_X \\) | n | \\( \tilde n \\) |
| \\( v\_a \\) | \\( V\_{loc} \\) | \\( \bar v \\) |
| Ewald force | yes | no |

- The on-site energies need no term of their own; they act through D.
- With collinear spin the first and the last term are sums over \\( \sigma \\) with \\( V\_Q^\sigma,\hat n^\sigma,D^\sigma \\). The core sees the mean \\( (V\_{xc}^\uparrow+V\_{xc}^\downarrow)/2 \\). Using the mean potential for the
  augmentation charge loses a magnetic force.
- With incomplete self-consistency add the first-order correction \\( -\int(V\_{out}-V\_{in})\\,\partial n^{at}\_a/\partial\mathbf R\_a \\), with the
  superposed atomic density.
- Symmetrize, then remove the net force and report its size. It measures the XC grid error.

The script checks the formula against finite differences for both conventions, with a toy local functional and without the Ewald term.

## Stress

\\( \sigma\_{\alpha\beta}=\Omega^{-1}\\,\partial E/\partial\epsilon\_{\alpha\beta} \\) at fixed coefficients \\( c\_{n\mathbf G} \\). The terms, as in SIRIUS (`geometry/stress.cpp`):

| Term | Origin |
|---|---|
| Kinetic | \\( \mathbf k+\mathbf G \\) under strain |
| Hartree, local, Ewald | \\( G^2 \\), volume, radial transforms |
| XC | volume; gradient terms of GGA |
| Smooth core | derivative of \\( \tilde n\_c(G) \\) |
| Nonlocal | strain derivative of the projectors, with \\( D-\varepsilon q \\) |
| Augmentation | strain derivative of \\( Q\_{ij}(\mathbf G) \\) in \\( V\_Q \\) |

\\( \Delta E\_a \\) depends on the strain only through \\( \rho\_{ij} \\), so it adds nothing beyond D. [Open]: the explicit formulas are to be written with a
numerical check like the one for forces.

The stress belongs to a fixed set of plane waves. For cell relaxation the basis set is kept during the run, and a final SCF with a new basis gives the
remaining cutoff error.

## Tests

- Total force and stress: finite differences of the **total** free energy, converged again at each displacement, at fixed smearing and electron number. Both conventions, spin-polarized
  with unequal moments, GGA, low-symmetry cell. Strains keep the set of plane waves.
- Sum rules: net force zero up to the grid error; symmetric stress.
- Single terms: finite differences at **frozen** coefficients, occupations and eigenvalues, including the term \\( -f\_n\varepsilon\_n\partial\tilde S \\). A term of a reconverged calculation has no such
  derivative of its own, because the response of the states cancels only in the total.
