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
- With collinear spin the projector term is a sum over \\( \sigma \\) with \\( D^\sigma \\). In the augmented form the augmentation term is also a sum over \\( \sigma \\) with \\( V\_{eff}^\sigma,\hat n^\sigma \\); using the
  mean potential there loses a magnetic force. In the separate form the **total** compensation charge, with its fixed monopole, is contracted once with \\( V\_H \\).
- The smooth core sees the XC potential averaged over spin, \\( (V\_{xc}^\uparrow+V\_{xc}^\downarrow)/2 \\), and in the separate form also \\( V\_H+\bar v \\), as in the table.

## Stress

\\( \sigma\_{\alpha\beta}=\Omega^{-1}\\,\partial E/\partial\epsilon\_{\alpha\beta} \\) for the total free energy E of the converged states. At a stationary point it equals the derivative of the constrained
functional \\( E-\sum\_nf\_n\varepsilon\_n(\langle\tilde\psi\_n|\tilde S|\tilde\psi\_n\rangle-1) \\) at fixed coefficients \\( c\_{n\mathbf G} \\), occupations and eigenvalues; the derivative of E alone at fixed coefficients lacks the term of the overlap. The terms, as in SIRIUS (`geometry/stress.cpp`):

| Term | Origin |
|---|---|
| Kinetic | \\( \mathbf k+\mathbf G \\) under strain |
| Hartree, local, Ewald | \\( G^2 \\), volume, radial transforms |
| XC | volume; gradient terms of GGA, with spin also the mixed term of \\( \nabla n^\uparrow\cdot\nabla n^\downarrow \\) |
| Smooth core | derivative of \\( \tilde n\_c(G) \\) |
| Nonlocal | strain derivative of the projectors, with \\( D-\varepsilon q \\) |
| Augmentation | strain derivative of the complete charge \\( \hat n\_{\mathbf G} \\) of the table above in \\( V\_Q \\), at fixed fractional positions and \\( \rho\_{ij} \\). In the separate form this includes the fixed monopole. The factor \\( 1/\Omega \\) is counted once |

\\( \Delta E\_a \\) depends on the strain only through \\( \rho\_{ij} \\), so it adds nothing beyond D. [Open]: the explicit formulas are to be written with a
numerical check like the one for forces.

QE prints the stress with the opposite sign (positive: compression) and in kbar and Ry/bohr³; its numbers are converted when they are read in.

The stress belongs to a fixed set of plane waves. At an external pressure p the cell minimizes \\( F+p\Omega \\), i.e. it drives \\( \sigma\_{\alpha\beta}+p\\,\delta\_{\alpha\beta} \\) to zero (positive σ: tension). The on-site terms assume that the augmentation spheres of neighbouring atoms, including periodic images, do not overlap much. Finite differences do not show a violation, so relaxation checks the
distances and warns. A strain can split a star of k points. Then the representative no longer stands for all of them: the calculation uses the full mesh of the start, each point with its own fixed G list, or creates the missing points
from the operations of the start structure. An optimizer that uses coordinates \\( \mathbf q=F^{-1}\mathbf r \\), \\( F=AA\_0^{-1} \\), needs the gradient \\( \partial E/\partial\mathbf q=-F^T\mathbf f \\) for Cartesian forces f. `vcsqnm/periodic_optimizer.hpp` in SIRIUS uses
\\( -F\mathbf f \\), which is right only for symmetric F. 
**Cell gradient.** Define the derivative of the discrete energy for a general deformation, \\( \delta E=\Omega\sum\_{ij}\sigma^{full}\_{ij}(\delta F\\,F^{-1})\_{ij} \\), with all nine components. With angular grids fixed in space it has a small
antisymmetric part, because a rotation of a nonspherical on-site density against the grid changes the discrete XC energy. The reported stress σ is the symmetric part. The optimizer uses **symmetric** F (six coordinates, no rigid rotation), with
the gradient \\( \mathrm{sym}[\Omega(\sigma^{full}+p)F^{-1}] \\) of \\( E+p\Omega \\): the antisymmetric part enters here once F differs from 1. SIRIUS varies nine components, and its `calc_lattice_derivatices` returns minus the given
stress times \\( \Omega A^{-T} \\), with the sign changed by the caller. The optimizer stops by **this** gradient, scaled to the units of stress, not by the reported \\( \sigma+p \\): away from \\( F=1 \\) one can vanish without the
other. The physical condition on \\( \sigma+p \\) is tested in the fresh calculation, where \\( F=1 \\); if only that test fails, a finer angular grid is needed. Tests: the decision to stop at \\( F=\mathrm{diag}(s,t,1) \\), \\( s\ne t \\), with an
antisymmetric part; directional derivative of \\( E+p\Omega \\) in the coordinates of the optimizer, at a sheared cell with nonzero forces and general orientation; the
antisymmetric part decreases with a finer angular grid; with positive pressure and no other stress the first step shrinks the cell.

For cell relaxation the basis set is kept during the run, and a final SCF with a new basis at the
same cutoff shows the effect of the basis change. The end of a relaxation is a fresh calculation from the **written** final structure, with a new
basis and a new angular grid of the on-site XC. It is judged in the degrees of freedom that were relaxed: the forces on movable atoms, and \\( \sigma+p \\) only if the cell was relaxed (with a fixed cell the stress is
reported and can be large). A k list given by representatives is written out as the full mesh. If they exceed the tolerance, the relaxation continues with these new discretizations. Test: a compressed crystal without
forces ends a fixed-cell relaxation at once, and does not end a cell relaxation.
Before the files are written, both FFT boxes are checked against the spheres of the final cell at the same cutoff: after an expansion an explicit box can be too small. It is then enlarged with a message, or, if the user
fixed the size, the run ends with an error and not as converged. A restart from a checkpoint keeps the old ones. For magnetic systems the
moments on the atoms of the fresh calculation must agree with those at the end of the relaxation; if not, this is reported, and the relaxation is not called verified: the fresh run is repeated from the moments of the end, or the
relaxation goes on from the new state. It does **not** show the cutoff error: that needs the stress at the same geometry with a higher cutoff.

## Irreducible k points

The sum over irreducible k points with weights is right for scalars only. Forces and stress from it must be averaged over the operations of the group used for the reduction: with the permutation of the
atoms and the rotation of the vector for forces, with the rotation of both indices for the stress. Test: reduced against full mesh, with nonzero forces on equivalent atoms and an anisotropic
contribution of a single k point.

## Tests

- The tests with reconverged energies are required for the augmented form. The separate form is tested at frozen states until a program has an SCF for it.
- Total force and stress: finite differences of the **total** free energy, converged again at each displacement, at fixed smearing and electron number. Both conventions, spin-polarized
  with unequal moments, GGA, low-symmetry cell. Strains keep the set of plane waves.
- The check program detects an exchange of the two core potentials (V_xc and V_eff in the row of V_c). Port this negative test.
- Sum rules: net force zero up to the grid error; stress symmetric up to the error of the angular grid.
- An energy term has contributions in several terms of the force: at frozen coefficients an atom moves both its augmentation charge and, through the projectors, \\( \rho\_{ij} \\). Compare the difference of one energy term with
  the **sum** of its parts, or vary the arguments one at a time (phases at fixed \\( \rho\_{ij} \\), then projectors at fixed charges). The same holds for strain.
- Single terms: finite differences at **frozen** coefficients, occupations and eigenvalues, including the term \\( -f\_n\varepsilon\_n\partial\tilde S \\). A term of a reconverged calculation has no such
  derivative of its own, because the response of the states cancels only in the total.
