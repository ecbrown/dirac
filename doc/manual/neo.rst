:orphan:

Nuclear-electronic Hartree-Fock
===============================

The optional **NEO** driver computes a time-reversal invariant electronic Slater
determinant coupled self-consistently to a Hartree product of distinguishable
hydrogen isotope orbitals. The basis centers are fixed in the laboratory frame.
Each quantum nucleus has its own normalized orbital and mass. The number of
electrons must be even for a closed shell, or one. The driver calculates
single-point energies for isolated molecules at zero external field. Energies
are in Hartree, distances in bohr, and masses in electron masses.

Build with ``-DENABLE_NEO=ON``. CMake needs Eigen 3.3 or later and the spinor
integrals in libcint (``Eigen3_DIR``, ``NEO_CINT_INCLUDE_DIR`` and
``NEO_CINT_LIBRARY``). Run with the regular ``pam --inp=... --mol=...`` command.
Use C1 symmetry, point nuclei (``**INTEGRALS .NUCMOD 1``), and the same nuclear
charge model in the reference calculation. Electronic angular functions are
spherical. Cartesian and spherical shells span the same space for s and p.

Choose the electronic Hamiltonian under **HAMILTONIAN**:

* ``.NONREL`` or ``.LEVY-LEBLOND`` gives nonrelativistic kinetic energy.
* ``.X2C`` selects the positive spectral subspace of the one-particle Dirac
  Hamiltonian in the potential of the classical nuclei. All interactions are
  evaluated in its lifted spinors, including electronic exchange and the
  Coulomb coupling to each quantum particle.
* The four-component option uses the Dirac-Coulomb Fock matrix with restricted
  kinetic balance. All LL and SS density pairings enter Coulomb and exchange.
  At every iteration the electrons occupy roots in the positive-energy branch.

The quantum nuclei use nonrelativistic kinetic energy in each electronic mode.
Their pair interaction is Coulomb repulsion. Quantizing a hydrogen atom removes
its classical point charge from the one-body potentials and the classical
repulsion sum.

The **NEO** section assigns the quantum centers. ``.QUANTUM`` takes the
one-based center index from DIRAC's C1 molecular input and the isotope mass.
Each following ``.SHELL`` supplies the angular momentum and positive exponent
of an uncontracted spherical Gaussian belonging to that center. Repeat
``.QUANTUM`` for each distinguishable nucleus. An optional ``.MODE`` value
(``LL``, ``X2C``, or ``4C``) checks agreement with the electronic Hamiltonian.
For LL calculations with an s/p electronic basis, ``.CARTNUC`` selects Cartesian
nuclear shells. Each d shell then contributes all six Cartesian monomials.
The scalar one- and two-particle integrals preserve the spin of each particle.

.. literalinclude:: ../../test/aim_neo_chronusq_parity/water.inp

Results
-------

The program prints the energy, each species' metric trace, and the largest
orthonormal-basis Fock commutator norm. Convergence requires an energy change
below 1e-11 Hartree and both the commutator norm and the change in density
below 1e-8. Every cycle prints one line with the cycle number, the energy and its change, the
largest commutator norm and density change, the time of the cycle and the time since the first
cycle, and the kind of step taken for each species (``damped`` or ``diis`` with the number of Fock
matrices used).

The first four cycles mix the old and the new density with weight one half. From the fifth cycle
the densities of all species (the electrons and every quantum nucleus) are rebuilt from a Pulay
DIIS extrapolation of the last Fock matrices (at most 8, ``.DIISSIZE``). The coefficients minimize
the norm of the commutator FPS - SPF in the orthonormal basis, summed over the species, and every
species extrapolates its own Fock matrix with the same coefficients. An ill-conditioned system
takes the damped step for that cycle. ``.NODIIS`` in the **NEO section selects the fixed mixing of
earlier versions for every cycle, which reproduces their cycle counts; the convergence criteria are
the same.

The three convergence tests can be set in the **NEO section: ``.ENERGYTOL`` (default 1e-11
Hartree), ``.RESIDUALTOL`` and ``.DENSITYTOL`` (default 1e-8), each followed by one number. Their
floors are set by rounding in the Fock matrix and in the orthogonalisation, and can lie above the
defaults for a heavy atom in an uncontracted basis (the energy of AuH is 1.8e4 Hartree, one unit in
its last place is 3.6e-12); the program prints the values in use before the first cycle. After every
cycle the densities that the next cycle starts from are written to ``NEO_DENSITY.DAT`` in the working
directory, and ``.READDENSITY`` starts a run from such a file (copy it into the scratch directory
with ``pam --put=<file>=NEO_DENSITY.DAT``), without the damped cycles. A file of another species
count or basis dimension is refused.

The driver caches shell quartets within the available DIRAC workspace
(``pam --mw``). For larger interactions, or when the NEO section specifies
``.DIRECT``, it recomputes one shell quartet at a time.

The native checkpoint stores the state in ``/result/wavefunctions/neo``.
A current, converged NEO state has ``active=1``. A subsequent calculation with
the same checkpoint clears this flag before processing its new geometry.
Real and imaginary parts of each density and overlap matrix are flattened
column first. Matrices are concatenated in species order, with the electrons
first, followed by quantum nuclei in deck order. Within a species, each shell
uses libcint's spherical spinors with kappa=0 when ``cartesian_spin_orbitals``
is zero. A value of one indicates libcint Cartesian monomial order with alpha
and beta spin adjacent within each monomial. Relativistic electronic states
store all large components followed by the small components in the same shell
order. The latter use :math:`(\sigma\cdot p)/(2c)` acting on the angular
spinors. X2C densities use the same lifted representation. ``centers`` and the
shell metadata, exponents and radial contraction coefficients, together with
the checkpoint molecular geometry, identify the full AO representation.
The one-particle Kramers partners have equal occupations in the stored
time-even density.

The ``aim_neo_chronusq_parity`` regression compares the nonrelativistic water
energy with a native ChronusQ NEO-RHF calculation using STO-3G and PROT-SP.
It compares HCN in STO-3G and Cartesian PB4-D with ChronusQ and openLOWDIN.
One- and two-electron analytic controls use one centered Gaussian per species.
Their Coulomb integrals and kinetic energies test LL, one-electron X2C and
four-component energies separately, including small-component pair repulsion.
The controls integrate particle counts
from the checkpoint density matrices and the overlap metric.

AIM export
----------

A converged state also fills ``/result/wavefunctions/neo/aim`` (see ``utils/DIRACschema.txt``). Its arrays rewrite every
orbital as unnormalized Cartesian primitives :math:`x^i y^j z^k e^{-\alpha r^2}`, the representation of the AIM files, and the
driver checks them before it stores them: the rewritten basis must reproduce the large and small blocks of the stored overlap
matrices of every species, the occupied spinors must be orthonormal and form time-reversed Kramers pairs, and the particle
numbers must follow. A failed check is reported as ``AIM export skipped`` and leaves ``aim/active`` at zero; the SCF result is
stored either way. The largest deviation found is printed (``NEO AIM export: ... largest self-check deviation``).

* The Cartesian components of a shell, the factor :math:`f_l` of libcint's integral kernels (:math:`0.28209\ldots` for s,
  :math:`0.48860\ldots` for p, 1 above) and the :math:`\kappa = 0` spinor transformation ``CINTc2s_ket_spinor_sf1`` (whose
  library signature is ``(kappa, l)``, the reverse of ``cint.h``) give the primitive coefficients of every large AO. The
  restricted-kinetic-balance small AO is :math:`(\boldsymbol\sigma\cdot\mathbf p/2c)` of its large partner, expanded on the
  :math:`l \pm 1` primitives, with the speed of light of the calculation (``**GENERAL .CVALUE`` reaches the checkpoint, the
  small component and the file).
* Levy-Leblond electrons are stored as scalar natural orbitals of the spin-summed density. X2C electrons are stored as the
  natural orbitals of the density of the two-component picture, :math:`R^{-1}` times the large block of the lifted
  spinors with the renormalization :math:`R = S^{-1/2}(S^{-1/2}\tilde S S^{-1/2})^{-1/2}S^{1/2}`: this is not
  :math:`\psi^\dagger\psi` of the lifted spinors, and AIM names it a two-component-picture density, not :math:`J^0`.
  Dirac-Coulomb electrons are stored as their occupied Kramers-paired spinors with large and small components, so that
  :math:`J_e^0 = \psi^\dagger\psi` is evaluated from the file.
* Every quantum nucleus is stored with its primitives and its spin-summed one-body density matrix in the particle-counting
  normalization.

``pam --wfx`` (or ``utils/dirac_to_expanded_wfx.py --h5 case.h5 --wfx case.wfx``) writes the ``.wfx``: the usual header, the
nuclei (a quantum hydrogen is listed with its charge, as the other hosts do), the electrons as above, and a
``<Non-BO Quantum Species>`` block with one ``<Quantum Species>`` per ``.QUANTUM`` record. The converter then recomputes the
electron count, the orthonormality and the nuclear counts with its own analytic primitive overlaps and stops if they differ.
The AIM HDF5 file of such a state is written by ``aim convert case.wfx case.aimh5``, which keeps the species. The descriptive
shell archive (``utils/AIM_NEO_BASIS_SHELL_ARCHIVE.md``) is written only with ``--neo-shell-archive``: its inner
``<Primitive Exponents>`` repeats a standard tag, and ``aim`` refuses a file in which that block appears twice. The native
writer ``src/prp/pga_wfx_export.F90`` is not reached by a NEO job, which skips the property module.

``aim mc case.wfx`` of AIM then partitions the multicomponent field :math:`\Gamma_{\mathrm{MC}}^{\mathrm{rel}} =
J_e^0 + (m_e/m_p)\rho_p` (Dirac-Coulomb electrons) or :math:`\Gamma_{\mathrm{MC}}` (Levy-Leblond) into its zero-flux basins.
The ``aim_neo_aim_export`` regression runs H2 with one quantum proton in all three modes and at three speeds of light and
checks the arrays, the file, and the :math:`c^{-2}` scaling of the energy lowering and of the small-component weight.

See `the nuclear Hartree-product equations <https://pubs.aip.org/aip/jcp/article/164/7/074103/3380084/Efficient-and-robust-optimization-of-nuclear-and>`_
and `the DIRAC discussion of X2C decoupling <https://www.diracprogram.org/doc/release-22/tutorials/two_component_hamiltonians/x2c_mol_loc.html>`_.
