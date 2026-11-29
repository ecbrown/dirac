:orphan:
 

star(KRMCSCF)

*2- and 4-component relativistic KR-MCSCF module*
=================================================
The original implementation written
by Joern Thyssen, Timo Fleig and Hans Joergen Aagaard Jensen,
parallelization and continuous improvement by Stefan Knecht and Hans
Joergen Aagaard Jensen. Linear symmetry adaptation by Stefan Knecht and Hans Joergen Aagaard Jensen.

For more details on the theory and actual implementation see :cite:`Jensen1996`, :cite:`Thyssen2004` , :cite:`Thyssen2008`, :cite:`Knecht2009`.


Mandatory keywords  under \*KRMCSCF
===================================

keyword(GAS SHELLS)

Specification of CI calculation with electron distribution in orbital (GAS) spaces. 
The first line contains the number of GA spaces to be used (1-7), 
followed by one line per GAS with a separation by a "/" of the min/max number of electrons in each GAS and the 
number of orbitals per fermion corep (either one (no inversion symmetry) or two (inversion
symmetry: *gerade* *ungerade*) entries per line). 

The first entry before the "/" gives the minimal number of accumulated (!) electrons
after consideration of this GAS, the second the corresponding maximum
number, separated by blanks. The minimum and maximum accumulated
occupations allow for a very flexible parameterization of the wave
function. All determinants fulfilling the occupation constraints will be
constructed. The second entry after the "/" gives  the 
number of orbitals per fermion corep. See also the open-shell input in :ref:`*SCF` which is similar to the syntax used
here. The design of a GAS scheme is non-trivial and should be motivated by the electronic structure of the system (e.g.
inner core, outer core, valence, virtual space). Sometimes it is useful to subdivide the valence space, for scientific reasons, or/and the
virtual space, for technical reasons (save core memory). See reference :cite:`Fleig2006a`,
pp. 27 for more details. 

Example for a CASSCF run with 10 electrons in 10 orbitals, also known as CAS(10,10):

::

    .GAS SHELLS
     1
     10 10 /  5  5

if all orbitals (fullMCSCF, feasible only for systems with 2-3 active electrons) should be included, use:

::

    .GAS SHELLS
     1
     2 2 / all


keyword(INACTIVE)

Inactive orbitals per fermion corep. *default*: all orbitals are active. The example below for a molecule with inversion
center marks the lowest 4 *gerade* and 2 *ungerade* orbitals as inactive, i.e. they are always kept doubly occupied in all determinants
of the CI expansion:

::

    .INACTIVE
     4 2

All remaining orbitals above the inactive + active space are considered as secondary orbitals, i.e. they are kept empty
in all determinants of the CI expansion. By default all orbital rotations between the inactive-active and active-secondary
space are included. 

Optional keywords under \*KRMCSCF
=================================

keyword(CI PROGRAM)

specifies the CI module behind KRMCSCF, choices are *LUCIAREL* and *GASCIP*. 
*Note*: GASCIP does not work with linear symmetry and for large-scale MCSCF (> :math:`1.0 \times 10^7` determinants) only
LUCIAREL can be used efficiently. *default*:

::

    .CI PROGRAM
    GASCIP

keyword(THRESH)

convergence threshold in the MCSCF gradient.
The present default value is quite tight and might be adapted if
one is only interested in MCSCF energies, e.g. :math:`1.e-03`. *default*:

::

    0.5e-05

keyword(SYMMETRY)

integer value giving the (boson/fermion) symmetry of the state to optimize on. *default*:

::

    1

If you run the calculation in **linear symmetry** you have to specify **2** :math:`\times \Omega` value
of the state to optimize on and use LUCIAREL as CI PROGRAM. The doubling stems from the fact
that we want to avoid non-integer input, e.g. in case of an odd number
of electrons we might have :math:`\Omega` = 1/2, 3/2, 5/2, etc. values and the
corresponding input for the :math:`\Omega` = 1/2 would then read as

::

    1

If we have a system with an even number of electrons and inversion
symmetry the input for an :math:`\Omega` = 2g state would read as

::

    4g

keyword(MAX MACRO)

integer value giving the maximum number of MACRO iterations in the MCSCF optimization. *default*:

::

    25

keyword(MAX MICRO)

integer value giving the maximum number of MICRO iterations in the MCSCF optimization. *default*:

::

    50

keyword(FROZEN)

specifies how many of the inactive orbitals for each fermion corep should be *frozen*, that is, not change during the KRMCSCF optimization.
The frozen orbitals are not included in 2-electron integral transformation, which saves some CPU time.
*default*: include all inactive orbital rotations.
*example:* Freeze the first two inactive orbitals in fermion corep 1 (*gerade*) and the first inactive orbital in fermion corep 2 (*ungerade*):

::

    .FROZEN
     2 1

keyword(DELETE)

delete occupied-secondary e-e rotations (rotations between
electronic-electronic spinors) in the gradient and Hessian calculation
specified by an orbital string of virtual (secondary) orbitals for each fermion corep.
*default*: include all active-secondary e-e rotations.
*example*: Delete all e-e rotations for secondary orbitals 20,21 and
22 in fermion corep 1 (*gerade*) and 24,25,26,27 and 28 in fermion corep 2 (*ungerade*):

::

    .DELETE
    20,21,22
    24..28

keyword(SKIPEE)

skip e-e rotations (rotations between electronic-electronic spinors) in the gradient and Hessian calculation. *default*: include e-e rotations.

keyword(WITHEP)

include e-p rotations (rotations between electronic-positronic spinors) in the gradient and Hessian calculation. *default*: skip e-p rotations.

keyword(SKIPEP)

skip e-p rotations (rotations between electronic-positronic spinors) in the gradient and Hessian calculation. *default*: skip e-p rotations.

keyword(MVOFAC)

generate modified inactive and virtual orbitals based on block-diagonalization of FC + "MVOFAC"\*FV.
The value does not change the MCSCF wave functions,
but the non-active orbitals for post-MCSCF calculations (e.g. \*LUCITA or \*KRCI) are modified.
*default*: MVOFAC = 1.0
*example*: Mimic Bauchschlicher's MVOs for HF-CI for the MCSCF wave function:

::

   .MVOFAC
   0.0

keyword(PRINT)

raise default print level to the given integer value. Please use with
care as you may get millions of output lines if you choose a too high value. *default*:

::

    .PRINT
     0

State-averaged KR-SA-GASSCF (ecbrown fork)
==========================================

.. note::

   This section documents additions in the ``ecbrown`` branch of DIRAC (commits
   ``e4f7db81d`` and ``a5177026d`` on top of ``v26.1-280``). They are not part of a
   DIRAC release.

The ``ecbrown`` branch adds a driver for multi-root, multi-symmetry, state-averaged
Kramers-restricted GASSCF (KR-SA-GASSCF), source ``src/krmc/krmc_sagasscf.F90``.
It is switched on by any of the keywords :ref:`KRMCSCF_.SAMCSCF`, :ref:`KRMCSCF_.CIROOTS`,
:ref:`KRMCSCF_.WSTATE`, :ref:`KRMCSCF_.KUMODE`, :ref:`KRMCSCF_.ZVECTOR` and
:ref:`KRMCSCF_.CVSROT` (:ref:`KRMCSCF_.NOZVEC` alone does not switch it on), and it then
replaces the macro iterations of the standard KR-MCSCF optimization:

#. The CI problem is solved for all requested roots with the GASCIP CI routines, in one
   *sector* per symmetry or in a single sector containing all symmetries (see
   :ref:`KRMCSCF_.CIROOTS`). A sector with at most 1500 determinants is diagonalized
   completely (any sector when a magnetic field is applied); larger sectors are solved
   iteratively (convergence threshold :math:`10^{-10}`, at most max(60, :ref:`OPTIMI_.MAX CI`)
   iterations).
#. The orbitals are optimized for the weighted average :math:`E_{\mathrm{SA}}=\sum_I w_I E_I`
   of the state energies with Newton steps based on the coupled orbital-CI Hessian of the state
   average, a trust radius and Levenberg-Marquardt damping. The iterations stop when the norm
   of the orbital gradient is at most :ref:`KRMCSCF_.THRESH` or after :ref:`KRMCSCF_.MAX MACRO`
   iterations; with ``.MAX MACRO`` equal to 0 only the CI problem is solved.
#. Unless :ref:`KRMCSCF_.NOZVEC` is given, the coupled-perturbed (Z-vector) equations of the
   state average are solved for every root. This gives Z-vector relaxed one-particle density
   matrices of every state in addition to the unrelaxed ones.
#. State expectation values and transition matrix elements of the electric dipole, orbital angular
   momentum and spin operators (and of :math:`c\boldsymbol{\alpha}` for 4-component Hamiltonians)
   are evaluated, and all results are written to CHECKPOINT.h5 (see :ref:`krsagasscf_checkpoint`).

The orbital spaces are defined as usual with :ref:`KRMCSCF_.INACTIVE` and
:ref:`KRMCSCF_.GAS SHELLS` (the input parser accepts up to 8 GAS spaces; the tests of the branch
use 1, 3 and 4). The driver uses the GASCIP CI routines, so keep the default
:ref:`KRMCSCF_.CI PROGRAM` ``GASCIP``; it was not tested with ``LUCIAREL``.

Example, adapted from ``utils/test_dirac_krgasscf.py``: the four lowest Kramers states
(:math:`^2\Pi_{3/2}` and :math:`^2\Pi_{1/2}`) of the OH radical with the Dirac-Coulomb Hamiltonian,
7 electrons in 5 active Kramers pairs, equal weights::

  **DIRAC
  .WAVE FUNCTION
  .PROPERTIES
  **HAMILTONIAN
  .LVCORR
  **WAVE FUNCTIONS
  .SCF
  .KRMCSCF
  *SCF
  .CLOSED SHELL
  8
  .OPEN SHELL
  1
  1/2
  *KRMCSCF
  .CI PROGRAM
  GASCIP
  .INACTIVE
  1
  .GAS SHELLS
  1
  7 7 / 5
  .CIROOTS
  -1 4
  .MAX MACRO
  30
  .THRESH
  1.0D-11
  **PROPERTIES
  .DIPOLE
  .WFX
  *END OF

keyword(SAMCSCF)

Switch on the KR-SA-GASSCF driver. An integer on the next line (optional) gives the total number
of roots, from 1 to 128; the roots are then taken from one sector that contains the determinants
of all symmetries, as with a symmetry index :math:`\le 0` in :ref:`KRMCSCF_.CIROOTS`. A next line
that starts with ``.``, ``*``, ``!`` or ``#`` is not read. Without a root count, and without
:ref:`KRMCSCF_.CIROOTS`, one root of symmetry :ref:`KRMCSCF_.SYMMETRY` is optimized.
*default*: standard KR-MCSCF optimization. *Example*:

::

    .SAMCSCF
     6

keyword(CIROOTS)

Roots of the KR-SA-GASSCF state average: a symmetry index ``isym`` and a number of roots
``nroots`` (1 to 128) on the next line. With ``isym`` :math:`\le 0` all symmetries are treated
in one sector and ``nroots`` is the total number of roots; this replaces any count given before.
With ``isym`` = 1, ..., 16 the roots are taken from the sector of that symmetry, and the keyword
can be repeated for several symmetries. The symmetry index is passed unchanged to GASCIP as the CI
symmetry, as :ref:`KRMCSCF_.SYMMETRY` is with the GASCIP CI program (the tests of the branch use 1 and 2
for OH in :math:`C_{2v}`); the syntax is that of :ref:`KRCI_.CIROOTS`. The total number of
roots must not exceed 128 (only the value on each line is checked). A sector with fewer
determinants than requested roots gets as many roots as it has determinants. Switches on the
KR-SA-GASSCF driver.

The roots are numbered sector by sector (increasing symmetry index) and by increasing energy
within a sector. This order is used by :ref:`KRMCSCF_.WSTATE`, in the output and on
CHECKPOINT.h5.

*Example*: four roots, all symmetries in one sector:

::

    .CIROOTS
    -1 4

*Example*: two roots of symmetry 1 and two of symmetry 2:

::

    .CIROOTS
    1 2
    .CIROOTS
    2 2

keyword(WSTATE)

Weights :math:`w_I` of the roots in the state average, one value per root in the order described
under :ref:`KRMCSCF_.CIROOTS`, read in free format (several lines are allowed). The keyword must
follow :ref:`KRMCSCF_.SAMCSCF` with a root count or :ref:`KRMCSCF_.CIROOTS`. The weights are
normalized to sum 1; their sum must be positive. Roots with weight zero are computed and analysed,
but do not enter the state average. Switches on the KR-SA-GASSCF driver. *default*: equal weights.
*Example*:

::

    .CIROOTS
    -1 4
    .WSTATE
    0.4 0.2 0.2 0.2

keyword(KUMODE)

Kramers-unrestricted mode: the active-space density matrices are not Kramers-symmetrized when
they are transformed to the quaternion form used by the orbital optimization. This mode is also
selected automatically when a magnetic field is applied (see ``PGA_DIRAC_BZ`` below). It is
recorded as ``ku_mode`` = 1 on CHECKPOINT.h5, and the output header shows
``Kramers-restricted:  F``. Switches on the KR-SA-GASSCF driver.
*Not exercised by the tests of the branch.*

keyword(ZVECTOR)

Solve the coupled-perturbed Z-vector equations and store the Z-vector relaxed density matrices.
This is already the default of the KR-SA-GASSCF driver; the keyword in addition switches the
driver on. *The keyword itself is not exercised by the tests of the branch (the default is).*

keyword(NOZVEC)

Skip the Z-vector equations. The "relaxed" density matrices on CHECKPOINT.h5 are then copies of
the unrelaxed ones, ``has_zvec`` is 0, the "relaxed" state dipole moments equal the unrelaxed
ones, and no ``ZVEC_RELAXED`` blocks are written to PGA-WFX-2.0 files. Does not switch on the
KR-SA-GASSCF driver by itself.

keyword(CVSROT)

Core-valence separation for core-hole states. The integer *k* on the next line removes the
non-redundant orbital rotations between the active orbitals of GAS spaces 1 to *k* and the
inactive orbitals, the secondary orbitals, and the active orbitals of GAS spaces *k*\ +1 to
:math:`N_{\mathrm{GAS}}` from the optimization, so that a core hole placed in the first GAS spaces
does not collapse variationally while the remaining orbitals relax. It has no effect unless
:math:`0 < k < N_{\mathrm{GAS}}`. The output reports the number of remaining rotations
(``CVS core-hole rotation filter``). Switches on the KR-SA-GASSCF driver.

*Example*, from ``utils/test_dirac_krgasscf.py``: Cl :math:`2p^{-1}\sigma^*` core-excited
states of HCl (STO-3G), with the Cl 1s and 2s spinors inactive and the Cl 2p spinors in GAS 1
holding one hole:

::

    .INACTIVE
    2
    .GAS SHELLS
    4
    5  5 / 3
    7  7 / 1
    13 13 / 3
    14 14 / 1
    .CVSROT
    1
    .CIROOTS
    -1 12

Environment variables of the KR-SA-GASSCF driver
------------------------------------------------

The variables are read by ``dirac.x``; export them in the shell that runs ``pam``.

``DIRAC_PGA_EXPORT_2RDM``
   If the value starts with ``1``, the state-specific active-space two-particle density matrices
   of all roots are stored on CHECKPOINT.h5 (see :ref:`krsagasscf_checkpoint`) and written to
   PGA-WFX-2.0 files (see :doc:`../pga_wfx`), and the output contains the line
   ``DIRAC_PGA_EXPORT_2RDM=1: exporting active 2-RDMs``. The export is skipped when there is at most
   one active Kramers pair or at most one active electron. Each root takes
   :math:`(2n_{\mathrm{act}})^4` complex numbers in memory and on the checkpoint file
   (:math:`n_{\mathrm{act}}` = number of active Kramers pairs), for example 2.6 MB per root for
   10 active Kramers pairs. *default*: not set, no export. *Example*::

     $ export DIRAC_PGA_EXPORT_2RDM=1
     $ pam --wfx --inp=sagas.inp --mol=LiH.mol

``PGA_KRYLOV_THRESH``
   Integer, default 200. If the number of non-redundant orbital rotation parameters (printed as
   ``Non-redundant quaternion orbital rotations``) exceeds this value and every sector is
   diagonalized completely, the Newton steps and the Z-vector equations are solved with a
   matrix-free block Krylov solver. Otherwise the full Hessian of the state average is built and
   diagonalized, which costs memory and time growing with the square and the cube of the number of
   parameters. *Not exercised by the tests of the branch.*

``PGA_DIRAC_BZ``
   External magnetic field :math:`B_z` in atomic units (a real number). It replaces the :math:`z`
   component of a field the driver finds among the ``XANGMOM``, ``YANGMOM`` and ``ZANGMOM``
   operators added with :ref:`HAMILTONIAN_.OPERATOR` (it takes :math:`B_k` as twice their
   factors). With a nonzero field the driver adds the Zeeman operator
   :math:`\hat{H}_Z=\frac{1}{2}\mathbf{B}\cdot(\hat{\mathbf{L}}+2\hat{\mathbf{S}})` to the
   one-electron part of the active-space CI Hamiltonian (not to the Fock matrices of the orbital
   optimization), uses complex CI coefficients, puts all symmetries into one sector, diagonalizes it
   completely whatever its size, and works in the Kramers-unrestricted mode. The field is stored as
   ``bfield`` on CHECKPOINT.h5. The tests of the branch use ``PGA_DIRAC_BZ=0.002`` for OH in
   :math:`C_2` symmetry; fields given only through ``.OPERATOR`` were not tested.

Output and files of the KR-SA-GASSCF driver
-------------------------------------------

The driver prints a header with the numbers of GAS spaces, inactive and active Kramers pairs, active
electrons and roots, the size of every sector (``NDET``, ``NROOTS``) and the number of orbital
rotation parameters, and then one line per macro iteration, for example::

  [KR-SA-GASSCF] Iter   3  E_SA =      -7.783415316099  ||g_orb|| =   1.105E-06  |E_CI-E_DM| =   8.88E-15

At the end it prints the state-averaged energy, the energy of every root and the :math:`z`
component of the state dipole moments without and with Z-vector relaxation::

  Converged KR-SA-GASSCF Ensemble Energy :      -7.78341531609994   (||g_orb|| =   5.374E-12
    Root   1 (sym=  1, w=  0.250000) : E =      -7.84544744597583
    ...
  * State-Specific Electric Dipole Moments (a.u., Total = Elec + Nuc):
    State         mu_z (CI_UNRELAXED)         mu_z (ZVEC_RELAXED)
        1       -1.035032536243948E+00       -1.695114442022809E+00

The usual final KR-MCSCF output and the export of the one-particle density of the standard driver
are skipped. The KRMCSCF restart file receives the final orbitals and, if it fits the length of the
standard CI vector, the CI vector of the first root of the first sector; the file MCDENS receives the
state-averaged active one-particle density.

On CHECKPOINT.h5 the driver writes the group ``/result/krmcscf_sagasscf`` (see
:ref:`krsagasscf_checkpoint`). It also **overwrites** ``/result/wavefunctions/scf/energy`` with the
state-averaged energy and ``/result/wavefunctions/scf/mobasis/orbitals`` (in two-component runs also
``.../x2c_mobasis/mobasis/orbitals``) with the final KR-SA-GASSCF orbitals, so that later modules
and the PGA-WFX-2.0 export use them; the orbital energies on the file are not changed.

Limitations of the KR-SA-GASSCF driver
--------------------------------------

* The limits of GASCIP apply: at most 64 active Kramers pairs and no linear symmetry.
* The driver itself contains no OpenMP directives or MPI calls; parallelism comes only from the DIRAC routines
  it calls (e.g. the integral transformation) and from threaded BLAS/LAPACK. Runs with ``--mpi`` were not checked.
* At most 128 roots in total, symmetry indices up to 16.
* The determinants of a sector are generated into buffers for :math:`s=\max(4096, 2^{\min(20,\,n_{\mathrm{act}}+2)})`
  strings and :math:`\max(16384, 4s)` determinants (at most 2 000 000 strings and 4 000 000
  determinants); a larger space stops the run with ``ERROR in GASCIP_GENDET``.
* For sectors with more than 1500 determinants (without magnetic field) the orbital-CI coupling
  terms of the Hessian and the CI contribution to the Z-vector relaxed density matrices are left
  out, and the Krylov solver is not used. The relaxed density matrices are then incomplete.
* Transition density matrices are only formed between roots of the same sector, and only for the
  first 6 root pairs when there are more than 60 electronic spinors.
* Matrix elements of :math:`c\boldsymbol{\alpha}` are only evaluated for 4-component Hamiltonians
  (not with X2C, other two-component Hamiltonians or Levy-Leblond).
* The line ``Converged KR-SA-GASSCF Ensemble Energy`` is also printed when :ref:`KRMCSCF_.MAX MACRO`
  is reached without convergence; check ``||g_orb||`` (dataset ``gnorm``).
* In the KR-SA-GASSCF runs checked for this documentation, the C1 occupations on CHECKPOINT.h5 and
  the standard (scalar) part of the native ``DIRAC.wfx`` contained the SCF occupations, not the
  state-averaged ones; see :doc:`../pga_wfx`.

Verification status: the 2-RDM export was run for this documentation with
``utils/test_dirac_2rdm_export.py`` (LiH, STO-3G, Levy-Leblond Hamiltonian, 2 and 4 active electrons
in 5 Kramers pairs, 17 and 4 roots) and passed. Everything else in this section is based on the source
code and on the tests in ``utils/test_dirac_krgasscf.py``, which were not re-run.

Other changes to \*KRMCSCF in the ecbrown branch
------------------------------------------------

* KR-MCSCF with :ref:`HAMILTONIAN_.LEVY-LEBLOND` no longer stops with
  ``MCSCF with Levy-Leblond Hamiltonian is not working``; it is treated like the spin-free case
  (boson symmetry in the CI expansion) and the electronic orbitals are Gram-Schmidt orthonormalized
  with the large-component metric only.
* The transformation of the two-particle density matrix to the quaternion format (``M2DNZ3``) is
  implemented for quaternion groups (NZ = 4); before, it stopped with ``NZ=4 not implemented``.
  In spin-free and Levy-Leblond runs the NZ :math:`\ge` 2 contributions are no longer set to zero.
  *Not covered by the tests of the branch, which use* :math:`C_{2v}` *and* :math:`C_2` *symmetry.*

star(OPTIMI)

optional keywords under \*OPTIMI
================================

**NOTE: the following keywords must be placed under the input deck**

::

    *OPTIMI

keyword(NOOCCN)

compute natural orbital occupation numbers for the final optimized electronic state. *default*: do not compute natural orbital occupation numbers.


keyword(ANALYZ)

analyze the final CI wave function printing the coefficients for each determinant above a given threshold
:math:`10^{-2}`. *default*: do not analyze the final CI wave function.


keyword(MAX CI)

maximum number of initial CI iterations. *default*:

::

    .MAX CI
     5

keyword(MXCIVE)

maximum size of Davidson subspace. *default*: 3 times the number of eigenstates (see :ref:`KRCI_.CIROOTS`) to optimize on.
example:

::

    .MXCIVE
     3

