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
   ``e4f7db81d`` and ``a5177026d`` on top of ``v26.1-280``, and the uncommitted fixes of
   2026-11-29 listed in ``doc/patches/ECBROWN-CHANGES.rst``). They are not part of a
   DIRAC release.

The ``ecbrown`` branch adds a driver for multi-root, multi-symmetry, state-averaged
Kramers-restricted GASSCF (KR-SA-GASSCF), source ``src/krmc/krmc_sagasscf.F90``.
It is switched on by any of the keywords :ref:`KRMCSCF_.SAMCSCF`, :ref:`KRMCSCF_.CIROOTS`,
:ref:`KRMCSCF_.WSTATE`, :ref:`KRMCSCF_.KUMODE`, :ref:`KRMCSCF_.ZVECTOR` and
:ref:`KRMCSCF_.CVSROT` (:ref:`KRMCSCF_.NOZVEC` alone does not switch it on), and it then
replaces the macro iterations of the standard KR-MCSCF optimization:

#. The CI problem is solved for all requested roots with the GASCIP CI routines, in one
   *sector* per symmetry or in a single sector containing all symmetries (see
   :ref:`KRMCSCF_.CIROOTS`). Every sector is diagonalized completely (all eigenvalues and eigenvectors are
   needed for the exact CI coupling of the orbital Hessian and the CI part of the relaxed densities).
   The memory of this grows as the square of the number of determinants of a sector; before the first
   iteration the driver compares it with a budget (:ref:`KRMCSCF_.SADENSE`, by default 70% of the
   available memory of the node) and stops with ``ERROR in KR-SA-GASSCF: ...`` (sector, number of
   determinants, bytes needed, budget, how to raise it) if it does not fit. Sectors of up to 1500
   determinants, the former limit, are diagonalized by the original Jacobi (real) and QDIAG (complex)
   routines and give the results of the earlier versions; larger sectors by LAPACK. With a magnetic field
   the memory is not checked (it never was).
#. The orbitals are optimized for the weighted average :math:`E_{\mathrm{SA}}=\sum_I w_I E_I`
   of the state energies with Newton steps based on the analytic coupled orbital-CI Hessian of the
   state average, a trust radius and Levenberg-Marquardt damping; no finite differences are used. The
   iterations stop when the norm of the orbital gradient is at most :ref:`KRMCSCF_.THRESH` (converged)
   or after :ref:`KRMCSCF_.MAX MACRO` iterations (not converged); with ``.MAX MACRO`` equal to 0 only the
   CI problem is solved. They also stop, as not converged, if the energy from the density matrices
   differs from the CI energy by more than :math:`\max(10^{-8}, 10^{-12}|E|)` hartree (an internal
   error). See *Output and files* below for how the result is reported.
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

Point groups with real (NZ = 1, e.g. D2h, C2v, D2) and complex (NZ = 2: C2, Cs, C2h) algebra are
supported. Point groups with quaternion algebra (NZ = 4: C1 and Ci) stop the run with
``ERROR in KR-SA-GASSCF: point groups with quaternion algebra (NZ = 4, i.e. C1 and Ci) are not supported``:
the NZ = 4 terms of the linear transformation used by the Hessian (``RADDFQ`` and ``SYMMH2AX1`` in
``src/krmc/krmctra.F``) are not implemented in DIRAC. For a molecule without symmetry this means that
KR-SA-GASSCF cannot be used; a molecule with a mirror plane or a twofold axis can be run in Cs or C2. (Before
the fixes of 2026-11-29 runs in complex groups did not converge, see the limitations below.)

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

Kramers-unrestricted mode, recorded as ``ku_mode`` = 1 on CHECKPOINT.h5 (the output header shows
``Kramers-restricted:  F``). This mode is also selected automatically when a magnetic field is applied (see
``PGA_DIRAC_BZ`` below). The time-even part of the energy (all of it without a field) is evaluated, as in the
Kramers-restricted mode, from the density matrices summed over the two spinors of each Kramers pair; the
time-odd Zeeman energy, its orbital gradient and Hessian, and its CI-orbital coupling are evaluated
analytically in the spinor basis. Without a field the keyword therefore gives the Kramers-restricted
results (``utils/test_dirac_krgasscf.py`` checks the state-averaged energy of OH in C2 to
:math:`10^{-12}` hartree). Switches on the KR-SA-GASSCF driver. (Before the fixes of 2026-11-29 the
densities were converted without the sum over the Kramers pairs, which left half of the active density, and
the orbitals were not optimized, see :doc:`../../patches/ECBROWN-CHANGES`.)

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

keyword(SADENSE)

Limit of the dense CI sectors of the KR-SA-GASSCF driver. The driver diagonalizes every CI sector
completely and keeps all eigenvectors (the exact CI coupling of the orbital Hessian and the CI part of
the relaxed densities are sums over all states of the sector). A sector with :math:`N` determinants therefore
takes :math:`8N^2` bytes for real CI vectors (point groups with real algebra, NZ = 1, e.g. D2h, C2v) and
:math:`16N^2` bytes for complex CI vectors (NZ = 2, e.g. C2h, Cs, C2, and every run with a magnetic field)
for as long as the run lasts, and its diagonalization needs LAPACK work space of twice that size
(:math:`16N^2` and :math:`32N^2` bytes) on top of it. The eigenvectors of all sectors, plus the larger
of the work space of the largest sector and the arrays of the orbital-CI coupling (the CI sigma vectors
of all roots for every orbital rotation of the explicit Hessian or for every vector of the Krylov space;
they are never allocated at the same time), are added up and compared with the limit before the first
iteration. The output lists the sectors, their memory and the total, and the run stops with a message
that names the sector, its number of determinants, the bytes needed, the budget and how to raise it, if the
total exceeds the limit.

The value on the next line is either a memory budget, ``<n> GB`` (units B, KB, MB, GB, TB, which are
powers of 1024, GB = GiB; K, M, G, T and KiB, MiB, GiB, TiB are accepted too), or a limit on the number of
determinants of a sector, ``<n>`` or ``<n> DET`` (the memory is then not compared with a budget; the output
warns if it exceeds the available memory), or ``AUTO`` or 0 for the default. *default*: 70% of the memory
that the node reports as available (``MemAvailable`` in ``/proc/meminfo``, reduced to the free part of
the memory limit of the control group of the job, if one is set), but not less than 1 GB, so that the sectors
that were always accepted are never refused; 4 GB if the available memory cannot be determined. The
environment variable ``DIRAC_SADENSE`` (same format) is used when the keyword is not given. Runs with a
magnetic field are never refused (they never had a limit): the output only warns. The
default of the earlier versions, at most 1500 determinants, is ``.SADENSE`` with ``1500``. The keyword
does not switch on the KR-SA-GASSCF driver.

Sectors of up to 1500 determinants are diagonalized by the original routines (Jacobi for real CI vectors,
QDIAG for complex ones), larger sectors by LAPACK ``DSYEVD`` (real) or ``ZHEEVD`` (complex): the same
eigenvalues, ascending, and eigenvectors that are normalized in the same layout, with the sign (real) or
phase (complex) fixed by making the component of largest modulus real and positive. Within degenerate
levels (the 2J+1 states of an atomic level, Kramers partners) the eigenvectors are arbitrary
mixtures in both solvers, so give complete degenerate sets the same weight in the state average.
With 32-bit integers (the default LP64 build) the LAPACK work space limits a sector to 32766
determinants; an ILP64 build has no such limit. The determinants are generated into a buffer that is
large enough for every determinant of the active space (at most 30 000 000), so that a sector that is too
large is reported with its size.

*Example*: allow 64 GB for the dense CI sectors (two complex sectors of about 30 000 determinants, as
for an open f-shell atom in C2h, need 54 GB):

::

    .SADENSE
    64 GB

Environment variables of the KR-SA-GASSCF driver
------------------------------------------------

The variables are read by ``dirac.x``; export them in the shell that runs ``pam``.

``DIRAC_SADENSE``
   Limit of the dense CI sectors in the format of :ref:`KRMCSCF_.SADENSE` (``40 GB``, or a number of
   determinants, ``20000``); used when the keyword is not given. *default*: not set, automatic budget.
   *Example*::

     $ export DIRAC_SADENSE="40 GB"

``DIRAC_SADENSE_SOLVER``
   If the value is ``LAPACK`` (or ``lapack``), LAPACK diagonalizes every sector, also the sectors of up to
   1500 determinants that the original Jacobi/QDIAG routines handle by default (see :ref:`KRMCSCF_.SADENSE`).
   Meant for tests of the LAPACK path; the energies agree with those of the original routines to
   rounding errors. *default*: not set.

``DIRAC_SA_EDM_TOL``
   Largest accepted difference, in hartree, between the CI energy of the state average and the energy that
   its density matrices give. The driver stops as not converged when the difference is larger, because then the
   gradient is not the gradient of the CI energy, and the output says whether the difference sits in the
   inactive or in the active energy. *default*: the larger of :math:`10^{-8}` and :math:`10^{-12}|E|`
   hartree, which the molecules of the test suite meet to :math:`10^{-13}`, OH with a sector of 3432
   determinants to :math:`10^{-14}`, and Hg (D2h and C2h) exactly. For a Pr atom (open 4f shell, 13 active
   Kramers pairs, C2h, sectors of 3822 determinants) the difference is 6.5E-6 hartree at the SCF orbitals,
   all of it in the active energy; the cause is not known, and the variable lets such a run continue.
   *Example*::

     $ export DIRAC_SA_EDM_TOL=1.0D-4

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
   ``Non-redundant quaternion orbital rotations``) exceeds this value, the Newton steps and the
   Z-vector equations are solved with a matrix-free block Krylov solver. Otherwise the full Hessian
   of the state average is built and diagonalized, which costs memory and time growing with the square
   and the cube of the number of parameters. With ``PGA_KRYLOV_THRESH=0`` (Krylov solver for every case)
   the converged energies and dipole moments agree with the full-Hessian runs (:math:`10^{-13}` hartree,
   :math:`3\times 10^{-6}` a.u.), but the macro iterations converge only linearly, because the micro
   solver stops after 10 iterations: for H\ :sub:`2`\ O in Cs (X2C, STO-3G) 7 macro iterations reach
   :math:`10^{-7}`, while 31 did not reach :math:`10^{-10}` (C2v and Cs). Raise :ref:`KRMCSCF_.MAX MACRO`
   accordingly or use a looser :ref:`KRMCSCF_.THRESH`. ``test_04`` of ``utils/test_dirac_krgasscf.py`` runs
   this case with ``PGA_KRYLOV_THRESH=0``.

``PGA_DIRAC_BZ``
   External magnetic field :math:`B_z` in atomic units (a real number). It replaces the :math:`z`
   component of a field the driver finds among the ``XANGMOM``, ``YANGMOM`` and ``ZANGMOM``
   operators added with :ref:`HAMILTONIAN_.OPERATOR` (it takes :math:`B_k` as twice their
   factors). With a nonzero field the driver adds the Zeeman operator
   :math:`\hat{H}_Z=\frac{1}{2}\mathbf{B}\cdot(\hat{\mathbf{L}}+2\hat{\mathbf{S}})` of all electrons
   (inactive and active) to the energy: to the active-space CI Hamiltonian, and analytically to the orbital
   gradient, the orbital Hessian, the orbital-CI coupling and the Z-vector equations. It uses complex CI
   coefficients, puts all symmetries into one sector, diagonalizes it completely whatever its size, and works
   in the Kramers-unrestricted mode. The field is stored as ``bfield`` on CHECKPOINT.h5.

   The field must leave the point group of the calculation unchanged, which needs a complex group (NZ = 2):
   C2 or C2h with the C2 axis along the field, or Cs with the mirror plane perpendicular to the field. Otherwise
   the run stops with ``ERROR in KR-SA-GASSCF: the field component along ... is not totally symmetric`` or
   ``a magnetic field needs a point group with complex algebra``; with electron-positron rotations
   (``.WITHEP``) it stops as well. Note that the 3-column generator field of the ``.mol`` file matters:
   ``C   2    1 XY`` is C2(z), but ``C   2    1  XY`` is read as generator ``X``, i.e. Cs with the mirror
   plane yz. The tests of the branch use ``PGA_DIRAC_BZ=0.002`` and ``1.0e-6`` for OH in C2(z); fields given only
   through ``.OPERATOR`` were not tested, and the sign convention of :math:`B` taken from them was not checked.

   The orbital part uses the ``ANGMOM`` integrals with the factor :math:`-1`, as in DIRAC's rotational
   g tensor (``DEF_ROTG`` in ``src/prp/pamprp.F``: the ``ANGMOM`` integrals correspond to :math:`-i\hat{L}`,
   ``XSIGMA`` to :math:`+i\Sigma`). Before 2026-11-29 the factor was :math:`+1`, so the operator was
   :math:`\frac{1}{2}\mathbf{B}\cdot(-\hat{\mathbf{L}}+2\hat{\mathbf{S}})`: for OH the
   :math:`^2\Pi_{3/2}` ground doublet split by :math:`10^{-4}B` instead of :math:`2B`, and the reported
   :math:`\langle L_z\rangle` had the wrong sign. Now :math:`\langle L_z\rangle+\langle S_z\rangle` is
   :math:`\pm 3/2` and :math:`\pm 1/2` (to :math:`10^{-8}`) for the four states, as it must be for a
   linear molecule. The absolute direction of :math:`B` follows DIRAC's ``XSIGMA`` convention; it was not
   compared with another program.

Output and files of the KR-SA-GASSCF driver
-------------------------------------------

The driver prints a header with the numbers of GAS spaces, inactive and active Kramers pairs, active
electrons and roots, the size of every sector (``NDET``, ``NROOTS``) and the number of orbital
rotation parameters, and then one line per macro iteration, for example::

  [KR-SA-GASSCF] Iter   3  E_SA =      -7.783415316099  ||g_orb|| =   1.105E-06  |E_CI-E_DM| =   8.88E-15

At the end it prints the state-averaged energy, the convergence status, the energy of every root and
the :math:`z` component of the state dipole moments without and with Z-vector relaxation. For LiH
(Levy-Leblond, STO-3G, 2 electrons in 5 active Kramers pairs, 4 roots, ``.THRESH 1.0D-12``, from
``test_04`` of ``utils/test_dirac_krgasscf.py``)::

  Converged KR-SA-GASSCF Ensemble Energy :      -7.79510118598291   (||g_orb|| =   1.138E-13
  KR-SA-GASSCF convergence: converged after 3 macro iterations: ||g_orb|| =  1.14E-13 <= threshold  1.00E-12
    Root   1 (sym=  1, w=  0.250000) : E =      -7.88198935741980
    ...
  * State-Specific Electric Dipole Moments (a.u., Total = Elec + Nuc):
    State         mu_z (CI_UNRELAXED)         mu_z (ZVEC_RELAXED)
    ...

The line ``Converged KR-SA-GASSCF Ensemble Energy`` is printed only when the orbital gradient norm is at most
:ref:`KRMCSCF_.THRESH`. Otherwise the output has, in its place (same case with ``.MAX MACRO 1``)::

  *** WARNING: KR-SA-GASSCF NOT CONVERGED ***
  *** NOT CONVERGED: maximum number of macro iterations (1) reached, ||g_orb|| =  3.30E-05 > threshold  1.00E-12 (lowest  3.30E-05 at iteration 1)
  *** Orbitals, CI vectors, energies and densities below (and in MCDENS, CHECKPOINT.h5 and the
  *** WFX export) are those of the last iteration; they are labelled NOT CONVERGED.

  KR-SA-GASSCF Ensemble Energy (NOT CONVERGED) :      -7.79510118546591   (||g_orb|| =   3.305E-05
  KR-SA-GASSCF convergence: NOT CONVERGED: maximum number of macro iterations (1) reached, ...

The convergence status is also stored on CHECKPOINT.h5 (``converged``, ``convergence_status`` and the text
``convergence`` in ``/result/krmcscf_sagasscf``, see :ref:`krsagasscf_checkpoint`), in the
``<KR-SA-GASSCF Convergence>`` block and the title of both PGA-WFX-2.0 files (see :doc:`../pga_wfx`), and in
``occupations_C1_source``. The four values of ``convergence_status`` are 0 (converged), 1 (maximum number of
macro iterations reached), 2 (:ref:`KRMCSCF_.MAX MACRO` 0: orbitals not optimized) and 3 (stopped because
:math:`|E_{\mathrm{CI}}-E_{\mathrm{DM}}|` exceeded :math:`\max(10^{-8}, 10^{-12}|E|)`). The run continues
after a non-converged optimization, with exit code 0, so that the labelled results are written; scripts
should check ``/result/krmcscf_sagasscf/converged``.

The usual final KR-MCSCF output and the export of the one-particle density of the standard driver
are skipped. The KRMCSCF restart file receives the final orbitals and, if it fits the length of the
standard CI vector, the CI vector of the first root of the first sector. The file MCDENS receives the
state-averaged active one-particle density :math:`\sum_I w_I D_I` in the quaternion format of the
standard KR-MCSCF (sum over the two spinors of each Kramers pair, trace equal to the number of active
electrons, also in the Kramers-unrestricted mode), under the label ``MC  DENS``. Together with the final
orbitals it gives the expectation values of the state-averaged density in the property module: list
``KRMC`` with the keyword ``.WAVE FUNCTION`` of ``**PROPERTIES`` (number of wave functions, then one name
per line after a blank), for example::

  **PROPERTIES
  .WAVE FUNCTION
  2
   DHF
   KRMC
  .DIPOLE

For the LiH example of ``utils/test_dirac_krgasscf.py`` the ``KRMC`` dipole moment equals
:math:`\sum_I w_I \mu_I` of the unrelaxed state dipole moments of the driver. In the Kramers-unrestricted
mode the sum over the Kramers partners keeps only the time-even part of the density: time-even expectation
values such as the dipole moment are right (checked for OH with ``PGA_DIRAC_BZ``), time-odd ones (spin,
magnetization) are not available from MCDENS; the state values in ``/result/krmcscf_sagasscf/si_vals`` include
them. (Before a fix of 2026-11-29, MCDENS of a KR-SA-GASSCF run held only a label and no density.)

On CHECKPOINT.h5 the driver writes the group ``/result/krmcscf_sagasscf`` (see
:ref:`krsagasscf_checkpoint`), with the final KR-SA-GASSCF orbitals in its subgroup ``mobasis`` (in
two-component runs also ``x2c_mobasis/mobasis``), in the layout of ``/result/wavefunctions/scf/mobasis``.
The SCF group ``/result/wavefunctions/scf`` is left as the SCF wrote it (energy, orbitals, orbital energies,
occupations, shell ids and their C1 versions), so that programs that read it (``h5towfx.x``, the TREXIO
notebook, VISUAL, restarts from CHECKPOINT.h5) get a consistent SCF wave function. (Before a fix of
2026-11-29 the driver overwrote the SCF energy and orbitals with the KR-SA-GASSCF ones and kept the SCF
occupations, so that the group described neither wave function.) Every later step that takes its orbitals
from the SCF group of CHECKPOINT.h5 (a restart from the checkpoint, and modules that read the checkpoint
orbitals, e.g. ExaCorr or VISUAL) therefore gets the SCF orbitals; the final KR-SA-GASSCF orbitals are in
``/result/krmcscf_sagasscf/mobasis`` and on the KRMCSCF file.

The default ``DHF`` pass of ``**PROPERTIES`` uses the SCF orbitals with the SCF occupations, i.e. it gives
the properties of the SCF wave function (for the LiH example of ``utils/test_dirac_krgasscf.py`` the same
dipole moment as an SCF-only run, :math:`-1.91113` a.u.); the output says so in a
``NOTE: KR-SA-GASSCF was run.`` paragraph. For the state average use the ``KRMC`` pass above, and for the
states the values in ``/result/krmcscf_sagasscf/si_vals``.

Limitations of the KR-SA-GASSCF driver
--------------------------------------

* The limits of GASCIP apply: at most 64 active Kramers pairs and no linear symmetry.
* The driver itself contains no OpenMP directives or MPI calls; parallelism comes only from the DIRAC routines
  it calls (e.g. the integral transformation) and from threaded BLAS/LAPACK. Runs with ``--mpi`` were not checked.
* At most 128 roots in total, symmetry indices up to 16.
* The determinants of a sector are generated into buffers for :math:`s=\max(4096, 2^{\min(20,\,n_{\mathrm{act}}+2)})`
  strings (at most 2 000 000) and for the larger of :math:`\min(4\,000\,000, \max(16384, 4s))` and
  :math:`\min(30\,000\,000, \binom{2n_{\mathrm{act}}}{n_{\mathrm{el}}})` determinants (the binomial coefficient is the number of
  all determinants of the active space); a larger space stops the run with ``ERROR in GASCIP_GENDET``.
* Every CI sector is diagonalized completely, so the memory grows as :math:`N^2` and the time as :math:`N^3`
  with the number of determinants :math:`N` of the sector: about :math:`24N^2` bytes with real and
  :math:`48N^2` bytes with complex CI vectors at the peak (18 GiB for :math:`N = 20\,000` complex, see
  :ref:`KRMCSCF_.SADENSE`), and with the default LP64 build :math:`N` is limited to 32766. There is no
  iterative CI in the driver, and so no way past that size.
* Transition density matrices are only formed between roots of the same sector, and only for the
  first 6 root pairs when there are more than 60 electronic spinors.
* Matrix elements of :math:`c\boldsymbol{\alpha}` are only evaluated for 4-component Hamiltonians
  (not with X2C, other two-component Hamiltonians or Levy-Leblond).
* Point groups with quaternion algebra (C1, Ci) are refused, see above.
* Away from convergence, the term of the orbital Hessian that contains the gradient (``RSIGOOGB`` in
  ``src/krmc/krmctra.F``) is not exact for the imaginary rotation parameters of complex groups (error of the
  order of the gradient norm; it vanishes at convergence). Newton steps are then slightly less than quadratic far
  from convergence; the converged results are not affected.
* With the Krylov solver (``PGA_KRYLOV_THRESH``) the macro iterations converge only linearly, see above.
* The standard single-root KR-MCSCF of DIRAC (without the KR-SA-GASSCF driver) stops in ``RCIGRAD`` for the
  asymmetric H\ :sub:`2`\ O example in Cs, with GASCIP and with LUCIAREL; upstream DIRAC keeps its complex-group
  KR-MCSCF tests in ``test/FIXME``. This was observed, not investigated.
* Electron-positron rotations (``.WITHEP``) together with a magnetic field are refused.

Verification status (2026-11-29): ``utils/test_dirac_krgasscf.py``, ``utils/test_dirac_2rdm_export.py`` and
``utils/test_dirac_wfx.py`` were run with the ``ecbrown`` build and passed. ``utils/test_dirac_krgasscf.py``
checks the energies, the Z-vector dipole moments against finite fields, the Kramers degeneracies and
splittings, and, for each of its KR-SA-GASSCF jobs (Levy-Leblond, X2C and 4-component LiH with and without
field, OH Kramers-restricted, multi-sector, in C2 and with magnetic field, HCl with 3 and 4 GAS spaces,
asymmetric H\ :sub:`2`\ O in Cs), that ``occupations_C1``, MCDENS and both PGA-WFX-2.0 files hold the
state-averaged density (see :ref:`krsagasscf_checkpoint` and :doc:`../pga_wfx`), the convergence status in the
output, on CHECKPOINT.h5 and in both WFX files, and that the SCF group is that of an SCF-only run. Its
``test_04`` covers the fixes of 2026-11-29: H\ :sub:`2`\ O in Cs (X2C) converges in 5 macro iterations to
``||g_orb||`` :math:`< 10^{-14}` and its Z-vector relaxed dipole moments agree with finite fields to
:math:`2\times 10^{-6}` a.u. (they were off by up to 0.09 a.u.); OH in C2 gives the C2v energy to
:math:`10^{-10}` hartree; ``.KUMODE`` without field and ``PGA_DIRAC_BZ=1.0e-6`` reproduce the
Kramers-restricted energy, with the Zeeman splittings :math:`2B` (:math:`^2\Pi_{3/2}`) and :math:`<10^{-9}`
(:math:`^2\Pi_{1/2}`) and half-integer :math:`\langle J_z\rangle`; a run with ``.MAX MACRO 1`` and one with
``.MAX MACRO 0`` are reported as not converged; C1 and a field that breaks the point group are refused. The
analytic orbital gradient and Hessian (also in the KU mode with field) were compared with finite differences
during the fixes (deviations :math:`< 10^{-8}` and :math:`< 5\times 10^{-7}`); this check is not part of the
tests. The 2-RDM export was checked with ``utils/test_dirac_2rdm_export.py`` (LiH, STO-3G, Levy-Leblond
Hamiltonian, 2 and 4 active electrons in 5 Kramers pairs, 17 and 4 roots). The keywords marked as not exercised
above are still not covered.

Other changes to \*KRMCSCF in the ecbrown branch
------------------------------------------------

* KR-MCSCF with :ref:`HAMILTONIAN_.LEVY-LEBLOND` no longer stops with
  ``MCSCF with Levy-Leblond Hamiltonian is not working``; it is treated like the spin-free case
  (boson symmetry in the CI expansion) and the electronic orbitals are Gram-Schmidt orthonormalized
  with the large-component metric only.
* The transformation of the two-particle density matrix to the quaternion format (``M2DNZ3``) is
  implemented for quaternion groups (NZ = 4); before, it stopped with ``NZ=4 not implemented``.
  In spin-free and Levy-Leblond runs the NZ :math:`\ge` 2 contributions are no longer set to zero.
  *Not covered by the tests of the branch, which use* :math:`C_{2v}`, :math:`C_2` *and* :math:`C_s` *symmetry.*
* Two fixes of 2026-11-29 in routines that the standard KR-MCSCF shares with the KR-SA-GASSCF driver; both
  change nothing for point groups with real algebra (NZ = 1):

  - ``GASCIP_DENMAT`` (``src/krmc/krmcgascip.F``): the imaginary part of the two-particle density matrix
    had two pairs of signs swapped (case ``IT = 4``). For H\ :sub:`2`\ O in Cs the two-electron energy from the
    density matrices was off by :math:`8.7\times 10^{-3}` hartree.
  - ``DMOLITX1`` (``src/prp/pamrvc.F``): the active part of the one-index transformed density for
    time-symmetric trial vectors used the trial vector instead of its conjugate for the non-real quaternion
    units, so the inactive-active block of the orbital Hessian was wrong for imaginary rotations (errors up to
    3.9 compared with finite differences). Time-antisymmetric trial vectors are unchanged and were not checked.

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

