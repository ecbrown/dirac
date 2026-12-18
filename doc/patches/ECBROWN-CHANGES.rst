:orphan:


Changes in the ecbrown branch of DIRAC
======================================

The ``ecbrown`` branch adds two commits, ``e4f7db81d`` and ``a5177026d``, on top of ``v26.1-280``
(``git describe``: ``v26.1-282-ga5177026d``). They are not part of a DIRAC release.

- KR-SA-GASSCF: multi-root, multi-symmetry state-averaged Kramers-restricted GASSCF with second-order
  orbital optimization, Z-vector relaxed state density matrices, state and transition matrix elements of
  dipole, orbital angular momentum, spin and :math:`c\boldsymbol{\alpha}`, an optional magnetic field
  (``PGA_DIRAC_BZ``) and core-valence separation for core holes.

  - New \*KRMCSCF keywords :ref:`KRMCSCF_.SAMCSCF`, :ref:`KRMCSCF_.CIROOTS`, :ref:`KRMCSCF_.WSTATE`,
    :ref:`KRMCSCF_.KUMODE`, :ref:`KRMCSCF_.ZVECTOR`, :ref:`KRMCSCF_.NOZVEC`, :ref:`KRMCSCF_.CVSROT` and
    :ref:`KRMCSCF_.SADENSE`.
  - Environment variables ``DIRAC_PGA_EXPORT_2RDM``, ``PGA_KRYLOV_THRESH``, ``PGA_DIRAC_BZ``, ``DIRAC_SADENSE`` and
    ``DIRAC_SADENSE_SOLVER``.
  - Results in ``/result/krmcscf_sagasscf`` on CHECKPOINT.h5, including the final orbitals (``mobasis``) and
    the convergence status, see :ref:`krsagasscf_checkpoint`; the SCF group ``/result/wavefunctions/scf`` is
    not changed (since the fixes of 2026-11-29).

- State-specific active-space two-particle density matrices on CHECKPOINT.h5 and in PGA-WFX-2.0 files with
  ``DIRAC_PGA_EXPORT_2RDM=1`` (commit ``a5177026d``).

- PGA-WFX-2.0 wave function files: :ref:`PROPERTIES_.WFX` (native ``DIRAC.wfx``), ``pam --wfx`` and
  ``utils/dirac_to_expanded_wfx.py``, see :doc:`../manual/pga_wfx`.

- CHECKPOINT.h5: C1 spinor data (orbitals, energies, occupations, shell ids) and C1 basis sets after every
  wave function step, and X2C picture-change data in ``/result/x2c_pct`` for X2C runs, see :doc:`../manual/data`.

- KR-MCSCF: the Levy-Leblond Hamiltonian is no longer rejected, and the transformation of the two-particle
  density matrix (``M2DNZ3``) is implemented for quaternion groups, see the end of the KR-SA-GASSCF section of
  :doc:`../manual/wave_function/krmcscf`.

- pam, with defaults chosen for one workstation:

  - 1000 MW of memory per process instead of 64 MW (:doc:`../getting_help/memory`);
  - 24 OpenMP/MKL/OpenBLAS threads, 24/N per process with ``--mpi=N`` (:doc:`../installation/mkl`);
  - scratch directory ``/run/media/ecbrown/ssd4t/ecbrown/scratch/dirac`` if it exists, then the CMake
    variable ``DEFAULT_SCRATCH`` (:doc:`../pam/scratch`);
  - ``--bind-to none --oversubscribe`` for OpenMPI (:doc:`../pam/mpi_command`);
  - new option ``--wfx``; ``*.wfx`` files are included in the archive of the work files.

- New utilities in ``utils/``: ``dirac_to_expanded_wfx.py`` (converter, also copied into the build directory),
  ``test_dirac_wfx.py``, ``test_dirac_krgasscf.py`` and ``test_dirac_2rdm_export.py`` (tests that run the
  ``pam`` given in ``DIRAC_PAM``, by default the one in ``build_ecbrown``), and ``run_pga_krgasscf_benchmarks.py``.

Fixes of 2026-11-29 (not committed)
-----------------------------------

First pass (exports of the state-averaged density):

- ``occupations_C1``/``shell_id_C1``, the native ``DIRAC.wfx`` and MCDENS after KR-SA-GASSCF held SCF
  occupations or no density; they now hold the state-averaged density :math:`\bar D`, see
  :ref:`krsagasscf_checkpoint` and :doc:`../manual/pga_wfx`.

Second pass (KR-SA-GASSCF optimization and checkpoint):

- Convergence is reported: ``Converged KR-SA-GASSCF Ensemble Energy`` only when the gradient threshold is
  met, otherwise a ``*** WARNING: KR-SA-GASSCF NOT CONVERGED ***`` block; datasets ``converged``,
  ``convergence_status``, ``convergence``, ``n_macro``, ``gnorm_threshold`` and ``e_ci_minus_e_dm``; a
  ``<KR-SA-GASSCF Convergence>`` block and ``NOT CONVERGED`` in the title of both WFX files; a
  ``NOT CONVERGED`` prefix of ``occupations_C1_source``; a warning of the converter on standard error.
- Point groups with complex algebra (C2, Cs, C2h) converge: the driver mixed the two transpose conventions of
  the active density (DIRAC's Fock and energy routines need :math:`D^T`, the gradient and Hessian routines
  :math:`D`), applied the Newton step in the wrong sign convention for the non-real quaternion units, and
  formed the Z-vector density response with an anticommutator in its imaginary part; ``GASCIP_DENMAT``
  (``src/krmc/krmcgascip.F``) had swapped signs in the imaginary two-particle density matrix and
  ``DMOLITX1`` (``src/prp/pamrvc.F``) did not conjugate the trial vector for the active density, both only for
  NZ = 2. The ensemble energy no longer counts ``E_LVCORR`` twice (:math:`1.4\times 10^{-8}` hartree for OH).
  C1 and Ci (NZ = 4) are refused with an explanation (the NZ = 4 linear transformation is not implemented in
  ``src/krmc/krmctra.F``), and so are CI sectors with more than 1500 determinants without a field (the
  iterative CI branch crashed).
- The Kramers-unrestricted mode (``.KUMODE``, magnetic field) optimizes the orbitals: the time-even energy uses
  the Kramers-summed densities, and the Zeeman energy, gradient, Hessian, CI coupling and Z-vector terms are
  analytic. The orbital Zeeman term had the wrong sign relative to the spin term
  (:math:`\frac{1}{2}\mathbf{B}\cdot(-\hat{\mathbf{L}}+2\hat{\mathbf{S}})`), and the reported
  :math:`\langle\hat{\mathbf{L}}\rangle` had the wrong sign. A field is accepted only in a complex point
  group that it leaves unchanged.
- The SCF group of CHECKPOINT.h5 is no longer overwritten; the KR-SA-GASSCF orbitals are in
  ``/result/krmcscf_sagasscf/mobasis``. The ``DHF`` property pass after KR-SA-GASSCF uses the SCF orbitals and
  occupations again (LiH dipole :math:`-1.91113` a.u. as in an SCF-only run, was :math:`-1.91159`), and says so in
  a ``NOTE``. The native WFX writer, the converter, ``utils/h5towfx.cpp`` (note, and refusal of the SA group)
  and ``demo_notebooks/TrexioConverter.ipynb`` (note) were adapted.
- The integrals of :math:`|\psi_L|^2` and :math:`|\psi_S|^2` in ``<Relativistic Density Invariants Summary>``
  (both writers) paired :math:`\bar D` with the transposed overlap matrix; for complex density matrices of
  4-component runs they were off by about :math:`10^{-9}`, see :doc:`../manual/pga_wfx`.
- ``utils/test_dirac_krgasscf.py``: new ``test_04`` (complex groups, Z-vector in Cs, convergence reporting,
  KU limit and Zeeman g factors, refused input) and new checks in the other tests (convergence labels, SCF
  group equal to an SCF-only run).

The backups, the diff and notes of both passes are in ``~/src/.backup/fork-fixes-2026-11-29/dirac``.

All three tests (``test_dirac_krgasscf.py``, ``test_dirac_wfx.py``, ``test_dirac_2rdm_export.py``) were run with
the ``ecbrown`` build on 2026-11-29 after the fixes and passed.

Dense CI sectors (2026-12-18)
-----------------------------

- KR-SA-GASSCF no longer stops at 1500 determinants per CI sector. Every sector is still diagonalized
  completely, so the run is limited by memory: the plan (eigenvectors of all sectors, work space of the
  largest one, arrays of the orbital-CI coupling) is printed and compared with a budget before the first
  iteration, :ref:`KRMCSCF_.SADENSE` (or ``DIRAC_SADENSE``; default 70% of the available memory, at least
  1 GB); a sector that does not fit is refused with its size, the bytes needed, the budget and the way to
  raise it. Runs with a magnetic field are not refused, as before.
- Sectors of up to 1500 determinants are diagonalized by the original Jacobi (real) and QDIAG (complex)
  routines, so earlier results are reproduced bit for bit; larger sectors by LAPACK ``DSYEVD`` (real) and
  ``ZHEEVD`` (complex), in place in the eigenvector array, with a BLAS-3 spectral resolvent
  (``src/krmc/krmc_sadense.F90``). With 32-bit LAPACK integers the largest sector is 32766 determinants.
  ``DIRAC_SADENSE_SOLVER=LAPACK`` uses LAPACK for every sector (tests). The iterative CI branch that
  crashed (wrong argument lists of ``GASCIP_STARTVEC`` and ``GASCIP_RCISTD``) is removed.
- Several CI sectors (``.CIROOTS`` with more than one symmetry) each keep the determinant-block tables
  (``IMK2``, ``NMK2``, ``IEL_STR``, ``NEL_STR``) that ``GASCIP_GENDET`` leaves in ``/DCI_GASCIP/``;
  ``GASCIP_SETUP`` does not restore them, so the density matrices and sigma vectors of every sector but the last
  were walked with the block boundaries of the last one. The pair loops label every determinant with the ``MK2``
  of its block and drop pairs by the ``Delta(MK2)`` rule, so couplings are lost whenever the block layouts of the
  sectors differ (they are mirrored in Kramers partner sectors). The effect was small in the one two-sector job of
  the test suite (``oh_4cdc_multisec``, two blocks per sector, 10/50 and 50/10 determinants: with the fix the
  Z-vector relaxed per-root densities change by 2E-8 and the state-interaction values by 7E-9, the energies and
  the unrelaxed densities not at all), and large with three blocks: a Pr atom in C2h (1120/2527/175 and
  175/2527/1120 determinants) gave a density-matrix energy 6.5E-6 hartree above the CI energy, and the run stopped
  at the first iteration. The E_CI - E_DM check tests only the density-matrix kernel, so the CI-orbital coupling
  and the Z-vector (sigma vectors) of multi-sector runs of earlier versions can carry errors that it does not
  see. When the two energies differ by more than the limit, the output now says whether the difference sits in
  the inactive or in the active energy.
- The determinant buffer of the driver holds every determinant of the active space (at most 30 000 000), so
  a sector that is too large is reported with its size instead of ``ERROR in GASCIP_GENDET``.
- ``utils/test_dirac_krgasscf.py``: new ``test_05`` (limits, refusal messages, LAPACK against Jacobi/QDIAG in
  real and complex point groups).
