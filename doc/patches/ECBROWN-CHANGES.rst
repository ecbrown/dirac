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
    :ref:`KRMCSCF_.KUMODE`, :ref:`KRMCSCF_.ZVECTOR`, :ref:`KRMCSCF_.NOZVEC` and :ref:`KRMCSCF_.CVSROT`.
  - Environment variables ``DIRAC_PGA_EXPORT_2RDM``, ``PGA_KRYLOV_THRESH`` and ``PGA_DIRAC_BZ``.
  - Results in ``/result/krmcscf_sagasscf`` on CHECKPOINT.h5, see :ref:`krsagasscf_checkpoint`; the run also
    overwrites the SCF energy and orbitals on CHECKPOINT.h5.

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

Of these tests only ``test_dirac_2rdm_export.py`` was run for this documentation (it passed); the other
descriptions are based on the source code.
