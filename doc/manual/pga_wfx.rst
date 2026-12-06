:orphan:

.. _pga_wfx:

PGA-WFX-2.0 wave function files (ecbrown fork)
==============================================

.. note::

   The PGA-WFX-2.0 export exists only in the ``ecbrown`` branch of DIRAC (commits ``e4f7db81d`` and
   ``a5177026d`` on top of ``v26.1-280``); it is not part of a DIRAC release.

A PGA-WFX-2.0 file is a text file in the AIM WFX format, extended with the relativistic spinors of DIRAC.
Its first part has the standard WFX tags, with real natural orbitals of the scalar large-component (or
two-component) density on Cartesian Gaussian primitives. Further tags hold the Kramers spinors as quaternion
and as explicit two-component coefficients, the small-component primitives of 4-component wave functions,
density invariants, external fields and, after a KR-SA-GASSCF run, state-specific and transition spinor density
matrices (see :ref:`KRMCSCF_.SAMCSCF`).

There are two writers. They produce the same spinor data but differ in some blocks, see the table below.

* The **native writer** in ``src/prp/pga_wfx_export.F90`` is called at the end of the property module when
  :ref:`PROPERTIES_.WFX` is given, and writes ``DIRAC.wfx`` in the work directory.
* The **converter** ``utils/dirac_to_expanded_wfx.py`` reads CHECKPOINT.h5, optionally the DIRAC output and
  ``PGA_WFX_META.txt``, and writes the file named on its command line.


How to write the files
----------------------

``**PROPERTIES`` ``.WFX``
   Native writer, ``DIRAC.wfx`` in the work directory. Needs :ref:`DIRAC_.PROPERTIES` under ``**DIRAC``.
   The output shows the section ``Output PGA-WFX-2.0 Expanded Wavefunction`` with the integrated large- and
   small-component densities and the largest deviation from spinor orthonormality.

``pam --wfx``
   After a successful run (exit code 0) ``pam`` runs the converter and writes ``<output name>.wfx`` (for
   ``pam --inp=job --mol=mol`` this is ``job_mol.wfx``) in the directory from which ``pam`` was started.
   ``pam`` does the same, also without ``--wfx``, when the work directory contains ``DIRAC.wfx``, i.e.
   after ``.WFX``. If the converter is missing or fails, ``DIRAC.wfx`` (if present) is copied to
   ``<output name>.wfx`` instead. ``DIRAC.wfx`` itself is only copied back with ``--get=DIRAC.wfx``; files
   matching ``*.wfx`` are included in the archive of the work files.

Running the converter yourself
   ::

     $ python3 dirac_to_expanded_wfx.py --h5 job_mol.h5 --wfx job_mol.wfx \
           [--out job_mol.out] [--meta PGA_WFX_META.txt] [--section scf] \
           [--summary-json summary.json] [--quiet]

   ``--h5`` (CHECKPOINT.h5 or the copy ``<output name>.h5``) and ``--wfx`` are required. ``--out`` adds the
   properties read from the DIRAC output (see ``<Relativistic Response Properties>`` below), ``--meta``
   the file ``PGA_WFX_META.txt`` from the work directory, and ``--section`` the wave function group under
   ``/result/wavefunctions`` (default ``scf``); after KR-SA-GASSCF the orbitals are read from
   ``/result/krmcscf_sagasscf/mobasis`` instead. ``--summary-json`` writes a JSON summary (integrated
   densities, electron count error, X2C picture-change comparison, and after KR-SA-GASSCF the convergence
   status). The converter needs ``numpy`` and ``h5py``. CMake copies it into the build directory next to
   ``pam``. After a KR-SA-GASSCF run that did not converge it prints, also with ``--quiet``, a line
   ``[PGA-WFX-2.0] WARNING: KR-SA-GASSCF NOT CONVERGED (...)`` on standard error.

   ``pam`` calls it with ``--h5`` (CHECKPOINT.h5 of the work directory, else ``<output name>.h5`` or
   CHECKPOINT.h5 in the start directory), ``--wfx``, ``--out``, ``--meta`` when ``PGA_WFX_META.txt``
   exists, and ``--quiet`` when ``pam`` runs with ``--silent`` (otherwise the converter prints a line
   ``[PGA-WFX-2.0] Wrote ...`` with the integrated density). It looks for the converter next to
   ``pam``, in ``../utils`` and in ``../share/dirac``, and runs it with the first of its own Python,
   ``/home/ecbrown/src/pyscf/env/bin/python`` (hard-coded) and ``/usr/bin/python3`` that can import
   ``h5py`` and ``numpy``.

For calculations with symmetry the converter needs ``orbitals_C1`` on the checkpoint file; the ``ecbrown``
build writes it after every wave function calculation (see the section on C1 spinor data in
:doc:`data`), otherwise use :ref:`GENERAL_.ACMOUT`.


Contents of a file
------------------

Tags written by the native writer (N) and the converter (C):

.. list-table::
   :header-rows: 1
   :widths: 38 8 54
   :class: longtable

   * - Tag
     - by
     - Content
   * - ``<Title>``, ``<Keywords>`` (``GTO``)
     - N, C
     - model and Hamiltonian; the title ends with ``NOT CONVERGED`` after a KR-SA-GASSCF run that did not
       converge
   * - ``<Number of Nuclei>``, ``<Nuclear Names>``, ``<Atomic Numbers>``, ``<Nuclear Charges>``,
       ``<Nuclear Cartesian Coordinates>``
     - N, C
     - all nuclei, symmetry-equivalent ones included; coordinates in bohr
   * - ``<Number of Primitives>``, ``<Primitive Centers>``, ``<Primitive Types>``, ``<Primitive Exponents>``
     - N, C
     - large-component (or two-component) Cartesian primitives, WFX types 1 to 35 (s to g)
   * - ``<Number of Occupied Molecular Orbitals>``, ``<Molecular Orbital Occupation Numbers>``,
       ``<Molecular Orbital Energies>``, ``<Molecular Orbital Spin Types>``,
       ``<Molecular Orbital Primitive Coefficients>``
     - N, C
     - natural orbitals with occupation above :math:`10^{-12}` of the scalar large-component density (spin
       type ``Alpha and Beta``); after KR-SA-GASSCF of the state-averaged density, see below. The "energies"
       are expectation values of :math:`\sum_p \varepsilon_p |\psi_p\rangle\langle\psi_p|` and not orbital
       energies
   * - ``<Number of Electrons>``, ``<Net Charge>``, ``<Number of Alpha Electrons>``,
       ``<Number of Beta Electrons>``, ``<Electronic Spin Multiplicity>``, ``<Model>``
     - N, C
     - electron count from the occupations; the multiplicity is the number of open shells plus 1 (formal)
   * - ``<Number of Perturbations>``
     - N, C
     - 3 if an electric or magnetic field is present, else 0
   * - ``<Energy = T + Vne + Vee + Vnn>``
     - N, C
     - total energy (state-averaged energy after KR-SA-GASSCF)
   * - ``<Virial Ratio (-V/T)>``
     - N, C
     - always 2.0, not computed
   * - ``<PGA Extended WFX Version>``
     - N, C
     - ``PGA-WFX-2.0  DIRAC``
   * - ``<Extended MO Count>``, ``<Extended MO Primitive Coefficients>``
     - N, C
     - all scalar natural orbitals, including unoccupied ones
   * - ``<External Electromagnetic Fields>``
     - N, C
     - three lines: :math:`\mathbf{E}`, :math:`\mathbf{B}`, six zeros (a.u.); fields of ``XDIPLEN``... and
       ``XANGMOM``... operators of :ref:`HAMILTONIAN_.OPERATOR` (:math:`B_k` = twice the factor); both
       writers also take the KR-SA-GASSCF field (``PGA_DIRAC_BZ``)
   * - ``<State Ensemble Metadata>``
     - N, C
     - number of states, then per state: index, multiplicity, irrep, weight, total energy, label (see below)
   * - ``<State Specific 1-RDMs>``
     - N, C
     - ``<RDM Block>`` per state in the basis of the scalar natural orbitals (see below)
   * - ``<State Interaction Matrix Elements>``
     - C
     - one line per entry: bra, ket, operator, :math:`x`, :math:`y`, :math:`z`, norm (KR-SA-GASSCF ``si_vals``,
       or ground-state and transition dipoles from the output)
   * - ``<Relativistic 4c and X2C Spinor Blocks>``
     - N, C
     - encloses all following blocks
   * - ``<Relativistic Hamiltonian>``
     - N, C
     - name and speed of light in a.u.; names ``4C-DC``, ``4C-DCG``, ``2C-X2C``, ``SF-X2C``, ``SF-DYALL``,
       ``ZORA``, ``LEVY-LEBLOND``
   * - ``<Kramers Symmetry Mode>``
     - N, C
     - ``KR`` or ``KU``; ``KU`` for a magnetic field (from ``.OPERATOR`` or the KR-SA-GASSCF field) and for
       ``ku_mode`` = 1
   * - ``<KR-SA-GASSCF Convergence>``, ``<GAS Subspace Specification>``
     - N, C
     - KR-SA-GASSCF only, see below
   * - ``<Small Component Primitive Count>``, ``<Small Component Primitive Centers>``,
       ``<Small Component Primitive Types>``, ``<Small Component Primitive Exponents>``
     - N, C
     - small-component primitives of 4-component wave functions (count 0 for two-component Hamiltonians and
       Levy-Leblond)
   * - ``<Kramers Spinor Count>``, ``<Kramers Pair Spinor Count>``
     - N, C
     - numbers of electronic spinors and Kramers pairs (positronic solutions are left out)
   * - ``<Kramers Spinor Quaternion Coefficients>``
     - N, C
     - per ``<Kramers Pair>``: a line with index, orbital energy, occupation (0 to 2 electrons; after
       KR-SA-GASSCF the diagonal of :math:`\bar D` summed over the pair) and shell id (see :doc:`data`), then
       ``<Large Quaternion Q0 Q1 Q2 Q3>`` and, for 4 components, ``<Small Quaternion Q0 Q1 Q2 Q3>``, one line
       per primitive
   * - ``<Quaternion Kramers Spinor Basis>``
     - N, C
     - per spinor: ``<Spinor Number>``, a line with Kramers pair, +1 (unbarred) or -1 (barred), orbital energy,
       occupation of the spinor (after KR-SA-GASSCF the diagonal element of :math:`\bar D`) and a class index
       (GAS space after KR-SA-GASSCF; otherwise native: shell id, converter: the shell id or 0), then
       ``<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>`` and, for 4 components,
       ``<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>``
   * - ``<Kramers State Specific Spinor 1-RDMs>``, ``<Kramers Transition Spinor 1-RDMs>``,
       ``<Kramers State Specific Active 2-RDMs>``
     - N, C
     - KR-SA-GASSCF only, see below
   * - ``<X2C Picture Change Density>``
     - C
     - X2C runs with ``/result/x2c_pct`` data, or 4-component runs: densities at probe points, see below
   * - ``<Relativistic Density Invariants Summary>``
     - N, C
     - integrals of :math:`\psi^\dagger\psi` (L+S), :math:`\bar{\psi}\psi` (L-S), :math:`|\psi_L|^2`,
       :math:`|\psi_S|^2` (after KR-SA-GASSCF with all elements of :math:`\bar D`,
       :math:`\sum_{pq}\bar D_{pq}\langle\psi_p|\psi_q\rangle`), and the largest deviation
       from spinor orthonormality; the converter adds the deviation for the scalar natural orbitals
   * - ``<Relativistic Response Properties>``
     - N, C
     - empty in the native file; the converter fills ``<Dipole Moment AU>``, ``<Relativistic Excitations>``,
       ``<Dynamic Polarizability Tensors>``, ``<NMR Shielding Tensors PPM>`` and
       ``<Parity Violating Energy AU>`` from the output given with ``--out``. After KR-SA-GASSCF it writes
       only ``<Dipole Moment AU>``, and only from a ``KRMC`` property pass (the state-averaged density, see
       :ref:`KRMCSCF_.SAMCSCF`); values of the ``DHF`` pass, which are those of the SCF wave function, are left
       out, and the converter prints a line naming them
   * - ``<End of WFX File>``
     - N, C
     -


Conventions
-----------

* The coefficients refer to unnormalized Cartesian primitives :math:`x^l y^m z^n e^{-\alpha r^2}`; contraction,
  normalization and the transformation of spherical functions are included in the coefficients. The converter
  merges identical primitives (same center, type and exponent).
* Kramers pair :math:`p` is stored with four real quaternion coefficients :math:`(q_0, q_1, q_2, q_3)` per
  primitive. The two spinors are

  .. math::

     \psi_{2p-1} = \begin{pmatrix} q_0 + i q_1 \\ -q_2 + i q_3 \end{pmatrix}, \qquad
     \psi_{2p} = \begin{pmatrix} q_2 + i q_3 \\ q_0 - i q_1 \end{pmatrix}

  (:math:`\alpha` and :math:`\beta` components, separately for the large and small components), as written in
  ``<Quaternion Kramers Spinor Basis>``.
* The Kramers pairs are in the C1 order of CHECKPOINT.h5 (see :doc:`data`); after KR-SA-GASSCF this is the
  canonical order inactive, GAS 1 ... GAS N, secondary.
* Matrices are written row by row (last index fastest), five numbers per line.
* After KR-SA-GASSCF the density of both files is that of the state-averaged spinor one-particle density
  matrix :math:`\bar D = \sum_I w_I D_I` of the ``CI_UNRELAXED`` matrices in ``/result/krmcscf_sagasscf``
  (see :ref:`krsagasscf_checkpoint`), with its off-diagonal elements:
  :math:`\rho(\mathbf{r}) = \sum_{pq}\bar D_{pq}\,\psi_p^\dagger(\mathbf{r})\psi_q(\mathbf{r})` over the spinors of
  ``<Quaternion Kramers Spinor Basis>``. The natural orbitals of the standard part are those of its scalar
  large-component density. The KR-SA-GASSCF spinors are not natural spinors of :math:`\bar D`, so the spinor
  occupations (its diagonal) alone do not give the density; a program that reads the spinor blocks has to use
  :math:`\bar D` from the ``<Kramers State Specific Spinor 1-RDMs>`` and the weights of
  ``<State Ensemble Metadata>``, as ``evaluate_wfx_relativistic_fields`` of the converter module does. ``<Model>``
  is ``<Hamiltonian>-KR-SA-GASSCF`` (e.g. ``4C-KR-SA-GASSCF``) and ``<Energy = T + Vne + Vee + Vnn>`` the
  state-averaged energy.
* ``<State Ensemble Metadata>``: after KR-SA-GASSCF both writers list every root with its irrep, weight and
  energy, label ``KR_SA_GASSCF_R<n>``, and multiplicity :math:`(N \bmod 2)+1`, which is a placeholder; otherwise
  the ground state (label ``<model>_GS``) and, in the converter with ``--out``, the linear-response excitations
  found in the output (energy :math:`E_0+\omega`, label ``PAMPRPRSP_<sym>_<n>``, multiplicity 0).
* ``<State Specific 1-RDMs>``: after KR-SA-GASSCF both writers write for each root the unrelaxed
  (``CI_UNRELAXED``) and, unless :ref:`KRMCSCF_.NOZVEC`, the relaxed (``ZVEC_RELAXED``) density matrix
  projected on the scalar natural orbitals; otherwise one diagonal block with the natural occupations.


KR-SA-GASSCF blocks
-------------------

After a KR-SA-GASSCF run both writers add the following blocks, taken from ``/result/krmcscf_sagasscf`` on
CHECKPOINT.h5 (see :ref:`krsagasscf_checkpoint` for the definitions and the spinor order). The spinors of the
file are the final KR-SA-GASSCF spinors of ``/result/krmcscf_sagasscf/mobasis``; the SCF group of the
checkpoint is not used.

``<KR-SA-GASSCF Convergence>``
   a line ``CONVERGED`` or ``NOT CONVERGED`` (each with a leading blank) and a line with the convergence
   message (dataset ``convergence``). For a run that did not converge the file holds the wave function of the last
   iteration, and the title says ``NOT CONVERGED`` as well. Files written before 2026-11-29 have no such
   block; ``parse_expanded_wfx_relativistic`` then returns ``None`` for ``sagas_convergence``.

``<GAS Subspace Specification>``
   a line with the number of GAS spaces, inactive Kramers pairs and active electrons, then one line per GAS space
   with index, number of Kramers pairs, minimum and maximum accumulated number of electrons.

``<Kramers State Specific Spinor 1-RDMs>``
   per root a ``<KRDM Block>`` with the header ``<root> CI_UNRELAXED <n_s>`` and the :math:`n_s\times n_s`
   matrix in ``<Real Part>`` and ``<Imag Part>``; unless :ref:`KRMCSCF_.NOZVEC` a second block
   ``<root> ZVEC_RELAXED <n_s>``.

``<Kramers Transition Spinor 1-RDMs>``
   per root pair a ``<KTDM Block>`` with the header ``<I> <J> <n_s>`` and real and imaginary parts.

``<Kramers State Specific Active 2-RDMs>``
   only with ``DIRAC_PGA_EXPORT_2RDM=1``: a line with the numbers of roots, active spinors :math:`n_a` and
   spinors :math:`n_s`, the ``<Active Spinor Map>`` (canonical spinor index of each active index), and per root a
   ``<K2RDM Block>`` with the header ``<root> CI_UNRELAXED_GAMMA_APRQ <n_a>`` and the :math:`n_a^4` values of
   :math:`\Gamma_{pqrs}=\langle a^\dagger_p a^\dagger_r a_s a_q\rangle` in ``<Real Part>`` and ``<Imag Part>``.
   These blocks dominate the file size.

The converter module also provides ``parse_expanded_wfx_relativistic`` (reads the blocks into ``numpy``
arrays, e.g. ``k2rdm_blocks`` and ``k2rdm_map``) and ``evaluate_wfx_relativistic_fields`` (densities at given
points), which the tests of the branch use.


Picture-change densities
------------------------

``<X2C Picture Change Density>`` (converter only) starts with a line
``MODE <mode> <number of points>`` followed by five integrated quantities, and then one line per probe point:
the coordinates (bohr) and five densities. The probe points are every nucleus, the points 0.05 and 0.20 bohr
along :math:`z` and 0.10 bohr along :math:`x` from it, and three points on the line between the first two
nuclei.

* ``2C_X2C_PICTURE_CHANGE`` (X2C runs with ``/result/x2c_pct``): the 2-component spinors are transformed with the
  stored X2C picture-change matrices to 4-component spinors. Integrated values: bare two-component density,
  picture-change transformed :math:`\psi^\dagger\psi`, its large and small parts, orthonormality error. Densities:
  bare two-component, transformed :math:`\psi^\dagger\psi`, :math:`\bar{\psi}\psi`, large and small part.
* ``4C_DIRAC_COULOMB_REFERENCE`` (4-component runs): the same quantities for the 4-component wave function
  itself, except that the first integrated value and the first density are those of the large component alone.


The file PGA_WFX_META.txt
-------------------------

The C1 spinor synchronization writes ``PGA_WFX_META.txt`` in the work directory, one item per line:
``HAMILTONIAN``, ``MODEL``, ``C_AU`` (speed of light ``CVAL`` used by the run), ``XTANG`` (bohr in Å), ``TOTERG``,
``POTNUC``, ``MC``, ``NZC1``, ``DOCART``, ``NOSMLV``, ``KRMCSCF_NATORB``, ``NOPEN``, ``QTAIM_DENSITY`` (``J0``
for the full density :math:`\rho_L + \rho_S`, ``RHO_L`` for ``.QTAIM LARGE``, or ``NONE``), ``EFIELD x y z``,
``BFIELD x y z``, ``NUCDEP n`` and then ``n`` lines ``ATOM index name charge x y z`` with the coordinates in bohr
(real numbers in ``ES24.16`` format). ``pam`` passes it to the converter but does not copy it back. Without it,
the converter takes the Hamiltonian and the fields from the input stored on CHECKPOINT.h5 and the coordinates from
``/input/molecule``.


Limitations and verification status
-----------------------------------

* Only s to g functions are supported. For higher angular momenta the converter stops with an error, and the
  native writer writes primitive type 0, which is not a valid WFX type (not tested).
* For 4-component wave functions the standard WFX part contains only the large-component density; programs that
  read only the standard tags miss the small-component density, whose integral is given in
  ``<Relativistic Density Invariants Summary>``. The in-memory :ref:`PROPERTIES_.QTAIM` property instead merges
  the large- and small-component primitives and analyses the full density :math:`J^0 = \rho_L + \rho_S` by
  default (``.QTAIM LARGE`` selects :math:`\rho_L` alone).
* ``<Virial Ratio (-V/T)>`` is always 2.0, and spin multiplicities and alpha/beta electron counts are formal values.
* After KR-SA-GASSCF the two files hold the same density and occupations, but the natural orbital coefficients
  can differ in sign and, for equal occupations, by a rotation among those orbitals; the per-root
  ``<State Specific 1-RDMs>`` blocks, which are written in these orbitals, differ accordingly element by element.
  (Before a fix of 2026-11-29 the standard part of the native ``DIRAC.wfx`` was built from the SCF occupations,
  e.g. two doubly occupied Kramers pairs for LiH, and its ``<State Ensemble Metadata>`` listed one state.)
* The index order of :math:`\bar D` in :math:`\rho=\sum_{pq}\bar D_{pq}\psi_p^\dagger\psi_q` was checked for a case
  with complex density matrices (asymmetric H\ :sub:`2`\ O in Cs, 4C-DC, :math:`|\mathrm{Im}\,\bar D| \le 3.6\times
  10^{-4}`): the dipole moment of the 4-component density of the spinor blocks equals
  :math:`\sum_I w_I\mu_I` of the driver to :math:`10^{-9}` a.u., the transposed order is off by
  :math:`1.7\times 10^{-5}` a.u. The integrals of :math:`|\psi_L|^2` and :math:`|\psi_S|^2` in
  ``<Relativistic Density Invariants Summary>`` used the transposed order before 2026-11-29 (off by
  :math:`10^{-9}` in that case); they now equal the integral of the written density. With X2C the dipole moment
  of the file density differs from the driver's by about :math:`2\times 10^{-5}` a.u. in that example, because the
  driver uses picture-change transformed dipole integrals and the file holds the untransformed two-component
  density (see ``<X2C Picture Change Density>``).
* The properties in ``<Relativistic Response Properties>`` are found with regular expressions in the output; blocks
  are left out when the output format does not match.
* Reading the files with AIMAll, Multiwfn or critic2 was not tested here.
* Verified (2026-11-29, ``ecbrown`` build): ``utils/test_dirac_krgasscf.py`` checks for each of its
  KR-SA-GASSCF jobs (Levy-Leblond, X2C and 4-component LiH, OH Kramers-restricted, in C2 and with magnetic field,
  HCl, H\ :sub:`2`\ O in Cs, and two LiH runs that do not converge) the convergence label of both files, and
  that ``DIRAC.wfx`` and the converter output have the same natural occupations (to :math:`10^{-10}`), the same
  Kramers pair occupations, one state per root, and the same density at 13 points (relative difference below
  :math:`10^{-9}`; observed :math:`< 10^{-14}`), and that this is the density of :math:`\bar D`; for the
  Levy-Leblond LiH case also that it differs from the SCF density and that the converter's
  ``<Dipole Moment AU>`` (from a ``KRMC`` pass) equals :math:`\sum_I w_I\mu_I` of the unrelaxed state dipoles.
  In a separate check for this documentation the dipole moment of the standard-part density of both files was
  :math:`0.61078` a.u. for that case, equal to :math:`\sum_I w_I\mu_I`; the SCF file gave :math:`-1.91113`
  a.u. (the SCF value) and the native file of the unfixed build :math:`-1.91159` a.u. The test cases have real
  (or nearly real) spinor density matrices; for a case with complex ones (asymmetric H\ :sub:`2`\ O in Cs with
  X2C, :math:`|\mathrm{Im}\,D_I|` up to :math:`4\times 10^{-2}`) the two files also agreed to :math:`10^{-14}` in
  occupations, density and per-root blocks. With
  ``utils/test_dirac_2rdm_export.py`` the ``<Kramers State Specific Active 2-RDMs>`` blocks of both files were
  identical and the parser returned :math:`\mathrm{Tr}\,\Gamma = N(N-1)` for every root. ``utils/test_dirac_wfx.py``
  (SCF and KR-MCSCF files) passed.
