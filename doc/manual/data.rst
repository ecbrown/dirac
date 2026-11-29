:orphan:
 

Data Handling in DIRAC
======================

Since release DIRAC23 all data suitable for restart and analysis purposes is stored on the file CHECKPOINT.h5

This file is in hdf5 format allowing for easy export of the generated data to other formats. The structure is
given by the data schema of which some important elements are highlighted below. This is usually so-called compound data,
also called data types, consisting of multiple individual elements. A full description can be found in the file `utils/DIRACschema.txt`,
we will merely summarize the most useful data here. For users familiar with Jupyter notebooks we recommend having a look
at the directory `demo_notebooks` that contains the Jupyter Notebook `DiracDataTutorial.ipynb` that demonstrates 
how data can be imported in Python for further processing. Similarly you may consult the notebook `TrexioConverter.ipynb`
to see how data can be converted to the TREXIO format. For developers we furthermore recommend consulting the
section on the CHECKPOINT file in the developer manual.

input
-----

This section contains of two sets of data: the `molecule` data type and the `aobasis` data type. 
 * The `molecule` data type contains the topology of the molecule with coordinates in xyz format, nuclear symbols and charges.
 * The `aobasis` data type contains all information regarding the employed atomic orbital basis: location of the expansion centers, exponential parameters, contraction coefficients, etc.

result
------

The amount of data in this section depends on the calculation that is carried out. Of interest for analysis is
typically the data type `mobasis` that contains the molecular orbitals and their energies. This data type is found for instance in
the `result/wavefunctions/scf` subsection that also contains the total energy of the SCF wavefunction.

Not all data is yet written to the CHECKPOINT file, for energies of wave functions other than SCF or MP2 it is still necessary to
consult the standard output file. In future releases the amount of data stored on CHECKPOINT.h5 will likely increase, but the aim
is to keep this file concise, large datasets like transformed 2-electron integrals will still be stored in a different file.


.. _krsagasscf_checkpoint:

KR-SA-GASSCF results (ecbrown fork)
-----------------------------------

*Only in the* ``ecbrown`` *branch of DIRAC.* A KR-SA-GASSCF run (see :ref:`KRMCSCF_.SAMCSCF` and the
related keywords) writes the group ``/result/krmcscf_sagasscf``, declared in ``utils/DIRACschema.txt``.

Spinor indices refer to the *canonical* order of the electronic Kramers pairs: the inactive pairs
(fermion irrep 1, then 2), then the active pairs of GAS 1, GAS 2, ..., GAS N (each by fermion irrep),
then the secondary pairs; positronic solutions are left out. Kramers pair :math:`p` gives the spinors
:math:`2p-1` (unbarred) and :math:`2p` (barred). Matrices are flattened in row-major order (last index
fastest), one block after the other for the roots or root pairs; real and imaginary parts are separate
datasets. :math:`n_s` is the number of electronic spinors and :math:`n_a` the number of active spinors.
Energies are in hartree, other quantities in atomic units.

.. list-table::
   :header-rows: 1
   :widths: 25 75
   :class: longtable

   * - Dataset
     - Content
   * - ``active``
     - 1 when the KR-SA-GASSCF driver ran
   * - ``ku_mode``
     - 0 Kramers-restricted, 1 Kramers-unrestricted (:ref:`KRMCSCF_.KUMODE` or magnetic field)
   * - ``n_gas``, ``n_inactive_kp``, ``n_active_kp``, ``n_active_elec``
     - numbers of GAS spaces, inactive and active Kramers pairs, active electrons
   * - ``n_elec_kp``, ``n_spinors``
     - numbers of electronic Kramers pairs and spinors (:math:`n_s` = 2 ``n_elec_kp``)
   * - ``n_roots``, ``n_ktdm``, ``n_si``
     - numbers of roots, transition density matrices and state-interaction entries
   * - ``has_zvec``
     - 1 unless :ref:`KRMCSCF_.NOZVEC` was given
   * - ``sa_energy``, ``gnorm``
     - state-averaged energy and norm of the orbital gradient at the final orbitals
   * - ``converged``
     - 1 if the orbital optimization converged (``gnorm`` :math:`\le` ``gnorm_threshold``), else 0
   * - ``convergence_status``
     - 0 converged, 1 maximum number of macro iterations reached, 2 orbitals not optimized
       (:ref:`KRMCSCF_.MAX MACRO` 0), 3 stopped because :math:`|E_{\mathrm{CI}}-E_{\mathrm{DM}}|` was too large
   * - ``convergence``
     - the convergence message of the output (string, blank-padded to 256 characters), e.g.
       ``converged after 3 macro iterations: ||g_orb|| =  1.14E-13 <= threshold  1.00E-12``
   * - ``n_macro``, ``gnorm_threshold``, ``e_ci_minus_e_dm``
     - number of macro iterations done, the threshold :ref:`KRMCSCF_.THRESH`, and :math:`E_{\mathrm{CI}}-E_{\mathrm{DM}}`
       (state-averaged CI energy minus the energy from the density matrices) at the final orbitals
   * - ``mobasis``
     - group with the final KR-SA-GASSCF orbitals in the layout of ``/result/wavefunctions/scf/mobasis``:
       ``n_basis``, ``n_mo``, ``n_po``, ``nz``, ``n_fsym`` and ``symmetry`` (copied from the SCF group),
       ``orbitals``, ``eigenvalues`` (the diagonal of the Fock matrix :math:`F^C+F^V` of the final orbitals,
       not orbital energies of an eigenvalue problem), ``occupations`` (:math:`\tfrac{1}{2}(\bar D_{2p-1,2p-1} +
       \bar D_{2p,2p})` per Kramers pair, see below), ``shell_id`` (-2 positronic, -1 inactive, 1 active,
       0 secondary), ``orbitals_source`` (a string that says what the group holds and repeats the convergence
       message), and the C1 data of the section on C1 spinor data below
   * - ``x2c_mobasis/mobasis``
     - the same for ``/result/wavefunctions/scf/x2c_mobasis/mobasis``, if the SCF group has it (DIRAC does not
       allow KR-MCSCF with ``.X2Cmmf``, so this group is not expected)
   * - ``weights``, ``energies``, ``root_irrep``
     - normalized weight, total energy and symmetry index of the sector of each root (1 for the sector
       with all symmetries)
   * - ``bfield``
     - magnetic field :math:`(B_x, B_y, B_z)` used by the driver
   * - ``kp_to_iorb``
     - DIRAC orbital index (1-based, over all fermion irreps, positronic orbitals included) of each
       canonical Kramers pair
   * - ``kp_igas``
     - GAS space of each canonical Kramers pair (0 for inactive and secondary pairs)
   * - ``gas_table``
     - four integers per GAS space: index, number of Kramers pairs, minimum and maximum accumulated
       number of electrons (as in :ref:`KRMCSCF_.GAS SHELLS`)
   * - ``krdm_unrel_re``, ``krdm_unrel_im``
     - unrelaxed spinor one-particle density matrix of every root, :math:`n_{\mathrm{roots}}\times n_s\times n_s`;
       inactive spinors have occupation 1
   * - ``krdm_rel_re``, ``krdm_rel_im``
     - Z-vector relaxed spinor one-particle density matrices (copies of the unrelaxed ones with
       :ref:`KRMCSCF_.NOZVEC`)
   * - ``ktdm_pairs``
     - root pairs :math:`(I, J)`, :math:`I<J`, of the transition density matrices
   * - ``ktdm_re``, ``ktdm_im``
     - transition density matrices :math:`\langle\Psi_I|a^\dagger_p a_q|\Psi_J\rangle`,
       :math:`n_{\mathrm{ktdm}}\times n_s\times n_s`
   * - ``si_idx``
     - (bra, ket, operator) for every state-interaction entry; operator 1 = ``DIPLEN``,
       2 = ``DIPLEN_UNRELAXED``, 3 = ``ANGMOM``, 4 = ``SPIN_S``, 5 = ``DIRAC_ALPHA``
       (:math:`c\boldsymbol{\alpha}`, 4-component Hamiltonians only)
   * - ``si_vals``
     - :math:`x`, :math:`y`, :math:`z` component and norm of every entry, see below
   * - ``has_kdm2``
     - 1 when the active two-particle density matrices were exported (``DIRAC_PGA_EXPORT_2RDM=1``)
   * - ``kdm2_n_act``
     - number of active spinors :math:`n_a` = 2 ``n_active_kp``
   * - ``kdm2_act_map``
     - canonical spinor index (1-based) of each active index
   * - ``kdm2_act_re``, ``kdm2_act_im``
     - active two-particle density matrix :math:`\Gamma_{pqrs}` of every root,
       :math:`n_{\mathrm{roots}}\times n_a^4`, :math:`p` slowest and :math:`s` fastest

For bra = ket the ``si_vals`` are expectation values: the electric dipole moment (electronic part
:math:`-\langle\mathbf{r}\rangle` plus the nuclear contribution) from the relaxed (operator 1) or unrelaxed
(operator 2) density matrix, and :math:`\langle\hat{\mathbf{L}}\rangle`, :math:`\langle\hat{\mathbf{S}}\rangle`
and :math:`\langle c\boldsymbol{\alpha}\rangle` from the relaxed density matrix; the fourth number is the
length of the vector. For bra :math:`\ne` ket they are the moduli :math:`|\langle I|\hat{O}_x|J\rangle|`, etc.,
of the transition matrix elements (for the dipole with the sign of the larger of the real and imaginary part),
and the fourth number is the square root of the sum of the squared moduli.

The two-particle density matrices are

.. math::

   \Gamma_{pqrs} = \langle a^\dagger_p a^\dagger_r a_s a_q\rangle, \qquad
   \sum_{pr}\Gamma_{pprr} = N_{\mathrm{act}}(N_{\mathrm{act}}-1),

over the active spinors in DIRAC's internal order: for each fermion irrep the unbarred and then the barred
spinors of its active Kramers pairs (for 5 active Kramers pairs and no inactive ones ``kdm2_act_map`` is
``1 3 5 7 9 2 4 6 8 10``). DIRAC stores only one triangle of the pair index :math:`(pq)\leftrightarrow(rs)`;
the exporter adds the swapped element, so that :math:`\Gamma_{pqrs}=\Gamma_{rspq}`.
``utils/test_dirac_2rdm_export.py`` checks for every root the trace above, the partial trace
:math:`\sum_r\Gamma_{pqrr}=(N_{\mathrm{act}}-1)D_{pq}` with the active block of the state one-particle density
matrix, the pair symmetry and the hermiticity :math:`\Gamma_{pqrs}=\Gamma_{qpsr}^*`. For this documentation it
was run with the ``ecbrown`` build (LiH, STO-3G, Levy-Leblond Hamiltonian, 2 and 4 active electrons in 5 Kramers
pairs, 17 and 4 roots) and all checks passed, with deviations below :math:`3\times 10^{-13}`. These cases are
real-valued; complex and quaternion cases were not checked.

The state-averaged density of the run is that of the averaged spinor one-particle density matrix
(weights :math:`w_I` from ``weights``, :math:`D^{(I)}` from ``krdm_unrel_re`` and ``krdm_unrel_im``)

.. math::

   \bar D_{pq} = \sum_I w_I\, D^{(I)}_{pq}, \qquad
   \rho(\mathbf{r}) = \sum_{pq} \bar D_{pq}\, \psi_p^\dagger(\mathbf{r})\, \psi_q(\mathbf{r}),

with the spinors :math:`\psi_p` of ``/result/krmcscf_sagasscf/mobasis/orbitals_C1`` (canonical order; the
two-spinor form of a Kramers pair is given in :doc:`pga_wfx`). This is the density for which the orbitals were optimized, and the density written
to both PGA-WFX-2.0 files. The KR-SA-GASSCF spinors are not natural spinors of :math:`\bar D` (in the LiH
example the off-diagonal elements reach 0.08), so the occupations alone do not give it:
``occupations_C1`` holds the diagonal of :math:`\bar D` (see the C1 section below), and the file MCDENS
holds its active block in quaternion form.

The SCF group ``/result/wavefunctions/scf`` is not changed by a KR-SA-GASSCF run: its energy, orbitals,
orbital energies, occupations, shell ids and C1 data are those of the SCF wave function, and ``h5towfx.x``
(which reads ``orbitals`` and ``occupations`` of the group named on its command line), the TREXIO notebook in
``demo_notebooks`` and other readers of the group get the SCF wave function. ``h5towfx.x`` prints a note when
the file also holds a KR-SA-GASSCF ensemble, and it refuses ``krmcscf_sagasscf`` as group name, because the
state-averaged density cannot be written from orbitals and occupations; use the PGA-WFX-2.0 files for it.
(Before a fix of 2026-11-29 the run overwrote ``/result/wavefunctions/scf/energy`` with the state-averaged
energy and the SCF orbitals with the KR-SA-GASSCF ones while keeping the SCF occupations, so that the group
described neither wave function.)

When the orbital optimization did not converge (``converged`` = 0), the datasets of the group hold the results of
the last iteration; ``occupations_C1_source`` of ``mobasis`` then starts with ``NOT CONVERGED``, and
``orbitals_source`` ends with the convergence message in any case.


X2C picture-change data (ecbrown fork)
--------------------------------------

*Only in the* ``ecbrown`` *branch of DIRAC.* Every X2C run (:ref:`HAMILTONIAN_.X2C`) with a small-component
basis stores, after the X2C transformation, the data needed to rebuild 4-component picture-change transformed spinors in the group
``/result/x2c_pct``, together with the C1 large- and small-component basis sets as ``/input/aobasis/3`` and
``/input/aobasis/5``. There is no keyword to switch this off.

.. list-table::
   :header-rows: 1
   :widths: 25 75
   :class: longtable

   * - Dataset
     - Content
   * - ``active``
     - 1 when the data were written
   * - ``nfsym``, ``nz``, ``nzc1``
     - number of fermion irreps; quaternion dimension in the symmetry-adapted and in the C1 basis
   * - ``nao_4c_c1``, ``nao_l_c1``, ``nao_s_c1``
     - numbers of C1 basis functions: large plus small, large, small
   * - ``naosh_all``, ``naosh_l``
     - 4-component and large-component basis functions per fermion irrep
   * - ``pct_so``
     - X2C picture-change transformation matrices (``pctmtAO`` on X2CMAT) of every fermion irrep
   * - ``c1coef_map``
     - linear map from symmetry-adapted 4-component coefficients to C1 coefficients
   * - ``orbitals_4c_pc_C1``
     - 4-component picture-change transformed spinors in the C1 basis (written with the C1 spinor data
       described below, in two-component runs)

``c1coef_map`` holds up to :math:`16\,n^2` real numbers, :math:`n` being the number of large plus small basis
functions, i.e. about 128 MB for :math:`n=1000`. These data are used by ``utils/dirac_to_expanded_wfx.py``
for the ``<X2C Picture Change Density>`` block of PGA-WFX-2.0 files (see :doc:`pga_wfx`).


C1 spinor data after the wave function step (ecbrown fork)
----------------------------------------------------------

*Only in the* ``ecbrown`` *branch of DIRAC.* After the wave function step (:ref:`DIRAC_.WAVE FUNCTION`) the
branch writes, whenever SCF or KR-MCSCF orbitals are available, C1 (desymmetrized) spinor data to ``/result/wavefunctions/scf/mobasis`` (to
``/result/wavefunctions/scf/x2c_mobasis/mobasis`` in two-component runs that have this group); after KR-SA-GASSCF
it writes them for the SCF orbitals to that group and for the KR-SA-GASSCF orbitals to
``/result/krmcscf_sagasscf/mobasis``. Upstream DIRAC writes ``eigenvalues_C1`` and ``orbitals_C1`` only in some
cases, e.g. with :ref:`GENERAL_.ACMOUT`. The datasets are

* ``eigenvalues_C1`` and ``orbitals_C1``: orbital energies and coefficients in the C1 basis;
* ``occupations_C1``: occupation of every Kramers pair between 0 and 1 (1 = both spinors occupied);
* ``shell_id_C1``: -2 positronic, -1 closed shell or inactive, 0 virtual or secondary, :math:`k>0` open shell
  :math:`k` (SCF) or active (KR-MCSCF and KR-SA-GASSCF, value 1);
* ``occupations_C1_source``: a string (blank-padded to 256 characters) that says what ``occupations_C1`` holds
  (``SCF occupations``, ``KR-MCSCF natural orbital occupations (...)``, ``KR-SA-GASSCF state-averaged 1-RDM
  (CI_UNRELAXED): diagonal elements ...``, or ``SCF occupation pattern on the KR-MCSCF orbitals ...`` when a
  KR-MCSCF run left no density); after a KR-SA-GASSCF run that did not converge it starts with
  ``NOT CONVERGED (see /result/krmcscf_sagasscf/convergence):``.

When the calculation uses symmetry, the C1 large-component basis and, for 4-component Hamiltonians, the C1
small-component basis are written as ``/input/aobasis/3`` and ``/input/aobasis/4``. The coefficients are the
SCF orbitals or, after KR-MCSCF (standard driver), the KR-MCSCF orbitals (natural orbitals when they are on the
KRMCSCF file or can be obtained from the file MCDENS); the standard KR-MCSCF driver thus still writes its orbitals
into the SCF group. With two fermion irreps the orbitals of both irreps are merged class by class. The orbital
energies are the SCF ones, except in ``/result/krmcscf_sagasscf/mobasis``.

After KR-SA-GASSCF the C1 data in ``/result/krmcscf_sagasscf/mobasis`` are those of the final KR-SA-GASSCF
orbitals (never natural orbitals), permuted into the canonical order described above, i.e. the spinor basis of
``/result/krmcscf_sagasscf``. ``occupations_C1`` of canonical Kramers pair :math:`p` is
:math:`\tfrac{1}{2}(\bar D_{2p-1,2p-1} + \bar D_{2p,2p})`, the diagonal of the state-averaged matrix :math:`\bar D`
above (1 for inactive pairs); these are not natural occupations, and together with the orbitals they do not give
the state-averaged density. ``shell_id_C1`` is -1 for the inactive, 1 for the active and 0 for the secondary pairs.
``eigenvalues_C1`` are the diagonal Fock matrix elements of ``eigenvalues`` of that group. The C1 data of the SCF
group are those of the SCF orbitals with the SCF occupations and shell ids, as after an SCF-only run
(``utils/test_dirac_krgasscf.py`` compares them). (Before the fixes of 2026-11-29 the SCF group held the
KR-SA-GASSCF orbitals, first with the SCF occupations and then with the state-averaged ones.) The work directory
also receives the file ``PGA_WFX_META.txt`` (see :doc:`pga_wfx`).

Other modules read ``orbitals_C1``, for example ExaCorr and the VISUAL spinor-component export; the effect of this
synchronization on them was not checked.

