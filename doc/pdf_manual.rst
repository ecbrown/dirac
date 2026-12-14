:orphan:
:nosearch:

.. Master document of the PDF (LaTeX) manual, see latex_documents in conf.py.

   index.rst links almost all pages with :doc: roles, and most pages carry
   :orphan:.  The LaTeX builder only follows toctree directives, so a PDF built
   from index.rst contains little more than the link lists.  This file repeats
   the structure of index.rst with toctrees instead: the sections of index.rst
   become parts, the bold categories become chapters, and every document becomes
   a section.  The HTML navigation is not affected (this page is an orphan).

   When you add a page and link it from index.rst, add it here as well, otherwise
   it is missing from the PDF manual.  Pages that are only pulled in with
   ".. include::" (tutorials/case_studies/UF6_anion/UF6_anion2.rst) must not be
   listed, and the separate slides project in workshop-slides/ is not part of
   the manual.

===================
DIRAC documentation
===================

.. only:: html

   This page defines the table of contents of the PDF version of this
   documentation. For the web version start from the :doc:`main page <index>`.


Setting up DIRAC
================

Installation
------------

.. toctree::
   :titlesonly:

   installation/requirements
   installation/easybuild
   installation/sysadmins
   installation/general
   installation/windows
   installation/expert

Math libraries
--------------

.. toctree::
   :titlesonly:

   installation/math
   installation/mkl
   installation/tensor_libraries

MPI
---

.. toctree::
   :titlesonly:

   installation/mpi

64-bit integer support
----------------------

.. toctree::
   :titlesonly:

   installation/int64/faq
   installation/int64/math
   installation/int64/mpi64
   installation/int64/troubleshooting

Testing
-------

.. toctree::
   :titlesonly:

   installation/testing

Example installations and run scripts
-------------------------------------

.. toctree::
   :titlesonly:

   installation/examples/hpc-unistra
   installation/examples/hpc-ulille
   installation/examples/hpc-tgcc

The pam script
--------------

.. toctree::
   :titlesonly:

   pam/scratch
   pam/mpi_command
   pam/replace


Updates
=======

ChangeLog
---------

.. toctree::
   :titlesonly:

   patches/CHANGELOG

ecbrown branch
--------------

.. toctree::
   :titlesonly:

   patches/ECBROWN-CHANGES

Known problems of DIRAC14
-------------------------

.. toctree::
   :titlesonly:

   patches/KNOWN-PROBLEMS


First steps in DIRAC territory
==============================

Getting started
---------------

.. toctree::
   :titlesonly:

   tutorials/getting_started

Molecule input formats
----------------------

.. toctree::
   :titlesonly:

   molecule_and_basis/molecule_using_mol
   molecule_and_basis/molecule_using_xyz
   molecule_and_basis/molecule_with_ecp
   molecule_and_basis/troubleshooting

Basis sets
----------

.. toctree::
   :titlesonly:

   molecule_and_basis/basis
   molecule_and_basis/howto_uncontract

Data storage
------------

.. toctree::
   :titlesonly:

   manual/data
   manual/pga_wfx

Troubleshooting
---------------

.. toctree::
   :titlesonly:

   getting_help/known_problems
   getting_help/memory


Reference manual
================

.. toctree::
   :titlesonly:

   manual/index

\*\*DIRAC
---------

.. toctree::
   :titlesonly:

   manual/dirac
   manual/optimize

\*\*GENERAL
-----------

.. toctree::
   :titlesonly:

   manual/general
   manual/parallel

\*\*MOLECULE
------------

.. toctree::
   :titlesonly:

   manual/molecule

\*\*HAMILTONIAN
---------------

.. toctree::
   :titlesonly:

   manual/hamiltonian
   manual/dftcfun
   manual/dft
   manual/effqed
   manual/xamfi
   manual/amfi
   manual/x2c
   manual/fde
   manual/pcm
   manual/pcmsolver
   manual/pelib

\*\*WAVE FUNCTION
-----------------

.. toctree::
   :titlesonly:

   manual/wave_function
   manual/wave_function/scf
   manual/wave_function/mp2cal
   manual/wave_function/resolve
   manual/wave_function/goscip
   manual/wave_function/cosci
   manual/wave_function/dirrci
   manual/wave_function/lucita
   manual/wave_function/krci
   manual/wave_function/krmcscf
   manual/wave_function/relccsd
   manual/wave_function/reladc
   manual/wave_function/polprp
   manual/wave_function/mvocal
   manual/wave_function/mp2no
   manual/wave_function/laplce
   manual/wave_function/exacorr
   manual/wave_function/caspt2

\*\*ANALYZE
-----------

.. toctree::
   :titlesonly:

   manual/analyze
   manual/analyze/mulpop
   manual/analyze/privec
   manual/analyze/prjana
   manual/analyze/localization
   manual/analyze/density
   manual/analyze/rho1

\*\*PROPERTIES
--------------

.. toctree::
   :titlesonly:

   manual/properties
   manual/properties/expectation
   manual/properties/excitation
   manual/properties/linear_response
   manual/properties/quadratic_response
   manual/properties/molgrd
   manual/properties/nmr
   manual/properties/stex
   manual/properties/nqcc
   manual/properties/esr

\*\*VISUAL
----------

.. toctree::
   :titlesonly:

   manual/visual

\*\*INTEGRALS
-------------

.. toctree::
   :titlesonly:

   manual/integrals

\*\*GRID
--------

.. toctree::
   :titlesonly:

   manual/grid

\*\*MOLTRA
----------

.. toctree::
   :titlesonly:

   manual/moltra

Notes
-----

.. toctree::
   :titlesonly:

   manual/one_electron_operators
   manual/orbital_strings
   manual/groupchain


Tutorials and walkthrus
=======================

Basis sets
----------

.. toctree::
   :titlesonly:

   tutorials/relbas
   tutorials/augmentation

SCF start guess
---------------

.. toctree::
   :titlesonly:

   tutorials/start_guess/atomic_start
   tutorials/start_guess/atomic_huckel
   tutorials/atomic_start2

Restarting and multi-step jobs
------------------------------

.. toctree::
   :titlesonly:

   tutorials/restart/scf
   tutorials/restart/x2c
   tutorials/restart/coupled_cluster
   tutorials/restart/dfcoef_and_dfpcmo
   tutorials/restart/troubleshooting

Natural orbitals
----------------

.. toctree::
   :titlesonly:

   tutorials/natural-orbital/mp2no
   tutorials/natural-orbital/fno++

Python interface with ASE
-------------------------

.. toctree::
   :titlesonly:

   tutorials/ase/ase

2-component Hamiltonians
------------------------

.. toctree::
   :titlesonly:

   tutorials/two_component_hamiltonians/xamfX2C
   tutorials/two_component_hamiltonians/x2c_mol_loc
   tutorials/two_component_hamiltonians/molecular_mean_field
   tutorials/two_component_hamiltonians/hamiltonians
   tutorials/two_component_hamiltonians/example

Relativistic effective core potentials
--------------------------------------

.. toctree::
   :titlesonly:

   tutorials/ecp/first
   tutorials/ecp/combine

Nonrelativistic limit
---------------------

.. toctree::
   :titlesonly:

   tutorials/reproducing_nr_results

DFT
---

.. toctree::
   :titlesonly:

   tutorials/dft/tddft
   tutorials/dft/bsse
   tutorials/dft/cam
   tutorials/dft/troubleshooting
   tutorials/dft/tddft_1score_N2
   tutorials/dft/bed

Orbital manipulations
---------------------

.. toctree::
   :titlesonly:

   tutorials/frozen_orbitals/tutorial
   tutorials/atomic_shift/tutorial

Long-range WFT/short-range DFT
------------------------------

.. toctree::
   :titlesonly:

   tutorials/srDFT/general

Property calculations
---------------------

.. toctree::
   :titlesonly:

   tutorials/simple_magnetic_balance/tutorial
   tutorials/properties/complex_response
   tutorials/lao_magnetizabilities/lao-magnetizabilities
   tutorials/properties/dipmom-polariz
   tutorials/properties/mcscf_properties
   tutorials/spinrot/tutorial
   tutorials/rotg/tutorial
   tutorials/pvcsr/tutorial
   tutorials/pvcefg/tutorial

X-ray spectroscopy
------------------

.. toctree::
   :titlesonly:

   tutorials/x_ray/CO_N2_IP1s/tutorial
   tutorials/x_ray/water_Kedge/tutorial
   tutorials/x_ray/BED_Ba/tutorial

Spectroscopy
------------

.. toctree::
   :titlesonly:

   tutorials/properties/scfexc/tutorial
   tutorials/polprp/general
   tutorials/polprp/osmium

Analysis
--------

.. toctree::
   :titlesonly:

   tutorials/analysis/projection_analysis
   tutorials/localization/tutorial

Visualization
-------------

.. toctree::
   :titlesonly:

   tutorials/visual/general/tutorial
   tutorials/visual/orbital_densities/tutorial
   tutorials/visual/magnetizability_density/tutorial
   tutorials/visual/mep/tutorial
   tutorials/visual/radial_distributions/tutorial

Open-shell SCF
--------------

.. toctree::
   :titlesonly:

   tutorials/open_shell_scf/aoc
   tutorials/open_shell_scf/converging_atoms

Coupled-Cluster
---------------

.. toctree::
   :titlesonly:

   tutorials/highspin_cc/O2
   tutorials/cc_memory_count/count_cc_memory
   tutorials/hybrid_parallel_cc_run/hybrid_parallel_cc_run

Case studies
------------

.. toctree::
   :titlesonly:

   tutorials/case_studies/Ir/Ir_16plus
   tutorials/case_studies/CmF/CmF
   tutorials/case_studies/MnO6
   tutorials/case_studies/UF6_molecule/UF6
   tutorials/case_studies/UF6_anion/UF6_anion
   tutorials/case_studies/UO6_6minus/UO6_6minus
   tutorials/case_studies/LuF3/LuF3
   tutorials/nmr_uf3cl3/tutorial

.. the two ADC tutorials have no title of their own, so each gets a chapter;
   the toctrees are hidden because HTML cannot link documents without a title

ADC: triatomic molecule
-----------------------

.. toctree::
   :hidden:

   tutorials/reladc/triatomic_molecule

ADC: atom
---------

.. toctree::
   :hidden:

   tutorials/reladc/atom

Polarizable continuum model
---------------------------

.. toctree::
   :titlesonly:

   tutorials/pcm/pcm_basics
   tutorials/pcm/pcm_scf
   tutorials/pcm/pcm_response

Polarizable embedding (PE) model
--------------------------------

.. toctree::
   :titlesonly:

   tutorials/polarizable_embedding/pe_scf
   tutorials/polarizable_embedding/pe_response

Frozen density embedding (FDE)
------------------------------

.. toctree::
   :titlesonly:

   tutorials/fde_nmr/tutorial

Davidson corrections for relCI
------------------------------

.. toctree::
   :titlesonly:

   tutorials/relci_q_corrections/q_corrections

Quantum electrodynamics (QED)
-----------------------------

.. toctree::
   :titlesonly:

   tutorials/qed/effqed

Utility programs
----------------

.. toctree::
   :titlesonly:

   tutorials/utils/twofit
   tutorials/utils/vibcal
   tutorials/utils/cfread
   tutorials/utils/labread

Python interface with OpenFermion
---------------------------------

.. toctree::
   :titlesonly:

   tutorials/openfermion/openfermion-dirac

Integrals for external DMRG codes
---------------------------------

.. toctree::
   :titlesonly:

   tutorials/dmrg/integral_generation

Outdated tutorials (need update)
--------------------------------

.. toctree::
   :titlesonly:

   tutorials/dusty_attic/dirrci
   tutorials/dusty_attic/goscip
   tutorials/dusty_attic/lucita
   tutorials/dusty_attic/moltra
   tutorials/dusty_attic/mp2
   tutorials/dusty_attic/open_shells


Exercises
=========

.. toctree::
   :titlesonly:

   exercises/Corrientes2012/index
   exercises/TCCM2021/index


Development
===========

Public and private repositories
-------------------------------

.. toctree::
   :titlesonly:

   development/multiple-remotes
   development/contributing-changes

Code review
-----------

.. toctree::
   :titlesonly:

   development/code_review

Releasing
---------

.. toctree::
   :titlesonly:

   development/release_preparation
   development/patch_preparation
   development/beta_testing
   development/commit_policy

Programming
-----------

.. toctree::
   :titlesonly:

   development/rules
   development/testing
   development/adding_moving_removing_sources
   development/input_reading
   development/relccsd
   development/external_projects
   development/cdash
   development/windows
   development/profiling
   development/debugging
   development/museum
   development/further_development
   development/good_fortran_90_practices
   development/faq

Data schema and the CHECKPOINT file
-----------------------------------

.. toctree::
   :titlesonly:

   development/checkpoint
   development/dfcoef

Basis sets
----------

.. toctree::
   :titlesonly:

   development/test_basis_sets

Moving code between machines
----------------------------

.. toctree::
   :titlesonly:

   development/transfering_uncommitted_code

Notes
-----

.. toctree::
   :titlesonly:

   development/screening
   development/int8
   development/num_constants
   development/xml
   development/static_linking
   development/diag
   development/one-electron-property-operators
   development/documentation_howto


Bibliography
============

.. toctree::
   :titlesonly:

   zreferences
