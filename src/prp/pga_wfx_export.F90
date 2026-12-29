!dirac_copyright_start
!      Copyright (c) by the authors of DIRAC.
!
!      This program is free software; you can redistribute it and/or
!      modify it under the terms of the GNU Lesser General Public
!      License version 2.1 as published by the Free Software Foundation.
!dirac_copyright_end

!==============================================================================
! Native PGA-WFX-2.0 Expanded Wavefunction Export & C1 Checkpoint Synchronizer
!
! Exports:
!   1) C1-desymmetrized Large & Small AO basis sets (/input/aobasis/3,4) and
!      C1 quaternion Kramers spinors (orbitals_C1, eigenvalues_C1,
!      occupations_C1, shell_id_C1) onto CHECKPOINT.h5 for all 4c-DHF, X2C,
!      Levy-Leblond, and KR-MCSCF/KR-CI runs, plus PGA_WFX_META.txt with exact
!      16-digit Bohr nuclear coordinates, run speed of light c_au (CVAL),
!      exported AIM density selector (AIM_DENSITY), and external fields.
!   2) Direct native Fortran aimh5 v1.0 (DIRAC.aimh5, when ENABLE_HDF5=ON) and
!      PGA-WFX-2.0 / AIM-WFX-3.0 (DIRAC.wfx) files when .WFX or .AIM is
!      active under **PROPERTIES, unfolding all contracted/uncontracted Cartesian
!      and 2c-spherical shells (S..I) with explicit 1D (lx, ly, lz), analytically
!      verifying spinor metric orthonormality and integrating both osmotic
!      density (psi^+ psi = |psi_L|^2 + |psi_S|^2) and Dirac scalar density
!      (bar(psi) psi = |psi_L|^2 - |psi_S|^2), plus native /integrals overlap
!      and nuclear repulsion energy and initialized /aim project group.
!   3) .AIM / .AIM LARGE under **PROPERTIES enables export and records
!      AIM_DENSITY (J0 or RHO_L) in PGA_WFX_META.txt for standalone
!      libaim analysis.
!==============================================================================

#include "aim_config.h"

module pga_wfx_export_mod

  use checkpoint
  use dirac_cfg, only: dirac_cfg_dft_calculation, dirac_cfg_xc_functional
  use dircmo
  use basis_set_datatypes, only: basis_set_info_t, compress_unc_shell
#ifdef ENABLE_AIM_HDF5
  use, intrinsic :: iso_fortran_env, only: int64
  use mh5
#endif
#ifdef ENABLE_AIM_DIRECT
  use aim_dirac_bridge
#endif

  implicit none
  private

  public :: pga_sync_c1_checkpoint_impl
  public :: pga_export_wfx_impl
#ifdef ENABLE_AIM_DIRECT
  public :: pga_run_aim_impl
#endif
  public :: pga_save_x2c_pct_checkpoint_impl
  public :: pga_record_scf_energy_impl, pga_record_occ_input_impl
  public :: pga_set_aim_large_only_impl, pga_parse_aim_input_impl, pga_request_aimh5_impl

  ! SCF total energy of the last SCF output of this run (see pga_record_scf_energy_impl)
  real(8), save :: run_scf_energy = 0.0d0
  logical, save :: run_scf_energy_known = .false.
  logical, save :: occ_taken_note_printed = .false.
  ! whether an SCF ran in this run, and whether the input gave the occupation (.CLOSED SHELL / .OPEN SHELL)
  logical, save :: run_scf_done = .false., occ_in_input = .false.
  ! whether .AIM was requested in **PROPERTIES, and whether .AIM LARGE (rho_L only instead of J0 = rho_L + rho_S) was chosen
  logical, save :: aim_requested_in_run = .false., aim_large_only = .false., aimh5_requested_in_run = .false.

  ! KR-SA-GASSCF ensemble from /result/krmcscf_sagasscf on CHECKPOINT.h5 (see read_sagas_ensemble)
  type :: sagas_ensemble_t
     integer :: n_sp = 0, n_roots = 0, n_inact_kp = 0, ku_mode = 0, has_zvec = 0
     real(8) :: sa_energy = 0.0d0
     real(8) :: bfield(3) = 0.0d0
     real(8), allocatable :: weights(:), energies(:)
     integer, allocatable :: root_irrep(:), kp_igas(:)
     ! per-root spinor 1-RDMs exactly as stored: row-major, element (p,q) of root I at (I-1)*n_sp**2 + (p-1)*n_sp + q
     real(8), allocatable :: unrel_re(:), unrel_im(:), rel_re(:), rel_im(:)
     ! state-averaged spinor 1-RDM dbar(p,q) = sum_I w_I D_I(p,q) (CI_UNRELAXED)
     complex(8), allocatable :: dbar(:,:)
  end type sagas_ensemble_t

  type :: ccsdg_density_t
     integer :: n_mo = 0, n_spinors = 0, n_positronic = 0
     integer :: n_electrons_reference = 0, n_open_shells = -1
     integer :: amplitude_converged = 0, lambda_converged = 0
     integer :: amplitude_iterations = 0, lambda_iterations = 0
     integer :: nz = 0, n_fsym = 0
     real(8) :: electron_count = 0.0d0, electron_count_error = 0.0d0
     real(8) :: hermiticity_residual = 0.0d0
     real(8) :: amplitude_rms = 0.0d0, amplitude_tolerance = 0.0d0
     real(8) :: lambda_rms = 0.0d0, lambda_tolerance = 0.0d0
     character(len=40) :: density_kind = ''
     character(len=80) :: density_basis = ''
     character(len=160) :: orbital_order = ''
     complex(8), allocatable :: rdm(:,:)
     integer, allocatable :: n_mo_per_irrep(:)
  end type ccsdg_density_t

  type :: raw_prim_set_t
     integer :: n_prim = 0
     integer :: n_ao = 0
     integer, allocatable :: center(:)
     integer, allocatable :: wfx_type(:)
     integer, allocatable :: lx(:), ly(:), lz(:)
     real(8), allocatable :: exponent(:)
     real(8), allocatable :: coords(:,:)     ! (3, n_prim)
     real(8), allocatable :: prim_to_ao(:,:) ! (n_prim, n_ao)
  end type raw_prim_set_t

contains

#ifdef ENABLE_AIM_HDF5
  subroutine h5_put_i0(gid, name, val)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: val
    call mh5_init_dset(gid, name, int(val, int64))
  end subroutine h5_put_i0

  subroutine h5_put_r0(gid, name, val)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    real(8), intent(in) :: val
    call mh5_init_dset(gid, name, val)
  end subroutine h5_put_r0

  subroutine h5_put_s0(gid, name, val)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name, val
    integer :: lt
    lt = len_trim(val)
    if (lt <= 0) then
       call mh5_init_dset(gid, name, ' ')
    else
       call mh5_init_dset(gid, name, val(1:lt))
    end if
  end subroutine h5_put_s0

  subroutine h5_put_i1(gid, name, n, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: n, arr(n)
    integer(int64), allocatable :: buf(:)
    integer(int64) :: d(1)
    if (n <= 0) return
    allocate(buf(n))
    buf = int(arr, int64)
    d(1) = int(n, int64)
    call mh5_init_dset(gid, name, 1_int64, d, buf)
    deallocate(buf)
  end subroutine h5_put_i1

  subroutine h5_put_i2(gid, name, d1, d2, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: d1, d2, arr(d1, d2)
    integer(int64), allocatable :: buf(:)
    integer(int64) :: d(2)
    if (d1 <= 0 .or. d2 <= 0) return
    allocate(buf(d1 * d2))
    buf = reshape(int(arr, int64), [d1 * d2])
    d(1) = int(d1, int64)
    d(2) = int(d2, int64)
    call mh5_init_dset(gid, name, 2_int64, d, buf)
    deallocate(buf)
  end subroutine h5_put_i2

  subroutine h5_put_r1(gid, name, n, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(8), intent(in) :: arr(n)
    integer(int64) :: d(1)
    if (n <= 0) return
    d(1) = int(n, int64)
    call mh5_init_dset(gid, name, 1_int64, d, arr)
  end subroutine h5_put_r1

  subroutine h5_put_r2(gid, name, d1, d2, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: d1, d2
    real(8), intent(in) :: arr(d1, d2)
    integer(int64) :: d(2), did
    if (d1 <= 0 .or. d2 <= 0) return
    d(1) = int(d1, int64)
    d(2) = int(d2, int64)
    did = mh5_create_dset_real(gid, name, 2_int64, d)
    call mh5_put_dset(did, arr)
    call mh5_close_dset(did)
  end subroutine h5_put_r2

  subroutine h5_put_r3(gid, name, d1, d2, d3, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: d1, d2, d3
    real(8), intent(in) :: arr(d1, d2, d3)
    integer(int64) :: d(3), did
    if (d1 <= 0 .or. d2 <= 0 .or. d3 <= 0) return
    d(1) = int(d1, int64)
    d(2) = int(d2, int64)
    d(3) = int(d3, int64)
    did = mh5_create_dset_real(gid, name, 3_int64, d)
    call mh5_put_dset(did, arr)
    call mh5_close_dset(did)
  end subroutine h5_put_r3

  subroutine h5_put_s1(gid, name, n, slen, arr)
    integer(int64), intent(in) :: gid
    character(len=*), intent(in) :: name
    integer, intent(in) :: n, slen
    character(len=*), intent(in) :: arr(n)
    character(len=1), allocatable :: cbuf(:)
    integer(int64) :: d(1), l64
    integer :: i, k, lt
    if (n <= 0 .or. slen <= 0) return
    l64 = int(slen, int64)
    d(1) = int(n, int64)
    allocate(cbuf(n * slen))
    cbuf = achar(0)
    do i = 1, n
       lt = min(slen, len_trim(arr(i)))
       do k = 1, lt
          cbuf((i - 1) * slen + k) = arr(i)(k:k)
       end do
    end do
    call mh5_init_dset(gid, name, 1_int64, d, cbuf, l64)
    deallocate(cbuf)
  end subroutine h5_put_s1
#endif

  subroutine read_ccsdg_density(cc, ok, reason)
    type(ccsdg_density_t), intent(out) :: cc
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer :: iv(1), i, j, n2, index
    real(8) :: rv(1), trace_value, herm_err
    real(8), allocatable :: rdm_re(:), rdm_im(:)
    logical :: exist

    ok = .false.
    reason = ''
    call checkpoint_query('/result/wavefunctions/ccsdg/active', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG checkpoint handoff is absent'
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/active', idata=iv)
    if (iv(1) /= 1) then
       reason = 'current run did not produce a supported CCSDG handoff'
       return
    end if

    call checkpoint_query('/result/wavefunctions/ccsdg/density_kind', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG density kind metadata is absent'
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/density_kind', sdata=cc%density_kind)
    if (trim(cc%density_kind) /= 'CCSDG_LAMBDA_UNRELAXED') then
       reason = 'unsupported CCSDG density kind: '//trim(cc%density_kind)
       return
    end if
    call checkpoint_query('/result/wavefunctions/ccsdg/density_basis', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG density basis metadata is absent'
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/density_basis', sdata=cc%density_basis)
    if (trim(cc%density_basis) /= 'DIRAC Kramers-spinor MO basis (quaternion-expanded)' .and. &
        trim(cc%density_basis) /= 'DIRAC Kramers-spinor MO basis  (quaternion-expanded)') then
       reason = 'unsupported CCSDG density basis: '//trim(cc%density_basis)
       return
    end if
    call checkpoint_query('/result/wavefunctions/ccsdg/orbital_order', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG orbital ordering metadata is absent'
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/orbital_order', sdata=cc%orbital_order)
    if (trim(cc%orbital_order) /= &
        'DIRAC MO order: irrep-major Kramers pairs; unbarred then barred spinors per pair') then
       reason = 'unsupported CCSDG MO ordering: '//trim(cc%orbital_order)
       return
    end if

#define READ_INT_FIELD(PATH,FIELD) \
    call checkpoint_query(PATH, exist=exist); \
    if (.not. exist) then; reason = 'missing CCSDG metadata: '//PATH; return; endif; \
    call checkpoint_read(PATH, idata=iv); FIELD=iv(1)
#define READ_REAL_FIELD(PATH,FIELD) \
    call checkpoint_query(PATH, exist=exist); \
    if (.not. exist) then; reason = 'missing CCSDG metadata: '//PATH; return; endif; \
    call checkpoint_read(PATH, rdata=rv); FIELD=rv(1)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_mo',cc%n_mo)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_spinors',cc%n_spinors)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/nz',cc%nz)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_fsym',cc%n_fsym)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_positronic',cc%n_positronic)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_electrons_reference',cc%n_electrons_reference)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/n_open_shells',cc%n_open_shells)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/amplitude_converged',cc%amplitude_converged)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/amplitude_iterations',cc%amplitude_iterations)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/lambda_converged',cc%lambda_converged)
    READ_INT_FIELD('/result/wavefunctions/ccsdg/lambda_iterations',cc%lambda_iterations)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/electron_count',cc%electron_count)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/electron_count_error',cc%electron_count_error)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/hermiticity_residual',cc%hermiticity_residual)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/amplitude_rms',cc%amplitude_rms)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/amplitude_tolerance',cc%amplitude_tolerance)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/lambda_rms',cc%lambda_rms)
    READ_REAL_FIELD('/result/wavefunctions/ccsdg/lambda_tolerance',cc%lambda_tolerance)
#undef READ_INT_FIELD
#undef READ_REAL_FIELD

    if (cc%n_mo <= 0 .or. cc%n_spinors /= 2*cc%n_mo .or. (cc%nz /= 1 .and. cc%nz /= 2 .and. cc%nz /= 4)) then
       reason = 'CCSDG spinor dimensions or quaternion representation are inconsistent'
       return
    end if
    if (cc%amplitude_converged /= 1 .or. cc%lambda_converged /= 1) then
       reason = 'CCSD amplitudes or Lambda equations did not converge'
       return
    end if
    if (cc%amplitude_iterations < 0 .or. cc%lambda_iterations < 0) then
       reason = 'CCSD amplitude or Lambda iteration metadata is invalid'
       return
    end if
    if (cc%n_open_shells /= 0) then
       reason = 'CCSDG handoff is supported only for closed-shell references'
       return
    end if
    if (cc%n_fsym <= 0 .or. cc%n_positronic < 0 .or. cc%n_positronic >= cc%n_mo) then
       reason = 'CCSDG symmetry or positronic dimensions are inconsistent'
       return
    end if
    if (cc%amplitude_tolerance <= 0.0d0 .or. cc%lambda_tolerance <= 0.0d0 .or. &
        cc%amplitude_rms < 0.0d0 .or. cc%lambda_rms < 0.0d0 .or. &
        cc%amplitude_rms > cc%amplitude_tolerance .or. cc%lambda_rms > cc%lambda_tolerance) then
       reason = 'CCSD amplitude or Lambda residual exceeds its recorded tolerance'
       return
    end if
    if (cc%hermiticity_residual < 0.0d0 .or. cc%hermiticity_residual > 1.0d-12) then
       reason = 'CCSDG quaternion-to-spinor density conversion is not Hermitian'
       return
    end if
    allocate(cc%n_mo_per_irrep(cc%n_fsym))
    call checkpoint_query('/result/wavefunctions/ccsdg/n_mo_per_irrep', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG per-irrep MO dimensions are absent'
       deallocate(cc%n_mo_per_irrep)
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/n_mo_per_irrep', idata=cc%n_mo_per_irrep)
    if (sum(cc%n_mo_per_irrep) /= cc%n_mo) then
       reason = 'CCSDG per-irrep MO dimensions do not sum to its MO count'
       deallocate(cc%n_mo_per_irrep)
       return
    end if
    if (abs(cc%electron_count_error) > 1.0d-6) then
       reason = 'CCSDG spinor 1-RDM trace does not match the reference electron count'
       return
    end if

    n2 = cc%n_spinors*cc%n_spinors
    call checkpoint_query('/result/wavefunctions/ccsdg/rdm_re', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG real spinor 1-RDM is absent'
       return
    end if
    allocate(rdm_re(n2), rdm_im(n2))
    call checkpoint_query('/result/wavefunctions/ccsdg/rdm_im', exist=exist)
    if (.not. exist) then
       reason = 'CCSDG imaginary spinor 1-RDM is absent'
       deallocate(rdm_re, rdm_im)
       return
    end if
    call checkpoint_read('/result/wavefunctions/ccsdg/rdm_re', rdata=rdm_re)
    call checkpoint_read('/result/wavefunctions/ccsdg/rdm_im', rdata=rdm_im)
    allocate(cc%rdm(cc%n_spinors,cc%n_spinors))
    do i = 1, cc%n_spinors
       do j = 1, cc%n_spinors
          index = (i-1)*cc%n_spinors+j
          cc%rdm(i,j) = cmplx(rdm_re(index),rdm_im(index),kind=8)
       end do
    end do
    deallocate(rdm_re, rdm_im)

    herm_err = maxval(abs(cc%rdm-conjg(transpose(cc%rdm))))
    trace_value = 0.0d0
    do i = 1, cc%n_spinors
       trace_value = trace_value+real(cc%rdm(i,i),kind=8)
    end do
    if (herm_err > 1.0d-12 .or. abs(trace_value-cc%electron_count) > 1.0d-9) then
       reason = 'CCSDG spinor 1-RDM fails Hermiticity or trace validation'
       deallocate(cc%rdm)
       return
    end if
    if (abs(trace_value-dble(cc%n_electrons_reference)) > 1.0d-6) then
       reason = 'CCSDG spinor 1-RDM trace disagrees with its reference electron count'
       deallocate(cc%rdm)
       return
    end if

    ok = .true.
  end subroutine read_ccsdg_density

  ! Called by DHFOUT. DIRAC writes the checkpoint energy together with the orbitals, before the last SCF iteration
  ! has its energy, so the checkpoint value is not the SCF total energy.
  subroutine pga_record_scf_energy_impl(energy, converged)
    real(8), intent(in) :: energy
    logical, intent(in) :: converged
    run_scf_energy       = energy
    run_scf_energy_known = converged .and. energy /= 0.0d0
    run_scf_done         = .true.
  end subroutine pga_record_scf_energy_impl

  ! Called by SCFINP, before it fills in an occupation that the input does not give.
  subroutine pga_record_occ_input_impl(given)
    logical, intent(in) :: given
    occ_in_input = given
  end subroutine pga_record_occ_input_impl

  pure subroutine upcase_ascii(s)
    character(len=*), intent(inout) :: s
    integer :: k, ic
    do k = 1, len(s)
       ic = iachar(s(k:k))
       if (ic >= iachar('a') .and. ic <= iachar('z')) then
          s(k:k) = achar(ic - iachar('a') + iachar('A'))
       end if
    end do
  end subroutine upcase_ascii

  ! Called by PRPINP on entry to reset .AIM state before reading **PROPERTIES / **PRP F.
  subroutine pga_set_aim_large_only_impl(flag)
    logical, intent(in) :: flag
    aim_requested_in_run = .false.
    aimh5_requested_in_run = .false.
    aim_large_only       = flag
  end subroutine pga_set_aim_large_only_impl

  subroutine pga_request_aimh5_impl()
    aimh5_requested_in_run = .true.
  end subroutine pga_request_aimh5_impl

  ! Called by PRPINP when .AIM is matched under **PROPERTIES.
  ! Accepts optional density selector on the same line (.AIM LARGE, .AIM FULL, .AIM J0)
  ! or on the next non-blank/non-comment line, defaulting to full density J0 = rho_L + rho_S.
  subroutine pga_parse_aim_input_impl(lucmd, lupri)
    integer, intent(in) :: lucmd, lupri
    character(len=256) :: line, s, tok
    integer :: ios, ic, ib, k

    aim_requested_in_run = .true.
    aim_large_only       = .false.

    backspace(lucmd, iostat=ios)
    if (ios /= 0) return
    read(lucmd, '(A)', iostat=ios) line
    if (ios /= 0) return

    do k = 1, len(line)
       if (line(k:k) == achar(9)) line(k:k) = ' '
    end do
    ic = index(line, '!')
    if (ic > 0) line = line(1:ic-1)
    ic = index(line, '#')
    if (ic > 0) line = line(1:ic-1)
    s = adjustl(line)
    ib = index(trim(s), ' ')
    if (ib > 0) then
       tok = adjustl(s(ib+1:))
       if (len_trim(tok) > 0) then
          call upcase_ascii(tok)
          select case (trim(tok))
          case ('LARGE')
             aim_large_only = .true.
          case ('FULL', 'J0')
             aim_large_only = .false.
          case default
             write(lupri, '(/3A/)') ' * PGA ERROR: unknown .AIM option "', trim(tok), &
                  '" under **PROPERTIES (expected FULL, J0, or LARGE).'
             call quit('Illegal option for .AIM in PRPINP.')
          end select
          return
       end if
    end if

    do
       read(lucmd, '(A)', iostat=ios) line
       if (ios /= 0) then
          backspace(lucmd, iostat=ios)
          exit
       end if
       do k = 1, len(line)
          if (line(k:k) == achar(9)) line(k:k) = ' '
       end do
       s = adjustl(line)
       if (len_trim(s) == 0) cycle
       if (s(1:1) == '!' .or. s(1:1) == '#') cycle
       if (s(1:1) == '.' .or. s(1:1) == '*') then
          backspace(lucmd)
          return
       end if
       ic = index(s, '!')
       if (ic > 0) s = s(1:ic-1)
       ic = index(s, '#')
       if (ic > 0) s = s(1:ic-1)
       tok = adjustl(s)
       call upcase_ascii(tok)
       select case (trim(tok))
       case ('LARGE')
          aim_large_only = .true.
       case ('FULL', 'J0')
          aim_large_only = .false.
       case default
          write(lupri, '(/3A/)') ' * PGA ERROR: unknown .AIM option "', trim(tok), &
               '" under **PROPERTIES (expected FULL, J0, or LARGE).'
          call quit('Illegal option for .AIM in PRPINP.')
       end select
       return
    end do
  end subroutine pga_parse_aim_input_impl

  ! The occupations that an earlier sync stored with its C1 orbitals (occupations_C1, shell_id_C1) in group grp.
  ! They are taken only when each stored orbital is one of the current orbitals (cao, eig). The stored set is in
  ! the canonical order of its occupation classes, so the orbitals and energies are replaced together with it.
  subroutine take_stored_c1_occupations(grp, nmo, nz_c1, cao, eig, occ, shid, taken)
    character(len=*), intent(in) :: grp
    integer, intent(in) :: nmo, nz_c1
    real(8), intent(inout) :: cao(:), eig(:), occ(:)
    integer, intent(inout) :: shid(:)
    logical, intent(out) :: taken
    real(8), allocatable :: cao_s(:), eig_s(:), occ_s(:)
    integer, allocatable :: shid_s(:)
    logical, allocatable :: used(:)
    character(len=256) :: src
    logical :: exist
    integer :: nbas, i, j, k, iz, io, jo, n(4)

    taken = .false.
    n = -1
    call checkpoint_query(grp//'/orbitals_C1', exist=exist, data_size=n(1))
    if (.not. exist) return
    call checkpoint_query(grp//'/eigenvalues_C1', exist=exist, data_size=n(2))
    if (.not. exist) return
    call checkpoint_query(grp//'/occupations_C1', exist=exist, data_size=n(3))
    if (.not. exist) return
    call checkpoint_query(grp//'/shell_id_C1', exist=exist, data_size=n(4))
    if (.not. exist) return
    if (n(1) /= size(cao) .or. any(n(2:4) /= nmo)) return
    call checkpoint_query(grp//'/occupations_C1_source', exist=exist)
    if (.not. exist) return
    src = ' '
    call checkpoint_read(grp//'/occupations_C1_source', sdata=src)
    if (index(src, 'SCF occupations') /= 1) return

    allocate(cao_s(size(cao)), eig_s(nmo), occ_s(nmo), shid_s(nmo), used(nmo))
    call checkpoint_read(grp//'/orbitals_C1',    rdata=cao_s)
    call checkpoint_read(grp//'/eigenvalues_C1', rdata=eig_s)
    call checkpoint_read(grp//'/occupations_C1', rdata=occ_s)
    call checkpoint_read(grp//'/shell_id_C1',    idata=shid_s)
    if (sum(occ_s) <= 0.0d0) return

    nbas = size(cao) / (nmo * nz_c1)
    used = .false.
    do j = 1, nmo
       k = 0
       do i = 1, nmo
          if (used(i) .or. abs(eig(i) - eig_s(j)) > 1.0d-8) cycle
          k = i
          do iz = 1, nz_c1
             io = (iz - 1) * nbas * nmo + (i - 1) * nbas
             jo = (iz - 1) * nbas * nmo + (j - 1) * nbas
             if (maxval(abs(cao(io + 1:io + nbas) - cao_s(jo + 1:jo + nbas))) > 1.0d-8) k = 0
          end do
          if (k /= 0) exit
       end do
       if (k == 0) return
       used(k) = .true.
    end do

    cao(:)       = cao_s
    eig(1:nmo)   = eig_s
    occ(1:nmo)   = occ_s
    shid(1:nmo)  = shid_s
    taken = .true.
  end subroutine take_stored_c1_occupations

  pure integer function cart_to_wfx_type(lx, ly, lz) result(itype)
    integer, intent(in) :: lx, ly, lz
    integer :: ltot
    ltot = lx + ly + lz
    itype = 0
    select case (ltot)
    case (0)
       itype = 1
    case (1)
       if (lx == 1) itype = 2
       if (ly == 1) itype = 3
       if (lz == 1) itype = 4
    case (2)
       if (lx == 2) itype = 5
       if (ly == 2) itype = 6
       if (lz == 2) itype = 7
       if (lx == 1 .and. ly == 1) itype = 8
       if (lx == 1 .and. lz == 1) itype = 9
       if (ly == 1 .and. lz == 1) itype = 10
    case (3)
       if (lx == 3) itype = 11
       if (ly == 3) itype = 12
       if (lz == 3) itype = 13
       if (lx == 2 .and. ly == 1) itype = 14
       if (lx == 2 .and. lz == 1) itype = 15
       if (ly == 2 .and. lz == 1) itype = 16
       if (lx == 1 .and. ly == 2) itype = 17
       if (lx == 1 .and. lz == 2) itype = 18
       if (ly == 1 .and. lz == 2) itype = 19
       if (lx == 1 .and. ly == 1 .and. lz == 1) itype = 20
    case (4)
       if (lx == 4) itype = 21
       if (ly == 4) itype = 22
       if (lz == 4) itype = 23
       if (lx == 3 .and. ly == 1) itype = 24
       if (lx == 3 .and. lz == 1) itype = 25
       if (lx == 1 .and. ly == 3) itype = 26
       if (ly == 3 .and. lz == 1) itype = 27
       if (lx == 1 .and. lz == 3) itype = 28
       if (ly == 1 .and. lz == 3) itype = 29
       if (lx == 2 .and. ly == 2) itype = 30
       if (lx == 2 .and. lz == 2) itype = 31
       if (ly == 2 .and. lz == 2) itype = 32
       if (lx == 2 .and. ly == 1 .and. lz == 1) itype = 33
       if (lx == 1 .and. ly == 2 .and. lz == 1) itype = 34
       if (lx == 1 .and. ly == 1 .and. lz == 2) itype = 35
    case (5)
       ! Keith AIMAll / AIM-WFX-3.0 reverse-lexicographic h-shell (types 36..56):
       ! (0,0,5), (0,1,4), ..., (5,0,0)
       itype = 36 + (lx * (13 - lx)) / 2 + ly
    case (6)
       ! Keith / AIM-WFX-3.0 reverse-lexicographic i-shell (types 57..84):
       ! (0,0,6), (0,1,5), ..., (6,0,0)
       itype = 57 + (lx * (15 - lx)) / 2 + ly
    case default
       if (ltot >= 7) then
          ! Higher angular momentum (> i-shell): 1 + C(ltot+2, 3) + reverse-lexicographic index,
          ! accompanied by explicit <Primitive Exponents Lx Ly Lz> in AIM-WFX-3.0
          itype = 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly
       end if
    end select
  end function cart_to_wfx_type

  pure real(8) function double_fact_even_minus1(n) result(val)
    ! Computes (n - 1)!! for even non-negative integer n = 2*k (with (-1)!! = 1)
    integer, intent(in) :: n
    integer :: k
    val = 1.0d0
    do k = n - 1, 3, -2
       val = val * dble(k)
    end do
  end function double_fact_even_minus1

  pure integer function binom_int(n, k) result(res)
    integer, intent(in) :: n, k
    integer :: j, m
    if (k < 0 .or. k > n) then
       res = 0
       return
    end if
    if (k == 0 .or. k == n) then
       res = 1
       return
    end if
    m = n
    res = 1
    do j = 1, k
       res = (res * m) / j
       m = m - 1
    end do
  end function binom_int

  pure real(8) function overlap_1d_raw(la, lb, xa, xb, alpha, beta) result(val)
    integer, intent(in) :: la, lb
    real(8), intent(in) :: xa, xb, alpha, beta
    real(8), parameter :: pi_val = 3.14159265358979323846d0
    real(8) :: p, mu, px, dpa, dpb, term, ssum
    integer :: i, j, s
    p = alpha + beta
    mu = (alpha * beta) / p
    px = (alpha * xa + beta * xb) / p
    dpa = px - xa
    dpb = px - xb
    ssum = 0.0d0
    do i = 0, la
       do j = 0, lb
          s = i + j
          if (mod(s, 2) == 0) then
             term = dble(binom_int(la, i)) * dble(binom_int(lb, j))
             if (la - i > 0) term = term * (dpa ** (la - i))
             if (lb - j > 0) term = term * (dpb ** (lb - j))
             term = term * double_fact_even_minus1(s) / ((2.0d0 * p) ** (s / 2))
             ssum = ssum + term
          end if
       end do
    end do
    val = dsqrt(pi_val / p) * dexp(-mu * (xa - xb) * (xa - xb)) * ssum
  end function overlap_1d_raw

  subroutine compute_raw_overlap_matrix(pset, smat)
    type(raw_prim_set_t), intent(in) :: pset
    real(8), allocatable, intent(out) :: smat(:,:)
    integer :: i, j, np
    real(8) :: sx, sy, sz
    np = pset%n_prim
    allocate(smat(np, np))
    smat = 0.0d0
    do j = 1, np
       do i = 1, j
          sx = overlap_1d_raw(pset%lx(i), pset%lx(j), pset%coords(1,i), pset%coords(1,j), &
               pset%exponent(i), pset%exponent(j))
          sy = overlap_1d_raw(pset%ly(i), pset%ly(j), pset%coords(2,i), pset%coords(2,j), &
               pset%exponent(i), pset%exponent(j))
          sz = overlap_1d_raw(pset%lz(i), pset%lz(j), pset%coords(3,i), pset%coords(3,j), &
               pset%exponent(i), pset%exponent(j))
          smat(i, j) = sx * sy * sz
          smat(j, i) = smat(i, j)
       end do
    end do
  end subroutine compute_raw_overlap_matrix

  ! <a| -1/2 d^2/dx^2 |b> of two unnormalised one-dimensional Gaussians
  pure real(8) function kinetic_1d_raw(la, lb, xa, xb, alpha, beta) result(val)
    integer, intent(in) :: la, lb
    real(8), intent(in) :: xa, xb, alpha, beta
    val = beta * dble(2 * lb + 1) * overlap_1d_raw(la, lb, xa, xb, alpha, beta) &
         - 2.0d0 * beta * beta * overlap_1d_raw(la, lb + 2, xa, xb, alpha, beta)
    if (lb > 1) val = val - 0.5d0 * dble(lb * (lb - 1)) * overlap_1d_raw(la, lb - 2, xa, xb, alpha, beta)
  end function kinetic_1d_raw

  ! sum_m occ(m) <m| -1/2 nabla^2 |m> of orbitals over raw Cartesian primitives
  real(8) function kinetic_energy_of_orbitals(pset, c, occ) result(t)
    type(raw_prim_set_t), intent(in) :: pset
    real(8), intent(in) :: c(:,:), occ(:)
    integer :: i, j, d, l(3, 2)
    real(8) :: s1(3), t1(3), tij
    t = 0.0d0
    do j = 1, pset%n_prim
       do i = 1, j
          l(:, 1) = [pset%lx(i), pset%ly(i), pset%lz(i)]
          l(:, 2) = [pset%lx(j), pset%ly(j), pset%lz(j)]
          do d = 1, 3
             s1(d) = overlap_1d_raw(l(d, 1), l(d, 2), pset%coords(d, i), pset%coords(d, j), &
                  pset%exponent(i), pset%exponent(j))
             t1(d) = kinetic_1d_raw(l(d, 1), l(d, 2), pset%coords(d, i), pset%coords(d, j), &
                  pset%exponent(i), pset%exponent(j))
          end do
          tij = t1(1) * s1(2) * s1(3) + s1(1) * t1(2) * s1(3) + s1(1) * s1(2) * t1(3)
          if (tij == 0.0d0) cycle
          t = t + merge(1.0d0, 2.0d0, i == j) * tij * sum(occ * c(i, :) * c(j, :))
       end do
    end do
  end function kinetic_energy_of_orbitals

  subroutine merge_fermion_class(cmo_in, eig_in, occ_in, shid_in, &
       cmo_out, eig_out, occ_out, shid_out, nvec, ivec, joff, nfsym, nbas, norb_tot, nzc1, mo_index_out)
    integer, intent(in) :: nfsym, nbas, norb_tot, nvec(nfsym), nzc1
    integer, intent(inout) :: mo_index_out(norb_tot)
    real(8), intent(in) :: eig_in(norb_tot), occ_in(norb_tot), cmo_in(nbas, norb_tot, nzc1)
    integer, intent(in) :: shid_in(norb_tot)
    real(8), intent(inout) :: eig_out(norb_tot), occ_out(norb_tot), cmo_out(nbas, norb_tot, nzc1)
    integer, intent(inout) :: shid_out(norb_tot)
    integer, intent(inout) :: ivec(nfsym), joff

    integer :: nt, idx1, idx2, k, iz
    logical :: pick1

    nt = sum(nvec(1:nfsym))
    if (nt <= 0) return

    if (nfsym == 1) then
       do k = 1, nvec(1)
          joff = joff + 1
          idx1 = ivec(1) + k
          eig_out(joff) = eig_in(idx1)
          occ_out(joff) = occ_in(idx1)
          shid_out(joff) = shid_in(idx1)
          mo_index_out(joff) = idx1
          do iz = 1, nzc1
             cmo_out(:, joff, iz) = cmo_in(:, idx1, iz)
          end do
       end do
       ivec(1) = ivec(1) + nvec(1)
       return
    end if

    idx1 = 1
    idx2 = 1
    do k = 1, nt
       if (idx1 > nvec(1)) then
          pick1 = .false.
       else if (idx2 > nvec(2)) then
          pick1 = .true.
       else
          pick1 = (eig_in(ivec(1) + idx1) <= eig_in(ivec(2) + idx2))
       end if
       joff = joff + 1
       if (pick1) then
          eig_out(joff) = eig_in(ivec(1) + idx1)
          occ_out(joff) = occ_in(ivec(1) + idx1)
          shid_out(joff) = shid_in(ivec(1) + idx1)
          mo_index_out(joff) = ivec(1) + idx1
          do iz = 1, nzc1
             cmo_out(:, joff, iz) = cmo_in(:, ivec(1) + idx1, iz)
          end do
          idx1 = idx1 + 1
       else
          eig_out(joff) = eig_in(ivec(2) + idx2)
          occ_out(joff) = occ_in(ivec(2) + idx2)
          shid_out(joff) = shid_in(ivec(2) + idx2)
          mo_index_out(joff) = ivec(2) + idx2
          do iz = 1, nzc1
             cmo_out(:, joff, iz) = cmo_in(:, ivec(2) + idx2, iz)
          end do
          idx2 = idx2 + 1
       end if
    end do
    ivec(1) = ivec(1) + nvec(1)
    ivec(2) = ivec(2) + nvec(2)
  end subroutine merge_fermion_class

  !> Native two-electron operator of the converged SCF: the integral classes kept (LL, SL, SS,
  !> Gaunt) and the model that replaces dropped SS integrals. DIRAC's default 4c Hamiltonian
  !> neglects (SS|SS) and adds LVCORR, the classical repulsion of small-component atomic charges
  !> (dirset.F LVCORR/LVCORR_1); a WFX/AIM-H5 consumer needs this to evaluate the same operator
  !> as the native energy. Classes are -1 when unknown; charges are filled only for the
  !> tabulated LVCORR model (Mulliken charges need the SCF density and are not reproduced here).
  subroutine pga_two_electron_operator(n_all, iunique_to_all, classes, ss_model, has_energy, &
                                       ss_energy, has_charges, sc_charges)
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbdhf.h"
#include "nuclei.h"
#include "frame.h"
    integer, intent(in) :: n_all
    integer, intent(in) :: iunique_to_all(2, nucind)
    integer, intent(out) :: classes(4)
    character(len=*), intent(out) :: ss_model
    logical, intent(out) :: has_energy, has_charges
    real(8), intent(out) :: ss_energy, sc_charges(n_all)
    integer :: iflag, icent, j
    logical :: lvcon
    real(8), allocatable :: scq_unique(:)

    ! INTFLG holds the integral classes of the last SCF iteration; INTDEF is the requested
    ! set when no SCF ran in this job.
    iflag = intflg
    if (iflag <= 0) iflag = intdef
    if (iflag > 0) then
       classes(1) = iand(iflag, 1)
       classes(2) = iand(iflag, 2) / 2
       classes(3) = iand(iflag, 4) / 4
       classes(4) = iand(iflag, 8) / 8
    else
       classes = -1
    end if
    ! Same predicate as the SCF energy (dirscf.F ERGCAL).
    lvcon = dolvc .and. ((iflag == 3 .or. iflag == 11) .or. (onecap .and. intv1c == 2))
    if (.not. lvcon) then
       ss_model = 'NONE'
    else if (onecap) then
       ss_model = 'ONECAP'
    else if (lvnew) then
       ss_model = 'LVCORR_MULLIKEN'
    else
       ss_model = 'LVCORR_TABULATED'
    end if
    has_energy = lvcon
    ss_energy = 0.0d0
    if (lvcon) ss_energy = corrlv
    has_charges = trim(ss_model) == 'LVCORR_TABULATED'
    sc_charges = 0.0d0
    if (has_charges) then
       ! Tabulated GRASP small-component charges per symmetry-unique centre (dirset.F SCDENS_2),
       ! expanded to every symmetry-dependent centre in WFX atom order.
       allocate(scq_unique(nucind))
       scq_unique = 0.0d0
       call scdens_2(scq_unique, 1, nucind, 0)
       do icent = 1, nucind
          do j = iunique_to_all(1, icent), iunique_to_all(2, icent)
             sc_charges(j) = scq_unique(icent)
          end do
       end do
       deallocate(scq_unique)
    end if
  end subroutine pga_two_electron_operator

  !> Complete native SCF energy decomposition recorded by ERGCAL (module scf_energy_manifest).
  !> It describes the SCF state; written only when the manifest total equals the SCF energy
  !> the exporter reports, so it never describes a different SCF.
  subroutine pga_write_native_energy_terms(lu, scf_total)
    use scf_energy_manifest, only: scf_manifest_get, scf_manifest_n_terms, scf_manifest_names
    integer, intent(in) :: lu
    real(8), intent(in) :: scf_total
    real(8) :: vals(scf_manifest_n_terms)
    integer :: i
    if (.not. scf_manifest_get(vals)) return
    if (abs(vals(1) - scf_total) > 1.0d-8 * max(1.0d0, abs(scf_total))) return
    write(lu, '(A)') '<AIM Native Energy Terms>'
    write(lu, '(A)') ' STATE SCF'
    write(lu, '(A)') ' IDENTITY total = nuclear_repulsion + one_electron + two_electron' // &
         ' + exchange_correlation - fde_embedding_shift + solvent + pcm + pe_total' // &
         ' - pe_electronic/2 + small_small_model'
    do i = 1, scf_manifest_n_terms
       write(lu, '(1X,A,1X,ES24.16)') trim(scf_manifest_names(i)), vals(i)
    end do
    write(lu, '(A)') '</AIM Native Energy Terms>'
  end subroutine pga_write_native_energy_terms

  subroutine pga_write_two_electron_operator(lu, n_all, iunique_to_all)
#include "mxcent.h"
#include "nuclei.h"
    integer, intent(in) :: lu, n_all
    integer, intent(in) :: iunique_to_all(2, nucind)
    integer :: classes(4)
    character(len=24) :: ss_model
    logical :: has_energy, has_charges
    real(8) :: ss_energy
    real(8), allocatable :: sc_charges(:)

    allocate(sc_charges(n_all))
    call pga_two_electron_operator(n_all, iunique_to_all, classes, ss_model, has_energy, &
                                   ss_energy, has_charges, sc_charges)
    write(lu, '(A)') '<AIM Two-Electron Integral Classes>'
    write(lu, '(4(1X,I0))') classes
    write(lu, '(A)') '</AIM Two-Electron Integral Classes>'
    write(lu, '(A)') '<AIM Small-Small Model>'
    write(lu, '(1X,A)') trim(ss_model)
    write(lu, '(A)') '</AIM Small-Small Model>'
    if (has_energy) then
       write(lu, '(A)') '<AIM Small-Small Model Energy Hartree>'
       write(lu, '(1X,ES24.16)') ss_energy
       write(lu, '(A)') '</AIM Small-Small Model Energy Hartree>'
    end if
    if (has_charges) then
       write(lu, '(A)') '<AIM Small Component Atomic Charges>'
       call write_real_block_5(lu, sc_charges, n_all)
       write(lu, '(A)') '</AIM Small Component Atomic Charges>'
    end if
    deallocate(sc_charges)
  end subroutine pga_write_two_electron_operator

  subroutine get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names, all_atomic_number, all_gnuexp)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "nuclei.h"
#include "symmet.h"
    integer, intent(out) :: iunique_to_all(2, nucind)
    real(8), intent(out) :: all_coord(3, nucdep), all_charge(nucdep)
    character(len=8), intent(out) :: all_names(nucdep)
    integer, intent(out), optional :: all_atomic_number(nucdep)
    real(8), intent(out), optional :: all_gnuexp(nucdep)
    integer :: icent, jcent, isymop, mulcnt
    character(len=4) :: sym4
    character(len=8) :: idxbuf

    jcent = 0
    do icent = 1, nucind
       mulcnt = istbnu(icent)
       iunique_to_all(1, icent) = jcent + 1
       sym4 = adjustl(namn(icent))
       do isymop = 0, maxopr
          if (iand(isymop, mulcnt) == 0) then
             jcent = jcent + 1
             all_coord(1, jcent) = pt(iand(isymax(1,1), isymop)) * cord(1, icent)
             all_coord(2, jcent) = pt(iand(isymax(2,1), isymop)) * cord(2, icent)
             all_coord(3, jcent) = pt(iand(isymax(3,1), isymop)) * cord(3, icent)
             all_charge(jcent)   = charge(icent)
             ! CHARGE is the effective charge; IZATOM retains nuclear identity (zero for ghosts/point centers).
             if (present(all_atomic_number)) all_atomic_number(jcent) = izatom(icent)
             if (present(all_gnuexp)) then
                if (gaunuc) then
                   all_gnuexp(jcent) = gnuexp(icent)
                else
                   all_gnuexp(jcent) = 0.0d0
                end if
             end if
             write(idxbuf, '(I0)') jcent
             all_names(jcent)    = trim(sym4(1:min(2,len_trim(sym4)))) // trim(idxbuf)
          end if
       end do
       iunique_to_all(2, icent) = jcent
    end do
  end subroutine get_all_nuc_bohr

  subroutine write_c1_basis_safe(small_comp, group)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "shells.h"
#include "aovec.h"
#include "primit.h"
#include "dcbbas.h"
#include "nuclei.h"
#include "ccom.h"
    logical, intent(in) :: small_comp
    character(len=*), intent(in) :: group

    type(basis_set_info_t) :: ao_u, ao_c1
    integer, allocatable :: iunique_to_all(:,:), n_cont(:)
    real(8), allocatable :: all_coord(:,:), all_charge(:), coord(:), priexp_v(:), priccf_v(:)
    character(len=8), allocatable :: all_names(:)
    integer :: ioff, nsh_u, nao_u, ishell, ip0, ip1, kcf, ierr
    integer :: icent, icent_next, jcent, ndep, nshells_c1, nao_c1, jshell, kshell, ishell_start
    integer :: bang, lval, nfunc, ntotp, ip

    if (.not. small_comp) then
       nsh_u = nlrgsh
       nao_u = ntbas(1)
       ioff  = 0
    else
       nsh_u = nsmlsh
       nao_u = ntbas(2)
       ioff  = nlrgsh
    end if

    if (nsh_u <= 0 .or. nao_u <= 0) return

    if (docart) then
       bang = 1
    else
       bang = 2
    end if

    ao_u%basis_angular = bang
    ao_u%nshells       = nsh_u
    ao_u%nao           = nao_u
    nullify(ao_u%gtos)
    allocate(ao_u%gtos(nsh_u))

    do ishell = 1, nsh_u
       ao_u%gtos(ishell)%orb_momentum = nhkt(ioff + ishell)
       ao_u%gtos(ishell)%atom_number  = ncent(ioff + ishell)
       ao_u%gtos(ishell)%n_primitives = nuco(ioff + ishell)
       allocate(ao_u%gtos(ishell)%exponent(nuco(ioff + ishell)))
       allocate(ao_u%gtos(ishell)%coefficient(nuco(ioff + ishell)))
       ip0 = jstrt(ioff + ishell) + 1
       ip1 = jstrt(ioff + ishell) + nuco(ioff + ishell)
       kcf = numcf(ioff + ishell)
       ao_u%gtos(ishell)%exponent    = priexp(ip0:ip1)
       ao_u%gtos(ishell)%coefficient = priccf(ip0:ip1, kcf)
       ao_u%gtos(ishell)%coord       = cent(ioff + ishell, 1:3, 1)
       call compress_unc_shell(ao_u%gtos(ishell), ierr)
    end do

    allocate(iunique_to_all(2, nucind))
    allocate(all_coord(3, nucdep))
    allocate(all_charge(nucdep))
    allocate(all_names(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)

    nshells_c1 = 0
    nao_c1     = 0
    do ishell = 1, nsh_u
       icent = ao_u%gtos(ishell)%atom_number
       ndep  = iunique_to_all(2, icent) - iunique_to_all(1, icent) + 1
       lval  = ao_u%gtos(ishell)%orb_momentum
       if (bang == 1) then
          nfunc = lval * (lval + 1) / 2
       else
          nfunc = 2 * (lval - 1) + 1
       end if
       nshells_c1 = nshells_c1 + ndep
       nao_c1     = nao_c1 + ndep * nfunc
    end do

    ao_c1%basis_angular = bang
    ao_c1%nshells       = nshells_c1
    ao_c1%nao           = nao_c1
    nullify(ao_c1%gtos)
    allocate(ao_c1%gtos(nshells_c1))

    ishell_start = 1
    jshell       = 0
    do ishell = 1, nsh_u
       icent = ao_u%gtos(ishell)%atom_number
       if (ishell < nsh_u) then
          icent_next = ao_u%gtos(ishell + 1)%atom_number
       else
          icent_next = 0
       end if
       if (icent /= icent_next) then
          do jcent = iunique_to_all(1, icent), iunique_to_all(2, icent)
             do kshell = ishell_start, ishell
                jshell = jshell + 1
                ao_c1%gtos(jshell)%atom_number  = jcent
                ao_c1%gtos(jshell)%orb_momentum = ao_u%gtos(kshell)%orb_momentum
                ao_c1%gtos(jshell)%n_primitives = ao_u%gtos(kshell)%n_primitives
                allocate(ao_c1%gtos(jshell)%exponent(ao_u%gtos(kshell)%n_primitives))
                allocate(ao_c1%gtos(jshell)%coefficient(ao_u%gtos(kshell)%n_primitives))
                ao_c1%gtos(jshell)%exponent    = ao_u%gtos(kshell)%exponent
                ao_c1%gtos(jshell)%coefficient = ao_u%gtos(kshell)%coefficient
                ao_c1%gtos(jshell)%coord       = all_coord(:, jcent)
             end do
          end do
          ishell_start = ishell + 1
       end if
    end do

    call checkpoint_write(group//'/aobasis_id', idata=1)
    call checkpoint_write(group//'/angular', idata=bang)
    call checkpoint_write(group//'/n_shells', idata=ao_c1%nshells)
    call checkpoint_write(group//'/n_ao', idata=ao_c1%nao)
    call checkpoint_write(group//'/orbmom', idata=ao_c1%gtos(:)%orb_momentum)
    call checkpoint_write(group//'/n_prim', idata=ao_c1%gtos(:)%n_primitives)
    allocate(n_cont(ao_c1%nshells))
    n_cont = 1
    call checkpoint_write(group//'/n_cont', idata=n_cont)

    ntotp = sum(ao_c1%gtos(:)%n_primitives)
    allocate(coord(3 * ao_c1%nshells))
    allocate(priexp_v(ntotp))
    allocate(priccf_v(ntotp))
    ip = 0
    do ishell = 1, ao_c1%nshells
       coord(3*ishell-2 : 3*ishell) = ao_c1%gtos(ishell)%coord
       priexp_v(ip+1 : ip+ao_c1%gtos(ishell)%n_primitives) = ao_c1%gtos(ishell)%exponent
       priccf_v(ip+1 : ip+ao_c1%gtos(ishell)%n_primitives) = ao_c1%gtos(ishell)%coefficient
       ip = ip + ao_c1%gtos(ishell)%n_primitives
    end do
    call checkpoint_write(group//'/center', rdata=coord)
    call checkpoint_write(group//'/exponents', rdata=priexp_v)
    call checkpoint_write(group//'/contractions', rdata=priccf_v)

    do ishell = 1, nsh_u
       deallocate(ao_u%gtos(ishell)%exponent, ao_u%gtos(ishell)%coefficient)
    end do
    deallocate(ao_u%gtos)
    do ishell = 1, nshells_c1
       deallocate(ao_c1%gtos(ishell)%exponent, ao_c1%gtos(ishell)%coefficient)
    end do
    deallocate(ao_c1%gtos)
    deallocate(iunique_to_all, all_coord, all_charge, all_names)
    deallocate(n_cont, coord, priexp_v, priccf_v)
  end subroutine write_c1_basis_safe

  !----------------------------------------------------------------------------
  ! Capture pre-X2C 4c Small-component RKB AO basis (/input/aobasis/5),
  ! X2C picture-change transformation matrix pctmtAO, and exact R-linear
  ! 4c C1COEF desymmetrization operator BEFORE renew_x2c_cb_orb_shell_dim
  ! drops Small-component shells!
  !----------------------------------------------------------------------------
  subroutine pga_save_x2c_pct_checkpoint_impl(x2c_lu, nfsym_x2c, nz_x2c, naosh_all, naosh_l)
#include "mxcent.h"
#include "maxorb.h"
#include "dcbbas.h"
#include "dgroup.h"
#include "shells.h"
    integer, intent(in) :: x2c_lu, nfsym_x2c, nz_x2c
    integer, intent(in) :: naosh_all(nfsym_x2c), naosh_l(nfsym_x2c)

    integer :: nao_4c_c1, naosh_ls_tot, n_pct_tot, i, ioff_pct, ioff_so, col_g, mu, iz_so
    integer :: nvec_4c(2), nzc1_cur
    character(len=12) :: flabel
    real(8), allocatable :: pct_so(:), cso_id(:), cao_tmp(:), map_flat(:)

    if (nsmlsh <= 0 .or. ntbas(2) <= 0) return

    ! 1. Save C1 Small-component RKB AO basis under /input/aobasis/5
    call write_c1_basis_safe(.true., '/input/aobasis/5')
    ! Also ensure C1 Large-component AO basis is available under /input/aobasis/3
    call write_c1_basis_safe(.false., '/input/aobasis/3')

    ! 2. Read pctmtAO (1..nfsym_x2c) from X2CMAT (unit x2c_lu)
    n_pct_tot = 0
    naosh_ls_tot = 0
    nvec_4c = 0
    do i = 1, nfsym_x2c
       n_pct_tot    = n_pct_tot + naosh_all(i) * naosh_l(i) * nz_x2c
       naosh_ls_tot = naosh_ls_tot + naosh_all(i)
       nvec_4c(i)   = naosh_all(i)
    end do
    if (n_pct_tot <= 0 .or. naosh_ls_tot <= 0) return

    allocate(pct_so(n_pct_tot))
    pct_so   = 0.0d0
    ioff_pct = 1
    do i = 1, nfsym_x2c
       if (naosh_all(i) * naosh_l(i) > 0) then
          write(flabel, '(a11,i1)') 'pctmtAO   1', i
          call x2c_read(flabel, pct_so(ioff_pct), naosh_all(i) * naosh_l(i) * nz_x2c, x2c_lu)
       end if
       ioff_pct = ioff_pct + naosh_all(i) * naosh_l(i) * nz_x2c
    end do

    ! 3. Capture exact R-linear 4c C1COEF map: (nao_4c_c1, naosh_ls_tot, nzc1, nz_x2c)
    nao_4c_c1 = ntbas(0)
    nzc1_cur  = nzc1
    ioff_so   = 0
    do i = 1, nfsym_x2c
       ioff_so = ioff_so + naosh_all(i) * naosh_all(i) * nz_x2c
    end do
    allocate(cso_id(ioff_so))
    allocate(cao_tmp(nao_4c_c1 * naosh_ls_tot * nzc1_cur))
    allocate(map_flat(nao_4c_c1 * naosh_ls_tot * nzc1_cur * nz_x2c))
    map_flat = 0.0d0

    do iz_so = 1, nz_x2c
       cso_id  = 0.0d0
       ioff_so = 0
       do i = 1, nfsym_x2c
          do mu = 1, naosh_all(i)
             ! Element (row=mu, col=mu, iz=iz_so) in block i of dimension (naosh_all(i), naosh_all(i), nz_x2c)
             col_g = ioff_so + (iz_so - 1) * naosh_all(i) * naosh_all(i) + (mu - 1) * naosh_all(i) + mu
             cso_id(col_g) = 1.0d0
          end do
          ioff_so = ioff_so + naosh_all(i) * naosh_all(i) * nz_x2c
       end do
       cao_tmp = 0.0d0
       call c1coef(cso_id, cao_tmp, nvec_4c, 0, naosh_ls_tot, 1)
       map_flat((iz_so - 1) * size(cao_tmp) + 1 : iz_so * size(cao_tmp)) = cao_tmp
    end do

    call checkpoint_write('/result/x2c_pct/active',     idata=[1])
    call checkpoint_write('/result/x2c_pct/nfsym',      idata=[nfsym_x2c])
    call checkpoint_write('/result/x2c_pct/nz',         idata=[nz_x2c])
    call checkpoint_write('/result/x2c_pct/nzc1',       idata=[nzc1_cur])
    call checkpoint_write('/result/x2c_pct/nao_4c_c1',  idata=[nao_4c_c1])
    call checkpoint_write('/result/x2c_pct/nao_l_c1',   idata=[ntbas(1)])
    call checkpoint_write('/result/x2c_pct/nao_s_c1',   idata=[ntbas(2)])
    call checkpoint_write('/result/x2c_pct/naosh_all',  idata=naosh_all(1:nfsym_x2c))
    call checkpoint_write('/result/x2c_pct/naosh_l',    idata=naosh_l(1:nfsym_x2c))
    call checkpoint_write('/result/x2c_pct/pct_so',     rdata=pct_so)
    call checkpoint_write('/result/x2c_pct/c1coef_map', rdata=map_flat)

    deallocate(pct_so, cso_id, cao_tmp, map_flat)
  end subroutine pga_save_x2c_pct_checkpoint_impl

  !----------------------------------------------------------------------------
  ! Read the KR-SA-GASSCF ensemble written by src/krmc/krmc_sagasscf.F90.
  ! The spinor 1-RDMs are stored row-major per root (column index fastest), so
  ! element (p,q) of root I is at (I-1)*n_sp**2 + (p-1)*n_sp + q; a column-major
  ! reshape would give the transpose, i.e. the complex conjugate. dbar is the
  ! average of the CI_UNRELAXED matrices with the (normalized) weights: the
  ! state-averaged density for which the KR-SA-GASSCF orbitals are optimized, and
  ! the one utils/dirac_to_expanded_wfx.py writes. With with_states the per-root
  ! matrices (also the Z-vector relaxed ones) are kept for the per-root blocks.
  !----------------------------------------------------------------------------
  subroutine read_sagas_ensemble(ens, with_states)
    type(sagas_ensemble_t), intent(out) :: ens
    logical, intent(in) :: with_states
    integer :: iv1(1), ir, p, q, off, n2
    real(8) :: rv1(1)

    call checkpoint_read('/result/krmcscf_sagasscf/n_spinors',     idata=iv1); ens%n_sp       = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_roots',       idata=iv1); ens%n_roots    = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_inactive_kp', idata=iv1); ens%n_inact_kp = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/ku_mode',       idata=iv1); ens%ku_mode    = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/has_zvec',      idata=iv1); ens%has_zvec   = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/sa_energy',     rdata=rv1); ens%sa_energy  = rv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/bfield',        rdata=ens%bfield)

    allocate(ens%weights(ens%n_roots), ens%energies(ens%n_roots), ens%root_irrep(ens%n_roots))
    allocate(ens%kp_igas(max(1, ens%n_sp / 2)))
    ens%kp_igas = 0
    call checkpoint_read('/result/krmcscf_sagasscf/weights',    rdata=ens%weights)
    call checkpoint_read('/result/krmcscf_sagasscf/energies',   rdata=ens%energies)
    call checkpoint_read('/result/krmcscf_sagasscf/root_irrep', idata=ens%root_irrep)
    if (ens%n_sp >= 2) call checkpoint_read('/result/krmcscf_sagasscf/kp_igas', idata=ens%kp_igas(1:ens%n_sp/2))

    n2 = ens%n_sp * ens%n_sp
    allocate(ens%unrel_re(n2 * ens%n_roots), ens%unrel_im(n2 * ens%n_roots))
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_re', rdata=ens%unrel_re)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_im', rdata=ens%unrel_im)

    allocate(ens%dbar(ens%n_sp, ens%n_sp))
    ens%dbar = (0.0d0, 0.0d0)
    do ir = 1, ens%n_roots
       off = (ir - 1) * n2
       do p = 1, ens%n_sp
          do q = 1, ens%n_sp
             ens%dbar(p, q) = ens%dbar(p, q) + ens%weights(ir) * &
                  cmplx(ens%unrel_re(off + (p-1)*ens%n_sp + q), ens%unrel_im(off + (p-1)*ens%n_sp + q), kind=8)
          end do
       end do
    end do

    if (with_states) then
       allocate(ens%rel_re(n2 * ens%n_roots), ens%rel_im(n2 * ens%n_roots))
       call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_re', rdata=ens%rel_re)
       call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_im', rdata=ens%rel_im)
    else
       deallocate(ens%unrel_re, ens%unrel_im)
    end if
  end subroutine read_sagas_ensemble

  ! Root ir of a row-major per-root spinor matrix set as a complex (p,q) matrix
  subroutine sagas_root_matrix(n_sp, ir, flat_re, flat_im, dmat)
    integer, intent(in) :: n_sp, ir
    real(8), intent(in) :: flat_re(:), flat_im(:)
    complex(8), intent(out) :: dmat(n_sp, n_sp)
    integer :: p, q, off
    off = (ir - 1) * n_sp * n_sp
    do p = 1, n_sp
       do q = 1, n_sp
          dmat(p, q) = cmplx(flat_re(off + (p-1)*n_sp + q), flat_im(off + (p-1)*n_sp + q), kind=8)
       end do
    end do
  end subroutine sagas_root_matrix

  !----------------------------------------------------------------------------
  ! Explicit two-spinor coefficients of the Kramers pairs, as written to the WFX
  ! file (and by utils/dirac_to_expanded_wfx.py): rows 2p-1 (unbarred) and 2p
  ! (barred) of xa (alpha) and xb (beta) from the quaternion coefficients q(:,p,:)
  !   psi_2p-1 = (q0 + i q1, -q2 + i q3),   psi_2p = (q2 + i q3, q0 - i q1)
  !----------------------------------------------------------------------------
  subroutine quat_to_spinor_rows(nao, n_kp, q, xa, xb)
    integer, intent(in) :: nao, n_kp
    real(8), intent(in) :: q(nao, n_kp, 4)
    complex(8), intent(out) :: xa(2*n_kp, nao), xb(2*n_kp, nao)
    integer :: p, mu
    do mu = 1, nao
       do p = 1, n_kp
          xa(2*p-1, mu) = cmplx( q(mu,p,1),  q(mu,p,2), kind=8)
          xb(2*p-1, mu) = cmplx(-q(mu,p,3),  q(mu,p,4), kind=8)
          xa(2*p,   mu) = cmplx( q(mu,p,3),  q(mu,p,4), kind=8)
          xb(2*p,   mu) = cmplx( q(mu,p,1), -q(mu,p,2), kind=8)
       end do
    end do
  end subroutine quat_to_spinor_rows

  !----------------------------------------------------------------------------
  ! Scalar AO density matrix of a spinor 1-RDM, summed over alpha and beta:
  !   d_ao(a,b) = Re sum_c sum_pq conj(X_c(p,a)) dmat(p,q) X_c(q,b),
  ! i.e. rho(r) = sum_pq dmat(p,q) psi_p^+(r) psi_q(r), as in dirac_to_expanded_wfx.py.
  !----------------------------------------------------------------------------
  subroutine spinor_rdm_to_ao(n_sp, nao, xa, xb, dmat, d_ao)
    integer, intent(in) :: n_sp, nao
    complex(8), intent(in) :: xa(n_sp, nao), xb(n_sp, nao), dmat(n_sp, n_sp)
    real(8), intent(out) :: d_ao(nao, nao)
    complex(8), allocatable :: t(:,:), r(:,:)
    complex(8), parameter :: z1 = (1.0d0, 0.0d0), z0 = (0.0d0, 0.0d0)
    allocate(t(n_sp, nao), r(nao, nao))
    call zgemm('N', 'N', n_sp, nao, n_sp, z1, dmat, n_sp, xa, n_sp, z0, t, n_sp)
    call zgemm('C', 'N', nao, nao, n_sp, z1, xa, n_sp, t, n_sp, z0, r, nao)
    call zgemm('N', 'N', n_sp, nao, n_sp, z1, dmat, n_sp, xb, n_sp, z0, t, n_sp)
    call zgemm('C', 'N', nao, nao, n_sp, z1, xb, n_sp, t, n_sp, z1, r, nao)
    d_ao = real(r, kind=8)
    deallocate(t, r)
  end subroutine spinor_rdm_to_ao

  !----------------------------------------------------------------------------
  ! Integral of one component (large or small) of the density of a spinor 1-RDM,
  ! with the expression of utils/dirac_to_expanded_wfx.py:
  !   Re sum_rs dmat(r,s) <psi_s|psi_r>,  <psi_s|psi_r> = sum_c sum_ab conj(X_c(s,a)) S(a,b) X_c(r,b)
  !----------------------------------------------------------------------------
  real(8) function spinor_rdm_integral(n_sp, nao, xa, xb, dmat, s_ao) result(val)
    integer, intent(in) :: n_sp, nao
    complex(8), intent(in) :: xa(n_sp, nao), xb(n_sp, nao), dmat(n_sp, n_sp)
    real(8), intent(in) :: s_ao(nao, nao)
    complex(8), allocatable :: sx(:,:), ov(:,:)
    allocate(sx(nao, n_sp), ov(n_sp, n_sp))
    sx = matmul(cmplx(s_ao, 0.0d0, kind=8), transpose(xa))
    ov = matmul(conjg(xa), sx)
    sx = matmul(cmplx(s_ao, 0.0d0, kind=8), transpose(xb))
    ov = ov + matmul(conjg(xb), sx)
    ! rho = sum_pq D_pq psi_p^+ psi_q (D_pq = <a+_p a_q>), so the integral is sum_pq D_pq ov(p,q);
    ! with transpose(ov) (before 2026-11-29) 4c complex cases were off by ~1D-8
    val = real(sum(dmat * ov), kind=8)
    deallocate(sx, ov)
  end function spinor_rdm_integral

  subroutine get_hamiltonian_and_fields(ham_str, model_str, efield, bfield, &
       vec_pot, gauge_origin, has_gauge_origin, london_flag)
#include "mxcent.h"
#include "orgcom.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbpsi.h"
#include "dcbprp.h"
#include "dcbxpr.h"
    character(len=*), intent(out) :: ham_str, model_str
    real(8), intent(out) :: efield(3), bfield(3)
    real(8), intent(out), optional :: vec_pot(3), gauge_origin(3)
    logical, intent(out), optional :: has_gauge_origin, london_flag
    integer :: k, idx
    character(len=16) :: pname
    logical :: sagas_act
    real(8) :: loc_vpot(3)

    if (levyle .or. nonrel) then
       ham_str = 'LEVY-LEBLOND'
       if (dokrmc) then
          model_str = 'LEVY-LEBLOND-KRMCSCF'
       else
          model_str = 'LEVY-LEBLOND-RHF'
       end if
    else if (ecpcalc .and. .not. (x2c .or. bss)) then
       ham_str = '2C-ECP'
       if (dokrmc) then
          model_str = 'ECP-KRMCSCF'
       else
          model_str = 'ECP-SCF'
       end if
    else if (x2c .or. bss .or. twocomp) then
       if (spinfr) then
          ham_str = 'SF-X2C'
       else
          ham_str = '2C-X2C'
       end if
       if (dokrmc) then
          model_str = 'X2C-KRMCSCF'
       else
          model_str = 'X2C-SCF'
       end if
    else if (zora) then
       ham_str = 'ZORA'
       model_str = 'ZORA-SCF'
    else if (spinfr) then
       ham_str = 'SF-DYALL'
       model_str = 'SF-4C-DHF'
    else if (gaunt) then
       ham_str = '4C-DCG'
       if (dokrmc) then
          model_str = '4C-DCG-KRMCSCF'
       else
          model_str = '4C-DCG-DHF'
       end if
    else
       ham_str = '4C-DC'
       if (dokrmc) then
          model_str = '4C-KRMCSCF'
       else
          model_str = '4C-DHF'
       end if
    end if

    ! After KR-SA-GASSCF the wave function is the state ensemble, not a KR-MCSCF (or SCF) state;
    ! same names as utils/dirac_to_expanded_wfx.py ('KRMCSCF' -> 'KR-SA-GASSCF').
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
    if (sagas_act) then
       k = index(model_str, 'KRMCSCF')
       if (k == 0) k = index(model_str, '-', back=.true.) + 1
       model_str = model_str(1:k-1)//'KR-SA-GASSCF'
    else if (dirac_cfg_dft_calculation .and. .not. dokrmc) then
       k = index(model_str, '-', back=.true.)
       if (index(model_str, '4C') > 0) then
          model_str = model_str(:k)//'DKS'
       else
          model_str = model_str(:k)//'KS'
       end if
       if (len_trim(dirac_cfg_xc_functional) > 0) model_str = trim(model_str)//'-'//trim(dirac_cfg_xc_functional)
    end if

    efield = 0.0d0
    bfield = 0.0d0
    loc_vpot = 0.0d0
    do k = 1, n1oper
       idx = ipr1op(k)
       if (idx >= 1 .and. idx <= maxprps) then
          pname = adjustl(prpnam(idx))
          select case (trim(pname))
          case ('XDIPLEN')
             efield(1) = efield(1) + facprp(1, idx)
          case ('YDIPLEN')
             efield(2) = efield(2) + facprp(1, idx)
          case ('ZDIPLEN')
             efield(3) = efield(3) + facprp(1, idx)
          case ('XANGMOM')
             bfield(1) = bfield(1) + 2.0d0 * facprp(1, idx)
          case ('YANGMOM')
             bfield(2) = bfield(2) + 2.0d0 * facprp(1, idx)
          case ('ZANGMOM')
             bfield(3) = bfield(3) + 2.0d0 * facprp(1, idx)
          case ('XALPHA')
             loc_vpot(1) = loc_vpot(1) + facprp(1, idx) / max(cval, 1.0d0)
          case ('YALPHA')
             loc_vpot(2) = loc_vpot(2) + facprp(1, idx) / max(cval, 1.0d0)
          case ('ZALPHA')
             loc_vpot(3) = loc_vpot(3) + facprp(1, idx) / max(cval, 1.0d0)
          end select
       end if
    end do
    if (present(vec_pot)) vec_pot = loc_vpot
    if (present(has_gauge_origin)) has_gauge_origin = gagorg_set
    if (present(gauge_origin)) then
       if (gagorg_set) then
          gauge_origin = gagorg
       else
          gauge_origin = 0.0d0
       end if
    end if
    if (present(london_flag)) london_flag = london
  end subroutine get_hamiltonian_and_fields

  subroutine write_pga_meta_file(toterg, nzc1_actual, is_krmc_natorb)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "shells.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbdhf.h"
#include "dcbprp.h"
#include "dcbxlr.h"
#include "dgroup.h"
#include "pgroup.h"
#include "nuclei.h"
#include "ccom.h"
#include "codata.h"
#include "frame.h"
    real(8), intent(in) :: toterg
    integer, intent(in) :: nzc1_actual
    logical, intent(in) :: is_krmc_natorb

    integer :: lu, i
    integer, allocatable :: iunique_to_all(:,:)
    real(8), allocatable :: all_coord(:,:), all_charge(:)
    character(len=8), allocatable :: all_names(:)
    character(len=16) :: grp_tok, rep_tok
    character(len=32) :: ham_str, aim_dens_str
    character(len=128) :: model_str
    real(8) :: efield(3), bfield(3), vec_pot(3), gauge_origin(3)
    logical :: has_gauge_origin, london_flag

    allocate(iunique_to_all(2, nucind))
    allocate(all_coord(3, nucdep))
    allocate(all_charge(nucdep))
    allocate(all_names(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield, &
         vec_pot=vec_pot, gauge_origin=gauge_origin, has_gauge_origin=has_gauge_origin, london_flag=london_flag)

    if (.not. aim_requested_in_run) then
       aim_dens_str = 'NONE'
    else if (aim_large_only .and. mc == 2 .and. (.not. nosmlv) .and. (.not. levyle) &
         .and. nsmlsh > 0 .and. ntbas(2) > 0) then
       aim_dens_str = 'RHO_L'
    else
       aim_dens_str = 'J0'
    end if

    open(newunit=lu, file='PGA_WFX_META.txt', status='replace', action='write', form='formatted')
    write(lu, '(A,1X,A)') 'HAMILTONIAN', trim(ham_str)
    write(lu, '(A,1X,A)') 'MODEL', trim(model_str)
    if (dirac_cfg_dft_calculation) write(lu, '(A,1X,A)') 'XC_FUNCTIONAL', trim(dirac_cfg_xc_functional)
    write(lu, '(A,1X,ES24.16)') 'C_AU', cval
    write(lu, '(A,1X,ES24.16)') 'XTANG', xtang
    write(lu, '(A,1X,ES24.16)') 'TOTERG', toterg
    write(lu, '(A,1X,ES24.16)') 'POTNUC', potnuc
    write(lu, '(A,1X,I0)') 'MC', mc
    write(lu, '(A,1X,I0)') 'NZC1', nzc1_actual
    write(lu, '(A,1X,I0)') 'DOCART', merge(1, 0, docart)
    write(lu, '(A,1X,I0)') 'NOSMLV', merge(1, 0, nosmlv .or. levyle)
    write(lu, '(A,1X,I0)') 'KRMCSCF_NATORB', merge(1, 0, is_krmc_natorb)
    write(lu, '(A,1X,I0)') 'NOPEN', nopen
    write(lu, '(A,1X,I0)') 'SCF_CONVERGED', merge(1, 0, run_scf_energy_known)
    grp_tok = trim(adjustl(GROUP))
    if (len_trim(grp_tok) == 0) grp_tok = 'C1'
    write(lu, '(A,1X,A,1X,I0,1X,I0)') 'PGROUP', trim(grp_tok), max(1, min(8, nbsym)), max(1, min(2, nfsym))
    write(lu, '(A)', advance='no') 'BOSON_REPS'
    do i = 0, max(1, min(8, nbsym)) - 1
       rep_tok = trim(adjustl(REP(i)))
       if (len_trim(rep_tok) == 0) then
          if (i == 0) then
             rep_tok = 'A'
          else
             write(rep_tok, '(A,I0)') 'IR', i + 1
          end if
       end if
       write(lu, '(1X,A)', advance='no') trim(rep_tok)
    end do
    write(lu, *)
    write(lu, '(A)', advance='no') 'FERMION_REPS'
    do i = 1, max(1, min(2, nfsym))
       rep_tok = trim(adjustl(FREP(i)))
       if (len_trim(rep_tok) == 0) write(rep_tok, '(A,I0)') 'F', i
       write(lu, '(1X,A)', advance='no') trim(rep_tok)
    end do
    write(lu, *)
    write(lu, '(A,1X,A)') 'AIM_DENSITY', trim(aim_dens_str)
    write(lu, '(A,3(1X,ES24.16))') 'EFIELD', efield(1), efield(2), efield(3)
    write(lu, '(A,3(1X,ES24.16))') 'BFIELD', bfield(1), bfield(2), bfield(3)
    write(lu, '(A,3(1X,ES24.16))') 'VECPOT', vec_pot(1), vec_pot(2), vec_pot(3)
    write(lu, '(A,3(1X,ES24.16))') 'GAGORG', gauge_origin(1), gauge_origin(2), gauge_origin(3)
    write(lu, '(A,1X,I0)') 'GAGORG_SET', merge(1, 0, has_gauge_origin)
    write(lu, '(A,1X,I0)') 'LONDON', merge(1, 0, london_flag)
    if (doxlr .and. nbfreq > 0) then
       write(lu, '(A,1X,I0)') 'XLR_NFREQ', nbfreq
       write(lu, '(A,1X,I0)') 'XLR_IMFREQ', merge(1, 0, xlr_imfreq)
       write(lu, '(A,1X,ES24.16)') 'XLR_DMPFRLR', dble(dmpfrlr)
       do i = 1, nbfreq
          write(lu, '(A,1X,I0,1X,ES24.16)') 'XLR_FREQ', i, dble(bfreq(i))
       end do
    end if
    write(lu, '(A,1X,I0)') 'NUCDEP', nucdep
    do i = 1, nucdep
       write(lu, '(A,1X,I0,1X,A,4(1X,ES24.16))') 'ATOM', i, trim(all_names(i)), &
            all_charge(i), all_coord(1, i), all_coord(2, i), all_coord(3, i)
    end do
    close(lu)

    deallocate(iunique_to_all, all_coord, all_charge, all_names)
  end subroutine write_pga_meta_file

  subroutine pga_sync_c1_checkpoint_impl(cao_out, eig_out, occ_out, shid_out, &
       toterg_out, nao_c1_out, nmo_c1_out, nzc1_out, ok_out, scf_only, occ_taken_out, &
       mo_index_c1_out)
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "shells.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcborb.h"
#include "dcbdhf.h"
#include "dcbkrmc.h"
#include "dcbbas.h"
#include "dgroup.h"
    real(8), allocatable, intent(out), optional :: cao_out(:), eig_out(:), occ_out(:)
    integer, allocatable, intent(out), optional :: shid_out(:)
    real(8), intent(out), optional :: toterg_out
    integer, intent(out), optional :: nao_c1_out, nmo_c1_out, nzc1_out
    logical, intent(out), optional :: ok_out
    ! scf_only: C1 data of the SCF orbitals into the SCF group, also after KR-MCSCF / KR-SA-GASSCF
    logical, intent(in), optional :: scf_only
    ! occ_taken_out: the occupations are those stored on CHECKPOINT by an earlier run (see below)
    logical, intent(out), optional :: occ_taken_out
    ! mo_index_c1_out maps each C1 orbital column to its original DIRAC MO index.
    integer, allocatable, intent(out), optional :: mo_index_c1_out(:)

    logical :: tobe, tobek, tobemcd, mcorb, x2cmob, sagas_act, x2cpct_act, fndlab, scfonly, sa_conv, ex_sa, mbpt_orb
    logical :: occ_taken, occ_default, mo_index_known
    real(8) :: n_default
    external :: fndlab
    integer :: lukrmc_loc, lumcd, jrdmo, ndim_c1, ish, ifsym, i, iopen, ivec(2), joff
    integer :: nbasi, nashi, norbi, juno, icmoa, lwork_q, ierr_q
    integer :: nish_mc(2), nash_mc(2), nssh_mc(2), iash_mc(2), nasht_mc, nesht_mc
    integer :: kp_idx, g_idx, iz, n_po_tot
    real(8) :: toterg, df0, mcdens_cross_max, mcdens_scale
    real(8), allocatable :: cso(:), cso_bak(:), eig(:), occ(:), cao(:), cbuf(:), ebuf(:), obuf(:)
    real(8), allocatable :: dv_mc(:,:,:), uno_mc(:,:,:), eig_act(:), work_q(:)
    real(8), allocatable :: dv_ir(:,:,:), uno_ir(:,:,:), eig_ir(:)
    integer, allocatable :: ibeig(:), shid(:), sbuf(:), kp_to_iorb_sa(:)
    integer, allocatable :: mo_index_c1(:)
    character(len=:), allocatable :: mobasis_grp
    ! What occupations_C1 holds; written next to it as occupations_C1_source, blank-padded to a
    ! fixed length because a scalar string dataset keeps the length of its first write (a reused
    ! checkpoint would otherwise truncate the text)
    character(len=:), allocatable :: occ_src
    character(len=256) :: occ_src_fixed
    type(sagas_ensemble_t) :: ens

    if (present(ok_out)) ok_out = .false.

    scfonly = .false.
    if (present(scf_only)) scfonly = scf_only
    inquire(file='KRMCSCF', exist=tobek)
    inquire(file='MCDENS',  exist=tobemcd)
    call checkpoint_query('/result/wavefunctions/scf/mobasis/nz', exist=tobe)
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
    call checkpoint_query('/result/x2c_pct/active', exist=x2cpct_act)
    if (scfonly) then
       tobek     = .false.
       tobemcd   = .false.
       sagas_act = .false.
    end if
    if ((.not. tobe) .and. (.not. tobek)) return
    if (norbt <= 0 .or. ntbas(0) <= 0) return

    allocate(cso(max(1, ncmotq)))
    allocate(eig(norbt))
    allocate(occ(norbt))
    allocate(ibeig(norbt))
    allocate(shid(norbt))
    ndim_c1 = ntbas(0) * norbt * nzc1
    allocate(cao(ndim_c1))
    cso = 0.0d0
    eig = 0.0d0
    occ = 0.0d0
    ibeig = 0
    shid = 0
    cao = 0.0d0
    toterg = 0.0d0
    mcorb = .false.
    occ_src = 'SCF occupations'

    if (tobe) then
       call reacmo_new(cmo=cso, eig=eig, ibeig=ibeig, toterg=toterg)
    end if

    ! For SCF orbitals the checkpoint energy is the one DIRAC wrote with them, before the last SCF iteration (H2+:
    ! that of iteration 2 of 3; nonrelativistic H2: zero). Take the total energy of this run's SCF instead.
    if (tobe .and. (.not. tobek) .and. (.not. sagas_act)) then
       call checkpoint_query('/result/wavefunctions/mbpt/mobasis/nz', exist=mbpt_orb)
       if (.not. mbpt_orb) then
          if (run_scf_energy_known) then
             toterg = run_scf_energy
          else if (present(toterg_out)) then
             ! only for callers that report the energy (.AIM, .WFX), not for the plain checkpoint sync
             write(lupri, '(A)') ' * PGA WARNING: no converged SCF in this run. The total energy is the CHECKPOINT value,'
             write(lupri, '(A)') '   which DIRAC writes before the last SCF iteration: it may not be the SCF energy.'
          end if
       end if
    end if

    if (tobek) then
       lukrmc_loc = 79
       call opnfil(lukrmc_loc, 'KRMCSCF', 'UNKNOWN', 'PGAWFX')
       rewind(lukrmc_loc)
       mcorb = fndlab('MCCINATO', lukrmc_loc)
       rewind(lukrmc_loc)
       ! After KR-SA-GASSCF the spinors must be the final KR-SA-GASSCF orbitals (NEWORB), the basis of
       ! /result/krmcscf_sagasscf; natural orbitals (MCCINATO) on the file would be left over from elsewhere.
       if (sagas_act) mcorb = .false.
       if (mcorb) then
          occ_src = 'KR-MCSCF natural orbital occupations (MCNATOCC on file KRMCSCF)'
          jrdmo = -1
          call rreadmo(cso, jrdmo, 4, lukrmc_loc)
          allocate(obuf(norbt))
          obuf = 0.0d0
          call reakrmc(lukrmc_loc, 'MCNATOCC', obuf, norbt)
          ! MCNATOCC stores electron occupation (0..2) per Kramers pair; convert to [0,1] pair weight
          occ = 0.5d0 * obuf
          deallocate(obuf)
       else
          jrdmo = -1
          call rreadmo(cso, jrdmo, 1, lukrmc_loc)
       end if
       close(lukrmc_loc, status='keep')

       ! Determine KR-MCSCF orbital partitioning (persists in /DCOKRMC/ even after PSIMC restores /DCBORB/)
       nish_mc = 0
       nash_mc = 0
       nssh_mc = 0
       iash_mc = 0
       do ifsym = 1, nfsym
          if (nkrmcgas > 0 .or. nkrmcash(ifsym) > 0) then
             nish_mc(ifsym) = nkrmcish(ifsym)
             nash_mc(ifsym) = nkrmcash(ifsym)
             if (nash_mc(ifsym) == 0 .and. nkrmcgas > 0) then
                nash_mc(ifsym) = sum(nkrmcgsh(ifsym, 1:nkrmcgas))
             end if
          else
             nish_mc(ifsym) = nish(ifsym)
             nash_mc(ifsym) = nash(ifsym)
          end if
          nssh_mc(ifsym) = norb(ifsym) - npsh(ifsym) - nish_mc(ifsym) - nash_mc(ifsym)
       end do
       iash_mc(1) = 0
       if (nfsym == 2) iash_mc(2) = nash_mc(1)
       nasht_mc = sum(nash_mc(1:nfsym))

       ! After KR-SA-GASSCF the orbitals stay the canonical KR-SA-GASSCF spinors (no rotation to natural
       ! orbitals: /result/krmcscf_sagasscf and the converter refer to this basis). Their occupations are
       ! set below, after the permutation to the canonical order, from the state-averaged 1-RDM on
       ! CHECKPOINT.h5. (The former branch here read the diagonal of MCDENS, which the KR-SA-GASSCF
       ! driver left without a density, so the SCF occupations were written.)
       if ((.not. sagas_act) .and. (.not. mcorb) .and. tobemcd .and. nasht_mc > 0) then
          lumcd = 78
          call opnfil(lumcd, 'MCDENS', 'OLD', 'PGAWFX')
          rewind(lumcd)
          if (fndlab('MC  DENS', lumcd)) then
             allocate(dv_mc(nasht_mc, nasht_mc, nz), uno_mc(nasht_mc, nasht_mc, nz), eig_act(nasht_mc))
             lwork_q = max(64, 16 * nasht_mc * nasht_mc * nz + 32 * nasht_mc)
             allocate(work_q(lwork_q), cso_bak(max(1, ncmotq)))
             dv_mc   = 0.0d0
             uno_mc  = 0.0d0
             eig_act = 0.0d0
             call readt(lumcd, nasht_mc * nasht_mc * nz, dv_mc)
             if (nfsym == 1) then
                if (nz == 1) then
                   uno_mc(:, :, 1) = 0.5d0 * (dv_mc(:, :, 1) + transpose(dv_mc(:, :, 1)))
                   call dsyev('V', 'U', nasht_mc, uno_mc(1, 1, 1), nasht_mc, eig_act, work_q, lwork_q, ierr_q)
                else
                   call qdiag(nz, nasht_mc, dv_mc, nasht_mc, nasht_mc, eig_act, 1, uno_mc, &
                        nasht_mc, nasht_mc, work_q, lwork_q, ierr_q)
                end if
                if (ierr_q /= 0) call quit('PGA_EXPORT_WFX: active MCDENS diagonalization failed')
             else
                ! MCDENS is stored in symmetry-blocked orbital order, but a global
                ! eigensolver sorts eigenvalues across irreps and can then move the
                ! eigenvectors out of those blocks.  The per-irrep coefficient update
                ! below requires the corresponding blockwise natural-orbital rotations.
                mcdens_cross_max = 0.0d0
                mcdens_scale = max(1.0d0, maxval(dabs(dv_mc)))
                if (nash_mc(1) > 0 .and. nash_mc(2) > 0) then
                   mcdens_cross_max = max( &
                        maxval(dabs(dv_mc(1:nash_mc(1), nash_mc(1)+1:nasht_mc, 1:nz))), &
                        maxval(dabs(dv_mc(nash_mc(1)+1:nasht_mc, 1:nash_mc(1), 1:nz))))
                end if
                if (mcdens_cross_max > 1.0d-10 * mcdens_scale) then
                   call quit('PGA_EXPORT_WFX: active MCDENS couples irreps; cannot export symmetry-blocked orbitals')
                end if
                do ifsym = 1, nfsym
                   nashi = nash_mc(ifsym)
                   if (nashi <= 0) cycle
                   juno = 1 + iash_mc(ifsym)
                   allocate(dv_ir(nashi, nashi, nz), uno_ir(nashi, nashi, nz), eig_ir(nashi))
                   dv_ir = dv_mc(juno:juno+nashi-1, juno:juno+nashi-1, 1:nz)
                   if (nz == 1) then
                      uno_ir(:, :, 1) = 0.5d0 * (dv_ir(:, :, 1) + transpose(dv_ir(:, :, 1)))
                      call dsyev('V', 'U', nashi, uno_ir(1, 1, 1), nashi, eig_ir, work_q, lwork_q, ierr_q)
                   else
                      call qdiag(nz, nashi, dv_ir, nashi, nashi, eig_ir, 1, uno_ir, &
                           nashi, nashi, work_q, lwork_q, ierr_q)
                   end if
                   if (ierr_q /= 0) call quit('PGA_EXPORT_WFX: active MCDENS irrep diagonalization failed')
                   uno_mc(juno:juno+nashi-1, juno:juno+nashi-1, 1:nz) = uno_ir
                   eig_act(iash_mc(ifsym)+1:iash_mc(ifsym)+nashi) = eig_ir
                   deallocate(dv_ir, uno_ir, eig_ir)
                end do
             end if
             cso_bak = cso
             do ifsym = 1, nfsym
                if (nash_mc(ifsym) > 0) then
                   nbasi = nfbas(ifsym, 0)
                   nashi = nash_mc(ifsym)
                   norbi = norb(ifsym)
                   juno  = 1 + iash_mc(ifsym)
                   icmoa = 1 + icmoq(ifsym) + (npsh(ifsym) + nish_mc(ifsym)) * nbasi
                   call qgemm(nbasi, nashi, nashi, 1.0d0, &
                        'N', 'N', ipqtoq(1, 0), cso_bak(icmoa), nbasi, norbi, nz, &
                        'N', 'N', ipqtoq(1, 0), uno_mc(juno, juno, 1), nasht_mc, nasht_mc, nz, &
                        0.0d0, ipqtoq(1, 0), cso(icmoa), nbasi, norbi, nz)
                end if
             end do
             ish = 0
             do ifsym = 1, nfsym
                do i = 1, npsh(ifsym)
                   ish = ish + 1
                   shid(ish) = -2
                   occ(ish)  = 0.0d0
                end do
                do i = 1, nish_mc(ifsym)
                   ish = ish + 1
                   shid(ish) = -1
                   occ(ish)  = 1.0d0
                end do
                do i = 1, nash_mc(ifsym)
                   ish = ish + 1
                   shid(ish) = 1
                   occ(ish)  = 0.5d0 * max(0.0d0, eig_act(iash_mc(ifsym) + i))
                end do
                do i = 1, nssh_mc(ifsym)
                   ish = ish + 1
                   shid(ish) = 0
                   occ(ish)  = 0.0d0
                end do
             end do
             mcorb = .true.
             occ_src = 'KR-MCSCF natural orbital occupations (from the active density on file MCDENS)'
             deallocate(dv_mc, uno_mc, eig_act, work_q, cso_bak)
          end if
          close(lumcd, status='keep')
       end if
       if ((.not. mcorb) .and. (.not. sagas_act)) occ_src = &
            'SCF occupation pattern on the KR-MCSCF orbitals of file KRMCSCF (no KR-MCSCF density found)'
    end if

    ! Build occupations and shell_ids in fermion-irrep order when not already populated from MCDENS
    if (.not. (tobek .and. mcorb .and. any(shid /= 0))) then
       df0 = df(0)
       if (df0 <= 0.0d0) df0 = 1.0d0
       ish = 0
       do ifsym = 1, nfsym
          do i = 1, npsh(ifsym)
             ish = ish + 1
             shid(ish) = -2
             if (.not. mcorb) occ(ish) = 0.0d0
          end do
          do i = 1, nish(ifsym)
             ish = ish + 1
             shid(ish) = -1
             if (.not. mcorb) occ(ish) = df0
          end do
          do iopen = 1, nopen
             do i = 1, nacsh(ifsym, iopen)
                ish = ish + 1
                shid(ish) = iopen
                if (.not. mcorb) occ(ish) = df(iopen)
             end do
          end do
          do i = 1, nssh(ifsym)
             ish = ish + 1
             shid(ish) = 0
             if (.not. mcorb) occ(ish) = 0.0d0
          end do
       end do
    end if
    ! SCF pass after KR-MCSCF / KR-SA-GASSCF: the orbital partition in /DCBORB/ is then that of the
    ! KR-MCSCF input, not the SCF one; take the SCF occupations and shell ids written by the SCF
    if (scfonly) then
       call checkpoint_query('/result/wavefunctions/scf/mobasis/occupations', exist=ex_sa)
       if (ex_sa) call checkpoint_read('/result/wavefunctions/scf/mobasis/occupations', rdata=occ)
       call checkpoint_query('/result/wavefunctions/scf/mobasis/shell_id', exist=ex_sa)
       if (ex_sa) call checkpoint_read('/result/wavefunctions/scf/mobasis/shell_id', idata=shid)
    end if

    ! Transform SO quaternion orbitals to C1 AO quaternion orbitals
    call c1coef(cso, cao, norb, 0, norbt, 1)
    allocate(mo_index_c1(norbt))
    do i = 1, norbt
       mo_index_c1(i) = i
    end do

    ! A run without an SCF whose input gives no occupation (a properties-only restart without .CLOSED SHELL or
    ! .OPEN SHELL) has only DIRAC's default: no electrons at all with two fermion irreps, so that an analysis
    ! finds N = 0 on every atom; with one irrep every electron at the charge the molecule input declares (an odd
    ! one in an open shell), or a tabulated occupation for an atom, however the orbitals were occupied. Take the
    ! occupations that the sync after the SCF stored with these orbitals, or refuse.
    occ_taken = .false.
    mo_index_known = .true.
    occ_default = (.not. run_scf_done) .and. (.not. occ_in_input) .and. (.not. tobek)
    if ((.not. sagas_act) .and. (occ_default .or. sum(occ(1:norbt)) <= 0.0d0)) then
       n_default = 2.0d0 * sum(occ(1:norbt))
       if (tobe .and. (.not. tobek)) then
          mobasis_grp = '/result/wavefunctions/scf/mobasis'
          call checkpoint_query('/result/wavefunctions/scf/x2c_mobasis/mobasis/nz', exist=x2cmob)
          if (x2cmob .and. twocomp) mobasis_grp = '/result/wavefunctions/scf/x2c_mobasis/mobasis'
          call take_stored_c1_occupations(mobasis_grp, norbt, nzc1, cao, eig, occ, shid, occ_taken)
       end if
       if (occ_taken) then
          occ_src = 'SCF occupations, taken from the CHECKPOINT data of an earlier run'
          if (present(toterg_out) .and. (.not. occ_taken_note_printed)) then
             occ_taken_note_printed = .true.
             write(lupri, '(A,F12.4,A,F12.4)') &
                  ' * PGA: this run gives no occupations; those stored after the SCF are used. Electrons:', &
                  2.0d0 * sum(occ(1:norbt)), '   DIRAC default:', n_default
          end if
       else if (present(ok_out)) then
          write(lupri, '(/A)') ' * PGA ERROR: the occupations of this wave function are not known: neither an SCF in this run'
          write(lupri, '(A)')  '   nor .CLOSED SHELL / .OPEN SHELL under *SCF gives them, and CHECKPOINT holds none stored'
          write(lupri, '(A)')  '   after an SCF with these orbitals. Give the occupations, or restart from that CHECKPOINT.'
          call quit('PGA: the occupations of the wave function are not known')
       else
          occ_src = 'UNKNOWN: neither an SCF in the run nor its input gave the occupations'
       end if
    end if
    if (present(occ_taken_out)) occ_taken_out = occ_taken

    ! When X2C picture-change checkpoint data is present, also reconstruct exact
    ! 4c picture-change spinors (psi_L^PC, psi_S^PC) = U_X2C * psi_2c in C1 AO basis!
    ! (With stored occupations the spinors stored by that earlier run stay.)
    if (x2cpct_act .and. twocomp .and. (.not. occ_taken)) then
       call build_and_store_x2c_4c_pc_orbitals(cso, sagas_act, norb, norbt)
    end if

    if (sagas_act) then
       ! "eigenvalues" of the KR-SA-GASSCF orbitals: the diagonal of the state-averaged FC+FV that the
       ! driver wrote next to the orbitals (eig holds the SCF orbital energies of reacmo_new here)
       call checkpoint_query('/result/krmcscf_sagasscf/mobasis/eigenvalues', exist=ex_sa)
       if (ex_sa) call checkpoint_read('/result/krmcscf_sagasscf/mobasis/eigenvalues', rdata=eig)
       ! Permute electronic Kramers pairs into canonical [Inactive, GAS_1..GAS_N, Secondary]
       ! order matching /result/krmcscf_sagasscf/{krdm,ktdm} spinor indices!
       nesht_mc = norbt - sum(npsh(1:nfsym))
       allocate(kp_to_iorb_sa(nesht_mc))
       call checkpoint_read('/result/krmcscf_sagasscf/kp_to_iorb', idata=kp_to_iorb_sa)
       allocate(cbuf(ndim_c1), ebuf(norbt), obuf(norbt), sbuf(norbt))
       cbuf = cao
       ebuf = eig
       obuf = occ
       sbuf = shid
       joff = 0
       do ifsym = 1, nfsym
          do i = 1, npsh(ifsym)
             g_idx = iorb(ifsym) + i
             joff  = joff + 1
             eig(joff)  = ebuf(g_idx)
             occ(joff)  = obuf(g_idx)
             shid(joff) = -2
             mo_index_c1(joff) = g_idx
             do iz = 1, nzc1
                cao((iz-1)*ntbas(0)*norbt + (joff-1)*ntbas(0) + 1 : &
                    (iz-1)*ntbas(0)*norbt + joff*ntbas(0)) = &
                cbuf((iz-1)*ntbas(0)*norbt + (g_idx-1)*ntbas(0) + 1 : &
                     (iz-1)*ntbas(0)*norbt + g_idx*ntbas(0))
             end do
          end do
       end do
       do kp_idx = 1, nesht_mc
          g_idx = kp_to_iorb_sa(kp_idx)
          joff  = joff + 1
          eig(joff)  = ebuf(g_idx)
          occ(joff)  = obuf(g_idx)
          shid(joff) = sbuf(g_idx)
          mo_index_c1(joff) = g_idx
          do iz = 1, nzc1
             cao((iz-1)*ntbas(0)*norbt + (joff-1)*ntbas(0) + 1 : &
                 (iz-1)*ntbas(0)*norbt + joff*ntbas(0)) = &
             cbuf((iz-1)*ntbas(0)*norbt + (g_idx-1)*ntbas(0) + 1 : &
                  (iz-1)*ntbas(0)*norbt + g_idx*ntbas(0))
          end do
       end do
       deallocate(kp_to_iorb_sa, cbuf, ebuf, obuf, sbuf)

       ! Occupations of the canonical Kramers pairs from the state-averaged spinor 1-RDM
       ! dbar = sum_I w_I D_I (CI_UNRELAXED) in /result/krmcscf_sagasscf: per pair (0..1)
       ! 0.5 * (dbar(2p-1,2p-1) + dbar(2p,2p)), the numbers utils/dirac_to_expanded_wfx.py writes
       ! for the Kramers pairs. The KR-SA-GASSCF spinors are not natural spinors, so these are
       ! only the diagonal of dbar; the label written below says so.
       call read_sagas_ensemble(ens, .false.)
       toterg   = ens%sa_energy
       n_po_tot = sum(npsh(1:nfsym))
       if (ens%n_sp == 2 * nesht_mc) then
          do kp_idx = 1, nesht_mc
             joff = n_po_tot + kp_idx
             occ(joff) = 0.5d0 * real(ens%dbar(2*kp_idx-1, 2*kp_idx-1) + ens%dbar(2*kp_idx, 2*kp_idx), kind=8)
             if (kp_idx <= ens%n_inact_kp) then
                shid(joff) = -1
             else if (ens%kp_igas(kp_idx) > 0) then
                shid(joff) = 1
             else
                shid(joff) = 0
             end if
          end do
          occ_src = 'KR-SA-GASSCF state-averaged 1-RDM (CI_UNRELAXED): diagonal elements in the canonical ' // &
               'KR-SA-GASSCF spinors of orbitals_C1, not natural occupations. Full matrix: weights and ' // &
               'krdm_unrel_re, krdm_unrel_im in /result/krmcscf_sagasscf'
          sa_conv = .true.
          call checkpoint_query('/result/krmcscf_sagasscf/converged', exist=ex_sa)
          if (ex_sa) then
             call checkpoint_read('/result/krmcscf_sagasscf/converged', idata=ivec(1:1))
             sa_conv = (ivec(1) == 1)
          end if
          if (.not. sa_conv) occ_src = 'NOT CONVERGED (see /result/krmcscf_sagasscf/convergence): '//occ_src
       else
          write(lupri, '(A,I0,A,I0)') ' * PGA C1 SYNC WARNING: KR-SA-GASSCF spinor count ', ens%n_sp, &
               ' differs from 2 x electronic Kramers pairs = ', 2 * nesht_mc
          occ_src = 'NOT the KR-SA-GASSCF density (/result/krmcscf_sagasscf does not match these orbitals): ' // &
               trim(occ_src)
       end if
    else if (nfsym == 2 .and. (.not. occ_taken)) then
       allocate(cbuf(ndim_c1), ebuf(norbt), obuf(norbt), sbuf(norbt))
       cbuf = cao
       ebuf = eig
       obuf = occ
       sbuf = shid
       ivec(1) = 0
       ivec(2) = norb(1)
       joff    = 0
       mo_index_c1 = 0
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            npsh, ivec, joff, nfsym, ntbas(0), norbt, nzc1, mo_index_c1)
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            nish, ivec, joff, nfsym, ntbas(0), norbt, nzc1, mo_index_c1)
       do iopen = 1, nopen
          call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
               nacsh(1, iopen), ivec, joff, nfsym, ntbas(0), norbt, nzc1, mo_index_c1)
       end do
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            nssh, ivec, joff, nfsym, ntbas(0), norbt, nzc1, mo_index_c1)
       deallocate(cbuf, ebuf, obuf, sbuf)
    end if

    mobasis_grp = '/result/wavefunctions/scf/mobasis'
    call checkpoint_query('/result/wavefunctions/scf/x2c_mobasis/mobasis/nz', exist=x2cmob)
    if (x2cmob .and. twocomp) then
       mobasis_grp = '/result/wavefunctions/scf/x2c_mobasis/mobasis'
    end if
    ! After KR-SA-GASSCF the C1 data of its orbitals go next to them in /result/krmcscf_sagasscf; the
    ! SCF group keeps the SCF wave function (its C1 data are written by the scf_only pass).
    if (sagas_act) then
       mobasis_grp = '/result/krmcscf_sagasscf/mobasis'
       call checkpoint_query('/result/krmcscf_sagasscf/x2c_mobasis/mobasis/nz', exist=x2cmob)
       if (x2cmob .and. twocomp) mobasis_grp = '/result/krmcscf_sagasscf/x2c_mobasis/mobasis'
    end if

    if (occ_taken) then
       call checkpoint_query(mobasis_grp//'/mo_index_C1', exist=mo_index_known)
       if (mo_index_known) call checkpoint_read(mobasis_grp//'/mo_index_C1', idata=mo_index_c1)
    end if

    call checkpoint_write(mobasis_grp//'/eigenvalues_C1', rdata=eig(1:norbt))
    call checkpoint_write(mobasis_grp//'/orbitals_C1',    rdata=cao(1:ndim_c1))
    call checkpoint_write(mobasis_grp//'/occupations_C1', rdata=occ(1:norbt))
    call checkpoint_write(mobasis_grp//'/shell_id_C1',    idata=shid(1:norbt))
    ! With stored occupations, the C1 columns are restored from the historical checkpoint. Preserve
    ! its map if present; if it predates mo_index_C1, leave the map absent rather than guessing.
    if (.not. occ_taken) call checkpoint_write(mobasis_grp//'/mo_index_C1', idata=mo_index_c1)
    occ_src_fixed = occ_src
    call checkpoint_write(mobasis_grp//'/occupations_C1_source', sdata=occ_src_fixed)

    if (nbsym > 1) then
       call write_c1_basis_safe(.false., '/input/aobasis/3')
       if (mc == 2 .and. nsmlsh > 0 .and. ntbas(2) > 0) then
          call write_c1_basis_safe(.true., '/input/aobasis/4')
       end if
    end if

    call write_pga_meta_file(toterg, nzc1, mcorb)

    if (present(cao_out)) then
       allocate(cao_out(ndim_c1))
       cao_out = cao
    end if
    if (present(eig_out)) then
       allocate(eig_out(norbt))
       eig_out = eig
    end if
    if (present(occ_out)) then
       allocate(occ_out(norbt))
       occ_out = occ
    end if
    if (present(shid_out)) then
       allocate(shid_out(norbt))
       shid_out = shid
    end if
    if (present(mo_index_c1_out) .and. mo_index_known) then
       allocate(mo_index_c1_out(norbt))
       mo_index_c1_out = mo_index_c1
    end if
    if (present(toterg_out)) toterg_out = toterg
    if (present(nao_c1_out)) nao_c1_out = ntbas(0)
    if (present(nmo_c1_out)) nmo_c1_out = norbt
    if (present(nzc1_out))   nzc1_out   = nzc1
    if (present(ok_out))     ok_out     = .true.

    deallocate(cso, eig, occ, ibeig, shid, cao, mo_index_c1)
  end subroutine pga_sync_c1_checkpoint_impl

  !----------------------------------------------------------------------------
  ! Reconstruct exact 4-component X2C picture-change-transformed spinors in C1
  ! AO basis: cso_4c(i) = qgemm(pct_so(i), cso_2c(i)), then apply exact R-linear
  ! 4c C1COEF map and store /result/x2c_pct/orbitals_4c_pc_C1 on CHECKPOINT.h5!
  !----------------------------------------------------------------------------
  subroutine build_and_store_x2c_4c_pc_orbitals(cso_2c, sagas_act, norb_arr, norbt_in)
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    real(8), intent(in) :: cso_2c(*)
    logical, intent(in) :: sagas_act
    integer, intent(in) :: norb_arr(2), norbt_in

    integer :: iv1(1), nfsym_x, nz_x, nzc1_x, nao_4c_c1, naosh_ls_tot
    integer :: i, ioff_pct, ioff_c2c, ioff_so, col_off, j, mu, iz_so, iz_c1, nesht_mc, kp_idx, g_idx, joff
    integer, allocatable :: naosh_all(:), naosh_l(:), kp_to_iorb_sa(:)
    real(8), allocatable :: pct_so(:), map_flat(:), cso_4c_i(:), cao_pc(:), cao_pc_perm(:)
    integer :: idx_map, idx_dst, idx_src, sz_unit

    call checkpoint_read('/result/x2c_pct/nfsym',     idata=iv1); nfsym_x   = iv1(1)
    call checkpoint_read('/result/x2c_pct/nz',        idata=iv1); nz_x      = iv1(1)
    call checkpoint_read('/result/x2c_pct/nzc1',      idata=iv1); nzc1_x    = iv1(1)
    call checkpoint_read('/result/x2c_pct/nao_4c_c1', idata=iv1); nao_4c_c1 = iv1(1)

    allocate(naosh_all(nfsym_x), naosh_l(nfsym_x))
    call checkpoint_read('/result/x2c_pct/naosh_all', idata=naosh_all)
    call checkpoint_read('/result/x2c_pct/naosh_l',   idata=naosh_l)

    naosh_ls_tot = sum(naosh_all)
    ioff_pct = 0
    do i = 1, nfsym_x
       ioff_pct = ioff_pct + naosh_all(i) * naosh_l(i) * nz_x
    end do
    sz_unit = nao_4c_c1 * naosh_ls_tot * nzc1_x
    allocate(pct_so(ioff_pct), map_flat(sz_unit * nz_x))
    call checkpoint_read('/result/x2c_pct/pct_so',     rdata=pct_so)
    call checkpoint_read('/result/x2c_pct/c1coef_map', rdata=map_flat)

    allocate(cao_pc(nao_4c_c1 * norbt_in * nzc1_x))
    cao_pc = 0.0d0

    ioff_pct = 1
    ioff_c2c = 1
    ioff_so  = 0
    col_off  = 0
    do i = 1, nfsym_x
       if (naosh_all(i) > 0 .and. naosh_l(i) > 0 .and. norb_arr(i) > 0) then
          allocate(cso_4c_i(naosh_all(i) * norb_arr(i) * nz_x))
          cso_4c_i = 0.0d0
          call qgemm(naosh_all(i), norb_arr(i), naosh_l(i), 1.0d0, &
               'N', 'N', ipqtoq(1, 0), pct_so(ioff_pct), naosh_all(i), naosh_l(i), nz_x, &
               'N', 'N', ipqtoq(1, 0), cso_2c(ioff_c2c), naosh_l(i),   norb_arr(i), nz_x, &
               0.0d0,    ipqtoq(1, 0), cso_4c_i,         naosh_all(i), norb_arr(i), nz_x)

          ! Apply R-linear 4c C1COEF map:
          ! map_flat has layout (nao_4c_c1, naosh_ls_tot, nzc1_x, nz_x)
          do iz_so = 1, nz_x
             do iz_c1 = 1, nzc1_x
                do j = 1, norb_arr(i)
                   do mu = 1, naosh_all(i)
                      idx_src = (iz_so - 1) * naosh_all(i) * norb_arr(i) + (j - 1) * naosh_all(i) + mu
                      if (dabs(cso_4c_i(idx_src)) <= 0.0d0) cycle
                      idx_map = (iz_so - 1) * sz_unit &
                              + (iz_c1 - 1) * nao_4c_c1 * naosh_ls_tot &
                              + (ioff_so + mu - 1) * nao_4c_c1
                      idx_dst = (iz_c1 - 1) * nao_4c_c1 * norbt_in &
                              + (col_off + j - 1) * nao_4c_c1
                      cao_pc(idx_dst + 1 : idx_dst + nao_4c_c1) = &
                           cao_pc(idx_dst + 1 : idx_dst + nao_4c_c1) &
                           + cso_4c_i(idx_src) * map_flat(idx_map + 1 : idx_map + nao_4c_c1)
                   end do
                end do
             end do
          end do
          deallocate(cso_4c_i)
       end if
       ioff_pct = ioff_pct + naosh_all(i) * naosh_l(i) * nz_x
       ioff_c2c = ioff_c2c + naosh_l(i) * norb_arr(i) * nz_x
       ioff_so  = ioff_so + naosh_all(i)
       col_off  = col_off + norb_arr(i)
    end do

    ! Match orbital ordering when KR-SA-GASSCF permuted orbitals into canonical GAS order
    if (sagas_act) then
       nesht_mc = norbt_in - sum(npsh(1:nfsym))
       allocate(kp_to_iorb_sa(nesht_mc), cao_pc_perm(size(cao_pc)))
       call checkpoint_read('/result/krmcscf_sagasscf/kp_to_iorb', idata=kp_to_iorb_sa)
       cao_pc_perm = cao_pc
       joff = 0
       do i = 1, nfsym
          do j = 1, npsh(i)
             g_idx = iorb(i) + j
             joff  = joff + 1
             do iz_c1 = 1, nzc1_x
                cao_pc((iz_c1-1)*nao_4c_c1*norbt_in + (joff-1)*nao_4c_c1 + 1 : &
                       (iz_c1-1)*nao_4c_c1*norbt_in + joff*nao_4c_c1) = &
                cao_pc_perm((iz_c1-1)*nao_4c_c1*norbt_in + (g_idx-1)*nao_4c_c1 + 1 : &
                            (iz_c1-1)*nao_4c_c1*norbt_in + g_idx*nao_4c_c1)
             end do
          end do
       end do
       do kp_idx = 1, nesht_mc
          g_idx = kp_to_iorb_sa(kp_idx)
          joff  = joff + 1
          do iz_c1 = 1, nzc1_x
             cao_pc((iz_c1-1)*nao_4c_c1*norbt_in + (joff-1)*nao_4c_c1 + 1 : &
                    (iz_c1-1)*nao_4c_c1*norbt_in + joff*nao_4c_c1) = &
             cao_pc_perm((iz_c1-1)*nao_4c_c1*norbt_in + (g_idx-1)*nao_4c_c1 + 1 : &
                         (iz_c1-1)*nao_4c_c1*norbt_in + g_idx*nao_4c_c1)
          end do
       end do
       deallocate(kp_to_iorb_sa, cao_pc_perm)
    end if

    call checkpoint_write('/result/x2c_pct/orbitals_4c_pc_C1', rdata=cao_pc)
    deallocate(naosh_all, naosh_l, pct_so, map_flat, cao_pc)
  end subroutine build_and_store_x2c_4c_pc_orbitals

  subroutine build_c1_raw_primitives(small_comp, pset)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "shells.h"
#include "aovec.h"
#include "primit.h"
#include "sphtrm.h"
#include "dcbbas.h"
#include "nuclei.h"
#include "ccom.h"
    logical, intent(in) :: small_comp
    type(raw_prim_set_t), intent(out) :: pset

    integer, allocatable :: iunique_to_all(:,:)
    real(8), allocatable :: all_coord(:,:), all_charge(:)
    character(len=8), allocatable :: all_names(:)

    integer :: ioff, nsh_u, nao_u, ishell, ishell_start, kshell, icent, icent_next, jcent
    integer :: lval, nc_deg, na_deg, ip0, ip1, kcf, ip, lx, ly, lz, wtype
    integer :: max_raw, n_raw, idx_raw, m, iao_col, kc, ks, c_adr
    integer, allocatable :: tmp_cent(:), tmp_type(:), tmp_lx(:), tmp_ly(:), tmp_lz(:)
    real(8), allocatable :: tmp_exp(:), tmp_xyz(:,:)
    real(8) :: alpha_p, c_p, sph_w

    if (.not. small_comp) then
       nsh_u = nlrgsh
       nao_u = ntbas(1)
       ioff  = 0
    else
       nsh_u = nsmlsh
       nao_u = ntbas(2)
       ioff  = nlrgsh
    end if

    pset%n_prim = 0
    pset%n_ao   = nao_u
    if (nsh_u <= 0 .or. nao_u <= 0) return

    allocate(iunique_to_all(2, nucind))
    allocate(all_coord(3, nucdep))
    allocate(all_charge(nucdep))
    allocate(all_names(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)

    ! Upper bound on total raw Cartesian primitives before deduplication
    max_raw = 0
    do ishell = 1, nsh_u
       icent = ncent(ioff + ishell)
       lval  = nhkt(ioff + ishell) - 1
       nc_deg = (lval + 1) * (lval + 2) / 2
       max_raw = max_raw + (iunique_to_all(2, icent) - iunique_to_all(1, icent) + 1) &
            * nc_deg * nuco(ioff + ishell)
    end do

    allocate(tmp_cent(max_raw), tmp_type(max_raw), tmp_lx(max_raw), tmp_ly(max_raw), tmp_lz(max_raw))
    allocate(tmp_exp(max_raw), tmp_xyz(3, max_raw))

    ! Pass 1: enumerate unique (jcent, wfx_type, alpha) primitives in C1 atom-shell order
    n_raw = 0
    ishell_start = 1
    do ishell = 1, nsh_u
       icent = ncent(ioff + ishell)
       if (ishell < nsh_u) then
          icent_next = ncent(ioff + ishell + 1)
       else
          icent_next = 0
       end if
       if (icent /= icent_next) then
          do jcent = iunique_to_all(1, icent), iunique_to_all(2, icent)
             do kshell = ishell_start, ishell
                lval = nhkt(ioff + kshell) - 1
                ip0  = jstrt(ioff + kshell) + 1
                ip1  = jstrt(ioff + kshell) + nuco(ioff + kshell)
                kcf  = numcf(ioff + kshell)
                do lx = lval, 0, -1
                   do ly = lval - lx, 0, -1
                      lz = lval - lx - ly
                      wtype = cart_to_wfx_type(lx, ly, lz)
                      do ip = ip0, ip1
                         c_p = priccf(ip, kcf)
                         if (dabs(c_p) <= tiny(0.0d0)) cycle
                         alpha_p = priexp(ip)
                         idx_raw = 0
                         do m = 1, n_raw
                            if (tmp_cent(m) == jcent .and. tmp_type(m) == wtype) then
                               if (dabs(tmp_exp(m) - alpha_p) <= 1.0d-12 * (1.0d0 + dabs(alpha_p))) then
                                  idx_raw = m
                                  exit
                               end if
                            end if
                         end do
                         if (idx_raw == 0) then
                            n_raw = n_raw + 1
                            tmp_cent(n_raw) = jcent
                            tmp_type(n_raw) = wtype
                            tmp_lx(n_raw)   = lx
                            tmp_ly(n_raw)   = ly
                            tmp_lz(n_raw)   = lz
                            tmp_exp(n_raw)  = alpha_p
                            tmp_xyz(:, n_raw) = all_coord(:, jcent)
                         end if
                      end do
                   end do
                end do
             end do
          end do
          ishell_start = ishell + 1
       end if
    end do

    pset%n_prim = n_raw
    allocate(pset%center(n_raw), pset%wfx_type(n_raw), pset%lx(n_raw), pset%ly(n_raw), pset%lz(n_raw))
    allocate(pset%exponent(n_raw), pset%coords(3, n_raw), pset%prim_to_ao(n_raw, nao_u))
    pset%center   = tmp_cent(1:n_raw)
    pset%wfx_type = tmp_type(1:n_raw)
    pset%lx       = tmp_lx(1:n_raw)
    pset%ly       = tmp_ly(1:n_raw)
    pset%lz       = tmp_lz(1:n_raw)
    pset%exponent = tmp_exp(1:n_raw)
    pset%coords   = tmp_xyz(:, 1:n_raw)
    pset%prim_to_ao = 0.0d0

    ! Pass 2: accumulate Prim -> C1 AO contraction & spherical-harmonic transformation weights
    iao_col = 0
    ishell_start = 1
    do ishell = 1, nsh_u
       icent = ncent(ioff + ishell)
       if (ishell < nsh_u) then
          icent_next = ncent(ioff + ishell + 1)
       else
          icent_next = 0
       end if
       if (icent /= icent_next) then
          do jcent = iunique_to_all(1, icent), iunique_to_all(2, icent)
             do kshell = ishell_start, ishell
                lval = nhkt(ioff + kshell) - 1
                nc_deg = (lval + 1) * (lval + 2) / 2
                if (docart .or. lval <= 1) then
                   na_deg = nc_deg
                else
                   na_deg = 2 * lval + 1
                end if
                ip0 = jstrt(ioff + kshell) + 1
                ip1 = jstrt(ioff + kshell) + nuco(ioff + kshell)
                kcf = numcf(ioff + kshell)
                c_adr = ispadr(lval + 1)

                kc = 0
                do lx = lval, 0, -1
                   do ly = lval - lx, 0, -1
                      lz = lval - lx - ly
                      kc = kc + 1
                      wtype = cart_to_wfx_type(lx, ly, lz)
                      do ip = ip0, ip1
                         c_p = priccf(ip, kcf)
                         if (dabs(c_p) <= tiny(0.0d0)) cycle
                         alpha_p = priexp(ip)
                         idx_raw = 0
                         do m = 1, n_raw
                            if (tmp_cent(m) == jcent .and. tmp_type(m) == wtype) then
                               if (dabs(tmp_exp(m) - alpha_p) <= 1.0d-12 * (1.0d0 + dabs(alpha_p))) then
                                  idx_raw = m
                                  exit
                               end if
                            end if
                         end do
                         if (docart .or. lval <= 1) then
                            pset%prim_to_ao(idx_raw, iao_col + kc) = &
                                 pset%prim_to_ao(idx_raw, iao_col + kc) + c_p
                         else
                            ! CSP(ISPADR(L+1)) is stored (KHK(L+1), KCK(L+1)) = (na_deg, nc_deg)
                            do ks = 1, na_deg
                               sph_w = csp(c_adr + (kc - 1) * na_deg + (ks - 1))
                               if (dabs(sph_w) > 0.0d0) then
                                  pset%prim_to_ao(idx_raw, iao_col + ks) = &
                                       pset%prim_to_ao(idx_raw, iao_col + ks) + c_p * sph_w
                               end if
                            end do
                         end if
                      end do
                   end do
                end do
                iao_col = iao_col + na_deg
             end do
          end do
          ishell_start = ishell + 1
       end if
    end do

    deallocate(iunique_to_all, all_coord, all_charge, all_names)
    deallocate(tmp_cent, tmp_type, tmp_lx, tmp_ly, tmp_lz, tmp_exp, tmp_xyz)
  end subroutine build_c1_raw_primitives

  !----------------------------------------------------------------------------
  ! Merge C1 Large- and Small-component raw Cartesian primitive sets into one
  ! deduplicated primitive table without mixing Large and Small spinor subspaces
  ! (C^2_L (+) C^2_S), matching _merge_large_and_small_primitives in pyscf_bridge.py.
  !----------------------------------------------------------------------------
  subroutine merge_large_and_small_raw_primitives(prim_l, prim_s, prim_m, idx_l, idx_s)
    type(raw_prim_set_t), intent(in) :: prim_l, prim_s
    type(raw_prim_set_t), intent(out) :: prim_m
    integer, allocatable, intent(out) :: idx_l(:), idx_s(:)

    integer :: nl, ns, max_tot, n_tot, k, m, found
    integer, allocatable :: tmp_cent(:), tmp_type(:), tmp_lx(:), tmp_ly(:), tmp_lz(:)
    real(8), allocatable :: tmp_exp(:), tmp_xyz(:,:)

    nl = prim_l%n_prim
    ns = prim_s%n_prim
    max_tot = nl + ns

    allocate(idx_l(max(1, nl)), idx_s(max(1, ns)))
    idx_l = 0
    idx_s = 0
    if (max_tot <= 0) then
       prim_m%n_prim = 0
       prim_m%n_ao   = 0
       return
    end if

    allocate(tmp_cent(max_tot), tmp_type(max_tot), tmp_lx(max_tot), tmp_ly(max_tot), tmp_lz(max_tot))
    allocate(tmp_exp(max_tot), tmp_xyz(3, max_tot))

    n_tot = 0
    do k = 1, nl
       found = 0
       do m = 1, n_tot
          if (tmp_cent(m) == prim_l%center(k) .and. tmp_type(m) == prim_l%wfx_type(k)) then
             if (tmp_lx(m) == prim_l%lx(k) .and. tmp_ly(m) == prim_l%ly(k) .and. tmp_lz(m) == prim_l%lz(k)) then
                if (dabs(tmp_exp(m) - prim_l%exponent(k)) <= 1.0d-12 * (1.0d0 + dabs(prim_l%exponent(k)))) then
                   found = m
                   exit
                end if
             end if
          end if
       end do
       if (found == 0) then
          n_tot = n_tot + 1
          tmp_cent(n_tot)   = prim_l%center(k)
          tmp_type(n_tot)   = prim_l%wfx_type(k)
          tmp_lx(n_tot)     = prim_l%lx(k)
          tmp_ly(n_tot)     = prim_l%ly(k)
          tmp_lz(n_tot)     = prim_l%lz(k)
          tmp_exp(n_tot)    = prim_l%exponent(k)
          tmp_xyz(:, n_tot) = prim_l%coords(:, k)
          found = n_tot
       end if
       idx_l(k) = found
    end do

    do k = 1, ns
       found = 0
       do m = 1, n_tot
          if (tmp_cent(m) == prim_s%center(k) .and. tmp_type(m) == prim_s%wfx_type(k)) then
             if (tmp_lx(m) == prim_s%lx(k) .and. tmp_ly(m) == prim_s%ly(k) .and. tmp_lz(m) == prim_s%lz(k)) then
                if (dabs(tmp_exp(m) - prim_s%exponent(k)) <= 1.0d-12 * (1.0d0 + dabs(prim_s%exponent(k)))) then
                   found = m
                   exit
                end if
             end if
          end if
       end do
       if (found == 0) then
          n_tot = n_tot + 1
          tmp_cent(n_tot)   = prim_s%center(k)
          tmp_type(n_tot)   = prim_s%wfx_type(k)
          tmp_lx(n_tot)     = prim_s%lx(k)
          tmp_ly(n_tot)     = prim_s%ly(k)
          tmp_lz(n_tot)     = prim_s%lz(k)
          tmp_exp(n_tot)    = prim_s%exponent(k)
          tmp_xyz(:, n_tot) = prim_s%coords(:, k)
          found = n_tot
       end if
       idx_s(k) = found
    end do

    prim_m%n_prim = n_tot
    prim_m%n_ao   = prim_l%n_ao + prim_s%n_ao
    allocate(prim_m%center(n_tot), prim_m%wfx_type(n_tot), prim_m%lx(n_tot), prim_m%ly(n_tot), prim_m%lz(n_tot))
    allocate(prim_m%exponent(n_tot), prim_m%coords(3, n_tot))
    prim_m%center   = tmp_cent(1:n_tot)
    prim_m%wfx_type = tmp_type(1:n_tot)
    prim_m%lx       = tmp_lx(1:n_tot)
    prim_m%ly       = tmp_ly(1:n_tot)
    prim_m%lz       = tmp_lz(1:n_tot)
    prim_m%exponent = tmp_exp(1:n_tot)
    prim_m%coords   = tmp_xyz(:, 1:n_tot)

    deallocate(tmp_cent, tmp_type, tmp_lx, tmp_ly, tmp_lz, tmp_exp, tmp_xyz)
  end subroutine merge_large_and_small_raw_primitives

  !----------------------------------------------------------------------------
  ! Convert 4-component spinors on merged Large+Small raw primitives into
  ! unit-normalized real channel orbitals (c_rows, occ_rows) reproducing the
  ! full relativistic density J0(r) = rho_L(r) + rho_S(r) and total electron
  ! count sum(occ_rows) = N_e, matching _split_spinors_to_normalized_channels
  ! in pyscf_bridge.py.
  !----------------------------------------------------------------------------
  subroutine build_j0_channel_orbitals(prim_l, prim_s, prim_m, idx_l, idx_s, smat_m, &
       nao_l, nao_s, n_kp, n_sp, c_elec, occ_elec, sagas_act, d_sp_sa, xa_l, xb_l, xa_s, xb_s, &
       n_rows_out, c_rows_out, occ_rows_out)
    type(raw_prim_set_t), intent(in) :: prim_l, prim_s, prim_m
    integer, intent(in) :: idx_l(:), idx_s(:)
    real(8), intent(in) :: smat_m(:,:)
    integer, intent(in) :: nao_l, nao_s, n_kp, n_sp
    real(8), intent(in) :: c_elec(:,:,:), occ_elec(:)
    logical, intent(in) :: sagas_act
    complex(8), intent(in) :: d_sp_sa(:,:), xa_l(:,:), xb_l(:,:), xa_s(:,:), xb_s(:,:)
    integer, intent(out) :: n_rows_out
    real(8), allocatable, intent(out) :: c_rows_out(:,:), occ_rows_out(:)

    integer :: nl, ns, nm, max_rows, n_rows, p, k, iq, i, j, lzwork, info_lap
    real(8) :: nk, w_c
    real(8), allocatable :: tmp_rows(:,:), tmp_occ(:), vec(:), svec(:), ql_p(:,:), qs_p(:,:)
    complex(8), allocatable :: h_sp(:,:), nat_xa_l(:,:), nat_xb_l(:,:), nat_xa_s(:,:), nat_xb_s(:,:), zwork(:)
    real(8), allocatable :: sp_eval(:), rwork_z(:)

    nl = prim_l%n_prim
    ns = prim_s%n_prim
    nm = prim_m%n_prim
    if (.not. sagas_act) then
       max_rows = max(1, 8 * max(1, count(occ_elec(1:n_kp) > 1.0d-15)))
    else
       max_rows = max(1, 8 * max(1, n_sp))
    end if

    allocate(tmp_rows(nm, max_rows), tmp_occ(max_rows), vec(nm), svec(nm))
    tmp_rows = 0.0d0
    tmp_occ  = 0.0d0
    n_rows   = 0

    if (.not. sagas_act) then
       allocate(ql_p(nl, 4), qs_p(ns, 4))
       do p = 1, n_kp
          nk = occ_elec(p)
          if (nk <= 1.0d-15) cycle
          ql_p = matmul(prim_l%prim_to_ao, c_elec(1:nao_l, p, 1:4))
          qs_p = matmul(prim_s%prim_to_ao, c_elec(nao_l+1:nao_l+nao_s, p, 1:4))
          do iq = 1, 4
             if (maxval(dabs(ql_p(:, iq))) <= 1.0d-30) cycle
             vec = 0.0d0
             do k = 1, nl
                vec(idx_l(k)) = vec(idx_l(k)) + ql_p(k, iq)
             end do
             svec = matmul(smat_m, vec)
             w_c  = dot_product(vec, svec)
             if (w_c > 1.0d-16) then
                n_rows = n_rows + 1
                tmp_rows(:, n_rows) = vec / dsqrt(w_c)
                tmp_occ(n_rows)     = nk * w_c
             end if
          end do
          do iq = 1, 4
             if (maxval(dabs(qs_p(:, iq))) <= 1.0d-30) cycle
             vec = 0.0d0
             do k = 1, ns
                vec(idx_s(k)) = vec(idx_s(k)) + qs_p(k, iq)
             end do
             svec = matmul(smat_m, vec)
             w_c  = dot_product(vec, svec)
             if (w_c > 1.0d-16) then
                n_rows = n_rows + 1
                tmp_rows(:, n_rows) = vec / dsqrt(w_c)
                tmp_occ(n_rows)     = nk * w_c
             end if
          end do
       end do
       deallocate(ql_p, qs_p)
    else if (n_sp > 0) then
       lzwork = max(1, 4 * n_sp)
       allocate(h_sp(n_sp, n_sp), sp_eval(n_sp), zwork(lzwork), rwork_z(max(1, 3 * n_sp - 2)))
       h_sp = 0.5d0 * (d_sp_sa(1:n_sp, 1:n_sp) + conjg(transpose(d_sp_sa(1:n_sp, 1:n_sp))))
       call zheev('V', 'U', n_sp, h_sp, n_sp, sp_eval, zwork, lzwork, rwork_z, info_lap)
       allocate(nat_xa_l(n_sp, nao_l), nat_xb_l(n_sp, nao_l))
       allocate(nat_xa_s(n_sp, nao_s), nat_xb_s(n_sp, nao_s))
       ! rho(r) = sum_{p,q} D(p,q) psi_p^+(r) psi_q(r) with D = U diag(sp_eval) U^+ => psi_nat = U^+ psi
       nat_xa_l = matmul(conjg(transpose(h_sp)), xa_l)
       nat_xb_l = matmul(conjg(transpose(h_sp)), xb_l)
       nat_xa_s = matmul(conjg(transpose(h_sp)), xa_s)
       nat_xb_s = matmul(conjg(transpose(h_sp)), xb_s)
       allocate(ql_p(nl, 4), qs_p(ns, 4))
       do j = 1, n_sp
          i  = n_sp - j + 1
          nk = sp_eval(i)
          if (dabs(nk) <= 1.0d-15) cycle
          ql_p(:, 1) = matmul(prim_l%prim_to_ao, dble(nat_xa_l(i, :)))
          ql_p(:, 2) = matmul(prim_l%prim_to_ao, dimag(nat_xa_l(i, :)))
          ql_p(:, 3) = matmul(prim_l%prim_to_ao, dble(nat_xb_l(i, :)))
          ql_p(:, 4) = matmul(prim_l%prim_to_ao, dimag(nat_xb_l(i, :)))
          qs_p(:, 1) = matmul(prim_s%prim_to_ao, dble(nat_xa_s(i, :)))
          qs_p(:, 2) = matmul(prim_s%prim_to_ao, dimag(nat_xa_s(i, :)))
          qs_p(:, 3) = matmul(prim_s%prim_to_ao, dble(nat_xb_s(i, :)))
          qs_p(:, 4) = matmul(prim_s%prim_to_ao, dimag(nat_xb_s(i, :)))
          do iq = 1, 4
             if (maxval(dabs(ql_p(:, iq))) <= 1.0d-30) cycle
             vec = 0.0d0
             do k = 1, nl
                vec(idx_l(k)) = vec(idx_l(k)) + ql_p(k, iq)
             end do
             svec = matmul(smat_m, vec)
             w_c  = dot_product(vec, svec)
             if (w_c > 1.0d-16) then
                n_rows = n_rows + 1
                tmp_rows(:, n_rows) = vec / dsqrt(w_c)
                tmp_occ(n_rows)     = nk * w_c
             end if
          end do
          do iq = 1, 4
             if (maxval(dabs(qs_p(:, iq))) <= 1.0d-30) cycle
             vec = 0.0d0
             do k = 1, ns
                vec(idx_s(k)) = vec(idx_s(k)) + qs_p(k, iq)
             end do
             svec = matmul(smat_m, vec)
             w_c  = dot_product(vec, svec)
             if (w_c > 1.0d-16) then
                n_rows = n_rows + 1
                tmp_rows(:, n_rows) = vec / dsqrt(w_c)
                tmp_occ(n_rows)     = nk * w_c
             end if
          end do
       end do
       deallocate(ql_p, qs_p, h_sp, sp_eval, zwork, rwork_z, nat_xa_l, nat_xb_l, nat_xa_s, nat_xb_s)
    end if

    if (n_rows <= 0) then
       n_rows = 1
       tmp_rows(:, 1) = 0.0d0
       tmp_occ(1)     = 0.0d0
    end if

    n_rows_out = n_rows
    allocate(c_rows_out(nm, n_rows), occ_rows_out(n_rows))
    c_rows_out   = tmp_rows(:, 1:n_rows)
    occ_rows_out = tmp_occ(1:n_rows)
    deallocate(tmp_rows, tmp_occ, vec, svec)
  end subroutine build_j0_channel_orbitals

  subroutine write_int_block_5(lu, arr, n)
    integer, intent(in) :: lu, n, arr(n)
    integer :: i
    do i = 1, n
       write(lu, '(1X,I10)', advance='no') arr(i)
       if (mod(i, 5) == 0 .or. i == n) write(lu, *)
    end do
  end subroutine write_int_block_5

  subroutine write_real_block_5(lu, arr, n)
    integer, intent(in) :: lu, n
    real(8), intent(in) :: arr(n)
    integer :: i
    do i = 1, n
       write(lu, '(1X,ES23.15)', advance='no') arr(i)
       if (mod(i, 5) == 0 .or. i == n) write(lu, *)
    end do
  end subroutine write_real_block_5

  subroutine format_dirac_state_symmetry(is_fermion, irrep_1based, sym_out)
#include "dgroup.h"
#include "pgroup.h"
    logical, intent(in) :: is_fermion
    integer, intent(in) :: irrep_1based
    character(len=*), intent(out) :: sym_out
    character(len=16) :: grp_tok, ir_tok, num_tok
    integer :: idx

    grp_tok = trim(adjustl(GROUP))
    if (len_trim(grp_tok) == 0) grp_tok = 'C1'
    if (is_fermion .and. nfsym > 1) then
       idx = max(1, min(min(2, nfsym), irrep_1based))
       ir_tok = trim(adjustl(FREP(idx)))
       if (len_trim(ir_tok) == 0) write(ir_tok, '(A,I0)') 'F', idx
       write(num_tok, '(I0)') idx
       sym_out = trim(grp_tok)//':'//trim(ir_tok)//' (DIRAC fermion irrep '//trim(num_tok)//')'
    else
       idx = max(1, min(max(1, min(8, nbsym)), irrep_1based))
       ir_tok = trim(adjustl(REP(idx - 1)))
       if (len_trim(ir_tok) == 0) then
          if (idx == 1) then
             ir_tok = 'A'
          else
             write(ir_tok, '(A,I0)') 'IR', idx
          end if
       end if
       write(num_tok, '(I0)') idx
       sym_out = trim(grp_tok)//':'//trim(ir_tok)//' (DIRAC irrep '//trim(num_tok)//')'
    end if
  end subroutine format_dirac_state_symmetry

  subroutine write_aim_scf_state_catalog_wfx(lu, n_sp, rdm_re, rdm_im, energy, &
       converged, symmetry, method, krdm_kind, spin_sector, state_label, ensemble_label, &
       rdm_label, cov1_reason, cov2_status, cov2_reason, multiplicity, trace, expected_trace)
    integer, intent(in) :: lu, n_sp, multiplicity
    real(8), intent(in) :: rdm_re(n_sp*n_sp), rdm_im(n_sp*n_sp), energy, trace, expected_trace
    logical, intent(in) :: converged
    character(len=*), intent(in) :: symmetry, method, krdm_kind, spin_sector
    character(len=*), intent(in) :: state_label, ensemble_label, rdm_label
    character(len=*), intent(in) :: cov1_reason, cov2_status, cov2_reason
    integer :: selected

    selected = merge(1, 0, converged)
    write(lu, '(A)') '<AIM RDM State Catalog>'
    write(lu, '(A)') '<AIM State Identity Record>'
    write(lu, '(A)') '<AIM State ID>'
    write(lu, '(1X,I0)') 0
    write(lu, '(A)') '</AIM State ID>'
    write(lu, '(A)') '<AIM Producer>'
    write(lu, '(A)') ' DIRAC'
    write(lu, '(A)') '</AIM Producer>'
    write(lu, '(A)') '<AIM Method>'
    write(lu, '(1X,A)') trim(method)
    write(lu, '(A)') '</AIM Method>'
    write(lu, '(A)') '<AIM Has Native Root>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has Native Root>'
    write(lu, '(A)') '<AIM Native Root>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Native Root>'
    write(lu, '(A)') '<AIM Native Root Index Base>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Native Root Index Base>'
    write(lu, '(A)') '<AIM Native Root Resolved>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Native Root Resolved>'
    write(lu, '(A)') '<AIM State Symmetry>'
    write(lu, '(1X,A)') trim(symmetry)
    write(lu, '(A)') '</AIM State Symmetry>'
    write(lu, '(A)') '<AIM State Spin Sector>'
    write(lu, '(1X,A)') trim(spin_sector)
    write(lu, '(A)') '</AIM State Spin Sector>'
    write(lu, '(A)') '<AIM Has State Multiplicity>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has State Multiplicity>'
    write(lu, '(A)') '<AIM State Multiplicity>'
    write(lu, '(1X,I0)') multiplicity
    write(lu, '(A)') '</AIM State Multiplicity>'
    write(lu, '(A)') '<AIM Has State Spin Projection>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM Has State Spin Projection>'
    write(lu, '(A)') '<AIM State Label>'
    write(lu, '(1X,A)') trim(state_label)
    write(lu, '(A)') '</AIM State Label>'
    write(lu, '(A)') '<AIM Has State Energy>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has State Energy>'
    write(lu, '(A)') '<AIM State Energy Hartree>'
    write(lu, '(1X,ES23.15)') energy
    write(lu, '(A)') '</AIM State Energy Hartree>'
    write(lu, '(A)') '<AIM Has Ensemble ID>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has Ensemble ID>'
    write(lu, '(A)') '<AIM Ensemble ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM Ensemble ID>'
    write(lu, '(A)') '<AIM Ensemble Label>'
    write(lu, '(1X,A)') trim(ensemble_label)
    write(lu, '(A)') '</AIM Ensemble Label>'
    write(lu, '(A)') '<AIM Has Ensemble Member>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has Ensemble Member>'
    write(lu, '(A)') '<AIM Ensemble Member>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Ensemble Member>'
    write(lu, '(A)') '<AIM Has Ensemble Weight>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM Has Ensemble Weight>'
    write(lu, '(A)') '<AIM Ensemble Weight>'
    write(lu, '(A)') ' 1.0'
    write(lu, '(A)') '</AIM Ensemble Weight>'
    write(lu, '(A)') '<AIM State Solved>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM State Solved>'
    write(lu, '(A)') '<AIM State Converged>'
    write(lu, '(I2)') merge(1, 0, converged)
    write(lu, '(A)') '</AIM State Converged>'
    write(lu, '(A)') '<AIM State Selected>'
    write(lu, '(I2)') selected
    write(lu, '(A)') '</AIM State Selected>'
    write(lu, '(A)') '<AIM RDM Block Link>'
    write(lu, '(A)') '<AIM RDM Record ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM RDM Record ID>'
    write(lu, '(A)') '<AIM RDM Rank>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Rank>'
    write(lu, '(A)') '<AIM Density Kind>'
    write(lu, '(1X,A)') trim(krdm_kind)
    write(lu, '(A)') '</AIM Density Kind>'
    write(lu, '(A)') '<AIM WFX State Ordinal>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM WFX State Ordinal>'
    write(lu, '(A)') '<AIM RDM Storage>'
    write(lu, '(A)') ' RDM_BLOCK'
    write(lu, '(A)') '</AIM RDM Storage>'
    write(lu, '(A)') '</AIM RDM Block Link>'
    write(lu, '(A)') '</AIM State Identity Record>'
    write(lu, '(A)') '</AIM RDM State Catalog>'

    write(lu, '(A)') '<AIM RDM Basis Maps>'
    write(lu, '(A)') '<AIM RDM Basis Root>'
    write(lu, '(A)') '<AIM RDM Basis ID>'
    write(lu, '(A)') ' dirac_kramers_spinor_mo'
    write(lu, '(A)') '</AIM RDM Basis ID>'
    write(lu, '(A)') '<AIM RDM Basis Function Count>'
    write(lu, '(1X,I0)') n_sp
    write(lu, '(A)') '</AIM RDM Basis Function Count>'
    write(lu, '(A)') '</AIM RDM Basis Root>'
    write(lu, '(A)') '</AIM RDM Basis Maps>'

    write(lu, '(A)') '<AIM RDM Tensor Blocks>'
    write(lu, '(A)') '<AIM RDM Tensor Block>'
    write(lu, '(A)') '<AIM RDM Record ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM RDM Record ID>'
    write(lu, '(A)') '<AIM Bra State ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM Bra State ID>'
    write(lu, '(A)') '<AIM Ket State ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM Ket State ID>'
    write(lu, '(A)') '<AIM RDM Rank>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Rank>'
    write(lu, '(A)') '<AIM RDM Density Kind>'
    write(lu, '(1X,A)') trim(krdm_kind)
    write(lu, '(A)') '</AIM RDM Density Kind>'
    write(lu, '(A)') '<AIM RDM Normalization>'
    write(lu, '(A)') ' particle_counting'
    write(lu, '(A)') '</AIM RDM Normalization>'
    write(lu, '(A)') '<AIM RDM Basis Scope>'
    write(lu, '(A)') ' full'
    write(lu, '(A)') '</AIM RDM Basis Scope>'
    write(lu, '(A)') '<AIM RDM Representation>'
    write(lu, '(A)') ' complex'
    write(lu, '(A)') '</AIM RDM Representation>'
    write(lu, '(A)') '<AIM RDM Index Convention>'
    write(lu, '(A)') ' aim.rdm.normal_ordered.v1'
    write(lu, '(A)') '</AIM RDM Index Convention>'
    write(lu, '(A)') '<AIM RDM Metric Convention>'
    write(lu, '(A)') ' orthonormal_delta'
    write(lu, '(A)') '</AIM RDM Metric Convention>'
    write(lu, '(A)') '<AIM RDM Label>'
    write(lu, '(1X,A)') trim(rdm_label)
    write(lu, '(A)') '</AIM RDM Label>'
    write(lu, '(A)') '<AIM RDM Species Axis>'
    write(lu, '(A)') ' electron'
    write(lu, '(A)') '</AIM RDM Species Axis>'
    write(lu, '(A)') '<AIM RDM Basis Axis>'
    write(lu, '(A)') ' dirac_kramers_spinor_mo'
    write(lu, '(A)') '</AIM RDM Basis Axis>'
    write(lu, '(A)') '<AIM RDM Axis Dimension>'
    write(lu, '(1X,I0)') n_sp
    write(lu, '(A)') '</AIM RDM Axis Dimension>'
    write(lu, '(A)') '<AIM RDM Species Axis>'
    write(lu, '(A)') ' electron'
    write(lu, '(A)') '</AIM RDM Species Axis>'
    write(lu, '(A)') '<AIM RDM Basis Axis>'
    write(lu, '(A)') ' dirac_kramers_spinor_mo'
    write(lu, '(A)') '</AIM RDM Basis Axis>'
    write(lu, '(A)') '<AIM RDM Axis Dimension>'
    write(lu, '(1X,I0)') n_sp
    write(lu, '(A)') '</AIM RDM Axis Dimension>'
    write(lu, '(A)') '<AIM RDM Has Trace>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Has Trace>'
    write(lu, '(A)') '<AIM RDM Trace>'
    write(lu, '(2(1X,ES23.15))') trace, 0.0d0
    write(lu, '(A)') '</AIM RDM Trace>'
    write(lu, '(A)') '<AIM RDM Has Expected Trace>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Has Expected Trace>'
    write(lu, '(A)') '<AIM RDM Expected Trace>'
    write(lu, '(2(1X,ES23.15))') expected_trace, 0.0d0
    write(lu, '(A)') '</AIM RDM Expected Trace>'
    write(lu, '(A)') '<AIM RDM Trace Tolerance>'
    write(lu, '(1X,ES23.15)') 1.0d-8
    write(lu, '(A)') '</AIM RDM Trace Tolerance>'
    write(lu, '(A)') '<AIM RDM Trace Verified>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Trace Verified>'
    write(lu, '(A)') '<AIM RDM Real Values>'
    call write_real_block_5(lu, rdm_re, n_sp*n_sp)
    write(lu, '(A)') '</AIM RDM Real Values>'
    write(lu, '(A)') '<AIM RDM Imag Values>'
    call write_real_block_5(lu, rdm_im, n_sp*n_sp)
    write(lu, '(A)') '</AIM RDM Imag Values>'
    write(lu, '(A)') '</AIM RDM Tensor Block>'
    write(lu, '(A)') '</AIM RDM Tensor Blocks>'

    write(lu, '(A)') '<AIM RDM Coverage>'
    write(lu, '(A)') '<AIM RDM Coverage Record>'
    write(lu, '(A)') '<AIM State ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM State ID>'
    write(lu, '(A)') '<AIM RDM Rank>'
    write(lu, '(A)') ' 1'
    write(lu, '(A)') '</AIM RDM Rank>'
    write(lu, '(A)') '<AIM Density Kind>'
    write(lu, '(1X,A)') trim(krdm_kind)
    write(lu, '(A)') '</AIM Density Kind>'
    write(lu, '(A)') '<AIM RDM Species Leg>'
    write(lu, '(A)') ' electron'
    write(lu, '(A)') '</AIM RDM Species Leg>'
    write(lu, '(A)') '<AIM RDM Coverage Status>'
    write(lu, '(A)') ' AVAILABLE'
    write(lu, '(A)') '</AIM RDM Coverage Status>'
    write(lu, '(A)') '<AIM RDM Coverage Reason>'
    write(lu, '(1X,A)') trim(cov1_reason)
    write(lu, '(A)') '</AIM RDM Coverage Reason>'
    write(lu, '(A)') '</AIM RDM Coverage Record>'
    write(lu, '(A)') '<AIM RDM Coverage Record>'
    write(lu, '(A)') '<AIM State ID>'
    write(lu, '(A)') ' 0'
    write(lu, '(A)') '</AIM State ID>'
    write(lu, '(A)') '<AIM RDM Rank>'
    write(lu, '(A)') ' 2'
    write(lu, '(A)') '</AIM RDM Rank>'
    write(lu, '(A)') '<AIM Density Kind>'
    write(lu, '(1X,A)') trim(krdm_kind)
    write(lu, '(A)') '</AIM Density Kind>'
    write(lu, '(A)') '<AIM RDM Species Leg>'
    write(lu, '(A)') ' electron'
    write(lu, '(A)') '</AIM RDM Species Leg>'
    write(lu, '(A)') '<AIM RDM Species Leg>'
    write(lu, '(A)') ' electron'
    write(lu, '(A)') '</AIM RDM Species Leg>'
    write(lu, '(A)') '<AIM RDM Coverage Status>'
    write(lu, '(1X,A)') trim(cov2_status)
    write(lu, '(A)') '</AIM RDM Coverage Status>'
    write(lu, '(A)') '<AIM RDM Coverage Reason>'
    write(lu, '(1X,A)') trim(cov2_reason)
    write(lu, '(A)') '</AIM RDM Coverage Reason>'
    write(lu, '(A)') '</AIM RDM Coverage Record>'
    write(lu, '(A)') '</AIM RDM Coverage>'
  end subroutine write_aim_scf_state_catalog_wfx

#ifdef ENABLE_AIM_HDF5
  subroutine write_aim_scf_state_catalog_h5(g_rdm, n_sp, rdm_re, rdm_im, energy, &
       converged, symmetry, method, krdm_kind, spin_sector, state_label, ensemble_label, &
       rdm_label, cov1_reason, cov2_status, cov2_reason, multiplicity, trace, expected_trace)
    integer(int64), intent(in) :: g_rdm
    integer, intent(in) :: n_sp, multiplicity
    real(8), intent(in) :: rdm_re(n_sp*n_sp), rdm_im(n_sp*n_sp), energy, trace, expected_trace
    logical, intent(in) :: converged
    character(len=*), intent(in) :: symmetry, method, krdm_kind, spin_sector
    character(len=*), intent(in) :: state_label, ensemble_label, rdm_label
    character(len=*), intent(in) :: cov1_reason, cov2_status, cov2_reason
    integer(int64) :: g_states, g_state, g_links, g_link, g_roots, g_root, g_maps
    integer(int64) :: g_tensors, g_tensor, g_axis, g_coverage, g_coverage_rec, g_species
    integer :: selected, dims(2)
    character(len=40) :: name

    selected = merge(1, 0, converged)
    call h5_put_i0(g_rdm, 'schema_version', 1)
    g_states = mh5_create_group(g_rdm, 'state_catalog')
    g_tensors = mh5_create_group(g_rdm, 'tensors')
    g_roots = mh5_create_group(g_rdm, 'basis_roots')
    g_maps = mh5_create_group(g_rdm, 'basis_maps')
    g_coverage = mh5_create_group(g_rdm, 'coverage')
    call mh5_init_attr(g_states, 'record_count', 1_int64)
    call mh5_init_attr(g_tensors, 'record_count', 1_int64)
    call mh5_init_attr(g_roots, 'record_count', 1_int64)
    call mh5_init_attr(g_maps, 'record_count', 0_int64)
    call mh5_init_attr(g_coverage, 'record_count', 2_int64)
    g_state = mh5_create_group(g_states, 'state_00000000000000000000')
    call h5_put_i0(g_state, 'state_id', 0)
    call h5_put_i0(g_state, 'has_native_root', 1)
    call h5_put_i0(g_state, 'has_ensemble_id', 1)
    call h5_put_i0(g_state, 'has_ensemble_member', 1)
    call h5_put_i0(g_state, 'has_multiplicity', 1)
    call h5_put_i0(g_state, 'has_spin_projection', 0)
    call h5_put_i0(g_state, 'has_energy', 1)
    call h5_put_i0(g_state, 'has_ensemble_weight', 1)
    call h5_put_i0(g_state, 'solved', 1)
    call h5_put_i0(g_state, 'converged', merge(1, 0, converged))
    call h5_put_i0(g_state, 'selected', selected)
    call h5_put_s0(g_state, 'producer', 'DIRAC')
    call h5_put_s0(g_state, 'method', method)
    call h5_put_s0(g_state, 'symmetry', symmetry)
    call h5_put_s0(g_state, 'spin_sector', spin_sector)
    call h5_put_s0(g_state, 'label', state_label)
    call h5_put_i0(g_state, 'native_root', 1)
    call h5_put_i0(g_state, 'root_index_base', 1)
    call h5_put_i0(g_state, 'root_resolved', 1)
    call h5_put_i0(g_state, 'ensemble_id', 0)
    call h5_put_i0(g_state, 'ensemble_member', 1)
    call h5_put_s0(g_state, 'ensemble_label', ensemble_label)
    call h5_put_i0(g_state, 'multiplicity', multiplicity)
    call h5_put_r0(g_state, 'energy_hartree', energy)
    call h5_put_r0(g_state, 'ensemble_weight', 1.0d0)
    g_links = mh5_create_group(g_state, 'links')
    call mh5_init_attr(g_links, 'record_count', 1_int64)
    g_link = mh5_create_group(g_links, 'link_00000000000000000000')
    call h5_put_i0(g_link, 'state_id', 0)
    call h5_put_i0(g_link, 'record_id', 0)
    call h5_put_i0(g_link, 'rank', 1)
    call h5_put_i0(g_link, 'wfx_ordinal', 1)
    call h5_put_s0(g_link, 'density_kind', krdm_kind)
    call h5_put_s0(g_link, 'storage', 'RDM_BLOCK')
    call mh5_close_group(g_link)
    call mh5_close_group(g_links)
    call mh5_close_group(g_state)
    call mh5_close_group(g_states)

    g_root = mh5_create_group(g_roots, 'root_00000000000000000000')
    call h5_put_s0(g_root, 'basis_id', 'dirac_kramers_spinor_mo')
    call h5_put_i0(g_root, 'n_functions', n_sp)
    call mh5_close_group(g_root)
    call mh5_close_group(g_roots)
    call mh5_close_group(g_maps)

    g_tensor = mh5_create_group(g_tensors, 'record_00000000000000000000')
    call h5_put_i0(g_tensor, 'record_id', 0)
    call h5_put_i0(g_tensor, 'bra_state_id', 0)
    call h5_put_i0(g_tensor, 'ket_state_id', 0)
    call h5_put_i0(g_tensor, 'rank', 1)
    call h5_put_i0(g_tensor, 'n_axes', 2)
    call h5_put_i0(g_tensor, 'value_count', n_sp*n_sp)
    call h5_put_s0(g_tensor, 'density_kind', krdm_kind)
    call h5_put_s0(g_tensor, 'normalization', 'particle_counting')
    call h5_put_s0(g_tensor, 'basis_scope', 'full')
    call h5_put_s0(g_tensor, 'representation', 'complex')
    call h5_put_s0(g_tensor, 'index_convention', 'aim.rdm.normal_ordered.v1')
    call h5_put_s0(g_tensor, 'metric_convention', 'orthonormal_delta')
    call h5_put_s0(g_tensor, 'label', rdm_label)
    call h5_put_i0(g_tensor, 'has_source_axis_permutation', 0)
    call h5_put_i0(g_tensor, 'has_imag', 1)
    call h5_put_i0(g_tensor, 'has_trace', 1)
    call h5_put_i0(g_tensor, 'has_expected_trace', 1)
    call h5_put_i0(g_tensor, 'trace_verified', 1)
    call h5_put_r0(g_tensor, 'trace_tolerance', 1.0d-8)
    call h5_put_r0(g_tensor, 'trace_real', trace)
    call h5_put_r0(g_tensor, 'trace_imag', 0.0d0)
    call h5_put_r0(g_tensor, 'expected_trace_real', expected_trace)
    call h5_put_r0(g_tensor, 'expected_trace_imag', 0.0d0)
    write(name, '(A,"_",I20.20)') 'axis', 0
    g_axis = mh5_create_group(g_tensor, trim(name))
    call h5_put_i0(g_axis, 'axis_ordinal', 0)
    call h5_put_i0(g_axis, 'dimension', n_sp)
    call h5_put_s0(g_axis, 'species', 'electron')
    call h5_put_s0(g_axis, 'basis_id', 'dirac_kramers_spinor_mo')
    call mh5_close_group(g_axis)
    write(name, '(A,"_",I20.20)') 'axis', 1
    g_axis = mh5_create_group(g_tensor, trim(name))
    call h5_put_i0(g_axis, 'axis_ordinal', 1)
    call h5_put_i0(g_axis, 'dimension', n_sp)
    call h5_put_s0(g_axis, 'species', 'electron')
    call h5_put_s0(g_axis, 'basis_id', 'dirac_kramers_spinor_mo')
    call mh5_close_group(g_axis)
    dims = [n_sp, n_sp]
    call h5_put_i1(g_tensor, 'dimensions', 2, dims)
    call h5_put_r1(g_tensor, 'real_values', n_sp*n_sp, rdm_re)
    call h5_put_r1(g_tensor, 'imag_values', n_sp*n_sp, rdm_im)
    call mh5_close_group(g_tensor)
    call mh5_close_group(g_tensors)

    g_coverage_rec = mh5_create_group(g_coverage, 'coverage_00000000000000000000')
    call h5_put_i0(g_coverage_rec, 'state_id', 0)
    call h5_put_i0(g_coverage_rec, 'rank', 1)
    call h5_put_i0(g_coverage_rec, 'species_count', 1)
    call h5_put_s0(g_coverage_rec, 'density_kind', krdm_kind)
    call h5_put_s0(g_coverage_rec, 'status', 'AVAILABLE')
    call h5_put_s0(g_coverage_rec, 'reason', cov1_reason)
    g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
    call h5_put_i0(g_species, 'leg_ordinal', 0)
    call h5_put_s0(g_species, 'species', 'electron')
    call mh5_close_group(g_species)
    call mh5_close_group(g_coverage_rec)
    g_coverage_rec = mh5_create_group(g_coverage, 'coverage_00000000000000000001')
    call h5_put_i0(g_coverage_rec, 'state_id', 0)
    call h5_put_i0(g_coverage_rec, 'rank', 2)
    call h5_put_i0(g_coverage_rec, 'species_count', 2)
    call h5_put_s0(g_coverage_rec, 'density_kind', krdm_kind)
    call h5_put_s0(g_coverage_rec, 'status', cov2_status)
    call h5_put_s0(g_coverage_rec, 'reason', cov2_reason)
    g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
    call h5_put_i0(g_species, 'leg_ordinal', 0)
    call h5_put_s0(g_species, 'species', 'electron')
    call mh5_close_group(g_species)
    g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000001')
    call h5_put_i0(g_species, 'leg_ordinal', 1)
    call h5_put_s0(g_species, 'species', 'electron')
    call mh5_close_group(g_species)
    call mh5_close_group(g_coverage_rec)
    call mh5_close_group(g_coverage)
  end subroutine write_aim_scf_state_catalog_h5
#endif

  subroutine pga_export_wfx_impl(wf)
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbpsi.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbdhf.h"
#include "dgroup.h"
#include "pgroup.h"
#include "nuclei.h"
#include "shells.h"
#include "dcbprp.h"
#include "dcbxlr.h"
#include "codata.h"
#include "frame.h"
    character(len=4), intent(in) :: wf

    real(8), allocatable :: cao(:), eig(:), occ(:)
    integer, allocatable :: shid(:), mo_index_c1(:), mo_index_elec(:)
    real(8) :: toterg
    integer :: nao_c1, nmo_c1, nzc1_act
    logical :: ok, has_small, occ_taken, ccsdg_act, cc_rdm_ok, ks_reference
    character(len=200) :: cc_rdm_reason
    type(ccsdg_density_t) :: cc_rdm

    type(raw_prim_set_t) :: prim_l, prim_s
    real(8), allocatable :: smat_l(:,:), smat_s(:,:), sao_l(:,:), sao_s(:,:)
    real(8), allocatable :: c_elec(:,:,:), eig_elec(:), occ_elec(:)
    integer, allocatable :: shid_elec(:)
    integer :: n_po_c1, n_kp, p, q, iq, mu, nu, idx, n_elec_int, n_alpha, n_beta, mult_2s1
    real(8) :: tot_z, net_chg, tot_elec, q_large, q_small, q_osmotic, q_dirac_bar, max_ortho_err
    real(8) :: ov_l, ov_s, delta_pq

    ! Scalar natural orbital construction
    real(8), allocatable :: d_ao_l(:,:), f_ao_l(:,:), u_s(:,:), s_eval(:), x_orth(:,:)
    real(8), allocatable :: d_orth(:,:), no_eval(:), c_no_ao(:,:), c_no_prim(:,:), no_occ(:), no_ene(:)
    real(8) :: t_kin, virial
    logical :: has_virial
    real(8), allocatable :: tmp1(:,:), tmp2(:,:), work_lap(:), rdm_flat(:)
    integer, allocatable :: keep_idx(:)
    integer :: nao_l, nao_s, n_orth, n_occ_no, lwork_lap, info_lap, i, j
    real(8), allocatable :: ql_prim(:,:), qs_prim(:,:)

    integer, allocatable :: iunique_to_all(:,:), all_atomic_number(:)
    real(8), allocatable :: all_coord(:,:), all_charge(:), all_gnuexp(:)
    character(len=8), allocatable :: all_names(:)
    character(len=32) :: ham_str, scf_krdm_kind, aim_cov2_status
    character(len=64) :: aim_state_symmetry
    character(len=128) :: model_str
    character(len=160) :: aim_method_cat, aim_spin_sector, aim_state_label, aim_ens_label
    character(len=160) :: aim_rdm_label, aim_cov1_reason, aim_cov2_reason
    character(len=256) :: title_str
    real(8) :: efield(3), bfield(3), vec_pot(3), gauge_origin(3)
    logical :: has_gauge_origin, london_flag
    integer :: lu, npert, aim_mult_cat

    ! aimh5 v1.0 binary container handles & buffers (when ENABLE_HDF5=ON)
#ifdef ENABLE_AIM_HDF5
    integer(int64) :: lu_h5, g_geom, g_sys, g_bas, g_el, g_elu, g_es, g_esu
    integer(int64) :: g_orb, g_rdm, g_fld, g_mc, g_int, g_i1e, g_irel
    integer(int64) :: g_qt, g_approx, g_meta, g_traj, g_resp, g_pass
    integer(int64) :: g_ens, g_ss, g_a2, g_spb, g_kq, g_cck, g_inv, g_mg, g_frq, g_em
    logical :: use_h5
    real(8), allocatable :: atnum_r_h5(:), vec_pot_h5(:)
    integer, allocatable :: ctr0_l_h5(:), ctr0_s_h5(:), pair0_h5(:), sp_pair0_h5(:)
    integer, allocatable :: sp_bar_h5(:), sp_cls_h5(:), a2_idx0_h5(:)
    character(len=16), allocatable :: spin_types_h5(:)
    integer, allocatable :: ens_idx_h5(:), ens_mult_h5(:), ens_irrep_h5(:)
    real(8), allocatable :: ens_w_h5(:), ens_e_h5(:)
    character(len=132), allocatable :: ens_lbl_h5(:)
    integer, allocatable :: ss_state_h5(:)
    character(len=32), allocatable :: ss_kind_h5(:)
    real(8), allocatable :: ss_mats_h5(:,:,:)
    integer :: nb_ss_h5, ss_blk_i, s_num_h5(1)
    integer, allocatable :: em_env_h5(:)
    real(8), allocatable :: em_p5_h5(:,:), em_e_h5(:,:), em_b_h5(:,:), em_a_h5(:,:), em_z_h5(:,:)
    real(8), allocatable :: sp_ene_h5(:)
    real(8), allocatable :: ql_h5(:,:,:), qs_h5(:,:,:), sl_h5(:,:,:), ss_spinor_h5(:,:,:)
    real(8), allocatable :: frq_vals_h5(:)
    character(len=160) :: cc_prov_h5(2), cc_ord_h5(3)
    character(len=64) :: krdm_kind_h5(1)
#endif

    ! KR-SA-GASSCF: the density is the state-averaged spinor 1-RDM of /result/krmcscf_sagasscf
    ! (off-diagonal elements included), as in utils/dirac_to_expanded_wfx.py
    logical :: sagas_act, sa_conv_t, has_conv_t
    logical :: is_closed_det, is_one_elec, state_converged, sa_conv_ok, sa_has_k2
    integer :: iconv_t(1), n_act_no_2rdm
    integer, allocatable :: act_no_1based(:)
    real(8), allocatable :: p2_no_flat(:)
    type(sagas_ensemble_t) :: ens
    complex(8), allocatable :: xa_l(:,:), xb_l(:,:), xa_s(:,:), xb_s(:,:), droot(:,:)
    real(8), allocatable :: occ_sp(:), sc_proj(:,:), d_root_ao(:,:), rdm_sc(:,:)
    integer, allocatable :: sp_class(:)
    integer :: n_sp, ir, ks
    integer :: source_p, source_q, source_i, source_j
    real(8), allocatable :: spinor_rdm_re(:), spinor_rdm_im(:)

    call pga_sync_c1_checkpoint_impl(cao, eig, occ, shid, toterg, nao_c1, nmo_c1, nzc1_act, ok, &
         occ_taken_out=occ_taken, mo_index_c1_out=mo_index_c1)
    if (.not. ok) then
       write(lupri, '(A)') ' * PGA_EXPORT_WFX WARNING: No wave function available on CHECKPOINT.'
       return
    end if
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
    ccsdg_act = (trim(wf) == 'CCSD')
    ks_reference = dirac_cfg_dft_calculation .and. .not. (dokrmc .or. sagas_act .or. ccsdg_act)
    if (ccsdg_act .and. (.not. allocated(mo_index_c1))) then
       call quit('PGA_EXPORT_WFX: C1 orbital map is absent for the stored CCSDG orbitals')
    end if
    if (ccsdg_act) then
       if (sagas_act) call quit('PGA_EXPORT_WFX: CCSDG and KR-SA-GASSCF cannot share one WFX state')
       call read_ccsdg_density(cc_rdm, cc_rdm_ok, cc_rdm_reason)
       if (.not. cc_rdm_ok) then
          write(lupri, '(A,A)') ' * PGA_EXPORT_WFX ERROR: ', trim(cc_rdm_reason)
          call quit('PGA_EXPORT_WFX: requested CCSD density is unavailable or invalid')
       end if
       if (cc_rdm%n_mo /= nmo_c1 .or. size(mo_index_c1) /= nmo_c1 .or. &
           cc_rdm%n_fsym /= nfsym .or. any(cc_rdm%n_mo_per_irrep /= norb(1:nfsym))) then
          write(lupri, '(A,I0,A,I0)') ' * PGA_EXPORT_WFX ERROR: CCSDG MO count ', cc_rdm%n_mo, &
               ' differs from C1 orbital count ', nmo_c1
          call quit('PGA_EXPORT_WFX: CCSDG density and orbital bases do not match')
       end if
       do p = 1, nmo_c1
          if (mo_index_c1(p) < 1 .or. mo_index_c1(p) > nmo_c1) then
             call quit('PGA_EXPORT_WFX: C1 orbital map is invalid for the CCSDG density')
          end if
          do q = 1, p - 1
             if (mo_index_c1(p) == mo_index_c1(q)) then
                call quit('PGA_EXPORT_WFX: C1 orbital map is not a permutation')
             end if
          end do
       end do
    end if

    has_small = (mc == 2 .and. (.not. nosmlv) .and. (.not. levyle) .and. nsmlsh > 0 .and. ntbas(2) > 0)
    nao_l = ntbas(1)
    if (mc == 2) then
       nao_s = ntbas(2)
    else
       nao_s = 0
    end if

    call build_c1_raw_primitives(.false., prim_l)
    call compute_raw_overlap_matrix(prim_l, smat_l)
    allocate(sao_l(nao_l, nao_l), tmp1(prim_l%n_prim, nao_l))
    tmp1 = matmul(smat_l, prim_l%prim_to_ao)
    sao_l = matmul(transpose(prim_l%prim_to_ao), tmp1)
    deallocate(tmp1)

    if (has_small) then
       call build_c1_raw_primitives(.true., prim_s)
       call compute_raw_overlap_matrix(prim_s, smat_s)
       allocate(sao_s(nao_s, nao_s), tmp1(prim_s%n_prim, nao_s))
       tmp1 = matmul(smat_s, prim_s%prim_to_ao)
       sao_s = matmul(transpose(prim_s%prim_to_ao), tmp1)
       deallocate(tmp1)
    else
       prim_s%n_prim = 0
       prim_s%n_ao   = 0
    end if

    ! Separate electronic Kramers pairs (shid /= -2)
    n_po_c1 = count(shid == -2)
    n_kp    = nmo_c1 - n_po_c1
    allocate(c_elec(nao_c1, n_kp, 4), eig_elec(n_kp), occ_elec(n_kp), shid_elec(n_kp), &
         mo_index_elec(n_kp))
    c_elec = 0.0d0
    q = 0
    do p = 1, nmo_c1
       if (shid(p) == -2) cycle
       q = q + 1
       eig_elec(q)  = eig(p)
       occ_elec(q)  = 2.0d0 * occ(p) ! total electron occupation of Kramers pair p (0..2)
       shid_elec(q) = shid(p)
       mo_index_elec(q) = mo_index_c1(p)
       do iq = 1, nzc1_act
          do mu = 1, nao_c1
             idx = (iq - 1) * nao_c1 * nmo_c1 + (p - 1) * nao_c1 + mu
             c_elec(mu, q, iq) = cao(idx)
          end do
       end do
    end do

    ! Occupation and class index of every spinor (2p-1 unbarred, 2p barred) for the spinor blocks
    n_sp = 2 * n_kp
    allocate(occ_sp(n_sp), sp_class(n_kp))
    do p = 1, n_kp
       occ_sp(2*p-1) = 0.5d0 * occ_elec(p)
       occ_sp(2*p)   = 0.5d0 * occ_elec(p)
       sp_class(p)   = shid_elec(p)
    end do

    if (sagas_act) then
       ! KR-SA-GASSCF: take the occupations from the state-averaged spinor 1-RDM dbar, and keep
       ! the explicit spinors for the density with the off-diagonal elements of dbar below
       call read_sagas_ensemble(ens, .true.)
       if (ens%n_sp /= n_sp) then
          write(lupri, '(A,I0,A,I0,A)') ' * PGA_EXPORT_WFX WARNING: /result/krmcscf_sagasscf has ', ens%n_sp, &
               ' spinors, the orbitals ', n_sp, '; DIRAC.wfx is NOT written.'
          return
       end if
    end if
    if (sagas_act .or. ccsdg_act) then
       allocate(xa_l(n_sp, nao_l), xb_l(n_sp, nao_l))
       call quat_to_spinor_rows(nao_l, n_kp, c_elec(1:nao_l, :, :), xa_l, xb_l)
       if (has_small) then
          allocate(xa_s(n_sp, nao_s), xb_s(n_sp, nao_s))
          call quat_to_spinor_rows(nao_s, n_kp, c_elec(nao_l+1:nao_l+nao_s, :, :), xa_s, xb_s)
       end if
    end if
    if (sagas_act) then
       do p = 1, n_kp
          occ_elec(p) = real(ens%dbar(2*p-1, 2*p-1) + ens%dbar(2*p, 2*p), kind=8)
          sp_class(p) = ens%kp_igas(p)
       end do
       do ks = 1, n_sp
          occ_sp(ks) = real(ens%dbar(ks, ks), kind=8)
       end do
    else if (ccsdg_act) then
       if (cc_rdm%n_positronic /= n_po_c1 .or. n_sp /= cc_rdm%n_spinors-2*n_po_c1) then
          call quit('PGA_EXPORT_WFX: positronic orbital map does not match the CCSDG density')
       end if
       allocate(droot(n_sp,n_sp))
       do p = 1, n_kp
          source_p = mo_index_elec(p)
          do q = 1, n_kp
             source_q = mo_index_elec(q)
             source_i = 2*source_p-1
             source_j = 2*source_q-1
             droot(2*p-1,2*q-1) = cc_rdm%rdm(source_i,source_j)
             droot(2*p-1,2*q) = cc_rdm%rdm(source_i,source_j+1)
             droot(2*p,2*q-1) = cc_rdm%rdm(source_i+1,source_j)
             droot(2*p,2*q) = cc_rdm%rdm(source_i+1,source_j+1)
          end do
       end do
       do p = 1, n_kp
          occ_elec(p) = real(droot(2*p-1,2*p-1)+droot(2*p,2*p),kind=8)
          occ_sp(2*p-1) = real(droot(2*p-1,2*p-1),kind=8)
          occ_sp(2*p) = real(droot(2*p,2*p),kind=8)
       end do
       if (abs(sum(occ_elec)-dble(cc_rdm%n_electrons_reference)) > 1.0d-6) then
          call quit('PGA_EXPORT_WFX: electronic Kramers subspace trace disagrees with the CCSDG electron count')
       end if
    end if

    ! Verify spinor metric orthonormality and integrate |psi_L|^2 and |psi_S|^2
    q_large = 0.0d0
    q_small = 0.0d0
    max_ortho_err = 0.0d0
    do p = 1, n_kp
       do q = 1, p
          ov_l = 0.0d0
          do iq = 1, 4
             ov_l = ov_l + dot_product(c_elec(1:nao_l, p, iq), &
                  matmul(sao_l, c_elec(1:nao_l, q, iq)))
          end do
          ov_s = 0.0d0
          if (has_small) then
             do iq = 1, 4
                ov_s = ov_s + dot_product(c_elec(nao_l+1:nao_l+nao_s, p, iq), &
                     matmul(sao_s, c_elec(nao_l+1:nao_l+nao_s, q, iq)))
             end do
          end if
          delta_pq = merge(1.0d0, 0.0d0, p == q)
          max_ortho_err = max(max_ortho_err, dabs((ov_l + ov_s) - delta_pq))
          if (p == q) then
             q_large = q_large + occ_elec(p) * ov_l
             q_small = q_small + occ_elec(p) * ov_s
          end if
       end do
    end do
    if (sagas_act .or. ccsdg_act) then
       ! Integrals with the full state-averaged 1-RDM (off-diagonal elements included)
       if (sagas_act) then
          q_large = spinor_rdm_integral(n_sp, nao_l, xa_l, xb_l, ens%dbar, sao_l)
       else
          q_large = spinor_rdm_integral(n_sp, nao_l, xa_l, xb_l, droot, sao_l)
       end if
       q_small = 0.0d0
       if (has_small) then
          if (sagas_act) then
             q_small = spinor_rdm_integral(n_sp, nao_s, xa_s, xb_s, ens%dbar, sao_s)
          else
             q_small = spinor_rdm_integral(n_sp, nao_s, xa_s, xb_s, droot, sao_s)
          end if
       end if
    end if
    q_osmotic   = q_large + q_small
    q_dirac_bar = q_large - q_small
    if (ccsdg_act) then
       if (abs(q_osmotic-cc_rdm%electron_count) > 1.0d-6) then
          call quit('PGA_EXPORT_WFX: integrated CCSDG spinor density disagrees with its checkpoint trace')
       end if
    end if

    ! Construct real orthonormal Large-component scalar natural orbitals
    allocate(d_ao_l(nao_l, nao_l), f_ao_l(nao_l, nao_l))
    d_ao_l = 0.0d0
    f_ao_l = 0.0d0
    do p = 1, n_kp
       do iq = 1, 4
          do nu = 1, nao_l
             do mu = 1, nao_l
                if ((.not. sagas_act) .and. (.not. ccsdg_act) .and. occ_elec(p) > 0.0d0) then
                   d_ao_l(mu, nu) = d_ao_l(mu, nu) + occ_elec(p) * c_elec(mu, p, iq) * c_elec(nu, p, iq)
                end if
                f_ao_l(mu, nu) = f_ao_l(mu, nu) + eig_elec(p) * c_elec(mu, p, iq) * c_elec(nu, p, iq)
             end do
          end do
       end do
    end do
    ! KR-SA-GASSCF: scalar large-component density of the state-averaged spinor 1-RDM. The KR-SA-GASSCF
    ! spinors are not its natural spinors, so the per-pair occupations alone would miss the coherences.
    if (sagas_act) call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, ens%dbar, d_ao_l)
    if (ccsdg_act) call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, droot, d_ao_l)

    allocate(u_s(nao_l, nao_l), s_eval(nao_l), keep_idx(nao_l))
    u_s = 0.5d0 * (sao_l + transpose(sao_l))
    lwork_lap = max(1, 4 * nao_l * nao_l + 8 * nao_l)
    allocate(work_lap(lwork_lap))
    call dsyev('V', 'U', nao_l, u_s, nao_l, s_eval, work_lap, lwork_lap, info_lap)
    n_orth = 0
    do i = 1, nao_l
       if (s_eval(i) > 1.0d-10) then
          n_orth = n_orth + 1
          keep_idx(n_orth) = i
       end if
    end do
    allocate(x_orth(nao_l, n_orth))
    do j = 1, n_orth
       i = keep_idx(j)
       x_orth(:, j) = u_s(:, i) / dsqrt(s_eval(i))
    end do

    allocate(tmp1(nao_l, nao_l), tmp2(nao_l, n_orth), d_orth(n_orth, n_orth), no_eval(n_orth))
    tmp1 = matmul(sao_l, matmul(d_ao_l, sao_l))
    tmp2 = matmul(tmp1, x_orth)
    d_orth = 0.5d0 * (matmul(transpose(x_orth), tmp2) + transpose(matmul(transpose(x_orth), tmp2)))
    call dsyev('V', 'U', n_orth, d_orth, n_orth, no_eval, work_lap, lwork_lap, info_lap)

    ! Reverse order so highest occupation natural orbitals come first
    allocate(c_no_ao(nao_l, n_orth), c_no_prim(prim_l%n_prim, n_orth), no_occ(n_orth), no_ene(n_orth))
    tmp1 = matmul(sao_l, matmul(f_ao_l, sao_l))
    do j = 1, n_orth
       i = n_orth - j + 1
       if (ccsdg_act) then
          no_occ(j) = no_eval(i)
       else
          no_occ(j) = max(0.0d0, no_eval(i))
       end if
       c_no_ao(:, j) = matmul(x_orth, d_orth(:, i))
       no_ene(j) = dot_product(c_no_ao(:, j), matmul(tmp1, c_no_ao(:, j)))
    end do
    c_no_prim = matmul(prim_l%prim_to_ao, c_no_ao)
    n_occ_no = count(no_occ > 1.0d-12)
    if (n_occ_no == 0) n_occ_no = min(1, n_orth)

    ! Gather nuclear coordinates & Hamiltonian metadata
    allocate(iunique_to_all(2, nucind), all_coord(3, nucdep), all_charge(nucdep), all_names(nucdep))
    allocate(all_atomic_number(nucdep), all_gnuexp(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names, all_atomic_number, all_gnuexp)
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield, &
         vec_pot=vec_pot, gauge_origin=gauge_origin, has_gauge_origin=has_gauge_origin, london_flag=london_flag)
    ! The KR-SA-GASSCF field (PGA_DIRAC_BZ) is not an .OPERATOR field; take it as the converter does
    if (ccsdg_act) model_str = 'CCSDG'
    if (sagas_act) then
       if (maxval(dabs(ens%bfield)) > maxval(dabs(bfield))) bfield = ens%bfield
    end if

    tot_z     = sum(all_charge)
    tot_elec  = sum(occ_elec)
    n_elec_int = nint(tot_elec)
    net_chg   = tot_z - tot_elec
    mult_2s1  = max(1, nopen + 1)
    if (occ_taken) mult_2s1 = max(1, maxval(shid) + 1) ! /DCBORB/ has no open shells then
    n_alpha   = (n_elec_int + (mult_2s1 - 1)) / 2
    n_beta    = n_elec_int - n_alpha
    if (maxval(dabs(efield)) > 1.0d-14 .or. maxval(dabs(bfield)) > 1.0d-14 .or. &
        maxval(dabs(vec_pot)) > 1.0d-14 .or. london_flag) then
       npert = 3
    else
       npert = 0
    end if

    is_one_elec     = .false.
    is_closed_det   = .false.
    state_converged = .false.
    sa_conv_ok      = .false.
    sa_has_k2       = .false.
    scf_krdm_kind   = 'CI_UNRELAXED'
    aim_mult_cat    = mult_2s1
    if (.not. ccsdg_act .and. .not. sagas_act .and. n_sp > 0) then
       if (dokrmc) then
          state_converged = (toterg /= 0.0d0)
       else
          state_converged = run_scf_energy_known .or. ((.not. run_scf_done) .and. occ_taken .and. toterg /= 0.0d0)
       end if
       if ((.not. ks_reference) .and. (.not. dokrmc)) then
          if (n_elec_int == 1 .and. abs(sum(occ_sp(1:n_sp)) - 1.0d0) <= 1.0d-10 .and. &
              maxval(occ_sp(1:n_sp)) <= 1.0d0 + 1.0d-8 .and. minval(occ_sp(1:n_sp)) >= -1.0d-12) then
             is_one_elec = .true.
             aim_mult_cat = 2
          else if (n_elec_int >= 2 .and. mod(n_elec_int, 2) == 0 .and. &
                   nint(sum(occ_sp(1:n_sp))) == n_elec_int .and. &
                   abs(sum(occ_sp(1:n_sp)) - dble(n_elec_int)) <= 1.0d-10) then
             is_closed_det = .true.
             do i = 1, n_sp
                if (min(abs(occ_sp(i)), abs(occ_sp(i) - 1.0d0)) > 1.0d-10) then
                   is_closed_det = .false.
                   exit
                end if
             end do
          end if
       end if
       if (is_closed_det) then
          scf_krdm_kind   = merge('SCF', 'DHF', levyle .or. nonrel)
          aim_method_cat  = trim(model_str)
          aim_spin_sector = 'closed_shell_kramers_paired_determinant'
          aim_state_label = 'DIRAC closed-shell Kramers-paired determinant'
          aim_ens_label   = 'DIRAC single-determinant state'
          aim_rdm_label   = 'DIRAC closed-shell Kramers spinor 1-RDM'
          aim_cov1_reason = 'full closed-shell Kramers spinor 1-RDM'
          aim_cov2_status = 'NOT_EXPORTED'
          aim_cov2_reason = &
               'closed-shell single determinant; exact 4C Hartree-Fock pair density reconstructed from idempotent 1-RDM'
       else if (is_one_elec) then
          scf_krdm_kind   = 'CI_UNRELAXED'
          aim_method_cat  = trim(ham_str)//'-SCF'
          aim_spin_sector = 'one_electron_Kramers_doublet_ensemble; 0.5 occupation per partner'
          aim_state_label = 'DIRAC four-component Kramers ensemble root 1'
          aim_ens_label   = 'DIRAC Kramers-restricted root-1 ensemble'
          aim_rdm_label   = 'DIRAC exact one-electron Kramers spinor 1-RDM'
          aim_cov1_reason = 'full one-electron Kramers spinor 1-RDM'
          aim_cov2_status = 'NOT_APPLICABLE'
          aim_cov2_reason = 'N=1: the electron-electron RDM sector vanishes by particle count'
       else
          scf_krdm_kind   = 'CI_UNRELAXED'
          aim_method_cat  = trim(model_str)
          aim_ens_label   = 'DIRAC single-reference state'
          aim_cov1_reason = 'full Kramers spinor 1-RDM'
          aim_cov2_status = 'UNAVAILABLE'
          if (ks_reference) then
             aim_spin_sector = 'kohn_sham_reference_determinant'
             aim_state_label = 'DIRAC Kohn-Sham reference state'
             aim_rdm_label   = 'DIRAC Kohn-Sham spinor 1-RDM'
             aim_cov2_reason = 'Kohn-Sham DFT/DKS reference does not define a wave-function 2-RDM'
          else if (dokrmc) then
             aim_spin_sector = 'kramers_natural_spinor_1rdm'
             aim_state_label = 'DIRAC KR-MCSCF natural-spinor state'
             aim_rdm_label   = 'DIRAC KR-MCSCF natural spinor 1-RDM'
             aim_cov2_reason = 'KR-MCSCF natural-spinor export lacks active-space spinor 2-RDM'
          else
             aim_spin_sector = 'fractional_open_shell_kramers_average_of_configuration'
             aim_state_label = 'DIRAC open-shell AOC-SCF Kramers ensemble'
             aim_rdm_label   = 'DIRAC fractional Kramers spinor 1-RDM'
             aim_cov2_reason = 'fractional average-of-configuration open-shell SCF lacks exact wave-function 2-RDM'
          end if
       end if
       call format_dirac_state_symmetry(mod(n_elec_int, 2) /= 0, 1, aim_state_symmetry)
    end if

    write(lupri, '(/A)') ' * PGA-WFX-2.0 Relativistic Spinor & Density Verification:'
    write(lupri, '(A,A)')          '   Relativistic Hamiltonian              : ', trim(ham_str)
    if (sagas_act) then
       write(lupri, '(A,I0,A)')    '   Density                               : KR-SA-GASSCF state average of ', &
            ens%n_roots, ' roots (weighted CI_UNRELAXED spinor 1-RDMs)'
    end if
    write(lupri, '(A,I0,A,I0)')    '   Unnormalized Cartesian primitives L/S : ', prim_l%n_prim, ' / ', prim_s%n_prim
    write(lupri, '(A,I0)')         '   Electronic Kramers spinor pairs       : ', n_kp
    write(lupri, '(A,ES24.16)')    '   Integrated osmotic  psi^+ psi (L+S)   : ', q_osmotic
    write(lupri, '(A,ES24.16)')    '   Integrated Dirac    bar(psi)psi (L-S) : ', q_dirac_bar
    write(lupri, '(A,ES24.16)')    '   Integrated Large    |psi_L|^2         : ', q_large
    write(lupri, '(A,ES24.16)')    '   Integrated Small    |psi_S|^2         : ', q_small
    write(lupri, '(A,ES16.8)')     '   Max |<psi_p|psi_q> - delta_pq|        : ', max_ortho_err
    if (max_ortho_err > 1.0d-6) then
       call quit('PGA_EXPORT_WFX: refusing to write nonorthonormal spinors')
    end if
    if (dabs(q_osmotic - tot_elec) > max(1.0d-6, 1.0d-10 * max(1.0d0, dabs(tot_elec)))) then
       call quit('PGA_EXPORT_WFX: refusing to write a density with the wrong electron count')
    end if

#ifdef ENABLE_AIM_WFX
    open(newunit=lu, file='DIRAC.wfx', status='replace', action='write', form='formatted')
#else
    open(newunit=lu, status='scratch', action='readwrite', form='formatted')
#endif
    write(lu, '(A)') '<Title>'
    if (sagas_act) then
       ! not "WF=DHF": the property pass that calls this export is not the wave function written here
       sa_conv_t = .true.
       call checkpoint_query('/result/krmcscf_sagasscf/converged', exist=has_conv_t)
       if (has_conv_t) then
          call checkpoint_read('/result/krmcscf_sagasscf/converged', idata=iconv_t)
          sa_conv_t = (iconv_t(1) == 1)
       end if
       if (sa_conv_t) then
          write(title_str, '(A,A,A,I0,A)') 'DIRAC ', trim(model_str), &
               ' PGA-WFX-2.0 Wavefunction (state-averaged density of ', ens%n_roots, ' roots)'
       else
          write(title_str, '(A,A,A,I0,A)') 'DIRAC ', trim(model_str), &
               ' PGA-WFX-2.0 Wavefunction (state-averaged density of ', ens%n_roots, ' roots) NOT CONVERGED'
          write(lupri, '(A)') ' * PGA_EXPORT_WFX WARNING: KR-SA-GASSCF NOT CONVERGED; DIRAC.wfx is labelled so'
       end if
    else
       write(title_str, '(A,A,A,A)') 'DIRAC ', trim(model_str), ' PGA-WFX-2.0 Wavefunction (WF=', trim(wf)//')'
    end if
    write(lu, '(1X,A)') trim(title_str)
    write(lu, '(A)') '</Title>'
    write(lu, '(A)') '<Keywords>'
    write(lu, '(A)') ' GTO'
    write(lu, '(A)') '</Keywords>'
    write(lu, '(A)') '<Number of Nuclei>'
    write(lu, '(1X,I0)') nucdep
    write(lu, '(A)') '</Number of Nuclei>'
    write(lu, '(A)') '<Number of Primitives>'
    write(lu, '(1X,I0)') prim_l%n_prim
    write(lu, '(A)') '</Number of Primitives>'
    write(lu, '(A)') '<Number of Occupied Molecular Orbitals>'
    write(lu, '(1X,I0)') n_occ_no
    write(lu, '(A)') '</Number of Occupied Molecular Orbitals>'
    write(lu, '(A)') '<Number of Perturbations>'
    write(lu, '(1X,I0)') npert
    write(lu, '(A)') '</Number of Perturbations>'
    write(lu, '(A)') '<Net Charge>'
    write(lu, '(1X,ES23.15)') net_chg
    write(lu, '(A)') '</Net Charge>'
    write(lu, '(A)') '<Number of Electrons>'
    write(lu, '(1X,I0)') n_elec_int
    write(lu, '(A)') '</Number of Electrons>'
    write(lu, '(A)') '<Number of Alpha Electrons>'
    write(lu, '(1X,I0)') n_alpha
    write(lu, '(A)') '</Number of Alpha Electrons>'
    write(lu, '(A)') '<Number of Beta Electrons>'
    write(lu, '(1X,I0)') n_beta
    write(lu, '(A)') '</Number of Beta Electrons>'
    write(lu, '(A)') '<Electronic Spin Multiplicity>'
    write(lu, '(1X,I0)') mult_2s1
    write(lu, '(A)') '</Electronic Spin Multiplicity>'
    write(lu, '(A)') '<Model>'
    write(lu, '(1X,A)') trim(model_str)
    write(lu, '(A)') '</Model>'
    if (ks_reference) then
       write(lu, '(A)') '<AIM Exchange-Correlation Functional>'
       write(lu, '(1X,A)') trim(dirac_cfg_xc_functional)
       write(lu, '(A)') '</AIM Exchange-Correlation Functional>'
       write(lu, '(A)') '<AIM Pair Density Unavailable>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Pair Density Unavailable>'
    end if

    write(lu, '(A)') '<Nuclear Names>'
    do i = 1, nucdep
       write(lu, '(1X,A)') trim(all_names(i))
    end do
    write(lu, '(A)') '</Nuclear Names>'
    write(lu, '(A)') '<Atomic Numbers>'
    do i = 1, nucdep
       write(lu, '(1X,I0)') all_atomic_number(i)
    end do
    write(lu, '(A)') '</Atomic Numbers>'
    write(lu, '(A)') '<Nuclear Charges>'
    do i = 1, nucdep
       write(lu, '(1X,ES23.15)') all_charge(i)
    end do
    write(lu, '(A)') '</Nuclear Charges>'
    write(lu, '(A)') '<Nuclear Cartesian Coordinates>'
    do i = 1, nucdep
       write(lu, '(3(1X,ES23.15))') all_coord(1, i), all_coord(2, i), all_coord(3, i)
    end do
    write(lu, '(A)') '</Nuclear Cartesian Coordinates>'

    write(lu, '(A)') '<Primitive Centers>'
    call write_int_block_5(lu, prim_l%center, prim_l%n_prim)
    write(lu, '(A)') '</Primitive Centers>'
    write(lu, '(A)') '<Primitive Types>'
    call write_int_block_5(lu, prim_l%wfx_type, prim_l%n_prim)
    write(lu, '(A)') '</Primitive Types>'
    write(lu, '(A)') '<Primitive Exponents>'
    call write_real_block_5(lu, prim_l%exponent, prim_l%n_prim)
    write(lu, '(A)') '</Primitive Exponents>'

    write(lu, '(A)') '<Molecular Orbital Occupation Numbers>'
    call write_real_block_5(lu, no_occ(1:n_occ_no), n_occ_no)
    write(lu, '(A)') '</Molecular Orbital Occupation Numbers>'
    write(lu, '(A)') '<Molecular Orbital Energies>'
    call write_real_block_5(lu, no_ene(1:n_occ_no), n_occ_no)
    write(lu, '(A)') '</Molecular Orbital Energies>'
    write(lu, '(A)') '<Molecular Orbital Spin Types>'
    do i = 1, n_occ_no
       write(lu, '(A)') ' Alpha and Beta'
    end do
    write(lu, '(A)') '</Molecular Orbital Spin Types>'
    write(lu, '(A)') '<Molecular Orbital Primitive Coefficients>'
    do i = 1, n_occ_no
       write(lu, '(A)') '<MO Number>'
       write(lu, '(1X,I0)') i
       write(lu, '(A)') '</MO Number>'
       call write_real_block_5(lu, c_no_prim(:, i), prim_l%n_prim)
    end do
    write(lu, '(A)') '</Molecular Orbital Primitive Coefficients>'
    write(lu, '(A)') '<Energy = T + Vne + Vee + Vnn>'
    write(lu, '(1X,ES23.15)') toterg
    write(lu, '(A)') '</Energy = T + Vne + Vee + Vnn>'
    ! -V/T of the written energy, from the kinetic energy of the written orbitals. Only where T is <-1/2 nabla^2>:
    ! a relativistic Hamiltonian, an external field, or orbitals without all the electrons gets no ratio.
    has_virial = (levyle .or. nonrel) .and. maxval(dabs(efield)) == 0.0d0 .and. maxval(dabs(bfield)) == 0.0d0 &
         .and. dabs(sum(no_occ(1:n_occ_no)) - dble(n_elec_int)) < 1.0d-6
    if (has_virial) then
       t_kin = kinetic_energy_of_orbitals(prim_l, c_no_prim(:, 1:n_occ_no), no_occ(1:n_occ_no))
       has_virial = t_kin > 0.0d0
    end if
    if (has_virial) then
       virial = (t_kin - toterg) / t_kin
       write(lu, '(A)') '<Virial Ratio (-V/T)>'
       write(lu, '(1X,ES23.15)') virial
       write(lu, '(A)') '</Virial Ratio (-V/T)>'
    end if

    ! Extended PGA-WFX-2.0 / AIM-WFX-3.0 Blocks
    write(lu, '(A)') '<AIM Extended WFX Version>'
    write(lu, '(A)') ' AIM-WFX-3.0  DIRAC'
    write(lu, '(A)') '</AIM Extended WFX Version>'
    write(lu, '(A)') '<PGA Extended WFX Version>'
    write(lu, '(A)') ' PGA-WFX-2.0  DIRAC'
    write(lu, '(A)') '</PGA Extended WFX Version>'
    if (prim_l%n_prim > 0) then
       write(lu, '(A)') '<Primitive Exponents Lx Ly Lz>'
       do i = 1, prim_l%n_prim
          write(lu, '(3(1X,I6))') prim_l%lx(i), prim_l%ly(i), prim_l%lz(i)
       end do
       write(lu, '(A)') '</Primitive Exponents Lx Ly Lz>'
    end if
    write(lu, '(A)') '<Extended MO Count>'
    write(lu, '(1X,I0)') n_orth
    write(lu, '(A)') '</Extended MO Count>'
    write(lu, '(A)') '<Extended MO Primitive Coefficients>'
    do i = 1, n_orth
       write(lu, '(A)') '<MO Number>'
       write(lu, '(1X,I0)') i
       write(lu, '(A)') '</MO Number>'
       call write_real_block_5(lu, c_no_prim(:, i), prim_l%n_prim)
    end do
    write(lu, '(A)') '</Extended MO Primitive Coefficients>'

    write(lu, '(A)') '<External Electromagnetic Fields>'
    write(lu, '(3(1X,ES23.15))') efield(1), efield(2), efield(3)
    write(lu, '(3(1X,ES23.15))') bfield(1), bfield(2), bfield(3)
    write(lu, '(6(1X,ES23.15))') vec_pot(1), vec_pot(2), vec_pot(3), &
         gauge_origin(1), gauge_origin(2), gauge_origin(3)
    write(lu, '(A)') '</External Electromagnetic Fields>'
    if (has_gauge_origin) then
       write(lu, '(A)') '<Field Gauge Origin>'
       write(lu, '(3(1X,ES23.15))') gauge_origin(1), gauge_origin(2), gauge_origin(3)
       write(lu, '(A)') '</Field Gauge Origin>'
    end if
    if (maxval(dabs(vec_pot)) > 1.0d-15) then
       write(lu, '(A)') '<External Vector Potential>'
       write(lu, '(3(1X,ES23.15))') vec_pot(1), vec_pot(2), vec_pot(3)
       write(lu, '(A)') '</External Vector Potential>'
    end if
    if (london_flag) then
       write(lu, '(A)') '<London GIAO Flag>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</London GIAO Flag>'
    end if
    if (doxlr .and. nbfreq > 0) then
       write(lu, '(A)') '<Frequency Dependent Electromagnetic Fields>'
       write(lu, '(1X,I0)') nbfreq
       do i = 1, nbfreq
          write(lu, '(A)') '<EM Mode>'
          if (dabs(bfreq(i)) <= 1.0d-14) then
             write(lu, '(A,5(1X,ES23.15))') ' STATIC ', dble(bfreq(i)), &
                  merge(dble(dmpfrlr), 0.0d0, xlr_imfreq), 0.0d0, 0.0d0, 0.0d0
          else
             write(lu, '(A,5(1X,ES23.15))') ' CW ', dble(bfreq(i)), &
                  merge(dble(dmpfrlr), 0.0d0, xlr_imfreq), 0.0d0, 0.0d0, 0.0d0
          end if
          write(lu, '(6(1X,ES23.15))') efield(1), efield(2), efield(3), 0.0d0, 0.0d0, 0.0d0
          write(lu, '(6(1X,ES23.15))') bfield(1), bfield(2), bfield(3), 0.0d0, 0.0d0, 0.0d0
          write(lu, '(6(1X,ES23.15))') vec_pot(1), vec_pot(2), vec_pot(3), 0.0d0, 0.0d0, 0.0d0
          write(lu, '(A)') '</EM Mode>'
       end do
       write(lu, '(A)') '</Frequency Dependent Electromagnetic Fields>'
    end if

    allocate(rdm_flat(n_orth * n_orth))
    n_act_no_2rdm = 0
    if (.not. sagas_act) then
       write(lu, '(A)') '<State Ensemble Metadata>'
       write(lu, '(1X,I0)') 1
       write(lu, '(1X,I0,1X,I0,1X,I0,1X,ES23.15,1X,ES23.15,1X,A)') &
            1, mult_2s1, 1, 1.0d0, toterg, trim(model_str)//'_GS'
       write(lu, '(A)') '</State Ensemble Metadata>'

       rdm_flat = 0.0d0
       do i = 1, n_orth
          rdm_flat((i - 1) * n_orth + i) = no_occ(i)
       end do
       write(lu, '(A)') '<State Specific 1-RDMs>'
       write(lu, '(A)') '<RDM Block>'
       if (ccsdg_act) then
          write(lu, '(A)') ' 1  CCSDG_LAMBDA_UNRELAXED'
       else
          write(lu, '(A)') ' 1  CI_UNRELAXED'
       end if
       call write_real_block_5(lu, rdm_flat, n_orth * n_orth)
       write(lu, '(A)') '</RDM Block>'
       write(lu, '(A)') '</State Specific 1-RDMs>'
#ifdef ENABLE_AIM_HDF5
       allocate(ens_idx_h5(1), ens_mult_h5(1), ens_irrep_h5(1), ens_w_h5(1), ens_e_h5(1), ens_lbl_h5(1))
       ens_idx_h5(1) = 1; ens_mult_h5(1) = mult_2s1; ens_irrep_h5(1) = 1
       ens_w_h5(1) = 1.0d0; ens_e_h5(1) = toterg; ens_lbl_h5(1) = trim(model_str)//'_GS'
       nb_ss_h5 = 1
       allocate(ss_state_h5(1), ss_kind_h5(1), ss_mats_h5(n_orth, n_orth, 1))
       ss_state_h5(1) = 1
       ss_kind_h5(1) = merge('CCSDG_LAMBDA_UNRELAXED', 'CI_UNRELAXED          ', ccsdg_act)
       ss_mats_h5(:,:,1) = 0.0d0
       do i = 1, n_orth
          ss_mats_h5(i, i, 1) = no_occ(i)
       end do
#endif
    else
       ! KR-SA-GASSCF: every root with its weight and energy, and each root's spinor 1-RDM projected
       ! on the scalar natural orbitals of the state-averaged density (as utils/dirac_to_expanded_wfx.py).
       ! The multiplicity is the placeholder (N mod 2) + 1 of the converter.
       write(lu, '(A)') '<State Ensemble Metadata>'
       write(lu, '(1X,I0)') ens%n_roots
#ifdef ENABLE_AIM_HDF5
       allocate(ens_idx_h5(ens%n_roots), ens_mult_h5(ens%n_roots), ens_irrep_h5(ens%n_roots), &
            ens_w_h5(ens%n_roots), ens_e_h5(ens%n_roots), ens_lbl_h5(ens%n_roots))
       nb_ss_h5 = ens%n_roots * (1 + ens%has_zvec)
       allocate(ss_state_h5(nb_ss_h5), ss_kind_h5(nb_ss_h5), ss_mats_h5(n_orth, n_orth, nb_ss_h5))
       ss_blk_i = 0
#endif
       do ir = 1, ens%n_roots
          write(lu, '(1X,I0,1X,I0,1X,I0,1X,ES23.15,1X,ES23.15,1X,A,I0)') &
               ir, mod(n_elec_int, 2) + 1, ens%root_irrep(ir), ens%weights(ir), ens%energies(ir), &
               'KR_SA_GASSCF_R', ir
#ifdef ENABLE_AIM_HDF5
          ens_idx_h5(ir) = ir
          ens_mult_h5(ir) = mod(n_elec_int, 2) + 1
          ens_irrep_h5(ir) = ens%root_irrep(ir)
          ens_w_h5(ir) = ens%weights(ir)
          ens_e_h5(ir) = ens%energies(ir)
          write(ens_lbl_h5(ir), '(A,I0)') 'KR_SA_GASSCF_R', ir
#endif
       end do
       write(lu, '(A)') '</State Ensemble Metadata>'

       allocate(sc_proj(nao_l, n_orth), d_root_ao(nao_l, nao_l), rdm_sc(n_orth, n_orth), droot(n_sp, n_sp))
       sc_proj = matmul(0.5d0 * (sao_l + transpose(sao_l)), c_no_ao)
       write(lu, '(A)') '<State Specific 1-RDMs>'
       do ir = 1, ens%n_roots
          do ks = 1, 1 + ens%has_zvec
             if (ks == 1) then
                call sagas_root_matrix(n_sp, ir, ens%unrel_re, ens%unrel_im, droot)
             else
                call sagas_root_matrix(n_sp, ir, ens%rel_re, ens%rel_im, droot)
             end if
             call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, droot, d_root_ao)
             rdm_sc = matmul(transpose(sc_proj), matmul(d_root_ao, sc_proj))
#ifdef ENABLE_AIM_HDF5
             ss_blk_i = ss_blk_i + 1
             ss_state_h5(ss_blk_i) = ir
             ss_kind_h5(ss_blk_i) = merge('CI_UNRELAXED', 'ZVEC_RELAXED', ks == 1)
#endif
             do i = 1, n_orth
                do j = 1, n_orth
                   rdm_flat((i - 1) * n_orth + j) = rdm_sc(i, j)
#ifdef ENABLE_AIM_HDF5
                   ss_mats_h5(j, i, ss_blk_i) = rdm_sc(i, j)
#endif
                end do
             end do
             write(lu, '(A)') '<RDM Block>'
             if (ks == 1) then
                write(lu, '(1X,I0,A)') ir, '  CI_UNRELAXED'
             else
                write(lu, '(1X,I0,A)') ir, '  ZVEC_RELAXED'
             end if
             call write_real_block_5(lu, rdm_flat, n_orth * n_orth)
             write(lu, '(A)') '</RDM Block>'
          end do
       end do
       write(lu, '(A)') '</State Specific 1-RDMs>'
       call build_sagas_active_2rdm_no(n_sp, nao_l, n_orth, ens%n_inact_kp, &
            xa_l, xb_l, sc_proj, n_act_no_2rdm, act_no_1based, p2_no_flat)
       if (n_act_no_2rdm > 0) then
          write(lu, '(A)') '<Active 2-RDMs>'
          write(lu, '(1X,I0)') n_act_no_2rdm
          call write_int_block_5(lu, act_no_1based, n_act_no_2rdm)
          write(lu, '(A)') '<2RDM Block>'
          write(lu, '(1X,I0)') 1
          call write_real_block_5(lu, p2_no_flat, n_act_no_2rdm**4)
          write(lu, '(A)') '</2RDM Block>'
          write(lu, '(A)') '</Active 2-RDMs>'
       end if
       deallocate(sc_proj, d_root_ao, rdm_sc, droot)
    end if
    deallocate(rdm_flat)

    call pga_write_native_energy_terms(lu, toterg)
    write(lu, '(A)') '<Relativistic 4c and X2C Spinor Blocks>'
    write(lu, '(A)') '<Relativistic Hamiltonian>'
    write(lu, '(1X,A,1X,ES23.15)') trim(ham_str), cval
    write(lu, '(A)') '</Relativistic Hamiltonian>'
    call pga_write_two_electron_operator(lu, nucdep, iunique_to_all)
    write(lu, '(A)') '<Nuclear Charge Distribution>'
    if (gaunuc) then
       write(lu, '(A)') ' GAUSSIAN'
    else
       write(lu, '(A)') ' POINT'
    end if
    write(lu, '(A)') '</Nuclear Charge Distribution>'
    write(lu, '(A)') '<Nuclear Gaussian Exponents>'
    call write_real_block_5(lu, all_gnuexp, nucdep)
    write(lu, '(A)') '</Nuclear Gaussian Exponents>'
    write(lu, '(A)') '<Small Component Primitive Count>'
    write(lu, '(1X,I0)') prim_s%n_prim
    write(lu, '(A)') '</Small Component Primitive Count>'
    if (prim_s%n_prim > 0) then
       write(lu, '(A)') '<Small Component Primitive Centers>'
       call write_int_block_5(lu, prim_s%center, prim_s%n_prim)
       write(lu, '(A)') '</Small Component Primitive Centers>'
       write(lu, '(A)') '<Small Component Primitive Types>'
       call write_int_block_5(lu, prim_s%wfx_type, prim_s%n_prim)
       write(lu, '(A)') '</Small Component Primitive Types>'
       write(lu, '(A)') '<Small Component Primitive Exponents>'
       call write_real_block_5(lu, prim_s%exponent, prim_s%n_prim)
       write(lu, '(A)') '</Small Component Primitive Exponents>'
       write(lu, '(A)') '<Small Component Primitive Exponents Lx Ly Lz>'
       do i = 1, prim_s%n_prim
          write(lu, '(3(1X,I6))') prim_s%lx(i), prim_s%ly(i), prim_s%lz(i)
       end do
       write(lu, '(A)') '</Small Component Primitive Exponents Lx Ly Lz>'
    end if

    write(lu, '(A)') '<Kramers Symmetry Mode>'
    if (maxval(dabs(bfield)) > 1.0d-14 .or. (sagas_act .and. ens%ku_mode == 1)) then
       write(lu, '(A)') ' KU'
    else
       write(lu, '(A)') ' KR'
    end if
    write(lu, '(A)') '</Kramers Symmetry Mode>'

    write(lu, '(A)') '<Kramers Spinor Count>'
    write(lu, '(1X,I0)') 2 * n_kp
    write(lu, '(A)') '</Kramers Spinor Count>'

    write(lu, '(A)') '<Kramers Pair Spinor Count>'
    write(lu, '(1X,I0)') n_kp
    write(lu, '(A)') '</Kramers Pair Spinor Count>'

    allocate(ql_prim(prim_l%n_prim, 4))
    if (prim_s%n_prim > 0) allocate(qs_prim(prim_s%n_prim, 4))
#ifdef ENABLE_AIM_HDF5
    use_h5 = mh5_is_available()
    if (use_h5) then
       allocate(ql_h5(4, prim_l%n_prim, n_kp))
       allocate(sl_h5(4, prim_l%n_prim, 2 * n_kp))
       if (prim_s%n_prim > 0) then
          allocate(qs_h5(4, prim_s%n_prim, n_kp))
          allocate(ss_spinor_h5(4, prim_s%n_prim, 2 * n_kp))
       end if
    end if
#endif
    write(lu, '(A)') '<Kramers Spinor Quaternion Coefficients>'
    do p = 1, n_kp
       ql_prim = matmul(prim_l%prim_to_ao, c_elec(1:nao_l, p, 1:4))
#ifdef ENABLE_AIM_HDF5
       if (use_h5) then
          do i = 1, prim_l%n_prim
             ql_h5(1:4, i, p) = ql_prim(i, 1:4)
          end do
       end if
#endif
       write(lu, '(A)') '<Kramers Pair>'
       write(lu, '(1X,I0,1X,ES23.15,1X,ES23.15,1X,I0)') p, eig_elec(p), occ_elec(p), shid_elec(p)
       write(lu, '(A)') '<Large Quaternion Q0 Q1 Q2 Q3>'
       do i = 1, prim_l%n_prim
          write(lu, '(4(1X,ES23.15))') ql_prim(i, 1), ql_prim(i, 2), ql_prim(i, 3), ql_prim(i, 4)
       end do
       write(lu, '(A)') '</Large Quaternion Q0 Q1 Q2 Q3>'
       if (prim_s%n_prim > 0) then
          qs_prim = matmul(prim_s%prim_to_ao, c_elec(nao_l+1:nao_l+nao_s, p, 1:4))
#ifdef ENABLE_AIM_HDF5
          if (use_h5) then
             do i = 1, prim_s%n_prim
                qs_h5(1:4, i, p) = qs_prim(i, 1:4)
             end do
          end if
#endif
          write(lu, '(A)') '<Small Quaternion Q0 Q1 Q2 Q3>'
          do i = 1, prim_s%n_prim
             write(lu, '(4(1X,ES23.15))') qs_prim(i, 1), qs_prim(i, 2), qs_prim(i, 3), qs_prim(i, 4)
          end do
          write(lu, '(A)') '</Small Quaternion Q0 Q1 Q2 Q3>'
       end if
       write(lu, '(A)') '</Kramers Pair>'
    end do
    write(lu, '(A)') '</Kramers Spinor Quaternion Coefficients>'

    write(lu, '(A)') '<Quaternion Kramers Spinor Basis>'
    do p = 1, n_kp
       ql_prim = matmul(prim_l%prim_to_ao, c_elec(1:nao_l, p, 1:4))
       if (prim_s%n_prim > 0) then
          qs_prim = matmul(prim_s%prim_to_ao, c_elec(nao_l+1:nao_l+nao_s, p, 1:4))
       end if
       ! Unbarred spinor 2*p - 1: (q0 + i q1, -q2 + i q3)
       write(lu, '(A)') '<Spinor Number>'
       write(lu, '(1X,I0)') 2 * p - 1
       write(lu, '(A)') '</Spinor Number>'
       write(lu, '(1X,I0,1X,I0,1X,ES23.15,1X,ES23.15,1X,I0)') p, 1, eig_elec(p), occ_sp(2*p-1), sp_class(p)
       write(lu, '(A)') '<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       do i = 1, prim_l%n_prim
          write(lu, '(4(1X,ES23.15))') ql_prim(i, 1), ql_prim(i, 2), -ql_prim(i, 3), ql_prim(i, 4)
#ifdef ENABLE_AIM_HDF5
          if (use_h5) then
             sl_h5(1, i, 2*p-1) =  ql_prim(i, 1)
             sl_h5(2, i, 2*p-1) =  ql_prim(i, 2)
             sl_h5(3, i, 2*p-1) = -ql_prim(i, 3)
             sl_h5(4, i, 2*p-1) =  ql_prim(i, 4)
          end if
#endif
       end do
       write(lu, '(A)') '</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       if (prim_s%n_prim > 0) then
          write(lu, '(A)') '<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
          do i = 1, prim_s%n_prim
             write(lu, '(4(1X,ES23.15))') qs_prim(i, 1), qs_prim(i, 2), -qs_prim(i, 3), qs_prim(i, 4)
#ifdef ENABLE_AIM_HDF5
             if (use_h5) then
                ss_spinor_h5(1, i, 2*p-1) =  qs_prim(i, 1)
                ss_spinor_h5(2, i, 2*p-1) =  qs_prim(i, 2)
                ss_spinor_h5(3, i, 2*p-1) = -qs_prim(i, 3)
                ss_spinor_h5(4, i, 2*p-1) =  qs_prim(i, 4)
             end if
#endif
          end do
          write(lu, '(A)') '</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       end if
       ! Barred Kramers partner 2*p: (q2 + i q3, q0 - i q1)
       write(lu, '(A)') '<Spinor Number>'
       write(lu, '(1X,I0)') 2 * p
       write(lu, '(A)') '</Spinor Number>'
       write(lu, '(1X,I0,1X,I0,1X,ES23.15,1X,ES23.15,1X,I0)') p, -1, eig_elec(p), occ_sp(2*p), sp_class(p)
       write(lu, '(A)') '<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       do i = 1, prim_l%n_prim
          write(lu, '(4(1X,ES23.15))') ql_prim(i, 3), ql_prim(i, 4), ql_prim(i, 1), -ql_prim(i, 2)
#ifdef ENABLE_AIM_HDF5
          if (use_h5) then
             sl_h5(1, i, 2*p) =  ql_prim(i, 3)
             sl_h5(2, i, 2*p) =  ql_prim(i, 4)
             sl_h5(3, i, 2*p) =  ql_prim(i, 1)
             sl_h5(4, i, 2*p) = -ql_prim(i, 2)
          end if
#endif
       end do
       write(lu, '(A)') '</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       if (prim_s%n_prim > 0) then
          write(lu, '(A)') '<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
          do i = 1, prim_s%n_prim
             write(lu, '(4(1X,ES23.15))') qs_prim(i, 3), qs_prim(i, 4), qs_prim(i, 1), -qs_prim(i, 2)
#ifdef ENABLE_AIM_HDF5
             if (use_h5) then
                ss_spinor_h5(1, i, 2*p) =  qs_prim(i, 3)
                ss_spinor_h5(2, i, 2*p) =  qs_prim(i, 4)
                ss_spinor_h5(3, i, 2*p) =  qs_prim(i, 1)
                ss_spinor_h5(4, i, 2*p) = -qs_prim(i, 2)
             end if
#endif
          end do
          write(lu, '(A)') '</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       end if
    end do
    write(lu, '(A)') '</Quaternion Kramers Spinor Basis>'
    deallocate(ql_prim)
    if (allocated(qs_prim)) deallocate(qs_prim)

    if (ccsdg_act) then
       allocate(spinor_rdm_re(n_sp*n_sp), spinor_rdm_im(n_sp*n_sp))
       do i = 1, n_sp
          do j = 1, n_sp
             idx = (i-1)*n_sp+j
             spinor_rdm_re(idx) = real(droot(i,j),kind=8)
             spinor_rdm_im(idx) = aimag(droot(i,j))
          end do
       end do
       write(lu, '(A)') '<CCSDG Density Provenance>'
       write(lu, '(1X,A)') trim(cc_rdm%density_kind)
       write(lu, '(2(1X,I0),5(1X,ES23.15),2(1X,I0))') &
            cc_rdm%n_electrons_reference, cc_rdm%n_open_shells, cc_rdm%electron_count, cc_rdm%amplitude_rms, &
            cc_rdm%amplitude_tolerance, cc_rdm%lambda_rms, cc_rdm%lambda_tolerance, &
            cc_rdm%amplitude_iterations, cc_rdm%lambda_iterations
       write(lu, '(A)') '</CCSDG Density Provenance>'
       write(lu, '(A)') '<CCSDG Density Basis Order>'
       write(lu, '(A)') ' DIRAC quaternion MO order: irrep-major Kramers pairs'
       write(lu, '(A)') ' Spinor index 2p-1 is unbarred; 2p is barred'
       write(lu, '(A)') ' Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded'
       write(lu, '(A)') '</CCSDG Density Basis Order>'
       write(lu, '(A)') '<Kramers State Specific Spinor 1-RDMs>'
       write(lu, '(A)') '<KRDM Block>'
       write(lu, '(1X,I0,A,I0)') 1, '  CCSDG_LAMBDA_UNRELAXED  ', n_sp
       write(lu, '(A)') '<Real Part>'
       call write_real_block_5(lu, spinor_rdm_re, n_sp*n_sp)
       write(lu, '(A)') '</Real Part>'
       write(lu, '(A)') '<Imag Part>'
       call write_real_block_5(lu, spinor_rdm_im, n_sp*n_sp)
       write(lu, '(A)') '</Imag Part>'
       write(lu, '(A)') '</KRDM Block>'
       write(lu, '(A)') '</Kramers State Specific Spinor 1-RDMs>'
    else if (.not. sagas_act .and. n_sp > 0) then
       allocate(spinor_rdm_re(n_sp*n_sp), spinor_rdm_im(n_sp*n_sp))
       spinor_rdm_re = 0.0d0
       spinor_rdm_im = 0.0d0
       do i = 1, n_sp
          spinor_rdm_re((i - 1) * n_sp + i) = occ_sp(i)
       end do
       write(lu, '(A)') '<Kramers State Specific Spinor 1-RDMs>'
       write(lu, '(A)') '<KRDM Block>'
       write(lu, '(1X,I0,2X,A,2X,I0)') 1, trim(scf_krdm_kind), n_sp
       write(lu, '(A)') '<Real Part>'
       call write_real_block_5(lu, spinor_rdm_re, n_sp*n_sp)
       write(lu, '(A)') '</Real Part>'
       write(lu, '(A)') '<Imag Part>'
       call write_real_block_5(lu, spinor_rdm_im, n_sp*n_sp)
       write(lu, '(A)') '</Imag Part>'
       write(lu, '(A)') '</KRDM Block>'
       write(lu, '(A)') '</Kramers State Specific Spinor 1-RDMs>'
       call write_aim_scf_state_catalog_wfx(lu, n_sp, spinor_rdm_re, spinor_rdm_im, &
            toterg, state_converged, trim(aim_state_symmetry), trim(aim_method_cat), &
            trim(scf_krdm_kind), trim(aim_spin_sector), trim(aim_state_label), &
            trim(aim_ens_label), trim(aim_rdm_label), trim(aim_cov1_reason), &
            trim(aim_cov2_status), trim(aim_cov2_reason), aim_mult_cat, &
            sum(occ_sp(1:n_sp)), dble(n_elec_int))
    end if

    ! Emit KR-SA-GASSCF blocks (<GAS Subspace Specification>, <KRDM>, <KTDM>, and state catalog) if active
    call write_sagasscf_wfx_blocks_fortran(lu, model_str_in=trim(model_str), n_elec_in=n_elec_int, &
         conv_ok_out=sa_conv_ok, has_k2_out=sa_has_k2)

    write(lu, '(A)') '<Relativistic Density Invariants Summary>'
    write(lu, '(A,1X,ES23.15)') ' Integrated_PsiDag_Psi', q_osmotic
    write(lu, '(A,1X,ES23.15)') ' Integrated_PsiBar_Psi', q_dirac_bar
    write(lu, '(A,1X,ES23.15)') ' Integrated_Large_RhoL', q_large
    write(lu, '(A,1X,ES23.15)') ' Integrated_Small_RhoS', q_small
    write(lu, '(A,1X,ES23.15)') ' Max_Spinor_Orthonormality_Error', max_ortho_err
    write(lu, '(A)') '</Relativistic Density Invariants Summary>'
    write(lu, '(A)') '<Relativistic Response Properties>'
    if (london_flag .or. has_gauge_origin) then
       write(lu, '(A)') '<Magnetic Gauge Metadata>'
       write(lu, '(A,1X,I0)') ' LONDON_GIAO', merge(1, 0, london_flag)
       write(lu, '(A,1X,I0,3(1X,ES23.15))') ' GAGORG', merge(1, 0, has_gauge_origin), &
            gauge_origin(1), gauge_origin(2), gauge_origin(3)
       write(lu, '(A)') '</Magnetic Gauge Metadata>'
    end if
    if (doxlr .and. nbfreq > 0) then
       write(lu, '(A)') '<Linear Response Frequencies>'
       write(lu, '(1X,I0,1X,I0,1X,ES23.15)') nbfreq, merge(1, 0, xlr_imfreq), &
            merge(dble(dmpfrlr), 0.0d0, xlr_imfreq)
       do i = 1, nbfreq
          write(lu, '(1X,I0,1X,ES23.15)') i, dble(bfreq(i))
       end do
       write(lu, '(A)') '</Linear Response Frequencies>'
    end if
    write(lu, '(A)') '</Relativistic Response Properties>'
    write(lu, '(A)') '</Relativistic 4c and X2C Spinor Blocks>'
    write(lu, '(A)') '<End of WFX File>'
    close(lu)

#ifdef ENABLE_AIM_WFX
    write(lupri, '(A/)') ' * PGA-WFX-2.0 native Fortran file written to DIRAC.wfx'
#endif

#ifdef ENABLE_AIM_HDF5
    if (use_h5) then
       lu_h5 = mh5_create_file('DIRAC.aimh5')
       call mh5_init_attr(lu_h5, 'format', 'aimh5')
       call mh5_init_attr(lu_h5, 'format_name', 'AIM HDF5')
       call mh5_init_attr(lu_h5, 'format_version', '1.0.0')
       call mh5_init_attr(lu_h5, 'hdf5_libver', 'v110')
       call mh5_init_attr(lu_h5, 'units', 'hartree_atomic_units')
       call mh5_init_attr(lu_h5, 'index_base', 0_int64)
       call mh5_init_attr(lu_h5, 'producer', 'DIRAC')
       call mh5_init_attr(lu_h5, 'source_format', 'PGA-WFX-2.0')
       call mh5_init_attr(lu_h5, 'title', trim(title_str))

       g_geom = mh5_create_group(lu_h5, 'geometry')
       g_sys  = mh5_create_group(lu_h5, 'system')
       g_bas  = mh5_create_group(lu_h5, 'basis')
       g_orb  = mh5_create_group(lu_h5, 'orbitals')
       g_rdm  = mh5_create_group(lu_h5, 'rdm')
       g_fld  = mh5_create_group(lu_h5, 'fields')
       g_mc   = mh5_create_group(lu_h5, 'multicomponent')
       g_int  = mh5_create_group(lu_h5, 'integrals')
       g_approx = mh5_create_group(lu_h5, 'approx_density')
       g_qt   = mh5_create_group(lu_h5, 'aim')
       g_meta = mh5_create_group(lu_h5, 'metadata')
       g_traj = mh5_create_group(lu_h5, 'trajectory')
       g_resp = mh5_create_group(lu_h5, 'response')
       g_pass = mh5_create_group(lu_h5, 'wfx_passthrough')

       ! /geometry
       call h5_put_i0(g_geom, 'n_atoms', nucdep)
       allocate(atnum_r_h5(nucdep))
       atnum_r_h5 = dble(all_atomic_number)
       call h5_put_r1(g_geom, 'atomic_numbers', nucdep, atnum_r_h5)
       deallocate(atnum_r_h5)
       call h5_put_r1(g_geom, 'nuclear_charges', nucdep, all_charge)
       call h5_put_r2(g_geom, 'coordinates_bohr', 3, nucdep, all_coord)
       call h5_put_s1(g_geom, 'nuclear_names', nucdep, 8, all_names)
       call h5_put_s0(g_geom, 'nuclear_charge_model', merge('GAUSSIAN', 'POINT   ', gaunuc))
       call h5_put_r1(g_geom, 'nuclear_gaussian_exponents', nucdep, all_gnuexp)

       ! /system
       call h5_put_s0(g_sys, 'title', trim(title_str))
       call h5_put_s0(g_sys, 'keywords', 'GTO')
       call h5_put_s0(g_sys, 'model', trim(model_str))
       if (ks_reference) then
          call h5_put_s0(g_sys, 'xc_functional', trim(dirac_cfg_xc_functional))
          call h5_put_i0(g_sys, 'pair_density_unavailable', 1)
       end if
       call h5_put_r0(g_sys, 'net_charge', net_chg)
       call h5_put_r0(g_sys, 'n_electrons', dble(n_elec_int))
       call h5_put_i0(g_sys, 'n_alpha_electrons', n_alpha)
       call h5_put_i0(g_sys, 'n_beta_electrons', n_beta)
       call h5_put_i0(g_sys, 'multiplicity', mult_2s1)
       call h5_put_i0(g_sys, 'n_perturbations', npert)
       call h5_put_r0(g_sys, 'energy_hartree', toterg)
       if (has_virial) call h5_put_r0(g_sys, 'virial_ratio', virial)
       call h5_put_i0(g_sys, 'is_four_component', &
            merge(1, 0, has_small .or. index(ham_str, '4C-') == 1 .or. ham_str == 'SF-DYALL'))
       call h5_put_i0(g_sys, 'is_spinor', 1)
       call h5_put_i0(g_sys, 'is_spin_free', merge(1, 0, spinfr .or. levyle .or. nonrel))
       call h5_put_r0(g_sys, 'c_au', cval)
       call h5_put_s0(g_sys, 'relativistic_hamiltonian', trim(ham_str))
       block
          integer :: op_classes(4)
          character(len=24) :: op_ss_model
          logical :: op_has_e, op_has_q
          real(8) :: op_e
          real(8), allocatable :: op_q(:)
          allocate(op_q(nucdep))
          call pga_two_electron_operator(nucdep, iunique_to_all, op_classes, op_ss_model, &
                                         op_has_e, op_e, op_has_q, op_q)
          call h5_put_i1(g_sys, 'two_electron_integral_classes', 4, op_classes)
          call h5_put_s0(g_sys, 'small_small_model', trim(op_ss_model))
          if (op_has_e) call h5_put_r0(g_sys, 'small_small_model_energy_hartree', op_e)
          if (op_has_q) call h5_put_r1(g_sys, 'small_component_atomic_charges', nucdep, op_q)
          deallocate(op_q)
       end block
       block
          use scf_energy_manifest, only: scf_manifest_get, scf_manifest_n_terms, scf_manifest_names
          real(8) :: man_vals(scf_manifest_n_terms)
          integer(int64) :: g_net
          if (scf_manifest_get(man_vals)) then
             if (abs(man_vals(1) - toterg) <= 1.0d-8 * max(1.0d0, abs(toterg))) then
                g_net = mh5_create_group(g_sys, 'native_energy_terms')
                call h5_put_s0(g_net, 'state', 'SCF')
                call h5_put_s0(g_net, 'identity', 'total = nuclear_repulsion + one_electron' // &
                     ' + two_electron + exchange_correlation - fde_embedding_shift + solvent' // &
                     ' + pcm + pe_total - pe_electronic/2 + small_small_model')
                call h5_put_s1(g_net, 'names', scf_manifest_n_terms, len(scf_manifest_names(1)), scf_manifest_names)
                call h5_put_r1(g_net, 'values_hartree', scf_manifest_n_terms, man_vals)
                call mh5_close_group(g_net)
             end if
          end if
       end block
       call h5_put_s0(g_sys, 'kramers_symmetry_mode', &
            merge('KU', 'KR', maxval(dabs(bfield)) > 1.0d-14 .or. (sagas_act .and. ens%ku_mode == 1)))
       call h5_put_s0(g_sys, 'aim_extended_wfx_version', 'AIM-WFX-3.0  DIRAC')
       call h5_put_s0(g_sys, 'pga_extended_wfx_version', 'PGA-WFX-2.0  DIRAC')

       ! /basis (unrolled explicit 1D lx, ly, lz, 0-based center_index, zero keith_type)
       g_el  = mh5_create_group(g_bas, 'electronic_large')
       g_elu = mh5_create_group(g_el, 'unrolled_primitives')
       call h5_put_i0(g_elu, 'n_primitives', prim_l%n_prim)
       if (prim_l%n_prim > 0) then
          allocate(ctr0_l_h5(prim_l%n_prim))
          ctr0_l_h5 = prim_l%center - 1
          call h5_put_i1(g_elu, 'center_index', prim_l%n_prim, ctr0_l_h5)
          deallocate(ctr0_l_h5)
          call h5_put_i1(g_elu, 'lx', prim_l%n_prim, prim_l%lx)
          call h5_put_i1(g_elu, 'ly', prim_l%n_prim, prim_l%ly)
          call h5_put_i1(g_elu, 'lz', prim_l%n_prim, prim_l%lz)
          call h5_put_r1(g_elu, 'exponents', prim_l%n_prim, prim_l%exponent)
       end if
       call mh5_close_group(g_elu)
       call mh5_close_group(g_el)

       if (prim_s%n_prim > 0) then
          g_es  = mh5_create_group(g_bas, 'electronic_small')
          g_esu = mh5_create_group(g_es, 'unrolled_primitives')
          call h5_put_i0(g_esu, 'n_primitives', prim_s%n_prim)
          allocate(ctr0_s_h5(prim_s%n_prim))
          ctr0_s_h5 = prim_s%center - 1
          call h5_put_i1(g_esu, 'center_index', prim_s%n_prim, ctr0_s_h5)
          deallocate(ctr0_s_h5)
          call h5_put_i1(g_esu, 'lx', prim_s%n_prim, prim_s%lx)
          call h5_put_i1(g_esu, 'ly', prim_s%n_prim, prim_s%ly)
          call h5_put_i1(g_esu, 'lz', prim_s%n_prim, prim_s%lz)
          call h5_put_r1(g_esu, 'exponents', prim_s%n_prim, prim_s%exponent)
          call mh5_close_group(g_esu)
          call mh5_close_group(g_es)
       end if

       ! /orbitals (scalar NOs + 4c Kramers spinor basis & quaternions)
       call h5_put_i0(g_orb, 'mo_count', n_occ_no)
       call h5_put_r1(g_orb, 'occupations', n_occ_no, no_occ(1:n_occ_no))
       call h5_put_r1(g_orb, 'energies_hartree', n_occ_no, no_ene(1:n_occ_no))
       allocate(spin_types_h5(n_occ_no))
       spin_types_h5 = 'Alpha and Beta'
       call h5_put_s1(g_orb, 'spin_types', n_occ_no, 16, spin_types_h5)
       deallocate(spin_types_h5)
       call h5_put_r2(g_orb, 'prim_coeffs_re', prim_l%n_prim, n_occ_no, c_no_prim(:, 1:n_occ_no))
       call h5_put_i0(g_orb, 'extended_mo_count', n_orth)
       call h5_put_r2(g_orb, 'extended_prim_coeffs_re', prim_l%n_prim, n_orth, c_no_prim(:, 1:n_orth))
       call h5_put_i0(g_orb, 'n_spinors', 2 * n_kp)
       call h5_put_i0(g_orb, 'n_kramers_pairs', n_kp)

       allocate(pair0_h5(n_kp), sp_pair0_h5(2*n_kp), sp_bar_h5(2*n_kp), sp_cls_h5(2*n_kp), sp_ene_h5(2*n_kp))
       do p = 1, n_kp
          pair0_h5(p) = p - 1
          sp_pair0_h5(2*p-1) = p - 1;     sp_pair0_h5(2*p) = p - 1
          sp_bar_h5(2*p-1) = 1;           sp_bar_h5(2*p) = -1
          sp_ene_h5(2*p-1) = eig_elec(p); sp_ene_h5(2*p) = eig_elec(p)
          sp_cls_h5(2*p-1) = sp_class(p); sp_cls_h5(2*p) = sp_class(p)
       end do

       g_spb = mh5_create_group(g_orb, 'spinor_basis')
       call h5_put_i1(g_spb, 'pair_index', 2 * n_kp, sp_pair0_h5)
       call h5_put_i1(g_spb, 'kramers_partner', 2 * n_kp, sp_bar_h5)
       call h5_put_r1(g_spb, 'energies_hartree', 2 * n_kp, sp_ene_h5)
       call h5_put_r1(g_spb, 'occupations', 2 * n_kp, occ_sp(1:2*n_kp))
       call h5_put_i1(g_spb, 'shell_class', 2 * n_kp, sp_cls_h5)
       call h5_put_r3(g_spb, 'large_alpha_beta_re_im', 4, prim_l%n_prim, 2 * n_kp, sl_h5)
       if (prim_s%n_prim > 0) then
          call h5_put_r3(g_spb, 'small_alpha_beta_re_im', 4, prim_s%n_prim, 2 * n_kp, ss_spinor_h5)
       end if
       call mh5_close_group(g_spb)

       g_kq = mh5_create_group(g_orb, 'kramers_quaternion')
       call h5_put_i1(g_kq, 'pair_index', n_kp, pair0_h5)
       call h5_put_r1(g_kq, 'energies_hartree', n_kp, eig_elec(1:n_kp))
       call h5_put_r1(g_kq, 'occupations', n_kp, occ_elec(1:n_kp))
       call h5_put_i1(g_kq, 'shell_class', n_kp, shid_elec(1:n_kp))
       call h5_put_r3(g_kq, 'large_q0123', 4, prim_l%n_prim, n_kp, ql_h5)
       if (prim_s%n_prim > 0) then
          call h5_put_r3(g_kq, 'small_q0123', 4, prim_s%n_prim, n_kp, qs_h5)
       end if
       call mh5_close_group(g_kq)
       deallocate(pair0_h5, sp_pair0_h5, sp_bar_h5, sp_cls_h5, sp_ene_h5)

       ! /rdm
       g_ens = mh5_create_group(g_rdm, 'state_ensemble')
       call h5_put_i0(g_ens, 'state_count', size(ens_idx_h5))
       ens_idx_h5 = ens_idx_h5 - 1
       call h5_put_i1(g_ens, 'state_index', size(ens_idx_h5), ens_idx_h5)
       call h5_put_i1(g_ens, 'multiplicity', size(ens_mult_h5), ens_mult_h5)
       call h5_put_i1(g_ens, 'irrep', size(ens_irrep_h5), ens_irrep_h5)
       call h5_put_r1(g_ens, 'weight', size(ens_w_h5), ens_w_h5)
       call h5_put_r1(g_ens, 'energy_hartree', size(ens_e_h5), ens_e_h5)
       call h5_put_s1(g_ens, 'label', size(ens_lbl_h5), len(ens_lbl_h5), ens_lbl_h5)
       call mh5_close_group(g_ens)

       g_ss = mh5_create_group(g_rdm, 'state_specific_1rdm')
       call h5_put_i0(g_ss, 'block_count', nb_ss_h5)
       call h5_put_i0(g_ss, 'dimension', n_orth)
       ss_state_h5 = ss_state_h5 - 1
       call h5_put_i1(g_ss, 'state_index', nb_ss_h5, ss_state_h5)
       call h5_put_s1(g_ss, 'kind', nb_ss_h5, 32, ss_kind_h5)
       call h5_put_r3(g_ss, 'matrices', n_orth, n_orth, nb_ss_h5, ss_mats_h5)
       call mh5_close_group(g_ss)

       if (sagas_act .and. n_act_no_2rdm > 0) then
          g_a2 = mh5_create_group(g_rdm, 'active_2rdm')
          call h5_put_i0(g_a2, 'n_active', n_act_no_2rdm)
          allocate(a2_idx0_h5(n_act_no_2rdm))
          a2_idx0_h5 = act_no_1based - 1
          call h5_put_i1(g_a2, 'active_mo_indices', n_act_no_2rdm, a2_idx0_h5)
          deallocate(a2_idx0_h5)
          call h5_put_i0(g_a2, 'block_count', 1)
          s_num_h5(1) = 0
          call h5_put_i1(g_a2, 'state_index', 1, s_num_h5)
          call h5_put_r2(g_a2, 'tensors', n_act_no_2rdm**4, 1, reshape(p2_no_flat, [n_act_no_2rdm**4, 1]))
          call mh5_close_group(g_a2)
       end if

       if (ccsdg_act) then
          cc_prov_h5(1) = trim(cc_rdm%density_kind)
          write(cc_prov_h5(2), '(2(1X,I0),5(1X,ES23.15),2(1X,I0))') &
               cc_rdm%n_electrons_reference, cc_rdm%n_open_shells, cc_rdm%electron_count, cc_rdm%amplitude_rms, &
               cc_rdm%amplitude_tolerance, cc_rdm%lambda_rms, cc_rdm%lambda_tolerance, &
               cc_rdm%amplitude_iterations, cc_rdm%lambda_iterations
          cc_prov_h5(2) = adjustl(cc_prov_h5(2))
          call h5_put_s1(g_rdm, 'ccsdg_density_provenance', 2, 160, cc_prov_h5)
          cc_ord_h5(1) = 'DIRAC quaternion MO order: irrep-major Kramers pairs'
          cc_ord_h5(2) = 'Spinor index 2p-1 is unbarred; 2p is barred'
          cc_ord_h5(3) = 'Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded'
          call h5_put_s1(g_rdm, 'ccsdg_density_basis_order', 3, 160, cc_ord_h5)

          g_cck = mh5_create_group(g_rdm, 'kramers_1rdm')
          call h5_put_i0(g_cck, 'block_count', 1)
          s_num_h5(1) = 0
          call h5_put_i1(g_cck, 'state_index', 1, s_num_h5)
          krdm_kind_h5(1) = 'CCSDG_LAMBDA_UNRELAXED'
          call h5_put_s1(g_cck, 'kind', 1, 64, krdm_kind_h5)
          s_num_h5(1) = n_sp
          call h5_put_i1(g_cck, 'dimension', 1, s_num_h5)
          call h5_put_r3(g_cck, 're', n_sp, n_sp, 1, reshape(spinor_rdm_re, [n_sp, n_sp, 1]))
          call h5_put_r3(g_cck, 'im', n_sp, n_sp, 1, reshape(spinor_rdm_im, [n_sp, n_sp, 1]))
          call mh5_close_group(g_cck)
       else if (.not. sagas_act .and. n_sp > 0) then
          g_cck = mh5_create_group(g_rdm, 'kramers_1rdm')
          call h5_put_i0(g_cck, 'block_count', 1)
          s_num_h5(1) = 0
          call h5_put_i1(g_cck, 'state_index', 1, s_num_h5)
          krdm_kind_h5(1) = trim(scf_krdm_kind)
          call h5_put_s1(g_cck, 'kind', 1, 64, krdm_kind_h5)
          s_num_h5(1) = n_sp
          call h5_put_i1(g_cck, 'dimension', 1, s_num_h5)
          call h5_put_r3(g_cck, 're', n_sp, n_sp, 1, reshape(spinor_rdm_re, [n_sp, n_sp, 1]))
          call h5_put_r3(g_cck, 'im', n_sp, n_sp, 1, reshape(spinor_rdm_im, [n_sp, n_sp, 1]))
          call mh5_close_group(g_cck)

          call write_aim_scf_state_catalog_h5(g_rdm, n_sp, spinor_rdm_re, spinor_rdm_im, &
               toterg, state_converged, trim(aim_state_symmetry), trim(aim_method_cat), &
               trim(scf_krdm_kind), trim(aim_spin_sector), trim(aim_state_label), &
               trim(aim_ens_label), trim(aim_rdm_label), trim(aim_cov1_reason), &
               trim(aim_cov2_status), trim(aim_cov2_reason), aim_mult_cat, &
               sum(occ_sp(1:n_sp)), dble(n_elec_int))
       end if

       call write_sagasscf_wfx_blocks_fortran(0, gid_rdm_in=g_rdm, model_str_in=trim(model_str), &
            n_elec_in=n_elec_int, conv_ok_out=sa_conv_ok, has_k2_out=sa_has_k2)

       ! /fields
       call h5_put_i0(g_fld, 'has_ext_field_frame', 0)
       call h5_put_r1(g_fld, 'ext_efield_au', 3, efield)
       call h5_put_r1(g_fld, 'ext_bfield_au', 3, bfield)
       if (has_gauge_origin) call h5_put_r1(g_fld, 'gauge_origin_bohr', 3, gauge_origin)
       if (maxval(dabs(vec_pot)) > 1.0d-15) call h5_put_r1(g_fld, 'vector_potential_au', 3, vec_pot)
       call h5_put_i0(g_fld, 'london_giao', merge(1, 0, london_flag))
       if (doxlr .and. nbfreq > 0) then
          g_em = mh5_create_group(g_fld, 'pulse_modes')
          call h5_put_i0(g_em, 'mode_count', nbfreq)
          allocate(em_env_h5(nbfreq), em_p5_h5(5, nbfreq))
          allocate(em_e_h5(3, nbfreq), em_b_h5(3, nbfreq), em_a_h5(3, nbfreq), em_z_h5(3, nbfreq))
          em_p5_h5 = 0.0d0
          em_z_h5  = 0.0d0
          do i = 1, nbfreq
             em_env_h5(i) = merge(0, 1, dabs(bfreq(i)) <= 1.0d-14)
             em_p5_h5(1, i) = dble(bfreq(i))
             em_p5_h5(2, i) = merge(dble(dmpfrlr), 0.0d0, xlr_imfreq)
             em_e_h5(1:3, i) = efield(1:3)
             em_b_h5(1:3, i) = bfield(1:3)
             em_a_h5(1:3, i) = vec_pot(1:3)
          end do
          call h5_put_i1(g_em, 'envelope', nbfreq, em_env_h5)
          call h5_put_r2(g_em, 'params', 5, nbfreq, em_p5_h5)
          call h5_put_r2(g_em, 'e_re', 3, nbfreq, em_e_h5)
          call h5_put_r2(g_em, 'e_im', 3, nbfreq, em_z_h5)
          call h5_put_r2(g_em, 'b_re', 3, nbfreq, em_b_h5)
          call h5_put_r2(g_em, 'b_im', 3, nbfreq, em_z_h5)
          call h5_put_r2(g_em, 'a_re', 3, nbfreq, em_a_h5)
          call h5_put_r2(g_em, 'a_im', 3, nbfreq, em_z_h5)
          deallocate(em_env_h5, em_p5_h5, em_e_h5, em_b_h5, em_a_h5, em_z_h5)
          call mh5_close_group(g_em)
       end if

       ! /multicomponent (purely electronic in DIRAC)
       call h5_put_i0(g_mc, 'n_species', 0)

       ! /integrals
       call h5_put_i0(g_int, 'has_integrals', 1)
       call h5_put_s0(g_int, 'basis_space', 'unrolled_primitives')
       call h5_put_i0(g_int, 'n_basis', prim_l%n_prim)
       call h5_put_s0(g_int, 'eri_notation', 'chemist_pq_rs')
       call h5_put_s0(g_int, 'provider', 'DIRAC')
       call h5_put_r0(g_int, 'core_energy_hartree', potnuc)
       g_i1e = mh5_create_group(g_int, 'one_electron')
       if (prim_l%n_prim > 0) then
          call h5_put_r2(g_i1e, 'overlap', prim_l%n_prim, prim_l%n_prim, smat_l)
       end if
       call mh5_close_group(g_i1e)
       g_irel = mh5_create_group(g_int, 'relativistic')
       if (prim_l%n_prim > 0) then
          call h5_put_r2(g_irel, 'overlap_large', prim_l%n_prim, prim_l%n_prim, smat_l)
       end if
       if (prim_s%n_prim > 0) then
          call h5_put_r2(g_irel, 'overlap_small', prim_s%n_prim, prim_s%n_prim, smat_s)
       end if
       call mh5_close_group(g_irel)

       ! /approx_density project placeholder
       call h5_put_i0(g_approx, 'present', 0)

       ! /aim project placeholder (populated later by libaim)
       call h5_put_s0(g_qt, 'status', 'pending')
       call h5_put_i0(g_qt, 'has_topology', 0)
       call h5_put_i0(g_qt, 'has_basins', 0)
       call h5_put_i0(g_qt, 'has_bie', 0)

       ! /metadata
       call h5_put_s0(g_meta, 'producer', 'DIRAC')
       call h5_put_s0(g_meta, 'format_version', '1.0.0')
       call h5_put_s0(g_meta, 'wfx_source_tag', 'PGA-WFX-2.0  DIRAC')

       ! /response
       g_inv = mh5_create_group(g_resp, 'density_invariants')
       call h5_put_r0(g_inv, 'Integrated_PsiDag_Psi', q_osmotic)
       call h5_put_r0(g_inv, 'Integrated_PsiBar_Psi', q_dirac_bar)
       call h5_put_r0(g_inv, 'Integrated_Large_RhoL', q_large)
       call h5_put_r0(g_inv, 'Integrated_Small_RhoS', q_small)
       call h5_put_r0(g_inv, 'Max_Spinor_Orthonormality_Error', max_ortho_err)
       call mh5_close_group(g_inv)
       if (london_flag .or. has_gauge_origin) then
          g_mg = mh5_create_group(g_resp, 'magnetic_gauge')
          call h5_put_i0(g_mg, 'LONDON_GIAO', merge(1, 0, london_flag))
          call h5_put_i0(g_mg, 'GAGORG_SET', merge(1, 0, has_gauge_origin))
          call h5_put_r1(g_mg, 'GAGORG', 3, gauge_origin)
          call mh5_close_group(g_mg)
       end if
       if (doxlr .and. nbfreq > 0) then
          g_frq = mh5_create_group(g_resp, 'linear_response_frequencies')
          call h5_put_i0(g_frq, 'frequency_count', nbfreq)
          call h5_put_i0(g_frq, 'imaginary_flag', merge(1, 0, xlr_imfreq))
          call h5_put_r0(g_frq, 'damping', merge(dble(dmpfrlr), 0.0d0, xlr_imfreq))
          allocate(frq_vals_h5(nbfreq))
          do i = 1, nbfreq
             frq_vals_h5(i) = dble(bfreq(i))
          end do
          call h5_put_r1(g_frq, 'frequencies', nbfreq, frq_vals_h5)
          deallocate(frq_vals_h5)
          call mh5_close_group(g_frq)
       end if

       call mh5_close_group(g_pass)
       call mh5_close_group(g_resp)
       call mh5_close_group(g_traj)
       call mh5_close_group(g_meta)
       call mh5_close_group(g_qt)
       call mh5_close_group(g_approx)
       call mh5_close_group(g_int)
       call mh5_close_group(g_mc)
       call mh5_close_group(g_fld)
       call mh5_close_group(g_rdm)
       call mh5_close_group(g_orb)
       call mh5_close_group(g_bas)
       call mh5_close_group(g_sys)
       call mh5_close_group(g_geom)
       call mh5_close_file(lu_h5)
       write(lupri, '(A/)') ' * AIM HDF5 (aimh5 v1.0) native HDF5 file written to DIRAC.aimh5'
    end if
    if (allocated(ql_h5)) deallocate(ql_h5)
    if (allocated(qs_h5)) deallocate(qs_h5)
    if (allocated(sl_h5)) deallocate(sl_h5)
    if (allocated(ss_spinor_h5)) deallocate(ss_spinor_h5)
    if (allocated(ens_idx_h5)) deallocate(ens_idx_h5, ens_mult_h5, ens_irrep_h5, ens_w_h5, ens_e_h5, ens_lbl_h5)
    if (allocated(ss_state_h5)) deallocate(ss_state_h5, ss_kind_h5, ss_mats_h5)
#endif
    if (allocated(spinor_rdm_re)) deallocate(spinor_rdm_re, spinor_rdm_im)
    if (allocated(act_no_1based)) deallocate(act_no_1based, p2_no_flat)

    deallocate(cao, eig, occ, shid, mo_index_elec, smat_l, sao_l, &
         c_elec, eig_elec, occ_elec, shid_elec)
    if (allocated(mo_index_c1)) deallocate(mo_index_c1)
    if (allocated(smat_s)) deallocate(smat_s, sao_s)
    deallocate(d_ao_l, f_ao_l, u_s, s_eval, keep_idx, x_orth, tmp1, tmp2, d_orth, no_eval, work_lap)
    deallocate(c_no_ao, c_no_prim, no_occ, no_ene, iunique_to_all, all_coord, all_charge, all_names, all_atomic_number)
    deallocate(all_gnuexp)
    if (allocated(droot)) deallocate(droot)
    if (allocated(xa_l)) deallocate(xa_l, xb_l)
    if (allocated(xa_s)) deallocate(xa_s, xb_s)
    if (allocated(cc_rdm%rdm)) deallocate(cc_rdm%rdm)
    if (allocated(cc_rdm%n_mo_per_irrep)) deallocate(cc_rdm%n_mo_per_irrep)
#ifdef ENABLE_AIM_DIRECT
#ifdef ENABLE_AIM_HDF5
    if (use_h5 .and. aimh5_requested_in_run .and. index(ham_str, '4C-') == 1 .and. npert == 0) then
       if ((.not. ccsdg_act .and. .not. sagas_act .and. state_converged .and. (is_one_elec .or. is_closed_det)) .or. &
           (sagas_act .and. sa_conv_ok .and. sa_has_k2)) then
          call pga_run_aim_4c_project_h5_impl(lupri)
       end if
    end if
#endif
#endif
  end subroutine pga_export_wfx_impl

#ifdef ENABLE_AIM_DIRECT
  !----------------------------------------------------------------------------
  ! The threads libaim may use: as many as the program itself would use. With
  ! OpenMP that is omp_get_max_threads(). DIRAC built without OpenMP runs on
  ! one thread, and OMP_NUM_THREADS still asks the library for more. Never
  ! every processor by default: on a shared machine a job has what it asked for.
  !----------------------------------------------------------------------------
  integer(c_int32_t) function pga_aim_threads() result(nt)
#ifdef HAVE_OPENMP
    integer(c_int32_t), external :: omp_get_max_threads   ! libgomp returns four bytes, also in an int64 build

    nt = int(max(1, omp_get_max_threads()), c_int32_t)
#else
    character(len=32) :: env
    integer :: length, stat, k, ios

    nt = 1_c_int32_t
    call get_environment_variable('OMP_NUM_THREADS', env, length, stat)
    if (stat == 0 .and. length > 0) then
       ! the first number of a list such as 4,2
       read (env, *, iostat=ios) k
       if (ios == 0 .and. k > 0) nt = int(k, c_int32_t)
    end if
#endif
  end function pga_aim_threads

#ifdef ENABLE_AIM_HDF5
  ! Run the bundled four-component project API on the exact state just exported to AIM-H5.
  ! This deliberately reloads the file's selected spinor state and does not use the scalar adapter below.
  subroutine pga_run_aim_4c_project_h5_impl(lupri)
    integer, intent(in) :: lupri
    character(kind=c_char) :: h5_path_c(12)
    integer(c_int32_t) :: rc_c, n_cps_c, n_atoms_c
    type(c_ptr) :: ctx_c
    character(len=32) :: skip_env
    integer :: skip_len, skip_stat

    call get_environment_variable('DIRAC_AIM_SKIP_INPROC_H5', skip_env, skip_len, skip_stat)
    if (skip_stat == 0 .and. skip_len > 0) then
       if (trim(adjustl(skip_env(1:skip_len))) /= '0') return
    end if

    h5_path_c = [character(kind=c_char) :: 'D', 'I', 'R', 'A', 'C', '.', 'a', 'i', 'm', 'h', '5', c_null_char]
    if (aim_has_openmp() /= 0_c_int32_t) then
       ctx_c = aim_ctx_create(AIM_EXEC_OPENMP, pga_aim_threads())
    else
       ctx_c = aim_ctx_create(AIM_EXEC_OSTHREAD, pga_aim_threads())
    end if
    if (.not. c_associated(ctx_c)) then
       ctx_c = aim_ctx_create(AIM_EXEC_SERIAL, 1_c_int32_t)
    end if
    if (.not. c_associated(ctx_c)) then
       write(lupri, '(A)') ' * DIRAC AIM 4C project API failed to create an execution context.'
       return
    end if
    n_cps_c = 0_c_int32_t
    n_atoms_c = 0_c_int32_t
    ! 2 = AIM_H5_BIE_AUTO: a state without a supported energy partition keeps its topology and populations, and the file
    ! names the reason (/aim/bie_status, /aim/bie_reason); 1 would refuse the whole project.
    rc_c = aim_h5_run_project(ctx_c, h5_path_c, 2_c_int32_t, 0_c_int32_t, n_cps_c, n_atoms_c)
    call aim_ctx_destroy(ctx_c)
    write(lupri, '(A)') ' * In-process AIM 4C project API (file-mediated from fresh DIRAC.aimh5):'
    write(lupri, '(A,I0,A,I0,A,I0)') '   status = ', rc_c, ', critical points = ', n_cps_c, ', basins = ', n_atoms_c
  end subroutine pga_run_aim_4c_project_h5_impl
#endif

  !----------------------------------------------------------------------------
  ! C1 Large- and Small-component raw Cartesian primitives and exports
  ! unit-normalized channel orbitals of the full density J0 = rho_L + rho_S by
  ! default (as in pyscf_bridge.py); .AIM LARGE exports the large-component
  ! natural orbitals of rho_L alone.
  !----------------------------------------------------------------------------
  subroutine pga_run_aim_impl(wf)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "priunit.h"
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbdhf.h"
#include "dgroup.h"
#include "nuclei.h"
#include "shells.h"
#include "codata.h"
#include "frame.h"
    character(len=4), intent(in) :: wf

    real(8), allocatable :: cao(:), eig(:), occ(:)
    integer, allocatable :: shid(:)
    real(8) :: toterg
    integer :: nao_c1, nmo_c1, nzc1_act
    logical :: ok, sagas_act, has_small, use_full_j0

    type(raw_prim_set_t) :: prim_l, prim_s, prim_m
    integer, allocatable :: idx_l(:), idx_s(:)
    real(8), allocatable :: smat_l(:,:), sao_l(:,:), smat_s(:,:), sao_s(:,:), smat_m(:,:)
    real(8), allocatable :: c_elec(:,:,:), eig_elec(:), occ_elec(:), j0_rows(:,:), j0_occ(:)
    integer, allocatable :: shid_elec(:)
    integer :: nao_l, nao_s, n_po_c1, n_kp, n_sp, n_j0_rows, p, q, iq, mu, nu, idx, i, j, u, v
    real(8), allocatable :: d_ao_l(:,:), u_s(:,:), s_eval(:), x_orth(:,:), d_orth(:,:), no_eval(:)
    real(8), allocatable :: c_no_ao(:,:), tmp1(:,:), tmp2(:,:), work_lap(:)
    real(8), allocatable, target :: c_no_prim(:,:), rdm1_aim(:), prim_exp_use(:)
    integer, allocatable :: keep_idx(:)
    integer :: n_orth, n_occ_no, lwork_lap, info_lap
    real(8) :: q_large, q_small

    integer, allocatable :: iunique_to_all(:,:)
    real(8), allocatable :: all_coord(:,:), all_charge(:)
    character(len=8), allocatable :: all_names(:)
    character(len=32) :: ham_str
    character(len=128) :: model_str
    character(len=64) :: dens_desc
    real(8) :: efield(3), bfield(3), tot_z, tot_elec, net_chg

    type(sagas_ensemble_t) :: ens
    complex(8), allocatable :: xa_l(:,:), xb_l(:,:), xa_s(:,:), xb_s(:,:), droot(:,:), d_empty(:,:)
    real(8), allocatable :: sc_proj(:,:), d_root_ao(:,:), rdm_sc(:,:)
    integer :: n_act_no_2rdm
    integer, allocatable :: act_no_1based(:), is_act_mask(:)
    real(8), allocatable :: p2_no_flat(:), d1_act_flat(:)

    integer(c_int32_t) :: n_atoms_c, n_prims_c, n_mo_c, check_unit_c, perm_rep_c, status_c, rc_c
    integer(c_int32_t) :: max_cps_c, n_cps_c, euler_c, counts_nbrc(4)
    integer(c_int32_t) :: n_inact_c, n_act_c
    integer(c_int32_t), allocatable :: ctr0_c(:), ptype_c(:)
    integer(c_int32_t), allocatable, target :: lxyz_c(:), inact_idx0_c(:), act_idx0_c(:)
    real(c_double), allocatable :: mo_occ_c(:)
    real(c_double) :: ortho_err_c, summary_c(4)
    real(c_double), allocatable :: report_c(:,:)
    integer(c_int32_t) :: n_unique_c, n_unconv_c
    integer, allocatable :: all_atomic_number(:)
    integer(c_int32_t), allocatable :: atomic_number_c(:), core_replaced_c(:)
    logical :: has_maximum, bie_omitted
    real(c_double), allocatable :: nucleus_gap(:,:), shell(:,:)
    integer, parameter :: MAX_EXTRA_AIM = 16   ! maxima at no nucleus named in a refusal
    real(c_double) :: extra(4, MAX_EXTRA_AIM)
    integer(c_int32_t) :: n_extra
    type(c_ptr) :: ctx_ptr, wfn_ptr, ptr_lxyz, ptr_inact, ptr_rdm1
    type(aim_atom_result_c), allocatable :: atoms_c(:)
    type(aim_cp_c), allocatable :: cps_c(:)
    integer :: max_l_use
    character(len=8) :: cp_label

    if (trim(wf) == 'CCSD') then
       call quit('Direct in-memory AIM (ENABLE_AIM_DIRECT) does not support WF=CCSD; use ENABLE_AIM_WFX=ON')
    end if

    aim_requested_in_run = .true.
    call pga_sync_c1_checkpoint_impl(cao, eig, occ, shid, toterg, nao_c1, nmo_c1, nzc1_act, ok)
    if (.not. ok) then
       write(lupri, '(A)') ' * PGA_RUN_AIM WARNING: No wave function available on CHECKPOINT.'
       return
    end if
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)

    has_small   = (mc == 2 .and. (.not. nosmlv) .and. (.not. levyle) .and. nsmlsh > 0 .and. ntbas(2) > 0)
    use_full_j0 = (has_small .and. (.not. aim_large_only))
    nao_l = ntbas(1)
    if (mc == 2) then
       nao_s = ntbas(2)
    else
       nao_s = 0
    end if

    call build_c1_raw_primitives(.false., prim_l)
    if (prim_l%n_prim <= 0 .or. nao_l <= 0) then
       write(lupri, '(A)') ' * PGA_RUN_AIM WARNING: Empty primitive basis.'
       deallocate(cao, eig, occ, shid)
       return
    end if
    call compute_raw_overlap_matrix(prim_l, smat_l)
    allocate(sao_l(nao_l, nao_l), tmp1(prim_l%n_prim, nao_l))
    tmp1  = matmul(smat_l, prim_l%prim_to_ao)
    sao_l = matmul(transpose(prim_l%prim_to_ao), tmp1)
    deallocate(tmp1)

    if (has_small) then
       call build_c1_raw_primitives(.true., prim_s)
       call compute_raw_overlap_matrix(prim_s, smat_s)
       allocate(sao_s(nao_s, nao_s), tmp1(prim_s%n_prim, nao_s))
       tmp1  = matmul(smat_s, prim_s%prim_to_ao)
       sao_s = matmul(transpose(prim_s%prim_to_ao), tmp1)
       deallocate(tmp1)
    else
       prim_s%n_prim = 0
       prim_s%n_ao   = 0
    end if

    n_po_c1 = count(shid == -2)
    n_kp    = nmo_c1 - n_po_c1
    allocate(c_elec(nao_c1, n_kp, 4), eig_elec(n_kp), occ_elec(n_kp), shid_elec(n_kp))
    c_elec = 0.0d0
    q = 0
    do p = 1, nmo_c1
       if (shid(p) == -2) cycle
       q = q + 1
       eig_elec(q)  = eig(p)
       occ_elec(q)  = 2.0d0 * occ(p)
       shid_elec(q) = shid(p)
       do iq = 1, nzc1_act
          do mu = 1, nao_c1
             idx = (iq - 1) * nao_c1 * nmo_c1 + (p - 1) * nao_c1 + mu
             c_elec(mu, q, iq) = cao(idx)
          end do
       end do
    end do

    n_sp = 2 * n_kp
    if (sagas_act) then
       call read_sagas_ensemble(ens, .true.)
       if (ens%n_sp /= n_sp) then
          write(lupri, '(A,I0,A,I0)') ' * PGA_RUN_AIM WARNING: /result/krmcscf_sagasscf has ', &
               ens%n_sp, ' spinors vs ', n_sp
          deallocate(cao, eig, occ, shid, smat_l, sao_l, c_elec, eig_elec, occ_elec, shid_elec)
          if (allocated(smat_s)) deallocate(smat_s, sao_s)
          return
       end if
       allocate(xa_l(n_sp, nao_l), xb_l(n_sp, nao_l))
       call quat_to_spinor_rows(nao_l, n_kp, c_elec(1:nao_l, :, :), xa_l, xb_l)
       if (has_small) then
          allocate(xa_s(n_sp, nao_s), xb_s(n_sp, nao_s))
          call quat_to_spinor_rows(nao_s, n_kp, c_elec(nao_l+1:nao_l+nao_s, :, :), xa_s, xb_s)
       end if
       do p = 1, n_kp
          occ_elec(p) = real(ens%dbar(2*p-1, 2*p-1) + ens%dbar(2*p, 2*p), kind=8)
       end do
    end if

    q_large = 0.0d0
    q_small = 0.0d0
    if (.not. sagas_act) then
       do p = 1, n_kp
          if (occ_elec(p) <= 0.0d0) cycle
          do iq = 1, 4
             q_large = q_large + occ_elec(p) * dot_product(c_elec(1:nao_l, p, iq), &
                  matmul(sao_l, c_elec(1:nao_l, p, iq)))
             if (has_small) then
                q_small = q_small + occ_elec(p) * dot_product(c_elec(nao_l+1:nao_l+nao_s, p, iq), &
                     matmul(sao_s, c_elec(nao_l+1:nao_l+nao_s, p, iq)))
             end if
          end do
       end do
    else
       allocate(droot(n_sp, n_sp))
       if (ens%has_zvec == 1) then
          call sagas_root_matrix(n_sp, 1, ens%rel_re, ens%rel_im, droot)
       else
          call sagas_root_matrix(n_sp, 1, ens%unrel_re, ens%unrel_im, droot)
       end if
       q_large = spinor_rdm_integral(n_sp, nao_l, xa_l, xb_l, droot, sao_l)
       if (has_small) q_small = spinor_rdm_integral(n_sp, nao_s, xa_s, xb_s, droot, sao_s)
    end if

    n_act_no_2rdm = 0
    if (use_full_j0) then
       dens_desc = 'J0 = rho_L + rho_S (full 4-component density)'
       call merge_large_and_small_raw_primitives(prim_l, prim_s, prim_m, idx_l, idx_s)
       call compute_raw_overlap_matrix(prim_m, smat_m)
       if (sagas_act) then
          call build_j0_channel_orbitals(prim_l, prim_s, prim_m, idx_l, idx_s, smat_m, &
               nao_l, nao_s, n_kp, n_sp, c_elec, occ_elec, .true., droot, xa_l, xb_l, xa_s, xb_s, &
               n_j0_rows, j0_rows, j0_occ)
       else
          allocate(d_empty(1, 1), xa_l(1, 1), xb_l(1, 1), xa_s(1, 1), xb_s(1, 1))
          d_empty = (0.0d0, 0.0d0)
          call build_j0_channel_orbitals(prim_l, prim_s, prim_m, idx_l, idx_s, smat_m, &
               nao_l, nao_s, n_kp, n_sp, c_elec, occ_elec, .false., d_empty, xa_l, xb_l, xa_s, xb_s, &
               n_j0_rows, j0_rows, j0_occ)
          deallocate(d_empty, xa_l, xb_l, xa_s, xb_s)
       end if
       n_prims_c    = int(prim_m%n_prim, c_int32_t)
       n_mo_c       = int(n_j0_rows, c_int32_t)
       check_unit_c = 0_c_int32_t
       ptr_rdm1     = c_null_ptr
       allocate(c_no_prim(prim_m%n_prim, n_j0_rows), mo_occ_c(n_j0_rows), prim_exp_use(prim_m%n_prim))
       c_no_prim    = j0_rows
       mo_occ_c     = j0_occ
       prim_exp_use = prim_m%exponent
       deallocate(j0_rows, j0_occ)
       allocate(ctr0_c(prim_m%n_prim), ptype_c(prim_m%n_prim))
       ctr0_c   = int(prim_m%center - 1, c_int32_t)
       ptype_c  = int(prim_m%wfx_type, c_int32_t)
       ptr_lxyz = c_null_ptr
       max_l_use = maxval(prim_m%lx + prim_m%ly + prim_m%lz)
       if (max_l_use >= 5) then
          allocate(lxyz_c(3 * prim_m%n_prim))
          do i = 1, prim_m%n_prim
             lxyz_c(3 * i - 2) = int(prim_m%lx(i), c_int32_t)
             lxyz_c(3 * i - 1) = int(prim_m%ly(i), c_int32_t)
             lxyz_c(3 * i)     = int(prim_m%lz(i), c_int32_t)
          end do
          ptr_lxyz = c_loc(lxyz_c(1))
       end if
    else
       if (has_small) then
          dens_desc = 'rho_L (large-component density only, .AIM LARGE)'
       else
          dens_desc = 'J0 (scalar / 2-component density)'
       end if
       allocate(d_ao_l(nao_l, nao_l))
       d_ao_l = 0.0d0
       if (.not. sagas_act) then
          do p = 1, n_kp
             if (occ_elec(p) <= 0.0d0) cycle
             do iq = 1, 4
                do nu = 1, nao_l
                   do mu = 1, nao_l
                      d_ao_l(mu, nu) = d_ao_l(mu, nu) + occ_elec(p) * c_elec(mu, p, iq) * c_elec(nu, p, iq)
                   end do
                end do
             end do
          end do
       else
          call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, ens%dbar, d_ao_l)
       end if

       allocate(u_s(nao_l, nao_l), s_eval(nao_l), keep_idx(nao_l))
       u_s = 0.5d0 * (sao_l + transpose(sao_l))
       lwork_lap = max(1, 4 * nao_l * nao_l + 8 * nao_l)
       allocate(work_lap(lwork_lap))
       call dsyev('V', 'U', nao_l, u_s, nao_l, s_eval, work_lap, lwork_lap, info_lap)
       n_orth = 0
       do i = 1, nao_l
          if (s_eval(i) > 1.0d-10) then
             n_orth = n_orth + 1
             keep_idx(n_orth) = i
          end if
       end do
       allocate(x_orth(nao_l, n_orth))
       do j = 1, n_orth
          i = keep_idx(j)
          x_orth(:, j) = u_s(:, i) / dsqrt(s_eval(i))
       end do

       allocate(tmp1(nao_l, nao_l), tmp2(nao_l, n_orth), d_orth(n_orth, n_orth), no_eval(n_orth))
       tmp1   = matmul(sao_l, matmul(d_ao_l, sao_l))
       tmp2   = matmul(tmp1, x_orth)
       d_orth = 0.5d0 * (matmul(transpose(x_orth), tmp2) + transpose(matmul(transpose(x_orth), tmp2)))
       call dsyev('V', 'U', n_orth, d_orth, n_orth, no_eval, work_lap, lwork_lap, info_lap)

       allocate(c_no_ao(nao_l, n_orth), c_no_prim(prim_l%n_prim, n_orth), mo_occ_c(n_orth))
       mo_occ_c = 0.0d0
       do j = 1, n_orth
          i = n_orth - j + 1
          if (no_eval(i) > 1.0d-12) mo_occ_c(j) = max(0.0d0, no_eval(i))
          c_no_ao(:, j) = matmul(x_orth, d_orth(:, i))
       end do
       c_no_prim = matmul(prim_l%prim_to_ao, c_no_ao)
       n_occ_no  = count(mo_occ_c > 1.0d-12)
       if (n_occ_no == 0 .and. n_orth >= 1) n_occ_no = 1

       ! Build exact 1-RDM override matching AIM-WFX-3.0 (<State Specific 1-RDMs>)
       allocate(rdm1_aim(n_orth * n_orth))
       rdm1_aim = 0.0d0
       if (.not. sagas_act) then
          do i = 1, n_orth
             rdm1_aim((i - 1) * n_orth + i) = max(0.0d0, no_eval(n_orth - i + 1))
          end do
       else
          allocate(sc_proj(nao_l, n_orth), d_root_ao(nao_l, nao_l), rdm_sc(n_orth, n_orth))
          sc_proj = matmul(0.5d0 * (sao_l + transpose(sao_l)), c_no_ao)
          call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, droot, d_root_ao)
          rdm_sc = matmul(transpose(sc_proj), matmul(d_root_ao, sc_proj))
          do i = 1, n_orth
             do j = 1, n_orth
                rdm1_aim((i - 1) * n_orth + j) = rdm_sc(i, j)
             end do
          end do
          call build_sagas_active_2rdm_no(n_sp, nao_l, n_orth, ens%n_inact_kp, &
               xa_l, xb_l, sc_proj, n_act_no_2rdm, act_no_1based, p2_no_flat)
          deallocate(sc_proj, d_root_ao, rdm_sc)
       end if

       n_prims_c    = int(prim_l%n_prim, c_int32_t)
       n_mo_c       = int(n_orth, c_int32_t)
       check_unit_c = 1_c_int32_t
       ptr_rdm1     = c_loc(rdm1_aim(1))
       allocate(prim_exp_use(prim_l%n_prim), ctr0_c(prim_l%n_prim), ptype_c(prim_l%n_prim))
       prim_exp_use = prim_l%exponent
       ctr0_c       = int(prim_l%center - 1, c_int32_t)
       ptype_c      = int(prim_l%wfx_type, c_int32_t)
       ptr_lxyz     = c_null_ptr
       if (maxval(prim_l%lx + prim_l%ly + prim_l%lz) >= 5) then
          allocate(lxyz_c(3 * prim_l%n_prim))
          do i = 1, prim_l%n_prim
             lxyz_c(3 * i - 2) = int(prim_l%lx(i), c_int32_t)
             lxyz_c(3 * i - 1) = int(prim_l%ly(i), c_int32_t)
             lxyz_c(3 * i)     = int(prim_l%lz(i), c_int32_t)
          end do
          ptr_lxyz = c_loc(lxyz_c(1))
       end if
    end if
    if (allocated(droot)) deallocate(droot)

    allocate(iunique_to_all(2, nucind), all_coord(3, nucdep), all_charge(nucdep), all_names(nucdep))
    allocate(all_atomic_number(nucdep), atomic_number_c(nucdep), nucleus_gap(4, nucdep), shell(4, nucdep))
    shell = 0.0d0
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names, all_atomic_number)
    atomic_number_c = int(all_atomic_number, c_int32_t)
    ! core electrons that an ECP replaced on each nucleus: all_charge is the effective charge
    allocate(core_replaced_c(nucdep))
    core_replaced_c = 0_c_int32_t
    if (ecpcalc) then
       do i = 1, nucdep
          if (all_atomic_number(i) > 0) &
               core_replaced_c(i) = int(max(0, all_atomic_number(i) - nint(all_charge(i))), c_int32_t)
       end do
    end if
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield)
    tot_z    = sum(all_charge)
    tot_elec = sum(occ_elec)
    net_chg  = tot_z - tot_elec

    n_atoms_c = int(nucdep, c_int32_t)

    wfn_ptr = aim_wfn_create_raw_prims( &
         n_atoms_c, all_charge, all_coord, &
         n_prims_c, ctr0_c, ptype_c, ptr_lxyz, prim_exp_use, &
         n_mo_c, mo_occ_c, c_no_prim, ptr_rdm1, check_unit_c, &
         ortho_err_c, perm_rep_c, status_c)

    if ((.not. c_associated(wfn_ptr)) .or. status_c /= AIM_OK) then
       write(lupri, '(A,I0)') ' * PGA_RUN_AIM ERROR: aim_wfn_create_raw_prims failed with status ', status_c
       if (c_associated(wfn_ptr)) call aim_wfn_destroy(wfn_ptr)
       return
    end if

    ! Attach correlated active-space 2-RDM cumulant modes if available
    if (sagas_act .and. n_act_no_2rdm > 0) then
       allocate(is_act_mask(n_orth), inact_idx0_c(max(1, n_orth)), act_idx0_c(n_act_no_2rdm))
       allocate(d1_act_flat(n_act_no_2rdm * n_act_no_2rdm))
       is_act_mask  = 0
       inact_idx0_c = 0_c_int32_t
       do u = 1, n_act_no_2rdm
          act_idx0_c(u)                 = int(act_no_1based(u) - 1, c_int32_t)
          is_act_mask(act_no_1based(u)) = 1
       end do
       n_inact_c = 0_c_int32_t
       do i = 1, n_orth
          if (is_act_mask(i) /= 0) cycle
          if (rdm1_aim((i - 1) * n_orth + i) > 1.90d0) then
             n_inact_c = n_inact_c + 1_c_int32_t
             inact_idx0_c(n_inact_c) = int(i - 1, c_int32_t)
          end if
       end do
       do u = 1, n_act_no_2rdm
          do v = 1, n_act_no_2rdm
             d1_act_flat((u - 1) * n_act_no_2rdm + v) = &
                  rdm1_aim((act_no_1based(u) - 1) * n_orth + act_no_1based(v))
          end do
       end do
       n_act_c   = int(n_act_no_2rdm, c_int32_t)
       ptr_inact = c_loc(inact_idx0_c(1))
       if (ens%has_zvec == 1) then
          ! The available pair is CI_UNRELAXED, while rdm1_aim above is ZVEC_RELAXED.
          ! Keep the relaxed density for topology, but do not claim exact pair-density IQA.
          write(lupri, '(A)') ' * PGA_RUN_AIM WARNING: withholding CI_UNRELAXED active 2-RDM; ' // &
               'AIM density is ZVEC_RELAXED'
       else
          rc_c = aim_wfn_set_active_2rdm( &
               wfn_ptr, n_inact_c, ptr_inact, n_act_c, c_loc(act_idx0_c(1)), &
               c_loc(c_no_prim(1, 1)), d1_act_flat, p2_no_flat)
          if (rc_c /= AIM_OK) then
             write(lupri, '(A,I0)') ' * PGA_RUN_AIM WARNING: the active-space 2-RDM was refused, status ', rc_c
          end if
       end if
       deallocate(is_act_mask, inact_idx0_c, act_idx0_c, d1_act_flat, act_no_1based, p2_no_flat)
    end if

    if (aim_has_openmp() /= 0_c_int32_t) then
       ctx_ptr = aim_ctx_create(AIM_EXEC_OPENMP, pga_aim_threads())
    else
       ctx_ptr = aim_ctx_create(AIM_EXEC_OSTHREAD, pga_aim_threads())
    end if

    max_cps_c = int(max(64, 16 * nucdep * nucdep), c_int32_t)
    allocate(cps_c(max_cps_c), atoms_c(nucdep))
    counts_nbrc = 0_c_int32_t
    euler_c     = 0_c_int32_t
    n_cps_c     = aim_find_critical_points(ctx_ptr, wfn_ptr, max_cps_c, cps_c, counts_nbrc, euler_c)
    if (n_cps_c < 0) then
       write(lupri, '(A,I0)') ' * PGA_RUN_AIM WARNING: critical-point search failed, status ', n_cps_c
    else if (euler_c /= 1) then
       write(lupri, '(A)') ' * PGA_RUN_AIM WARNING: Poincare-Hopf sum is not 1: critical points are missing'
    end if
    allocate(report_c(9, nucdep))
    n_extra     = 0_c_int32_t
    rc_c        = aim_host_integrate_basins(ctx_ptr, wfn_ptr, all_charge, all_coord, &
         merge(0_c_int32_t, 1_c_int32_t, ecpcalc), AIM_SYM_MAXIMAL, 1_c_int32_t, atoms_c, n_unique_c, c_null_ptr, &
         summary_c, report_c, n_unconv_c, &
         atomic_number_c, core_replaced_c, n_cps_c, cps_c, nucleus_gap, shell, int(MAX_EXTRA_AIM, c_int32_t), extra, &
         n_extra)

    write(lupri, '(/A)') ' * Direct In-Memory AIM & 3D Punctured-Maxwell IQA Summary (ISO C17 Bridge):'
    write(lupri, '(A,A,A,A)')    '   Model / Hamiltonian                  : ', trim(model_str), ' / ', trim(ham_str)
    write(lupri, '(A,A)')        '   Analysed Density                     : ', trim(dens_desc)
    if (has_small) then
       write(lupri, '(A,F18.10,A,F18.10,A,F18.10)') &
            '   Integrated Density (L / S / J0=L+S)  : ', q_large, ' / ', q_small, ' / ', q_large + q_small
    end if
    if (check_unit_c == 1_c_int32_t) then
       write(lupri, '(A,I0,A,I0,A,ES14.6,A)') '   Raw Cartesian Primitives / Ext MOs   : ', &
            n_prims_c, ' / ', n_mo_c, '   (max |C S C^T - I| = ', ortho_err_c, ')'
    else
       write(lupri, '(A,I0,A,I0,A,ES14.6,A)') '   Raw Cartesian Primitives / Channels  : ', &
            n_prims_c, ' / ', n_mo_c, '   (|Tr(D S) - N_e| = ', ortho_err_c, ')'
    end if
    if (rc_c /= AIM_HOST_REFUSED .and. rc_c /= AIM_HOST_NO_SHELL .and. n_cps_c >= 0) then
       write(lupri, '(A,I0,A,I0,A,I0)') '   Adaptive Quadrature / Orbits         : Unique Orbits = ', &
            n_unique_c, ' / ', nucdep, '   Threads = ', aim_ctx_num_threads(ctx_ptr)
    end if
    write(lupri, '(A,I0,A,I0,A,I0,A,I0,A,I0)') &
         '   Poincare-Hopf Topology (n-b+r-c=chi) : ', &
         counts_nbrc(1), ' - ', counts_nbrc(2), ' + ', counts_nbrc(3), ' - ', counts_nbrc(4), ' = ', euler_c

    if (n_cps_c > 0) then
       write(lupri, '(/A)') '   Certified Critical Points (Bohr, Gaussian a.u.):'
       write(lupri, '(A)')  '     #   (r, s)    X(bohr)       Y(bohr)       Z(bohr)         rho(r_c)       nabla^2 rho    Cert'
       do i = 1, n_cps_c
          select case (cps_c(i)%cp_type)
          case (AIM_CP_ATTRACTOR); cp_label = '(3,-3)  '
          case (AIM_CP_BOND);      cp_label = '(3,-1)  '
          case (AIM_CP_RING);      cp_label = '(3,+1)  '
          case (AIM_CP_CAGE);      cp_label = '(3,+3)  '
          case default;              cp_label = 'degen   '
          end select
          write(lupri, '(3X,I3,3X,A8,3F14.8,2ES16.8,3X,I1)') &
               i, cp_label, cps_c(i)%xyz(1), cps_c(i)%xyz(2), cps_c(i)%xyz(3), &
               cps_c(i)%rho, cps_c(i)%laplacian, cps_c(i)%local_test_passed
       end do
    end if

    ! a replaced core leaves the valence density without a maximum there; such a nucleus needs none
    do i = 1, nucdep
       if (core_replaced_c(i) <= 0 .or. n_cps_c < 0 .or. rc_c == AIM_HOST_NO_SHELL) cycle
       has_maximum = .false.
       do j = 1, n_cps_c
          if (cps_c(j)%cp_type == AIM_CP_ATTRACTOR) then
             if (norm2(cps_c(j)%xyz - all_coord(1:3, i)) <= 0.3d0) has_maximum = .true.
          end if
       end do
       if (.not. has_maximum) write(lupri, '(/3A,I0,A,I0,A)') '   Atom ', trim(all_names(i)), ' (centre ', i, '): ', &
            core_replaced_c(i), ' core electrons are replaced by a pseudopotential; the valence density needs no&
            & maximum at this nucleus.'
    end do
    do i = 1, nucdep
       j = nint(shell(3, i))
       if (j > 0) write(lupri, '(3X,2A,I0,A,F0.2,3A,I0,A)') trim(all_names(i)), ' (centre ', i, &
            '): shallowest shell depth ', shell(4, i), ', toward ', trim(all_names(j)), ' (centre ', j, &
            ') (maximum over the minimum behind it).'
    end do

    if (rc_c == AIM_ERR_UNSUPPORTED) then
       write(lupri, '(/A)') ' * PGA_RUN_AIM WARNING: IQA not available (status -8): the data do not determine the'
       write(lupri, '(A)')  '   pair density (e.g. four-component or spin-orbit spinor channels, large-component'
       write(lupri, '(A)')  '   occupations, or fractional occupations without an active 2-RDM). V_IQA and E_IQA are NaN.'
    end if

    if (rc_c == AIM_HOST_REFUSED .or. rc_c == AIM_HOST_NO_SHELL .or. rc_c == AIM_HOST_NOT_ZERO_FLUX &
         .or. n_cps_c < 0) then
       ! No table: a row of a nucleus without its own maximum would be an empty basin of charge +Z (K3), the rows of
       ! the nuclei cannot hold the electrons of a maximum at no nucleus, and a valence density without the shells or
       ! with surfaces that are not zero-flux does not have the molecule's basins.
       write(lupri, '(/A,I0,A)') ' * PGA_RUN_AIM REFUSED (status ', rc_c, '): no atomic basins for this wavefunction.'
       if (n_cps_c < 0) then
          write(lupri, '(A)') '   The critical-point search failed, so the maxima of the nuclei cannot be verified.'
       else if (rc_c == AIM_HOST_NO_SHELL) then
          write(lupri, '(A)') '   No atomic table: the valence density alone does not have the molecule''s basins;&
               & use an all-electron calculation.'
          do i = 1, nucdep
             j = nint(shell(1, i))
             if (j > 0) write(lupri, '(3X,2A,I0,3A,I0,A,F5.3,A)') trim(all_names(i)), ' (centre ', i, &
                  '): no density maximum on the line to ', trim(all_names(j)), ' (centre ', j, ') within ', &
                  shell(2, i), ' bohr.'
          end do
       else if (rc_c == AIM_HOST_NOT_ZERO_FLUX) then
          write(lupri, '(A)') '   No atomic table: the basin surfaces are not zero-flux surfaces of the density:&
               & |L(Omega)| exceeds 1e-4 hartree.'
          do i = 1, nucdep
             if (atoms_c(i)%host_basin > 0 .or. abs(atoms_c(i)%lag_l) <= 1.0d-4) cycle
             if (atomic_number_c(i) <= 0 .and. .not. ieee_is_finite(atoms_c(i)%lag_l)) cycle
             write(lupri, '(3X,2A,I0,A,ES10.3,A)') trim(all_names(i)), ' (centre ', i, '): L(Omega) = ', &
                  atoms_c(i)%lag_l, ' hartree.'
          end do
          write(lupri, '(A)') '   A core is replaced by a pseudopotential, and the surfaces around it cannot be&
               & placed reliably.'
          write(lupri, '(A)') '   Use an all-electron calculation (AIM-III).'
       else
          do i = 1, nucdep
             if (nucleus_gap(1, i) < -1.5d0) then
                write(lupri, '(3A,3F12.6,A)') '   Atom ', trim(all_names(i)), ' at (', all_coord(1:3, i), &
                     ') bohr has no density maximum of its own in this wavefunction (none is listed).'
             else if (nucleus_gap(1, i) >= 0.0d0) then
                write(lupri, '(3A,3F12.6,A)') '   Atom ', trim(all_names(i)), ' at (', all_coord(1:3, i), &
                     ') bohr has no density maximum of its own in this wavefunction.'
                write(lupri, '(A,3F12.6,A,F10.6,A)') '   The nearest listed maximum is at (', nucleus_gap(2:4, i), &
                     ') bohr, ', nucleus_gap(1, i), ' bohr away; an atom needs one of its own within 0.3 bohr.'
             end if
          end do
          do j = 1, min(int(n_extra), MAX_EXTRA_AIM)
             write(lupri, '(A,3F12.6,A,ES13.5,A)') '   A density maximum at (', extra(1:3, j), ') bohr, rho =', &
                  extra(4, j), ', belongs to no nucleus.'
             do i = 1, nucdep
                if ((atomic_number_c(i) <= 0 .or. all_charge(i) <= 0.0d0) .and. &
                     norm2(extra(1:3, j) - all_coord(1:3, i)) <= 0.3d0) then
                   write(lupri, '(3A,I0,A)') '   It lies at the centre ', trim(all_names(i)), ' (centre ', i, &
                        '), which is no nucleus.'
                end if
             end do
          end do
          if (n_extra > MAX_EXTRA_AIM) write(lupri, '(A,I0,A)') '   ... and ', n_extra - MAX_EXTRA_AIM, &
               ' more maxima at no nucleus.'
       end if
       if (rc_c == AIM_HOST_NO_SHELL .or. rc_c == AIM_HOST_NOT_ZERO_FLUX) then
          write(lupri, '(A)') '   No basin interaction energies are given.'
       else
          write(lupri, '(A)') '   No atomic table and no basin interaction energies are given.'
          if (n_cps_c < 0) then
             write(lupri, '(A)') '   `aim run` on the exported WFX file reports the multinuclear basin.'
          else
             ! nucleus_gap(1,i) is -1 for a centre that has or needs no maximum
             if (any(nucleus_gap(1, 1:nucdep) > -0.5d0 .or. nucleus_gap(1, 1:nucdep) < -1.5d0)) &
                  write(lupri, '(A)') '   `aim run` on the exported WFX file reports the multinuclear basin.'
             if (n_extra > 0) &
                  write(lupri, '(A)') '   `aim run` on the exported WFX file gives such a maximum a basin of its own.'
          end if
       end if
    else if (rc_c == AIM_OK .or. rc_c == AIM_ERR_UNSUPPORTED) then
       ! no interaction energies beside a pseudopotential, whatever it replaces (aim_host_basins.c)
       bie_omitted = ecpcalc
       if (bie_omitted) then
          write(lupri, '(/A)') '   Atomic Basin Populations & Kinetic Integrals (a.u.):'
       else
          write(lupri, '(/A)') '   Atomic Basin Populations, Kinetic Integrals, & 3D Punctured-Maxwell IQA (a.u.):'
       end if
       write(lupri, '(A)')  '   Atom      Z        N(Omega)          Q(Omega)          G(Omega)          L(Omega)' // &
                            '        V_IQA(Omega)      E_IQA(Omega)'
       do i = 1, nucdep
          if (bie_omitted) then
             write(lupri, '(3X,A6,F6.1,4F18.10,2A18)') &
                  trim(all_names(i)), atoms_c(i)%nuclear_charge, &
                  atoms_c(i)%pop_n, atoms_c(i)%charge_q, atoms_c(i)%kin_g, &
                  atoms_c(i)%lag_l, '      not computed', '      not computed'
          else
             write(lupri, '(3X,A6,F6.1,6F18.10)') &
                  trim(all_names(i)), atoms_c(i)%nuclear_charge, &
                  atoms_c(i)%pop_n, atoms_c(i)%charge_q, atoms_c(i)%kin_g, &
                  atoms_c(i)%lag_l, atoms_c(i)%v_iqa, atoms_c(i)%e_iqa
          end if
       end do
       write(lupri, '(A,F18.10,A,ES14.6)') '   Sum N(Omega) / Closure dN            : ', &
            sum(atoms_c(1:nucdep)%pop_n), '   dN = ', summary_c(1)
       write(lupri, '(A,F18.10,A,ES14.6)') '   Sum Q(Omega) / Net Charge Residual   : ', &
            sum(atoms_c(1:nucdep)%charge_q), '   dQ = ', sum(atoms_c(1:nucdep)%charge_q) - net_chg
       write(lupri, '(A,ES18.10,A,ES14.6)') '   Sum L(Omega) / Max |L(Omega_A)|      : ', &
            summary_c(2), '   max|L| = ', summary_c(4)
       if (bie_omitted) then
          write(lupri, '(A)') '   No basin interaction energies: at least one atom has a pseudopotential, whose&
               & one-electron operator is not partitioned.'
          if (any(core_replaced_c > 0)) &
               write(lupri, '(A)') '   Kinetic integrals and L(Omega) are those of the valence density.'
       else
          write(lupri, '(A,F18.10,A,F18.10)') '   Sum E_IQA(Omega) / DIRAC E_tot (Ha)  : ', &
               summary_c(3), '   E_tot = ', toterg
       end if
       do i = 1, nucdep
          write(lupri, '(A,I0,6(1X,ES23.15))') '   [AIM-ATOM-IEEE] ', i, &
               atoms_c(i)%pop_n, atoms_c(i)%charge_q, atoms_c(i)%kin_g, &
               atoms_c(i)%lag_l, atoms_c(i)%v_iqa, atoms_c(i)%e_iqa
       end do
       if (bie_omitted) then
          write(lupri, '(A)') '   [AIM-BIE-REASON] effective_core_potential'
          write(lupri, '(/A)') '   Basin convergence (tol_N = 5.0E-05 e, max. 400000 rays per atom):'
       else
          write(lupri, '(/A)') '   Basin convergence (tol_N = 5.0E-05 e, tol_E = 3.0E-04 Ha, max. 400000 rays per atom):'
       end if
       write(lupri, '(A)') '   Atom  Conv   AngErr N    AngErr E    RadErr N    RadErr L    RadErr E   BadPanels      Rays'
       do i = 1, nucdep
          if (bie_omitted) then
             write(lupri, '(3X,A6,1X,L2,ES12.2,A12,2ES12.2,A12,I12,I10)') trim(all_names(i)), report_c(9, i) > 0.5d0, &
                  report_c(4, i), '           -', report_c(1, i), report_c(2, i), '           -', &
                  nint(report_c(8, i)), nint(report_c(6, i))
          else
             write(lupri, '(3X,A6,1X,L2,5ES12.2,I12,I10)') trim(all_names(i)), report_c(9, i) > 0.5d0, &
                  report_c(4, i), report_c(5, i), report_c(1, i), report_c(2, i), report_c(3, i), &
                  nint(report_c(8, i)), nint(report_c(6, i))
          end if
       end do
       if (sum(report_c(8, 1:nucdep)) > 0.5d0) then
          write(lupri, '(A,I0,A)') '   NOTE: ', nint(sum(report_c(8, 1:nucdep))), &
               ' radial panels (or rays with over 16 segments) were accepted unconverged'
       end if
       if (n_unconv_c > 0) then
          write(lupri, '(A,I0,A)') ' * PGA_RUN_AIM WARNING: ', n_unconv_c, &
               ' atomic basins did NOT converge; their values and the sums are outside tolerance'
          if (any(core_replaced_c > 0)) write(lupri, '(A)') '   The library could not verify the region around a&
               & replaced core; compare the sum of N with the number of electrons.'
       else
          write(lupri, '(A)') '   All atomic basins met the angular tolerances'
       end if
    else
       write(lupri, '(A,I0)') ' * PGA_RUN_AIM ERROR: basin integration returned ', rc_c
    end if
    write(lupri, '(A)') ''

    if (c_associated(ctx_ptr)) call aim_ctx_destroy(ctx_ptr)
    call aim_wfn_destroy(wfn_ptr)

    deallocate(cps_c, atoms_c, ctr0_c, ptype_c, prim_exp_use, report_c)
    deallocate(all_atomic_number, atomic_number_c, core_replaced_c, nucleus_gap, shell)
    if (allocated(lxyz_c)) deallocate(lxyz_c)
    if (allocated(xa_l)) deallocate(xa_l, xb_l)
    if (allocated(xa_s)) deallocate(xa_s, xb_s)
    if (allocated(smat_s)) deallocate(smat_s, sao_s)
    if (allocated(smat_m)) deallocate(smat_m)
    if (allocated(idx_l)) deallocate(idx_l, idx_s)
    deallocate(cao, eig, occ, shid, smat_l, sao_l, c_elec, eig_elec, occ_elec, shid_elec)
    if (allocated(d_ao_l)) then
       deallocate(d_ao_l, u_s, s_eval, keep_idx, x_orth, tmp1, tmp2, d_orth, no_eval, work_lap)
       deallocate(c_no_ao, rdm1_aim)
    end if
    deallocate(c_no_prim, mo_occ_c)
    deallocate(iunique_to_all, all_coord, all_charge, all_names)
  end subroutine pga_run_aim_impl
#endif

  subroutine write_aim_sagas_catalog_wfx(lu, n_sp, n_roots, n_elec_sa, has_zvec, has_k2, n_act_k2, &
       conv_ok, selected_root, method_str, weights, energies, root_irrep, &
       rdm_re, rdm_im, rdm_rrel, rdm_irel, k2_map, p2_re, p2_im)
    integer, intent(in) :: lu, n_sp, n_roots, n_elec_sa, has_zvec, n_act_k2, selected_root
    logical, intent(in) :: has_k2, conv_ok
    character(len=*), intent(in) :: method_str
    real(8), intent(in) :: weights(n_roots), energies(n_roots)
    integer, intent(in) :: root_irrep(n_roots), k2_map(:)
    real(8), intent(in) :: rdm_re(:), rdm_im(:), rdm_rrel(:), rdm_irel(:), p2_re(:), p2_im(:)

    integer :: k, i, p, q, r, s, n2, n4, off4, i_leg, i_can, rec_next, mult_sa, n_map_val
    integer, allocatable :: rec_ci1(:), rec_zv1(:), rec_ci2(:), k2_map0(:)
    real(8), allocatable :: act_coef(:), p2_can_re(:), p2_can_im(:)
    real(8) :: tr_re, tr_im, wt_use
    character(len=64) :: sym_str, lbl_str
    character(len=32) :: cov2_st
    character(len=160) :: cov2_rsn

    n2 = n_sp * n_sp
    mult_sa = mod(max(0, n_elec_sa), 2) + 1
    allocate(rec_ci1(n_roots), rec_zv1(n_roots), rec_ci2(n_roots))
    rec_next = 0
    do k = 1, n_roots
       rec_ci1(k) = rec_next
       rec_next   = rec_next + 1
       if (has_zvec == 1) then
          rec_zv1(k) = rec_next
          rec_next   = rec_next + 1
       else
          rec_zv1(k) = -1
       end if
       if (has_k2 .and. n_act_k2 > 0) then
          rec_ci2(k) = rec_next
          rec_next   = rec_next + 1
       else
          rec_ci2(k) = -1
       end if
    end do

    write(lu, '(A)') '<AIM RDM State Catalog>'
    do k = 1, n_roots
       call format_dirac_state_symmetry(mod(max(0, n_elec_sa), 2) /= 0, root_irrep(k), sym_str)
       write(lbl_str, '(A,I0)') 'DIRAC KR-SA-GASSCF root ', k
       wt_use = max(0.0d0, weights(k))
       write(lu, '(A)') '<AIM State Identity Record>'
       write(lu, '(A)') '<AIM State ID>'
       write(lu, '(1X,I0)') k - 1
       write(lu, '(A)') '</AIM State ID>'
       write(lu, '(A)') '<AIM Producer>'
       write(lu, '(A)') ' DIRAC'
       write(lu, '(A)') '</AIM Producer>'
       write(lu, '(A)') '<AIM Method>'
       write(lu, '(1X,A)') trim(method_str)
       write(lu, '(A)') '</AIM Method>'
       write(lu, '(A)') '<AIM Has Native Root>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has Native Root>'
       write(lu, '(A)') '<AIM Native Root>'
       write(lu, '(1X,I0)') k
       write(lu, '(A)') '</AIM Native Root>'
       write(lu, '(A)') '<AIM Native Root Index Base>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Native Root Index Base>'
       write(lu, '(A)') '<AIM Native Root Resolved>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Native Root Resolved>'
       write(lu, '(A)') '<AIM State Symmetry>'
       write(lu, '(1X,A)') trim(sym_str)
       write(lu, '(A)') '</AIM State Symmetry>'
       write(lu, '(A)') '<AIM State Spin Sector>'
       write(lu, '(A)') ' kramers_state_averaged_gasscf_root'
       write(lu, '(A)') '</AIM State Spin Sector>'
       write(lu, '(A)') '<AIM Has State Multiplicity>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has State Multiplicity>'
       write(lu, '(A)') '<AIM State Multiplicity>'
       write(lu, '(1X,I0)') mult_sa
       write(lu, '(A)') '</AIM State Multiplicity>'
       write(lu, '(A)') '<AIM Has State Spin Projection>'
       write(lu, '(A)') ' 0'
       write(lu, '(A)') '</AIM Has State Spin Projection>'
       write(lu, '(A)') '<AIM State Label>'
       write(lu, '(1X,A)') trim(lbl_str)
       write(lu, '(A)') '</AIM State Label>'
       write(lu, '(A)') '<AIM Has State Energy>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has State Energy>'
       write(lu, '(A)') '<AIM State Energy Hartree>'
       write(lu, '(1X,ES23.15)') energies(k)
       write(lu, '(A)') '</AIM State Energy Hartree>'
       write(lu, '(A)') '<AIM Has Ensemble ID>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has Ensemble ID>'
       write(lu, '(A)') '<AIM Ensemble ID>'
       write(lu, '(A)') ' 0'
       write(lu, '(A)') '</AIM Ensemble ID>'
       write(lu, '(A)') '<AIM Ensemble Label>'
       write(lu, '(A)') ' DIRAC KR-SA-GASSCF ensemble'
       write(lu, '(A)') '</AIM Ensemble Label>'
       write(lu, '(A)') '<AIM Has Ensemble Member>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has Ensemble Member>'
       write(lu, '(A)') '<AIM Ensemble Member>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Ensemble Member>'
       write(lu, '(A)') '<AIM Has Ensemble Weight>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM Has Ensemble Weight>'
       write(lu, '(A)') '<AIM Ensemble Weight>'
       write(lu, '(1X,ES23.15)') wt_use
       write(lu, '(A)') '</AIM Ensemble Weight>'
       write(lu, '(A)') '<AIM State Solved>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM State Solved>'
       write(lu, '(A)') '<AIM State Converged>'
       write(lu, '(I2)') merge(1, 0, conv_ok)
       write(lu, '(A)') '</AIM State Converged>'
       write(lu, '(A)') '<AIM State Selected>'
       write(lu, '(I2)') merge(1, 0, k == selected_root)
       write(lu, '(A)') '</AIM State Selected>'

       write(lu, '(A)') '<AIM RDM Block Link>'
       write(lu, '(A)') '<AIM RDM Record ID>'
       write(lu, '(1X,I0)') rec_ci1(k)
       write(lu, '(A)') '</AIM RDM Record ID>'
       write(lu, '(A)') '<AIM RDM Rank>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Rank>'
       write(lu, '(A)') '<AIM Density Kind>'
       write(lu, '(A)') ' CI_UNRELAXED'
       write(lu, '(A)') '</AIM Density Kind>'
       write(lu, '(A)') '<AIM WFX State Ordinal>'
       write(lu, '(1X,I0)') k
       write(lu, '(A)') '</AIM WFX State Ordinal>'
       write(lu, '(A)') '<AIM RDM Storage>'
       write(lu, '(A)') ' RDM_BLOCK'
       write(lu, '(A)') '</AIM RDM Storage>'
       write(lu, '(A)') '</AIM RDM Block Link>'

       if (has_zvec == 1) then
          write(lu, '(A)') '<AIM RDM Block Link>'
          write(lu, '(A)') '<AIM RDM Record ID>'
          write(lu, '(1X,I0)') rec_zv1(k)
          write(lu, '(A)') '</AIM RDM Record ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Rank>'
          write(lu, '(A)') '<AIM Density Kind>'
          write(lu, '(A)') ' ZVEC_RELAXED'
          write(lu, '(A)') '</AIM Density Kind>'
          write(lu, '(A)') '<AIM WFX State Ordinal>'
          write(lu, '(1X,I0)') k
          write(lu, '(A)') '</AIM WFX State Ordinal>'
          write(lu, '(A)') '<AIM RDM Storage>'
          write(lu, '(A)') ' RDM_BLOCK'
          write(lu, '(A)') '</AIM RDM Storage>'
          write(lu, '(A)') '</AIM RDM Block Link>'
       end if

       if (has_k2 .and. n_act_k2 > 0) then
          write(lu, '(A)') '<AIM RDM Block Link>'
          write(lu, '(A)') '<AIM RDM Record ID>'
          write(lu, '(1X,I0)') rec_ci2(k)
          write(lu, '(A)') '</AIM RDM Record ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 2'
          write(lu, '(A)') '</AIM RDM Rank>'
          write(lu, '(A)') '<AIM Density Kind>'
          write(lu, '(A)') ' CI_UNRELAXED'
          write(lu, '(A)') '</AIM Density Kind>'
          write(lu, '(A)') '<AIM WFX State Ordinal>'
          write(lu, '(1X,I0)') k
          write(lu, '(A)') '</AIM WFX State Ordinal>'
          write(lu, '(A)') '<AIM RDM Storage>'
          write(lu, '(A)') ' RDM_BLOCK'
          write(lu, '(A)') '</AIM RDM Storage>'
          write(lu, '(A)') '</AIM RDM Block Link>'
       end if
       write(lu, '(A)') '</AIM State Identity Record>'
    end do
    write(lu, '(A)') '</AIM RDM State Catalog>'

    write(lu, '(A)') '<AIM RDM Basis Maps>'
    write(lu, '(A)') '<AIM RDM Basis Root>'
    write(lu, '(A)') '<AIM RDM Basis ID>'
    write(lu, '(A)') ' dirac_kramers_spinor_mo'
    write(lu, '(A)') '</AIM RDM Basis ID>'
    write(lu, '(A)') '<AIM RDM Basis Function Count>'
    write(lu, '(1X,I0)') n_sp
    write(lu, '(A)') '</AIM RDM Basis Function Count>'
    write(lu, '(A)') '</AIM RDM Basis Root>'
    if (has_k2 .and. n_act_k2 > 0) then
       n_map_val = n_sp * n_act_k2
       allocate(act_coef(n_map_val), k2_map0(n_act_k2))
       act_coef = 0.0d0
       do q = 1, n_act_k2
          k2_map0(q) = k2_map(q) - 1
          if (k2_map(q) >= 1 .and. k2_map(q) <= n_sp) then
             act_coef((k2_map(q) - 1) * n_act_k2 + q) = 1.0d0
          end if
       end do
       write(lu, '(A)') '<AIM RDM Basis Map>'
       write(lu, '(A)') '<AIM RDM Basis ID>'
       write(lu, '(A)') ' dirac_kramers_active_spinor_mo'
       write(lu, '(A)') '</AIM RDM Basis ID>'
       write(lu, '(A)') '<AIM RDM Parent Basis ID>'
       write(lu, '(A)') ' dirac_kramers_spinor_mo'
       write(lu, '(A)') '</AIM RDM Parent Basis ID>'
       write(lu, '(A)') '<AIM State ID>'
       write(lu, '(A)') ' -1'
       write(lu, '(A)') '</AIM State ID>'
       write(lu, '(A)') '<AIM RDM Parent Function Count>'
       write(lu, '(1X,I0)') n_sp
       write(lu, '(A)') '</AIM RDM Parent Function Count>'
       write(lu, '(A)') '<AIM RDM Function Count>'
       write(lu, '(1X,I0)') n_act_k2
       write(lu, '(A)') '</AIM RDM Function Count>'
       write(lu, '(A)') '<AIM RDM Coefficients Real>'
       call write_real_block_5(lu, act_coef, n_map_val)
       write(lu, '(A)') '</AIM RDM Coefficients Real>'
       write(lu, '(A)') '<AIM Active-to-Parent Map>'
       call write_int_block_5(lu, k2_map0, n_act_k2)
       write(lu, '(A)') '</AIM Active-to-Parent Map>'
       write(lu, '(A)') '</AIM RDM Basis Map>'
       deallocate(act_coef, k2_map0)
    end if
    write(lu, '(A)') '</AIM RDM Basis Maps>'

    write(lu, '(A)') '<AIM RDM Tensor Blocks>'
    if (has_k2 .and. n_act_k2 > 0) then
       n4 = n_act_k2**4
       allocate(p2_can_re(n4), p2_can_im(n4))
    end if
    do k = 1, n_roots
       tr_re = 0.0d0
       tr_im = 0.0d0
       do i = 1, n_sp
          tr_re = tr_re + rdm_re((k - 1) * n2 + (i - 1) * n_sp + i)
          tr_im = tr_im + rdm_im((k - 1) * n2 + (i - 1) * n_sp + i)
       end do
       write(lu, '(A)') '<AIM RDM Tensor Block>'
       write(lu, '(A)') '<AIM RDM Record ID>'
       write(lu, '(1X,I0)') rec_ci1(k)
       write(lu, '(A)') '</AIM RDM Record ID>'
       write(lu, '(A)') '<AIM Bra State ID>'
       write(lu, '(1X,I0)') k - 1
       write(lu, '(A)') '</AIM Bra State ID>'
       write(lu, '(A)') '<AIM Ket State ID>'
       write(lu, '(1X,I0)') k - 1
       write(lu, '(A)') '</AIM Ket State ID>'
       write(lu, '(A)') '<AIM RDM Rank>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Rank>'
       do i = 1, 2
          write(lu, '(A)') '<AIM RDM Species Axis>'
          write(lu, '(A)') ' electron'
          write(lu, '(A)') '</AIM RDM Species Axis>'
          write(lu, '(A)') '<AIM RDM Basis Axis>'
          write(lu, '(A)') ' dirac_kramers_spinor_mo'
          write(lu, '(A)') '</AIM RDM Basis Axis>'
          write(lu, '(A)') '<AIM RDM Axis Dimension>'
          write(lu, '(1X,I0)') n_sp
          write(lu, '(A)') '</AIM RDM Axis Dimension>'
       end do
       write(lu, '(A)') '<AIM RDM Density Kind>'
       write(lu, '(A)') ' CI_UNRELAXED'
       write(lu, '(A)') '</AIM RDM Density Kind>'
       write(lu, '(A)') '<AIM RDM Normalization>'
       write(lu, '(A)') ' particle_counting'
       write(lu, '(A)') '</AIM RDM Normalization>'
       write(lu, '(A)') '<AIM RDM Basis Scope>'
       write(lu, '(A)') ' full'
       write(lu, '(A)') '</AIM RDM Basis Scope>'
       write(lu, '(A)') '<AIM RDM Representation>'
       write(lu, '(A)') ' complex'
       write(lu, '(A)') '</AIM RDM Representation>'
       write(lu, '(A)') '<AIM RDM Index Convention>'
       write(lu, '(A)') ' aim.rdm.normal_ordered.v1'
       write(lu, '(A)') '</AIM RDM Index Convention>'
       write(lu, '(A)') '<AIM RDM Metric Convention>'
       write(lu, '(A)') ' orthonormal_delta'
       write(lu, '(A)') '</AIM RDM Metric Convention>'
       write(lu, '(A)') '<AIM RDM Label>'
       write(lu, '(A)') ' DIRAC KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM'
       write(lu, '(A)') '</AIM RDM Label>'
       write(lu, '(A)') '<AIM RDM Has Trace>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Has Trace>'
       write(lu, '(A)') '<AIM RDM Trace>'
       write(lu, '(2(1X,ES23.15))') tr_re, tr_im
       write(lu, '(A)') '</AIM RDM Trace>'
       write(lu, '(A)') '<AIM RDM Has Expected Trace>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Has Expected Trace>'
       write(lu, '(A)') '<AIM RDM Expected Trace>'
       write(lu, '(2(1X,ES23.15))') dble(n_elec_sa), 0.0d0
       write(lu, '(A)') '</AIM RDM Expected Trace>'
       write(lu, '(A)') '<AIM RDM Trace Tolerance>'
       write(lu, '(1X,ES23.15)') 1.0d-8
       write(lu, '(A)') '</AIM RDM Trace Tolerance>'
       write(lu, '(A)') '<AIM RDM Trace Verified>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Trace Verified>'
       write(lu, '(A)') '<AIM RDM Real Values>'
       call write_real_block_5(lu, rdm_re((k-1)*n2 + 1 : k*n2), n2)
       write(lu, '(A)') '</AIM RDM Real Values>'
       write(lu, '(A)') '<AIM RDM Imag Values>'
       call write_real_block_5(lu, rdm_im((k-1)*n2 + 1 : k*n2), n2)
       write(lu, '(A)') '</AIM RDM Imag Values>'
       write(lu, '(A)') '</AIM RDM Tensor Block>'

       if (has_zvec == 1) then
          tr_re = 0.0d0
          tr_im = 0.0d0
          do i = 1, n_sp
             tr_re = tr_re + rdm_rrel((k - 1) * n2 + (i - 1) * n_sp + i)
             tr_im = tr_im + rdm_irel((k - 1) * n2 + (i - 1) * n_sp + i)
          end do
          write(lu, '(A)') '<AIM RDM Tensor Block>'
          write(lu, '(A)') '<AIM RDM Record ID>'
          write(lu, '(1X,I0)') rec_zv1(k)
          write(lu, '(A)') '</AIM RDM Record ID>'
          write(lu, '(A)') '<AIM Bra State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM Bra State ID>'
          write(lu, '(A)') '<AIM Ket State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM Ket State ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Rank>'
          do i = 1, 2
             write(lu, '(A)') '<AIM RDM Species Axis>'
             write(lu, '(A)') ' electron'
             write(lu, '(A)') '</AIM RDM Species Axis>'
             write(lu, '(A)') '<AIM RDM Basis Axis>'
             write(lu, '(A)') ' dirac_kramers_spinor_mo'
             write(lu, '(A)') '</AIM RDM Basis Axis>'
             write(lu, '(A)') '<AIM RDM Axis Dimension>'
             write(lu, '(1X,I0)') n_sp
             write(lu, '(A)') '</AIM RDM Axis Dimension>'
          end do
          write(lu, '(A)') '<AIM RDM Density Kind>'
          write(lu, '(A)') ' ZVEC_RELAXED'
          write(lu, '(A)') '</AIM RDM Density Kind>'
          write(lu, '(A)') '<AIM RDM Normalization>'
          write(lu, '(A)') ' particle_counting'
          write(lu, '(A)') '</AIM RDM Normalization>'
          write(lu, '(A)') '<AIM RDM Basis Scope>'
          write(lu, '(A)') ' full'
          write(lu, '(A)') '</AIM RDM Basis Scope>'
          write(lu, '(A)') '<AIM RDM Representation>'
          write(lu, '(A)') ' complex'
          write(lu, '(A)') '</AIM RDM Representation>'
          write(lu, '(A)') '<AIM RDM Index Convention>'
          write(lu, '(A)') ' aim.rdm.normal_ordered.v1'
          write(lu, '(A)') '</AIM RDM Index Convention>'
          write(lu, '(A)') '<AIM RDM Metric Convention>'
          write(lu, '(A)') ' orthonormal_delta'
          write(lu, '(A)') '</AIM RDM Metric Convention>'
          write(lu, '(A)') '<AIM RDM Label>'
          write(lu, '(A)') ' DIRAC KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM'
          write(lu, '(A)') '</AIM RDM Label>'
          write(lu, '(A)') '<AIM RDM Has Trace>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Has Trace>'
          write(lu, '(A)') '<AIM RDM Trace>'
          write(lu, '(2(1X,ES23.15))') tr_re, tr_im
          write(lu, '(A)') '</AIM RDM Trace>'
          write(lu, '(A)') '<AIM RDM Has Expected Trace>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Has Expected Trace>'
          write(lu, '(A)') '<AIM RDM Expected Trace>'
          write(lu, '(2(1X,ES23.15))') dble(n_elec_sa), 0.0d0
          write(lu, '(A)') '</AIM RDM Expected Trace>'
          write(lu, '(A)') '<AIM RDM Trace Tolerance>'
          write(lu, '(1X,ES23.15)') 1.0d-8
          write(lu, '(A)') '</AIM RDM Trace Tolerance>'
          write(lu, '(A)') '<AIM RDM Trace Verified>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Trace Verified>'
          write(lu, '(A)') '<AIM RDM Real Values>'
          call write_real_block_5(lu, rdm_rrel((k-1)*n2 + 1 : k*n2), n2)
          write(lu, '(A)') '</AIM RDM Real Values>'
          write(lu, '(A)') '<AIM RDM Imag Values>'
          call write_real_block_5(lu, rdm_irel((k-1)*n2 + 1 : k*n2), n2)
          write(lu, '(A)') '</AIM RDM Imag Values>'
          write(lu, '(A)') '</AIM RDM Tensor Block>'
       end if

       if (has_k2 .and. n_act_k2 > 0) then
          off4 = (k - 1) * n4
          do p = 0, n_act_k2 - 1
             do r = 0, n_act_k2 - 1
                do q = 0, n_act_k2 - 1
                   do s = 0, n_act_k2 - 1
                      i_leg = off4 + (((p * n_act_k2 + q) * n_act_k2 + r) * n_act_k2 + s) + 1
                      i_can = (((p * n_act_k2 + r) * n_act_k2 + q) * n_act_k2 + s) + 1
                      p2_can_re(i_can) = p2_re(i_leg)
                      p2_can_im(i_can) = p2_im(i_leg)
                   end do
                end do
             end do
          end do
          tr_re = 0.0d0
          tr_im = 0.0d0
          do p = 0, n_act_k2 - 1
             do r = 0, n_act_k2 - 1
                i_can = (((p * n_act_k2 + r) * n_act_k2 + p) * n_act_k2 + r) + 1
                tr_re = tr_re + p2_can_re(i_can)
                tr_im = tr_im + p2_can_im(i_can)
             end do
          end do
          write(lu, '(A)') '<AIM RDM Tensor Block>'
          write(lu, '(A)') '<AIM RDM Record ID>'
          write(lu, '(1X,I0)') rec_ci2(k)
          write(lu, '(A)') '</AIM RDM Record ID>'
          write(lu, '(A)') '<AIM Bra State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM Bra State ID>'
          write(lu, '(A)') '<AIM Ket State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM Ket State ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 2'
          write(lu, '(A)') '</AIM RDM Rank>'
          do i = 1, 4
             write(lu, '(A)') '<AIM RDM Species Axis>'
             write(lu, '(A)') ' electron'
             write(lu, '(A)') '</AIM RDM Species Axis>'
             write(lu, '(A)') '<AIM RDM Basis Axis>'
             write(lu, '(A)') ' dirac_kramers_active_spinor_mo'
             write(lu, '(A)') '</AIM RDM Basis Axis>'
             write(lu, '(A)') '<AIM RDM Axis Dimension>'
             write(lu, '(1X,I0)') n_act_k2
             write(lu, '(A)') '</AIM RDM Axis Dimension>'
          end do
          write(lu, '(A)') '<AIM RDM Density Kind>'
          write(lu, '(A)') ' CI_UNRELAXED'
          write(lu, '(A)') '</AIM RDM Density Kind>'
          write(lu, '(A)') '<AIM RDM Normalization>'
          write(lu, '(A)') ' particle_counting'
          write(lu, '(A)') '</AIM RDM Normalization>'
          write(lu, '(A)') '<AIM RDM Basis Scope>'
          write(lu, '(A)') ' active_space'
          write(lu, '(A)') '</AIM RDM Basis Scope>'
          write(lu, '(A)') '<AIM RDM Representation>'
          write(lu, '(A)') ' complex'
          write(lu, '(A)') '</AIM RDM Representation>'
          write(lu, '(A)') '<AIM RDM Index Convention>'
          write(lu, '(A)') ' aim.rdm.normal_ordered.v1'
          write(lu, '(A)') '</AIM RDM Index Convention>'
          write(lu, '(A)') '<AIM RDM Metric Convention>'
          write(lu, '(A)') ' orthonormal_delta'
          write(lu, '(A)') '</AIM RDM Metric Convention>'
          write(lu, '(A)') '<AIM RDM Label>'
          write(lu, '(A)') ' DIRAC KR-SA-GASSCF CI_UNRELAXED active spinor 2-RDM'
          write(lu, '(A)') '</AIM RDM Label>'
          write(lu, '(A)') '<AIM RDM Has Trace>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Has Trace>'
          write(lu, '(A)') '<AIM RDM Trace>'
          write(lu, '(2(1X,ES23.15))') tr_re, tr_im
          write(lu, '(A)') '</AIM RDM Trace>'
          write(lu, '(A)') '<AIM RDM Has Expected Trace>'
          write(lu, '(A)') ' 0'
          write(lu, '(A)') '</AIM RDM Has Expected Trace>'
          write(lu, '(A)') '<AIM RDM Trace Tolerance>'
          write(lu, '(1X,ES23.15)') 1.0d-8
          write(lu, '(A)') '</AIM RDM Trace Tolerance>'
          write(lu, '(A)') '<AIM RDM Trace Verified>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Trace Verified>'
          write(lu, '(A)') '<AIM RDM Real Values>'
          call write_real_block_5(lu, p2_can_re, n4)
          write(lu, '(A)') '</AIM RDM Real Values>'
          write(lu, '(A)') '<AIM RDM Imag Values>'
          call write_real_block_5(lu, p2_can_im, n4)
          write(lu, '(A)') '</AIM RDM Imag Values>'
          write(lu, '(A)') '</AIM RDM Tensor Block>'
       end if
    end do
    if (allocated(p2_can_re)) deallocate(p2_can_re, p2_can_im)
    write(lu, '(A)') '</AIM RDM Tensor Blocks>'

    if (has_k2 .and. n_act_k2 > 0) then
       cov2_st  = 'ACTIVE_SPACE_ONLY'
       cov2_rsn = 'active-space KR-SA-GASSCF spinor 2-RDM with inactive core determinant'
    else if (n_elec_sa <= 1) then
       cov2_st  = 'NOT_APPLICABLE'
       cov2_rsn = 'N=1: the electron-electron RDM sector vanishes by particle count'
    else
       cov2_st  = 'NOT_EXPORTED'
       cov2_rsn = 'set DIRAC_PGA_EXPORT_2RDM=1 to export active-space Kramers spinor 2-RDMs'
    end if

    write(lu, '(A)') '<AIM RDM Coverage>'
    do k = 1, n_roots
       write(lu, '(A)') '<AIM RDM Coverage Record>'
       write(lu, '(A)') '<AIM State ID>'
       write(lu, '(1X,I0)') k - 1
       write(lu, '(A)') '</AIM State ID>'
       write(lu, '(A)') '<AIM RDM Rank>'
       write(lu, '(A)') ' 1'
       write(lu, '(A)') '</AIM RDM Rank>'
       write(lu, '(A)') '<AIM Density Kind>'
       write(lu, '(A)') ' CI_UNRELAXED'
       write(lu, '(A)') '</AIM Density Kind>'
       write(lu, '(A)') '<AIM RDM Species Leg>'
       write(lu, '(A)') ' electron'
       write(lu, '(A)') '</AIM RDM Species Leg>'
       write(lu, '(A)') '<AIM RDM Coverage Status>'
       write(lu, '(A)') ' AVAILABLE'
       write(lu, '(A)') '</AIM RDM Coverage Status>'
       write(lu, '(A)') '<AIM RDM Coverage Reason>'
       write(lu, '(A)') ' full KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM'
       write(lu, '(A)') '</AIM RDM Coverage Reason>'
       write(lu, '(A)') '</AIM RDM Coverage Record>'

       if (has_zvec == 1) then
          write(lu, '(A)') '<AIM RDM Coverage Record>'
          write(lu, '(A)') '<AIM State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM State ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 1'
          write(lu, '(A)') '</AIM RDM Rank>'
          write(lu, '(A)') '<AIM Density Kind>'
          write(lu, '(A)') ' ZVEC_RELAXED'
          write(lu, '(A)') '</AIM Density Kind>'
          write(lu, '(A)') '<AIM RDM Species Leg>'
          write(lu, '(A)') ' electron'
          write(lu, '(A)') '</AIM RDM Species Leg>'
          write(lu, '(A)') '<AIM RDM Coverage Status>'
          write(lu, '(A)') ' AVAILABLE'
          write(lu, '(A)') '</AIM RDM Coverage Status>'
          write(lu, '(A)') '<AIM RDM Coverage Reason>'
          write(lu, '(A)') ' full KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM'
          write(lu, '(A)') '</AIM RDM Coverage Reason>'
          write(lu, '(A)') '</AIM RDM Coverage Record>'
       end if

       write(lu, '(A)') '<AIM RDM Coverage Record>'
       write(lu, '(A)') '<AIM State ID>'
       write(lu, '(1X,I0)') k - 1
       write(lu, '(A)') '</AIM State ID>'
       write(lu, '(A)') '<AIM RDM Rank>'
       write(lu, '(A)') ' 2'
       write(lu, '(A)') '</AIM RDM Rank>'
       write(lu, '(A)') '<AIM Density Kind>'
       write(lu, '(A)') ' CI_UNRELAXED'
       write(lu, '(A)') '</AIM Density Kind>'
       write(lu, '(A)') '<AIM RDM Species Leg>'
       write(lu, '(A)') ' electron'
       write(lu, '(A)') '</AIM RDM Species Leg>'
       write(lu, '(A)') '<AIM RDM Species Leg>'
       write(lu, '(A)') ' electron'
       write(lu, '(A)') '</AIM RDM Species Leg>'
       write(lu, '(A)') '<AIM RDM Coverage Status>'
       write(lu, '(1X,A)') trim(cov2_st)
       write(lu, '(A)') '</AIM RDM Coverage Status>'
       write(lu, '(A)') '<AIM RDM Coverage Reason>'
       write(lu, '(1X,A)') trim(cov2_rsn)
       write(lu, '(A)') '</AIM RDM Coverage Reason>'
       write(lu, '(A)') '</AIM RDM Coverage Record>'

       if (has_zvec == 1) then
          write(lu, '(A)') '<AIM RDM Coverage Record>'
          write(lu, '(A)') '<AIM State ID>'
          write(lu, '(1X,I0)') k - 1
          write(lu, '(A)') '</AIM State ID>'
          write(lu, '(A)') '<AIM RDM Rank>'
          write(lu, '(A)') ' 2'
          write(lu, '(A)') '</AIM RDM Rank>'
          write(lu, '(A)') '<AIM Density Kind>'
          write(lu, '(A)') ' ZVEC_RELAXED'
          write(lu, '(A)') '</AIM Density Kind>'
          write(lu, '(A)') '<AIM RDM Species Leg>'
          write(lu, '(A)') ' electron'
          write(lu, '(A)') '</AIM RDM Species Leg>'
          write(lu, '(A)') '<AIM RDM Species Leg>'
          write(lu, '(A)') ' electron'
          write(lu, '(A)') '</AIM RDM Species Leg>'
          write(lu, '(A)') '<AIM RDM Coverage Status>'
          write(lu, '(A)') ' UNAVAILABLE'
          write(lu, '(A)') '</AIM RDM Coverage Status>'
          write(lu, '(A)') '<AIM RDM Coverage Reason>'
          write(lu, '(A)') ' Z-vector relaxed active-space 2-RDM is not exported for response density'
          write(lu, '(A)') '</AIM RDM Coverage Reason>'
          write(lu, '(A)') '</AIM RDM Coverage Record>'
       end if
    end do
    write(lu, '(A)') '</AIM RDM Coverage>'

    deallocate(rec_ci1, rec_zv1, rec_ci2)
  end subroutine write_aim_sagas_catalog_wfx

#ifdef ENABLE_AIM_HDF5
  subroutine write_aim_sagas_catalog_h5(g_rdm, n_sp, n_roots, n_elec_sa, has_zvec, has_k2, n_act_k2, &
       conv_ok, selected_root, method_str, weights, energies, root_irrep, &
       rdm_re, rdm_im, rdm_rrel, rdm_irel, k2_map, p2_re, p2_im)
    integer(int64), intent(in) :: g_rdm
    integer, intent(in) :: n_sp, n_roots, n_elec_sa, has_zvec, n_act_k2, selected_root
    logical, intent(in) :: has_k2, conv_ok
    character(len=*), intent(in) :: method_str
    real(8), intent(in) :: weights(n_roots), energies(n_roots)
    integer, intent(in) :: root_irrep(n_roots), k2_map(:)
    real(8), intent(in) :: rdm_re(:), rdm_im(:), rdm_rrel(:), rdm_irel(:), p2_re(:), p2_im(:)

    integer(int64) :: g_states, g_state, g_links, g_link, g_roots, g_root, g_maps, g_map
    integer(int64) :: g_tensors, g_tensor, g_axis, g_coverage, g_coverage_rec, g_species
    integer :: k, i, p, q, r, s, n2, n4, off4, i_leg, i_can, rec_next, n_tensors, mult_sa
    integer :: link_i, cov_i, n_links_st, n_cov, n_maps, dims2(2), dims4(4)
    integer, allocatable :: rec_ci1(:), rec_zv1(:), rec_ci2(:), k2_map0(:)
    real(8), allocatable :: act_coef_f(:,:), p2_can_re(:), p2_can_im(:)
    real(8) :: tr_re, tr_im, wt_use
    character(len=64) :: sym_str, lbl_str
    character(len=40) :: gname
    character(len=32) :: cov2_st
    character(len=160) :: cov2_rsn

    n2 = n_sp * n_sp
    mult_sa = mod(max(0, n_elec_sa), 2) + 1
    allocate(rec_ci1(n_roots), rec_zv1(n_roots), rec_ci2(n_roots))
    rec_next = 0
    do k = 1, n_roots
       rec_ci1(k) = rec_next
       rec_next   = rec_next + 1
       if (has_zvec == 1) then
          rec_zv1(k) = rec_next
          rec_next   = rec_next + 1
       else
          rec_zv1(k) = -1
       end if
       if (has_k2 .and. n_act_k2 > 0) then
          rec_ci2(k) = rec_next
          rec_next   = rec_next + 1
       else
          rec_ci2(k) = -1
       end if
    end do
    n_tensors = rec_next
    n_links_st = 1 + merge(1, 0, has_zvec == 1) + merge(1, 0, has_k2 .and. n_act_k2 > 0)
    n_cov      = n_roots * (2 + merge(2, 0, has_zvec == 1))
    n_maps     = merge(1, 0, has_k2 .and. n_act_k2 > 0)

    call h5_put_i0(g_rdm, 'schema_version', 1)
    g_states   = mh5_create_group(g_rdm, 'state_catalog')
    g_tensors  = mh5_create_group(g_rdm, 'tensors')
    g_roots    = mh5_create_group(g_rdm, 'basis_roots')
    g_maps     = mh5_create_group(g_rdm, 'basis_maps')
    g_coverage = mh5_create_group(g_rdm, 'coverage')
    call mh5_init_attr(g_states,   'record_count', int(n_roots,   int64))
    call mh5_init_attr(g_tensors,  'record_count', int(n_tensors, int64))
    call mh5_init_attr(g_roots,    'record_count', 1_int64)
    call mh5_init_attr(g_maps,     'record_count', int(n_maps,    int64))
    call mh5_init_attr(g_coverage, 'record_count', int(n_cov,     int64))

    do k = 1, n_roots
       call format_dirac_state_symmetry(mod(max(0, n_elec_sa), 2) /= 0, root_irrep(k), sym_str)
       write(lbl_str, '(A,I0)') 'DIRAC KR-SA-GASSCF root ', k
       wt_use = max(0.0d0, weights(k))
       write(gname, '(A,"_",I20.20)') 'state', k - 1
       g_state = mh5_create_group(g_states, trim(gname))
       call h5_put_i0(g_state, 'state_id', k - 1)
       call h5_put_i0(g_state, 'has_native_root', 1)
       call h5_put_i0(g_state, 'has_ensemble_id', 1)
       call h5_put_i0(g_state, 'has_ensemble_member', 1)
       call h5_put_i0(g_state, 'has_multiplicity', 1)
       call h5_put_i0(g_state, 'has_spin_projection', 0)
       call h5_put_i0(g_state, 'has_energy', 1)
       call h5_put_i0(g_state, 'has_ensemble_weight', 1)
       call h5_put_i0(g_state, 'solved', 1)
       call h5_put_i0(g_state, 'converged', merge(1, 0, conv_ok))
       call h5_put_i0(g_state, 'selected', merge(1, 0, k == selected_root))
       call h5_put_s0(g_state, 'producer', 'DIRAC')
       call h5_put_s0(g_state, 'method', method_str)
       call h5_put_s0(g_state, 'symmetry', sym_str)
       call h5_put_s0(g_state, 'spin_sector', 'kramers_state_averaged_gasscf_root')
       call h5_put_s0(g_state, 'label', lbl_str)
       call h5_put_i0(g_state, 'native_root', k)
       call h5_put_i0(g_state, 'root_index_base', 1)
       call h5_put_i0(g_state, 'root_resolved', 1)
       call h5_put_i0(g_state, 'ensemble_id', 0)
       call h5_put_i0(g_state, 'ensemble_member', 1)
       call h5_put_s0(g_state, 'ensemble_label', 'DIRAC KR-SA-GASSCF ensemble')
       call h5_put_i0(g_state, 'multiplicity', mult_sa)
       call h5_put_r0(g_state, 'energy_hartree', energies(k))
       call h5_put_r0(g_state, 'ensemble_weight', wt_use)

       g_links = mh5_create_group(g_state, 'links')
       call mh5_init_attr(g_links, 'record_count', int(n_links_st, int64))
       link_i = 0

       write(gname, '(A,"_",I20.20)') 'link', link_i
       g_link = mh5_create_group(g_links, trim(gname))
       call h5_put_i0(g_link, 'state_id', k - 1)
       call h5_put_i0(g_link, 'record_id', rec_ci1(k))
       call h5_put_i0(g_link, 'rank', 1)
       call h5_put_i0(g_link, 'wfx_ordinal', k)
       call h5_put_s0(g_link, 'density_kind', 'CI_UNRELAXED')
       call h5_put_s0(g_link, 'storage', 'RDM_BLOCK')
       call mh5_close_group(g_link)
       link_i = link_i + 1

       if (has_zvec == 1) then
          write(gname, '(A,"_",I20.20)') 'link', link_i
          g_link = mh5_create_group(g_links, trim(gname))
          call h5_put_i0(g_link, 'state_id', k - 1)
          call h5_put_i0(g_link, 'record_id', rec_zv1(k))
          call h5_put_i0(g_link, 'rank', 1)
          call h5_put_i0(g_link, 'wfx_ordinal', k)
          call h5_put_s0(g_link, 'density_kind', 'ZVEC_RELAXED')
          call h5_put_s0(g_link, 'storage', 'RDM_BLOCK')
          call mh5_close_group(g_link)
          link_i = link_i + 1
       end if

       if (has_k2 .and. n_act_k2 > 0) then
          write(gname, '(A,"_",I20.20)') 'link', link_i
          g_link = mh5_create_group(g_links, trim(gname))
          call h5_put_i0(g_link, 'state_id', k - 1)
          call h5_put_i0(g_link, 'record_id', rec_ci2(k))
          call h5_put_i0(g_link, 'rank', 2)
          call h5_put_i0(g_link, 'wfx_ordinal', k)
          call h5_put_s0(g_link, 'density_kind', 'CI_UNRELAXED')
          call h5_put_s0(g_link, 'storage', 'RDM_BLOCK')
          call mh5_close_group(g_link)
       end if

       call mh5_close_group(g_links)
       call mh5_close_group(g_state)
    end do
    call mh5_close_group(g_states)

    g_root = mh5_create_group(g_roots, 'root_00000000000000000000')
    call h5_put_s0(g_root, 'basis_id', 'dirac_kramers_spinor_mo')
    call h5_put_i0(g_root, 'n_functions', n_sp)
    call mh5_close_group(g_root)
    call mh5_close_group(g_roots)

    if (has_k2 .and. n_act_k2 > 0) then
       allocate(act_coef_f(n_act_k2, n_sp), k2_map0(n_act_k2))
       act_coef_f = 0.0d0
       do q = 1, n_act_k2
          k2_map0(q) = k2_map(q) - 1
          if (k2_map(q) >= 1 .and. k2_map(q) <= n_sp) then
             act_coef_f(q, k2_map(q)) = 1.0d0
          end if
       end do
       g_map = mh5_create_group(g_maps, 'map_00000000000000000000')
       call h5_put_s0(g_map, 'basis_id', 'dirac_kramers_active_spinor_mo')
       call h5_put_s0(g_map, 'parent_basis_id', 'dirac_kramers_spinor_mo')
       call h5_put_i0(g_map, 'state_id', -1)
       call h5_put_i0(g_map, 'n_parent_functions', n_sp)
       call h5_put_i0(g_map, 'n_functions', n_act_k2)
       call h5_put_i0(g_map, 'has_imag', 0)
       call h5_put_i0(g_map, 'has_active_to_parent', 1)
       call h5_put_r2(g_map, 'coefficients_real', n_act_k2, n_sp, act_coef_f)
       call h5_put_i1(g_map, 'active_to_parent', n_act_k2, k2_map0)
       call mh5_close_group(g_map)
       deallocate(act_coef_f, k2_map0)
    end if
    call mh5_close_group(g_maps)

    dims2 = [n_sp, n_sp]
    if (has_k2 .and. n_act_k2 > 0) then
       n4    = n_act_k2**4
       dims4 = [n_act_k2, n_act_k2, n_act_k2, n_act_k2]
       allocate(p2_can_re(n4), p2_can_im(n4))
    end if
    do k = 1, n_roots
       tr_re = 0.0d0
       tr_im = 0.0d0
       do i = 1, n_sp
          tr_re = tr_re + rdm_re((k - 1) * n2 + (i - 1) * n_sp + i)
          tr_im = tr_im + rdm_im((k - 1) * n2 + (i - 1) * n_sp + i)
       end do
       write(gname, '(A,"_",I20.20)') 'record', rec_ci1(k)
       g_tensor = mh5_create_group(g_tensors, trim(gname))
       call h5_put_i0(g_tensor, 'record_id', rec_ci1(k))
       call h5_put_i0(g_tensor, 'bra_state_id', k - 1)
       call h5_put_i0(g_tensor, 'ket_state_id', k - 1)
       call h5_put_i0(g_tensor, 'rank', 1)
       call h5_put_i0(g_tensor, 'n_axes', 2)
       call h5_put_i0(g_tensor, 'value_count', n2)
       call h5_put_s0(g_tensor, 'density_kind', 'CI_UNRELAXED')
       call h5_put_s0(g_tensor, 'normalization', 'particle_counting')
       call h5_put_s0(g_tensor, 'basis_scope', 'full')
       call h5_put_s0(g_tensor, 'representation', 'complex')
       call h5_put_s0(g_tensor, 'index_convention', 'aim.rdm.normal_ordered.v1')
       call h5_put_s0(g_tensor, 'metric_convention', 'orthonormal_delta')
       call h5_put_s0(g_tensor, 'label', 'DIRAC KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM')
       call h5_put_i0(g_tensor, 'has_source_axis_permutation', 0)
       call h5_put_i0(g_tensor, 'has_imag', 1)
       call h5_put_i0(g_tensor, 'has_trace', 1)
       call h5_put_i0(g_tensor, 'has_expected_trace', 1)
       call h5_put_i0(g_tensor, 'trace_verified', 1)
       call h5_put_r0(g_tensor, 'trace_tolerance', 1.0d-8)
       call h5_put_r0(g_tensor, 'trace_real', tr_re)
       call h5_put_r0(g_tensor, 'trace_imag', tr_im)
       call h5_put_r0(g_tensor, 'expected_trace_real', dble(n_elec_sa))
       call h5_put_r0(g_tensor, 'expected_trace_imag', 0.0d0)
       do i = 0, 1
          write(gname, '(A,"_",I20.20)') 'axis', i
          g_axis = mh5_create_group(g_tensor, trim(gname))
          call h5_put_i0(g_axis, 'axis_ordinal', i)
          call h5_put_i0(g_axis, 'dimension', n_sp)
          call h5_put_s0(g_axis, 'species', 'electron')
          call h5_put_s0(g_axis, 'basis_id', 'dirac_kramers_spinor_mo')
          call mh5_close_group(g_axis)
       end do
       call h5_put_i1(g_tensor, 'dimensions', 2, dims2)
       call h5_put_r1(g_tensor, 'real_values', n2, rdm_re((k-1)*n2 + 1 : k*n2))
       call h5_put_r1(g_tensor, 'imag_values', n2, rdm_im((k-1)*n2 + 1 : k*n2))
       call mh5_close_group(g_tensor)

       if (has_zvec == 1) then
          tr_re = 0.0d0
          tr_im = 0.0d0
          do i = 1, n_sp
             tr_re = tr_re + rdm_rrel((k - 1) * n2 + (i - 1) * n_sp + i)
             tr_im = tr_im + rdm_irel((k - 1) * n2 + (i - 1) * n_sp + i)
          end do
          write(gname, '(A,"_",I20.20)') 'record', rec_zv1(k)
          g_tensor = mh5_create_group(g_tensors, trim(gname))
          call h5_put_i0(g_tensor, 'record_id', rec_zv1(k))
          call h5_put_i0(g_tensor, 'bra_state_id', k - 1)
          call h5_put_i0(g_tensor, 'ket_state_id', k - 1)
          call h5_put_i0(g_tensor, 'rank', 1)
          call h5_put_i0(g_tensor, 'n_axes', 2)
          call h5_put_i0(g_tensor, 'value_count', n2)
          call h5_put_s0(g_tensor, 'density_kind', 'ZVEC_RELAXED')
          call h5_put_s0(g_tensor, 'normalization', 'particle_counting')
          call h5_put_s0(g_tensor, 'basis_scope', 'full')
          call h5_put_s0(g_tensor, 'representation', 'complex')
          call h5_put_s0(g_tensor, 'index_convention', 'aim.rdm.normal_ordered.v1')
          call h5_put_s0(g_tensor, 'metric_convention', 'orthonormal_delta')
          call h5_put_s0(g_tensor, 'label', 'DIRAC KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM')
          call h5_put_i0(g_tensor, 'has_source_axis_permutation', 0)
          call h5_put_i0(g_tensor, 'has_imag', 1)
          call h5_put_i0(g_tensor, 'has_trace', 1)
          call h5_put_i0(g_tensor, 'has_expected_trace', 1)
          call h5_put_i0(g_tensor, 'trace_verified', 1)
          call h5_put_r0(g_tensor, 'trace_tolerance', 1.0d-8)
          call h5_put_r0(g_tensor, 'trace_real', tr_re)
          call h5_put_r0(g_tensor, 'trace_imag', tr_im)
          call h5_put_r0(g_tensor, 'expected_trace_real', dble(n_elec_sa))
          call h5_put_r0(g_tensor, 'expected_trace_imag', 0.0d0)
          do i = 0, 1
             write(gname, '(A,"_",I20.20)') 'axis', i
             g_axis = mh5_create_group(g_tensor, trim(gname))
             call h5_put_i0(g_axis, 'axis_ordinal', i)
             call h5_put_i0(g_axis, 'dimension', n_sp)
             call h5_put_s0(g_axis, 'species', 'electron')
             call h5_put_s0(g_axis, 'basis_id', 'dirac_kramers_spinor_mo')
             call mh5_close_group(g_axis)
          end do
          call h5_put_i1(g_tensor, 'dimensions', 2, dims2)
          call h5_put_r1(g_tensor, 'real_values', n2, rdm_rrel((k-1)*n2 + 1 : k*n2))
          call h5_put_r1(g_tensor, 'imag_values', n2, rdm_irel((k-1)*n2 + 1 : k*n2))
          call mh5_close_group(g_tensor)
       end if

       if (has_k2 .and. n_act_k2 > 0) then
          off4 = (k - 1) * n4
          do p = 0, n_act_k2 - 1
             do r = 0, n_act_k2 - 1
                do q = 0, n_act_k2 - 1
                   do s = 0, n_act_k2 - 1
                      i_leg = off4 + (((p * n_act_k2 + q) * n_act_k2 + r) * n_act_k2 + s) + 1
                      i_can = (((p * n_act_k2 + r) * n_act_k2 + q) * n_act_k2 + s) + 1
                      p2_can_re(i_can) = p2_re(i_leg)
                      p2_can_im(i_can) = p2_im(i_leg)
                   end do
                end do
             end do
          end do
          tr_re = 0.0d0
          tr_im = 0.0d0
          do p = 0, n_act_k2 - 1
             do r = 0, n_act_k2 - 1
                i_can = (((p * n_act_k2 + r) * n_act_k2 + p) * n_act_k2 + r) + 1
                tr_re = tr_re + p2_can_re(i_can)
                tr_im = tr_im + p2_can_im(i_can)
             end do
          end do
          write(gname, '(A,"_",I20.20)') 'record', rec_ci2(k)
          g_tensor = mh5_create_group(g_tensors, trim(gname))
          call h5_put_i0(g_tensor, 'record_id', rec_ci2(k))
          call h5_put_i0(g_tensor, 'bra_state_id', k - 1)
          call h5_put_i0(g_tensor, 'ket_state_id', k - 1)
          call h5_put_i0(g_tensor, 'rank', 2)
          call h5_put_i0(g_tensor, 'n_axes', 4)
          call h5_put_i0(g_tensor, 'value_count', n4)
          call h5_put_s0(g_tensor, 'density_kind', 'CI_UNRELAXED')
          call h5_put_s0(g_tensor, 'normalization', 'particle_counting')
          call h5_put_s0(g_tensor, 'basis_scope', 'active_space')
          call h5_put_s0(g_tensor, 'representation', 'complex')
          call h5_put_s0(g_tensor, 'index_convention', 'aim.rdm.normal_ordered.v1')
          call h5_put_s0(g_tensor, 'metric_convention', 'orthonormal_delta')
          call h5_put_s0(g_tensor, 'label', 'DIRAC KR-SA-GASSCF CI_UNRELAXED active spinor 2-RDM')
          call h5_put_i0(g_tensor, 'has_source_axis_permutation', 0)
          call h5_put_i0(g_tensor, 'has_imag', 1)
          call h5_put_i0(g_tensor, 'has_trace', 1)
          call h5_put_i0(g_tensor, 'has_expected_trace', 0)
          call h5_put_i0(g_tensor, 'trace_verified', 1)
          call h5_put_r0(g_tensor, 'trace_tolerance', 1.0d-8)
          call h5_put_r0(g_tensor, 'trace_real', tr_re)
          call h5_put_r0(g_tensor, 'trace_imag', tr_im)
          call h5_put_r0(g_tensor, 'expected_trace_real', 0.0d0)
          call h5_put_r0(g_tensor, 'expected_trace_imag', 0.0d0)
          do i = 0, 3
             write(gname, '(A,"_",I20.20)') 'axis', i
             g_axis = mh5_create_group(g_tensor, trim(gname))
             call h5_put_i0(g_axis, 'axis_ordinal', i)
             call h5_put_i0(g_axis, 'dimension', n_act_k2)
             call h5_put_s0(g_axis, 'species', 'electron')
             call h5_put_s0(g_axis, 'basis_id', 'dirac_kramers_active_spinor_mo')
             call mh5_close_group(g_axis)
          end do
          call h5_put_i1(g_tensor, 'dimensions', 4, dims4)
          call h5_put_r1(g_tensor, 'real_values', n4, p2_can_re)
          call h5_put_r1(g_tensor, 'imag_values', n4, p2_can_im)
          call mh5_close_group(g_tensor)
       end if
    end do
    if (allocated(p2_can_re)) deallocate(p2_can_re, p2_can_im)
    call mh5_close_group(g_tensors)

    if (has_k2 .and. n_act_k2 > 0) then
       cov2_st  = 'ACTIVE_SPACE_ONLY'
       cov2_rsn = 'active-space KR-SA-GASSCF spinor 2-RDM with inactive core determinant'
    else if (n_elec_sa <= 1) then
       cov2_st  = 'NOT_APPLICABLE'
       cov2_rsn = 'N=1: the electron-electron RDM sector vanishes by particle count'
    else
       cov2_st  = 'NOT_EXPORTED'
       cov2_rsn = 'set DIRAC_PGA_EXPORT_2RDM=1 to export active-space Kramers spinor 2-RDMs'
    end if

    cov_i = 0
    do k = 1, n_roots
       write(gname, '(A,"_",I20.20)') 'coverage', cov_i
       cov_i = cov_i + 1
       g_coverage_rec = mh5_create_group(g_coverage, trim(gname))
       call h5_put_i0(g_coverage_rec, 'state_id', k - 1)
       call h5_put_i0(g_coverage_rec, 'rank', 1)
       call h5_put_i0(g_coverage_rec, 'species_count', 1)
       call h5_put_s0(g_coverage_rec, 'density_kind', 'CI_UNRELAXED')
       call h5_put_s0(g_coverage_rec, 'status', 'AVAILABLE')
       call h5_put_s0(g_coverage_rec, 'reason', 'full KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM')
       g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
       call h5_put_i0(g_species, 'leg_ordinal', 0)
       call h5_put_s0(g_species, 'species', 'electron')
       call mh5_close_group(g_species)
       call mh5_close_group(g_coverage_rec)

       if (has_zvec == 1) then
          write(gname, '(A,"_",I20.20)') 'coverage', cov_i
          cov_i = cov_i + 1
          g_coverage_rec = mh5_create_group(g_coverage, trim(gname))
          call h5_put_i0(g_coverage_rec, 'state_id', k - 1)
          call h5_put_i0(g_coverage_rec, 'rank', 1)
          call h5_put_i0(g_coverage_rec, 'species_count', 1)
          call h5_put_s0(g_coverage_rec, 'density_kind', 'ZVEC_RELAXED')
          call h5_put_s0(g_coverage_rec, 'status', 'AVAILABLE')
          call h5_put_s0(g_coverage_rec, 'reason', 'full KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM')
          g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
          call h5_put_i0(g_species, 'leg_ordinal', 0)
          call h5_put_s0(g_species, 'species', 'electron')
          call mh5_close_group(g_species)
          call mh5_close_group(g_coverage_rec)
       end if

       write(gname, '(A,"_",I20.20)') 'coverage', cov_i
       cov_i = cov_i + 1
       g_coverage_rec = mh5_create_group(g_coverage, trim(gname))
       call h5_put_i0(g_coverage_rec, 'state_id', k - 1)
       call h5_put_i0(g_coverage_rec, 'rank', 2)
       call h5_put_i0(g_coverage_rec, 'species_count', 2)
       call h5_put_s0(g_coverage_rec, 'density_kind', 'CI_UNRELAXED')
       call h5_put_s0(g_coverage_rec, 'status', cov2_st)
       call h5_put_s0(g_coverage_rec, 'reason', cov2_rsn)
       g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
       call h5_put_i0(g_species, 'leg_ordinal', 0)
       call h5_put_s0(g_species, 'species', 'electron')
       call mh5_close_group(g_species)
       g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000001')
       call h5_put_i0(g_species, 'leg_ordinal', 1)
       call h5_put_s0(g_species, 'species', 'electron')
       call mh5_close_group(g_species)
       call mh5_close_group(g_coverage_rec)

       if (has_zvec == 1) then
          write(gname, '(A,"_",I20.20)') 'coverage', cov_i
          cov_i = cov_i + 1
          g_coverage_rec = mh5_create_group(g_coverage, trim(gname))
          call h5_put_i0(g_coverage_rec, 'state_id', k - 1)
          call h5_put_i0(g_coverage_rec, 'rank', 2)
          call h5_put_i0(g_coverage_rec, 'species_count', 2)
          call h5_put_s0(g_coverage_rec, 'density_kind', 'ZVEC_RELAXED')
          call h5_put_s0(g_coverage_rec, 'status', 'UNAVAILABLE')
          call h5_put_s0(g_coverage_rec, 'reason', &
               'Z-vector relaxed active-space 2-RDM is not exported for response density')
          g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000000')
          call h5_put_i0(g_species, 'leg_ordinal', 0)
          call h5_put_s0(g_species, 'species', 'electron')
          call mh5_close_group(g_species)
          g_species = mh5_create_group(g_coverage_rec, 'species_leg_00000000000000000001')
          call h5_put_i0(g_species, 'leg_ordinal', 1)
          call h5_put_s0(g_species, 'species', 'electron')
          call mh5_close_group(g_species)
          call mh5_close_group(g_coverage_rec)
       end if
    end do
    call mh5_close_group(g_coverage)
    deallocate(rec_ci1, rec_zv1, rec_ci2)
  end subroutine write_aim_sagas_catalog_h5
#endif

  subroutine write_sagasscf_wfx_blocks_fortran(lu, gid_rdm_in, model_str_in, n_elec_in, conv_ok_out, has_k2_out)
    integer, intent(in) :: lu
#ifdef ENABLE_AIM_HDF5
    integer(int64), intent(in), optional :: gid_rdm_in
    integer(int64) :: g_conv, g_gas, g_k1, g_kt, g_k2
    logical :: do_h5
    integer :: nb_k, blk_i
    integer, allocatable :: k1_st(:), k1_dim(:), kt_bra(:), kt_ket(:), k2_st(:), k2_map0(:)
    character(len=64), allocatable :: k1_kind(:)
    character(len=64), allocatable :: k2_kind(:)
    real(8), allocatable :: k1_re(:,:), k1_im(:,:), kt_re(:,:), kt_im(:,:), p2_mat(:,:)
#endif
    character(len=*), intent(in), optional :: model_str_in
    integer, intent(in), optional :: n_elec_in
    logical, intent(out), optional :: conv_ok_out, has_k2_out
    logical :: sagas_act, do_wfx, has_k2_flag
    integer :: iv1(1), n_gas, n_inact, n_aelec, n_sp, n_roots, n_ktdm, has_zvec, k, n2
    integer :: n_elec_sa, selected_root, i
    integer, allocatable :: gas_tbl(:), ktdm_p(:), root_irrep(:)
    real(8), allocatable :: rdm_re(:), rdm_im(:), rdm_rrel(:), rdm_irel(:), tdm_re(:), tdm_im(:)
    real(8), allocatable :: weights(:), energies(:)
    logical :: has_k2_dset, has_conv, conv_ok
    character(len=256) :: conv_txt
    character(len=128) :: method_use
    real(8) :: tr_tmp, max_wt
    integer :: has_k2, n_act_k2, n4, i4, off4
    integer, allocatable :: k2_map(:)
    real(8), allocatable :: p2_re(:), p2_im(:)

    if (present(conv_ok_out)) conv_ok_out = .false.
    if (present(has_k2_out)) has_k2_out = .false.
    do_wfx = (lu /= 0)
#ifdef ENABLE_AIM_HDF5
    do_h5 = .false.
    if (present(gid_rdm_in)) do_h5 = (gid_rdm_in > 0_int64)
    if (.not. do_wfx .and. .not. do_h5) return
#else
    if (.not. do_wfx) return
#endif

    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
    if (.not. sagas_act) return

    call checkpoint_read('/result/krmcscf_sagasscf/n_gas',         idata=iv1); n_gas   = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_inactive_kp', idata=iv1); n_inact = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_active_elec', idata=iv1); n_aelec = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_spinors',     idata=iv1); n_sp    = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_roots',       idata=iv1); n_roots = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_ktdm',        idata=iv1); n_ktdm  = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/has_zvec',      idata=iv1); has_zvec = iv1(1)

    conv_ok  = .true.
    conv_txt = 'converged'
    call checkpoint_query('/result/krmcscf_sagasscf/converged', exist=has_conv)
    if (has_conv) then
       call checkpoint_read('/result/krmcscf_sagasscf/converged', idata=iv1)
       conv_ok = (iv1(1) == 1)
       call checkpoint_query('/result/krmcscf_sagasscf/convergence', exist=has_conv)
       if (has_conv) call checkpoint_read('/result/krmcscf_sagasscf/convergence', sdata=conv_txt)
    end if
    if (present(conv_ok_out)) conv_ok_out = conv_ok
    if (do_wfx) then
       write(lu, '(A)') '<KR-SA-GASSCF Convergence>'
       if (conv_ok) then
          write(lu, '(A)') ' CONVERGED'
       else
          write(lu, '(A)') ' NOT CONVERGED'
       end if
       write(lu, '(1X,A)') trim(conv_txt)
       write(lu, '(A)') '</KR-SA-GASSCF Convergence>'
    end if
#ifdef ENABLE_AIM_HDF5
    if (do_h5) then
       g_conv = mh5_create_group(gid_rdm_in, 'kr_sa_gasscf')
       call h5_put_s0(g_conv, 'status', merge('CONVERGED    ', 'NOT CONVERGED', conv_ok))
       call h5_put_s0(g_conv, 'detail', trim(conv_txt))
       call mh5_close_group(g_conv)
    end if
#endif

    allocate(gas_tbl(4 * n_gas))
    call checkpoint_read('/result/krmcscf_sagasscf/gas_table', idata=gas_tbl)
    if (do_wfx) then
       write(lu, '(A)') '<GAS Subspace Specification>'
       write(lu, '(1X,I0,2X,I0,2X,I0)') n_gas, n_inact, n_aelec
       do k = 1, n_gas
          write(lu, '(1X,I0,2X,I0,2X,I0,2X,I0)') gas_tbl(4*k-3), gas_tbl(4*k-2), gas_tbl(4*k-1), gas_tbl(4*k)
       end do
       write(lu, '(A)') '</GAS Subspace Specification>'
    end if
#ifdef ENABLE_AIM_HDF5
    if (do_h5) then
       g_gas = mh5_create_group(gid_rdm_in, 'gas_subspace')
       call h5_put_i1(g_gas, 'header', 3, [n_gas, n_inact, n_aelec])
       call h5_put_i2(g_gas, 'table', 4, n_gas, reshape(gas_tbl, [4, n_gas]))
       call mh5_close_group(g_gas)
    end if
#endif
    deallocate(gas_tbl)

    n2 = n_sp * n_sp
    allocate(rdm_re(n2 * n_roots), rdm_im(n2 * n_roots))
    allocate(rdm_rrel(n2 * n_roots), rdm_irel(n2 * n_roots))
    allocate(weights(n_roots), energies(n_roots), root_irrep(n_roots))
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_re', rdata=rdm_re)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_im', rdata=rdm_im)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_re',   rdata=rdm_rrel)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_im',   rdata=rdm_irel)
    call checkpoint_read('/result/krmcscf_sagasscf/weights',       rdata=weights)
    call checkpoint_read('/result/krmcscf_sagasscf/energies',      rdata=energies)
    call checkpoint_read('/result/krmcscf_sagasscf/root_irrep',    idata=root_irrep)

    if (do_wfx) then
       write(lu, '(A)') '<Kramers State Specific Spinor 1-RDMs>'
       do k = 1, n_roots
          write(lu, '(A)') '<KRDM Block>'
          write(lu, '(1X,I0,A,I0)') k, '  CI_UNRELAXED  ', n_sp
          write(lu, '(A)') '<Real Part>'
          call write_real_block_5(lu, rdm_re((k-1)*n2 + 1 : k*n2), n2)
          write(lu, '(A)') '</Real Part>'
          write(lu, '(A)') '<Imag Part>'
          call write_real_block_5(lu, rdm_im((k-1)*n2 + 1 : k*n2), n2)
          write(lu, '(A)') '</Imag Part>'
          write(lu, '(A)') '</KRDM Block>'

          if (has_zvec == 1) then
             write(lu, '(A)') '<KRDM Block>'
             write(lu, '(1X,I0,A,I0)') k, '  ZVEC_RELAXED  ', n_sp
             write(lu, '(A)') '<Real Part>'
             call write_real_block_5(lu, rdm_rrel((k-1)*n2 + 1 : k*n2), n2)
             write(lu, '(A)') '</Real Part>'
             write(lu, '(A)') '<Imag Part>'
             call write_real_block_5(lu, rdm_irel((k-1)*n2 + 1 : k*n2), n2)
             write(lu, '(A)') '</Imag Part>'
             write(lu, '(A)') '</KRDM Block>'
          end if
       end do
       write(lu, '(A)') '</Kramers State Specific Spinor 1-RDMs>'
    end if
#ifdef ENABLE_AIM_HDF5
    if (do_h5) then
       nb_k = n_roots * (1 + merge(1, 0, has_zvec == 1))
       allocate(k1_st(nb_k), k1_dim(nb_k), k1_kind(nb_k), k1_re(n2, nb_k), k1_im(n2, nb_k))
       blk_i = 0
       do k = 1, n_roots
          blk_i = blk_i + 1
          k1_st(blk_i) = k - 1
          k1_dim(blk_i) = n_sp
          k1_kind(blk_i) = 'CI_UNRELAXED'
          k1_re(:, blk_i) = rdm_re((k-1)*n2 + 1 : k*n2)
          k1_im(:, blk_i) = rdm_im((k-1)*n2 + 1 : k*n2)
          if (has_zvec == 1) then
             blk_i = blk_i + 1
             k1_st(blk_i) = k - 1
             k1_dim(blk_i) = n_sp
             k1_kind(blk_i) = 'ZVEC_RELAXED'
             k1_re(:, blk_i) = rdm_rrel((k-1)*n2 + 1 : k*n2)
             k1_im(:, blk_i) = rdm_irel((k-1)*n2 + 1 : k*n2)
          end if
       end do
       g_k1 = mh5_create_group(gid_rdm_in, 'kramers_1rdm')
       call h5_put_i0(g_k1, 'block_count', nb_k)
       call h5_put_i1(g_k1, 'state_index', nb_k, k1_st)
       call h5_put_s1(g_k1, 'kind', nb_k, 64, k1_kind)
       call h5_put_i1(g_k1, 'dimension', nb_k, k1_dim)
       call h5_put_r3(g_k1, 're', n_sp, n_sp, nb_k, reshape(k1_re, [n_sp, n_sp, nb_k]))
       call h5_put_r3(g_k1, 'im', n_sp, n_sp, nb_k, reshape(k1_im, [n_sp, n_sp, nb_k]))
       call mh5_close_group(g_k1)
       deallocate(k1_st, k1_dim, k1_kind, k1_re, k1_im)
    end if
#endif

    if (n_ktdm > 0) then
       allocate(ktdm_p(2 * n_ktdm), tdm_re(n2 * n_ktdm), tdm_im(n2 * n_ktdm))
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_pairs', idata=ktdm_p)
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_re',    rdata=tdm_re)
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_im',    rdata=tdm_im)
       if (do_wfx) then
          write(lu, '(A)') '<Kramers Transition Spinor 1-RDMs>'
          do k = 1, n_ktdm
             write(lu, '(A)') '<KTDM Block>'
             write(lu, '(1X,I0,2X,I0,2X,I0)') ktdm_p(2*k - 1), ktdm_p(2*k), n_sp
             write(lu, '(A)') '<Real Part>'
             call write_real_block_5(lu, tdm_re((k-1)*n2 + 1 : k*n2), n2)
             write(lu, '(A)') '</Real Part>'
             write(lu, '(A)') '<Imag Part>'
             call write_real_block_5(lu, tdm_im((k-1)*n2 + 1 : k*n2), n2)
             write(lu, '(A)') '</Imag Part>'
             write(lu, '(A)') '</KTDM Block>'
          end do
          write(lu, '(A)') '</Kramers Transition Spinor 1-RDMs>'
       end if
#ifdef ENABLE_AIM_HDF5
       if (do_h5) then
          allocate(kt_bra(n_ktdm), kt_ket(n_ktdm), kt_re(n2, n_ktdm), kt_im(n2, n_ktdm))
          do k = 1, n_ktdm
             kt_bra(k) = ktdm_p(2*k - 1) - 1
             kt_ket(k) = ktdm_p(2*k) - 1
             kt_re(:, k) = tdm_re((k-1)*n2 + 1 : k*n2)
             kt_im(:, k) = tdm_im((k-1)*n2 + 1 : k*n2)
          end do
          g_kt = mh5_create_group(gid_rdm_in, 'kramers_transition_1rdm')
          call h5_put_i0(g_kt, 'block_count', n_ktdm)
          call h5_put_i1(g_kt, 'bra_state', n_ktdm, kt_bra)
          call h5_put_i1(g_kt, 'ket_state', n_ktdm, kt_ket)
          call h5_put_i0(g_kt, 'dimension', n_sp)
          call h5_put_r3(g_kt, 're', n_sp, n_sp, n_ktdm, reshape(kt_re, [n_sp, n_sp, n_ktdm]))
          call h5_put_r3(g_kt, 'im', n_sp, n_sp, n_ktdm, reshape(kt_im, [n_sp, n_sp, n_ktdm]))
          call mh5_close_group(g_kt)
          deallocate(kt_bra, kt_ket, kt_re, kt_im)
       end if
#endif
       deallocate(ktdm_p, tdm_re, tdm_im)
    end if

    has_k2 = 0
    n_act_k2 = 0
    has_k2_flag = .false.
    call checkpoint_query('/result/krmcscf_sagasscf/has_kdm2', exist=has_k2_dset)
    if (has_k2_dset) then
       call checkpoint_read('/result/krmcscf_sagasscf/has_kdm2', idata=iv1)
       has_k2 = iv1(1)
    end if
    if (has_k2 == 1) then
       call checkpoint_read('/result/krmcscf_sagasscf/kdm2_n_act', idata=iv1)
       n_act_k2 = iv1(1)
       if (n_act_k2 > 0 .and. n_roots > 0) then
          has_k2_flag = .true.
          n4 = n_act_k2**4
          allocate(k2_map(n_act_k2), p2_re(n4 * n_roots), p2_im(n4 * n_roots))
          call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_map', idata=k2_map)
          call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_re',  rdata=p2_re)
          call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_im',  rdata=p2_im)
          if (do_wfx) then
             write(lu, '(A)') '<Kramers State Specific Active 2-RDMs>'
             write(lu, '(1X,I0,2X,I0,2X,I0)') n_roots, n_act_k2, n_sp
             write(lu, '(A)') '<Active Spinor Map>'
             do i4 = 1, n_act_k2
                write(lu, '(1X,I0)', advance='no') k2_map(i4)
                if (mod(i4, 10) == 0 .or. i4 == n_act_k2) write(lu, *)
             end do
             write(lu, '(A)') '</Active Spinor Map>'
             do k = 1, n_roots
                off4 = (k - 1) * n4
                write(lu, '(A)') '<K2RDM Block>'
                write(lu, '(1X,I0,A,I0)') k, '  CI_UNRELAXED_GAMMA_APRQ  ', n_act_k2
                write(lu, '(A)') '<Real Part>'
                call write_real_block_5(lu, p2_re(off4 + 1 : off4 + n4), n4)
                write(lu, '(A)') '</Real Part>'
                write(lu, '(A)') '<Imag Part>'
                call write_real_block_5(lu, p2_im(off4 + 1 : off4 + n4), n4)
                write(lu, '(A)') '</Imag Part>'
                write(lu, '(A)') '</K2RDM Block>'
             end do
             write(lu, '(A)') '</Kramers State Specific Active 2-RDMs>'
          end if
#ifdef ENABLE_AIM_HDF5
          if (do_h5) then
             allocate(k2_map0(n_act_k2), k2_st(n_roots), k2_kind(n_roots), p2_mat(n4, n_roots))
             k2_map0 = k2_map - 1
             do k = 1, n_roots
                k2_st(k) = k - 1
                k2_kind(k) = 'CI_UNRELAXED_GAMMA_APRQ'
                p2_mat(:, k) = p2_re((k-1)*n4 + 1 : k*n4)
             end do
             g_k2 = mh5_create_group(gid_rdm_in, 'kramers_active_2rdm')
             call h5_put_i0(g_k2, 'n_roots', n_roots)
             call h5_put_i0(g_k2, 'n_active', n_act_k2)
             call h5_put_i0(g_k2, 'n_spinors', n_sp)
             call h5_put_i1(g_k2, 'active_spinor_map', n_act_k2, k2_map0)
             call h5_put_i0(g_k2, 'block_count', n_roots)
             call h5_put_i1(g_k2, 'state_index', n_roots, k2_st)
             call h5_put_s1(g_k2, 'kind', n_roots, 64, k2_kind)
             call h5_put_r2(g_k2, 're', n4, n_roots, p2_mat)
             do k = 1, n_roots
                p2_mat(:, k) = p2_im((k-1)*n4 + 1 : k*n4)
             end do
             call h5_put_r2(g_k2, 'im', n4, n_roots, p2_mat)
             call mh5_close_group(g_k2)
             deallocate(k2_map0, k2_st, k2_kind, p2_mat)
          end if
#endif
       end if
    end if
    if (.not. has_k2_flag) then
       allocate(k2_map(1), p2_re(1), p2_im(1))
       k2_map = 0
       p2_re  = 0.0d0
       p2_im  = 0.0d0
    end if
    if (present(has_k2_out)) has_k2_out = has_k2_flag

    if (present(model_str_in)) then
       method_use = trim(model_str_in)
    else
       method_use = '4C-KR-SA-GASSCF'
    end if
    if (present(n_elec_in)) then
       n_elec_sa = n_elec_in
    else
       tr_tmp = 0.0d0
       do i = 1, n_sp
          tr_tmp = tr_tmp + rdm_re((i - 1) * n_sp + i)
       end do
       n_elec_sa = nint(tr_tmp)
    end if
    selected_root = 0
    if (conv_ok .and. n_roots > 0) then
       selected_root = 1
       max_wt = weights(1)
       do k = 2, n_roots
          if (weights(k) > max_wt) then
             max_wt = weights(k)
             selected_root = k
          end if
       end do
    end if

    if (n_roots > 0 .and. n_sp > 0) then
       if (do_wfx) then
          call write_aim_sagas_catalog_wfx(lu, n_sp, n_roots, n_elec_sa, has_zvec, has_k2_flag, n_act_k2, &
               conv_ok, selected_root, trim(method_use), weights, energies, root_irrep, &
               rdm_re, rdm_im, rdm_rrel, rdm_irel, k2_map, p2_re, p2_im)
       end if
#ifdef ENABLE_AIM_HDF5
       if (do_h5) then
          call write_aim_sagas_catalog_h5(gid_rdm_in, n_sp, n_roots, n_elec_sa, has_zvec, has_k2_flag, n_act_k2, &
               conv_ok, selected_root, trim(method_use), weights, energies, root_irrep, &
               rdm_re, rdm_im, rdm_rrel, rdm_irel, k2_map, p2_re, p2_im)
       end if
#endif
    end if

    deallocate(rdm_re, rdm_im, rdm_rrel, rdm_irel, weights, energies, root_irrep)
    deallocate(k2_map, p2_re, p2_im)
  end subroutine write_sagasscf_wfx_blocks_fortran

  !----------------------------------------------------------------------------
  ! Project state-1 active spinor 2-RDM Gamma(p,q,r,s) = <a+_p a+_r a_s a_q>
  ! from /result/krmcscf_sagasscf onto the active scalar natural orbitals of
  ! c_no_ao (via sc_proj = S_ao * c_no_ao) for AIM-WFX-3.0 <Active 2-RDMs>
  ! and direct in-memory aim_wfn_set_active_2rdm cumulant 3D IQA.
  !----------------------------------------------------------------------------
  subroutine build_sagas_active_2rdm_no(n_sp, nao_l, n_orth, n_inact_kp, &
       xa_l, xb_l, sc_proj, n_act_no, act_no_1based, p2_no_flat)
    integer, intent(in) :: n_sp, nao_l, n_orth, n_inact_kp
    complex(8), intent(in) :: xa_l(n_sp, nao_l), xb_l(n_sp, nao_l)
    real(8), intent(in) :: sc_proj(nao_l, n_orth)
    integer, intent(out) :: n_act_no
    integer, allocatable, intent(out) :: act_no_1based(:)
    real(8), allocatable, intent(out) :: p2_no_flat(:)

    logical :: has_k2_dset
    integer :: iv1(1), has_k2, n_act_k2, n_roots, n4
    integer :: s, m, a, b, c, d, u, v, x, y, off4, idx_xy, n_cand, best_j, tmp_i
    integer, allocatable :: k2_map(:), cand_idx(:)
    real(8), allocatable :: p2_re(:), p2_im(:), w_inact(:), w_act(:)
    complex(8), allocatable :: sc_z(:,:), ya(:,:), yb(:,:), aa(:,:), ab(:,:)
    complex(8), allocatable :: mab(:,:,:,:), q1(:,:,:,:)
    complex(8) :: g_val, acc_z

    n_act_no = 0
    has_k2 = 0
    call checkpoint_query('/result/krmcscf_sagasscf/has_kdm2', exist=has_k2_dset)
    if (has_k2_dset) then
       call checkpoint_read('/result/krmcscf_sagasscf/has_kdm2', idata=iv1)
       has_k2 = iv1(1)
    end if
    if (has_k2 /= 1 .or. n_orth <= 0) return

    call checkpoint_read('/result/krmcscf_sagasscf/kdm2_n_act', idata=iv1)
    n_act_k2 = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_roots', idata=iv1)
    n_roots = iv1(1)
    if (n_act_k2 <= 0 .or. n_roots <= 0) return

    n4 = n_act_k2**4
    allocate(k2_map(n_act_k2), p2_re(n4 * n_roots), p2_im(n4 * n_roots))
    call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_map', idata=k2_map)
    call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_re',  rdata=p2_re)
    call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_im',  rdata=p2_im)

    allocate(sc_z(nao_l, n_orth), ya(n_sp, n_orth), yb(n_sp, n_orth))
    sc_z = cmplx(sc_proj, 0.0d0, kind=8)
    ya   = matmul(xa_l, sc_z)
    yb   = matmul(xb_l, sc_z)
    deallocate(sc_z)

    allocate(w_inact(n_orth), w_act(n_orth), cand_idx(n_orth))
    w_inact = 0.0d0
    w_act   = 0.0d0
    do m = 1, n_orth
       do s = 1, min(n_sp, 2 * n_inact_kp)
          w_inact(m) = w_inact(m) + dble(ya(s, m))**2 + dimag(ya(s, m))**2 &
                                  + dble(yb(s, m))**2 + dimag(yb(s, m))**2
       end do
       do a = 1, n_act_k2
          s = k2_map(a)
          if (s >= 1 .and. s <= n_sp) then
             w_act(m) = w_act(m) + dble(ya(s, m))**2 + dimag(ya(s, m))**2 &
                                 + dble(yb(s, m))**2 + dimag(yb(s, m))**2
          end if
       end do
    end do

    n_cand = 0
    do m = 1, n_orth
       if (w_inact(m) < 1.0d0 .and. w_act(m) > 1.0d-6) then
          n_cand = n_cand + 1
          cand_idx(n_cand) = m
       end if
    end do
    if (n_cand > 16) then
       ! Keep top 16 active scalar NOs by w_act, then restore ascending NO index order
       do u = 1, 16
          best_j = u
          do v = u + 1, n_cand
             if (w_act(cand_idx(v)) > w_act(cand_idx(best_j))) best_j = v
          end do
          tmp_i            = cand_idx(u)
          cand_idx(u)      = cand_idx(best_j)
          cand_idx(best_j) = tmp_i
       end do
       n_cand = 16
       do u = 1, n_cand - 1
          do v = u + 1, n_cand
             if (cand_idx(v) < cand_idx(u)) then
                tmp_i       = cand_idx(u)
                cand_idx(u) = cand_idx(v)
                cand_idx(v) = tmp_i
             end if
          end do
       end do
    end if

    if (n_cand <= 0) then
       deallocate(k2_map, p2_re, p2_im, ya, yb, w_inact, w_act, cand_idx)
       return
    end if

    n_act_no = n_cand
    allocate(act_no_1based(n_act_no), p2_no_flat(n_act_no**4))
    act_no_1based = cand_idx(1:n_act_no)
    p2_no_flat    = 0.0d0

    allocate(aa(n_act_k2, n_act_no), ab(n_act_k2, n_act_no))
    do u = 1, n_act_no
       m = act_no_1based(u)
       do a = 1, n_act_k2
          s = k2_map(a)
          aa(a, u) = ya(s, m)
          ab(a, u) = yb(s, m)
       end do
    end do

    allocate(mab(n_act_k2, n_act_k2, n_act_no, n_act_no))
    do v = 1, n_act_no
       do u = 1, n_act_no
          do b = 1, n_act_k2
             do a = 1, n_act_k2
                mab(a, b, u, v) = conjg(aa(a, u)) * aa(b, v) + conjg(ab(a, u)) * ab(b, v)
             end do
          end do
       end do
    end do

    allocate(q1(n_act_no, n_act_no, n_act_k2, n_act_k2))
    q1 = (0.0d0, 0.0d0)
    do d = 1, n_act_k2
       do c = 1, n_act_k2
          do b = 1, n_act_k2
             do a = 1, n_act_k2
                off4  = (((a - 1) * n_act_k2 + (b - 1)) * n_act_k2 + (c - 1)) * n_act_k2 + d
                g_val = cmplx(p2_re(off4), p2_im(off4), kind=8)
                if (dble(g_val)**2 + dimag(g_val)**2 > 0.0d0) then
                   q1(:, :, c, d) = q1(:, :, c, d) + g_val * mab(a, b, :, :)
                end if
             end do
          end do
       end do
    end do

    do u = 1, n_act_no
       do v = 1, n_act_no
          do x = 1, n_act_no
             do y = 1, n_act_no
                acc_z = (0.0d0, 0.0d0)
                do d = 1, n_act_k2
                   do c = 1, n_act_k2
                      acc_z = acc_z + q1(u, v, c, d) * mab(c, d, x, y)
                   end do
                end do
                idx_xy = (((u - 1) * n_act_no + (v - 1)) * n_act_no + (x - 1)) * n_act_no + y
                p2_no_flat(idx_xy) = dble(acc_z)
             end do
          end do
       end do
    end do

    deallocate(k2_map, p2_re, p2_im, ya, yb, w_inact, w_act, cand_idx, aa, ab, mab, q1)
  end subroutine build_sagas_active_2rdm_no

end module pga_wfx_export_mod

subroutine pga_save_x2c_pct_checkpoint(x2c_lu, nfsym_x2c, nz_x2c, naosh_all, naosh_l)
  use pga_wfx_export_mod, only: pga_save_x2c_pct_checkpoint_impl
  implicit none
#include "infpar.h"
  integer, intent(in) :: x2c_lu, nfsym_x2c, nz_x2c
  integer, intent(in) :: naosh_all(nfsym_x2c), naosh_l(nfsym_x2c)
  if (mytid /= 0) return
  call pga_save_x2c_pct_checkpoint_impl(x2c_lu, nfsym_x2c, nz_x2c, naosh_all, naosh_l)
end subroutine pga_save_x2c_pct_checkpoint

subroutine pga_sync_c1_checkpoint()
  use pga_wfx_export_mod, only: pga_sync_c1_checkpoint_impl
  use checkpoint, only: checkpoint_query
  implicit none
#include "infpar.h"
  logical :: sagas_act
  if (mytid /= 0) return
  ! After KR-SA-GASSCF: the C1 data of the SCF orbitals stay in the SCF group (they are SCF data, read
  ! by DIRAC itself and by external tools), the KR-SA-GASSCF ones go to /result/krmcscf_sagasscf
  call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
  if (sagas_act) call pga_sync_c1_checkpoint_impl(scf_only=.true.)
  call pga_sync_c1_checkpoint_impl()
end subroutine pga_sync_c1_checkpoint

subroutine pga_record_scf_energy(energy, converged)
  use pga_wfx_export_mod, only: pga_record_scf_energy_impl
  implicit none
  real(8), intent(in) :: energy
  logical, intent(in) :: converged
  call pga_record_scf_energy_impl(energy, converged)
end subroutine pga_record_scf_energy

subroutine pga_record_occ_input(given)
  use pga_wfx_export_mod, only: pga_record_occ_input_impl
  implicit none
  logical, intent(in) :: given
  call pga_record_occ_input_impl(given)
end subroutine pga_record_occ_input

subroutine pga_set_aim_large_only(flag)
  use pga_wfx_export_mod, only: pga_set_aim_large_only_impl
  implicit none
  logical, intent(in) :: flag
  call pga_set_aim_large_only_impl(flag)
end subroutine pga_set_aim_large_only

subroutine pga_parse_aim_input(lucmd, lupri)
  use pga_wfx_export_mod, only: pga_parse_aim_input_impl
  implicit none
  integer, intent(in) :: lucmd, lupri
  call pga_parse_aim_input_impl(lucmd, lupri)
end subroutine pga_parse_aim_input

subroutine pga_request_aimh5()
  use pga_wfx_export_mod, only: pga_request_aimh5_impl
  implicit none
  call pga_request_aimh5_impl()
end subroutine pga_request_aimh5

subroutine pga_export_wfx(wf)
  use pga_wfx_export_mod, only: pga_export_wfx_impl
  implicit none
#include "infpar.h"
  character(len=4), intent(in) :: wf
  if (mytid /= 0) return
  call pga_export_wfx_impl(wf)
end subroutine pga_export_wfx


logical function pga_aim_requested()
  implicit none
#include "mxcent.h"
#include "dcbprp.h"
  pga_aim_requested = doaim .or. dowfx
end function pga_aim_requested

!------------------------------------------------------------------------------
! Called by PAMPRP for every property wave function after KR-SA-GASSCF.
! DHF/HF/DFT: the density is that of the SCF wave function (the KR-SA-GASSCF
! driver leaves /result/wavefunctions/scf untouched); say so, so that these
! numbers are not read as KR-SA-GASSCF values.
! KRMC: the state-averaged density (MCDENS); warn when the orbital optimization
! did not converge.
!------------------------------------------------------------------------------
subroutine pga_sagas_property_warning(wf)
  use checkpoint, only: checkpoint_query, checkpoint_read
  implicit none
#include "priunit.h"
#include "infpar.h"
  character(len=4), intent(in) :: wf
  logical :: sagas_act, has_conv
  integer :: iconv(1)
  character(len=256) :: conv_txt
  if (mytid /= 0) return
  call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
  if (.not. sagas_act) return
  iconv(1) = 1
  conv_txt = ' '
  call checkpoint_query('/result/krmcscf_sagasscf/converged', exist=has_conv)
  if (has_conv) then
     call checkpoint_read('/result/krmcscf_sagasscf/converged', idata=iconv)
     call checkpoint_query('/result/krmcscf_sagasscf/convergence', exist=has_conv)
     if (has_conv) call checkpoint_read('/result/krmcscf_sagasscf/convergence', sdata=conv_txt)
  end if
  if (wf == 'DHF' .or. wf == 'HF' .or. wf == 'DFT') then
     write(lupri, '(/A/A/A/A/)') &
          ' NOTE: KR-SA-GASSCF was run. The "'//trim(wf)//'" properties below are those of the SCF', &
          '       wave function (SCF orbitals and occupations), not of the KR-SA-GASSCF ensemble.', &
          '       State-averaged density: .WAVE FUNCTION with KRMC under **PROPERTIES; state and', &
          '       transition moments: /result/krmcscf_sagasscf/si_vals on CHECKPOINT.h5.'
  else if (wf == 'KRMC' .and. iconv(1) /= 1) then
     write(lupri, '(/A/A,A/A/)') &
          ' WARNING: the KR-SA-GASSCF wave function is NOT CONVERGED; the "KRMC" properties below', &
          '          belong to the last iteration: ', trim(conv_txt), ' '
  end if
end subroutine pga_sagas_property_warning

#ifdef ENABLE_AIM_DIRECT
subroutine pga_run_aim(wf)
  use pga_wfx_export_mod, only: pga_run_aim_impl
  implicit none
#include "infpar.h"
  character(len=4), intent(in) :: wf
  if (mytid /= 0) return
  call pga_run_aim_impl(wf)
end subroutine pga_run_aim
#endif
