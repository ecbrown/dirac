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
!      exported QTAIM density selector (QTAIM_DENSITY), and external fields.
!   2) Direct native Fortran PGA-WFX-2.0 file (DIRAC.wfx) when .WFX is active
!      under **PROPERTIES, unfolding all contracted/uncontracted Cartesian and
!      2c-spherical shells (S..G, types 1..35) to unnormalized Cartesian
!      primitives, analytically verifying spinor metric orthonormality and
!      integrating both osmotic density (psi^+ psi = |psi_L|^2 + |psi_S|^2)
!      and Dirac scalar density (bar(psi) psi = |psi_L|^2 - |psi_S|^2).
!   3) Direct in-memory QTAIM & 3D Punctured-Maxwell IQA when .QTAIM is active
!      under **PROPERTIES, exporting merged Large+Small channel orbitals of the
!      full 4-component density J0 = rho_L + rho_S by default (or rho_L alone
!      with .QTAIM LARGE).
!==============================================================================

module pga_wfx_export_mod

  use checkpoint
  use dircmo
  use basis_set_datatypes, only: basis_set_info_t, compress_unc_shell
  use qtaim_dirac_bridge

  implicit none
  private

  public :: pga_sync_c1_checkpoint_impl
  public :: pga_export_wfx_impl
  public :: pga_run_qtaim_impl
  public :: pga_save_x2c_pct_checkpoint_impl
  public :: pga_record_scf_energy_impl, pga_record_occ_input_impl
  public :: pga_set_qtaim_large_only_impl, pga_parse_qtaim_input_impl

  ! SCF total energy of the last SCF output of this run (see pga_record_scf_energy_impl)
  real(8), save :: run_scf_energy = 0.0d0
  logical, save :: run_scf_energy_known = .false.
  ! whether an SCF ran in this run, and whether the input gave the occupation (.CLOSED SHELL / .OPEN SHELL)
  logical, save :: run_scf_done = .false., occ_in_input = .false.
  ! whether .QTAIM was requested in **PROPERTIES, and whether .QTAIM LARGE (rho_L only instead of J0 = rho_L + rho_S) was chosen
  logical, save :: qtaim_requested_in_run = .false., qtaim_large_only = .false.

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

  ! Called by PRPINP on entry to reset .QTAIM state before reading **PROPERTIES / **PRP F.
  subroutine pga_set_qtaim_large_only_impl(flag)
    logical, intent(in) :: flag
    qtaim_requested_in_run = .false.
    qtaim_large_only       = flag
  end subroutine pga_set_qtaim_large_only_impl

  ! Called by PRPINP when .QTAIM is matched under **PROPERTIES.
  ! Accepts optional density selector on the same line (.QTAIM LARGE, .QTAIM FULL, .QTAIM J0)
  ! or on the next non-blank/non-comment line, defaulting to full density J0 = rho_L + rho_S.
  subroutine pga_parse_qtaim_input_impl(lucmd, lupri)
    integer, intent(in) :: lucmd, lupri
    character(len=256) :: line, s, tok
    integer :: ios, ic, ib, k

    qtaim_requested_in_run = .true.
    qtaim_large_only       = .false.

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
             qtaim_large_only = .true.
          case ('FULL', 'J0')
             qtaim_large_only = .false.
          case default
             write(lupri, '(/3A/)') ' * PGA ERROR: unknown .QTAIM option "', trim(tok), &
                  '" under **PROPERTIES (expected FULL, J0, or LARGE).'
             call quit('Illegal option for .QTAIM in PRPINP.')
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
          qtaim_large_only = .true.
       case ('FULL', 'J0')
          qtaim_large_only = .false.
       case default
          write(lupri, '(/3A/)') ' * PGA ERROR: unknown .QTAIM option "', trim(tok), &
               '" under **PROPERTIES (expected FULL, J0, or LARGE).'
          call quit('Illegal option for .QTAIM in PRPINP.')
       end select
       return
    end do
  end subroutine pga_parse_qtaim_input_impl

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
       ! Keith AIMAll / QTAIM-WFX-3.0 reverse-lexicographic h-shell (types 36..56):
       ! (0,0,5), (0,1,4), ..., (5,0,0)
       itype = 36 + (lx * (13 - lx)) / 2 + ly
    case (6)
       ! Keith / QTAIM-WFX-3.0 reverse-lexicographic i-shell (types 57..84):
       ! (0,0,6), (0,1,5), ..., (6,0,0)
       itype = 57 + (lx * (15 - lx)) / 2 + ly
    case default
       if (ltot >= 7) then
          ! Higher angular momentum (> i-shell): 1 + C(ltot+2, 3) + reverse-lexicographic index,
          ! accompanied by explicit <Primitive Exponents Lx Ly Lz> in QTAIM-WFX-3.0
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

  subroutine merge_fermion_class(cmo_in, eig_in, occ_in, shid_in, &
       cmo_out, eig_out, occ_out, shid_out, nvec, ivec, joff, nfsym, nbas, norb_tot, nzc1)
    integer, intent(in) :: nfsym, nbas, norb_tot, nvec(nfsym), nzc1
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
          do iz = 1, nzc1
             cmo_out(:, joff, iz) = cmo_in(:, ivec(1) + idx1, iz)
          end do
          idx1 = idx1 + 1
       else
          eig_out(joff) = eig_in(ivec(2) + idx2)
          occ_out(joff) = occ_in(ivec(2) + idx2)
          shid_out(joff) = shid_in(ivec(2) + idx2)
          do iz = 1, nzc1
             cmo_out(:, joff, iz) = cmo_in(:, ivec(2) + idx2, iz)
          end do
          idx2 = idx2 + 1
       end if
    end do
    ivec(1) = ivec(1) + nvec(1)
    ivec(2) = ivec(2) + nvec(2)
  end subroutine merge_fermion_class

  subroutine get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "nuclei.h"
#include "symmet.h"
    integer, intent(out) :: iunique_to_all(2, nucind)
    real(8), intent(out) :: all_coord(3, nucdep), all_charge(nucdep)
    character(len=8), intent(out) :: all_names(nucdep)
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

  subroutine get_hamiltonian_and_fields(ham_str, model_str, efield, bfield)
#include "mxcent.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbpsi.h"
#include "dcbxpr.h"
    character(len=32), intent(out) :: ham_str, model_str
    real(8), intent(out) :: efield(3), bfield(3)
    integer :: k, idx
    character(len=16) :: pname
    logical :: sagas_act

    if (levyle .or. nonrel) then
       ham_str = 'LEVY-LEBLOND'
       if (dokrmc) then
          model_str = 'LEVY-LEBLOND-KRMCSCF'
       else
          model_str = 'LEVY-LEBLOND-RHF'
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
    end if

    efield = 0.0d0
    bfield = 0.0d0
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
          end select
       end if
    end do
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
#include "dgroup.h"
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
    character(len=32) :: ham_str, model_str, qtaim_dens_str
    real(8) :: efield(3), bfield(3)

    allocate(iunique_to_all(2, nucind))
    allocate(all_coord(3, nucdep))
    allocate(all_charge(nucdep))
    allocate(all_names(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield)

    if (.not. qtaim_requested_in_run) then
       qtaim_dens_str = 'NONE'
    else if (qtaim_large_only .and. mc == 2 .and. (.not. nosmlv) .and. (.not. levyle) &
         .and. nsmlsh > 0 .and. ntbas(2) > 0) then
       qtaim_dens_str = 'RHO_L'
    else
       qtaim_dens_str = 'J0'
    end if

    open(newunit=lu, file='PGA_WFX_META.txt', status='replace', action='write', form='formatted')
    write(lu, '(A,1X,A)') 'HAMILTONIAN', trim(ham_str)
    write(lu, '(A,1X,A)') 'MODEL', trim(model_str)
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
    write(lu, '(A,1X,A)') 'QTAIM_DENSITY', trim(qtaim_dens_str)
    write(lu, '(A,3(1X,ES24.16))') 'EFIELD', efield(1), efield(2), efield(3)
    write(lu, '(A,3(1X,ES24.16))') 'BFIELD', bfield(1), bfield(2), bfield(3)
    write(lu, '(A,1X,I0)') 'NUCDEP', nucdep
    do i = 1, nucdep
       write(lu, '(A,1X,I0,1X,A,4(1X,ES24.16))') 'ATOM', i, trim(all_names(i)), &
            all_charge(i), all_coord(1, i), all_coord(2, i), all_coord(3, i)
    end do
    close(lu)

    deallocate(iunique_to_all, all_coord, all_charge, all_names)
  end subroutine write_pga_meta_file

  subroutine pga_sync_c1_checkpoint_impl(cao_out, eig_out, occ_out, shid_out, &
       toterg_out, nao_c1_out, nmo_c1_out, nzc1_out, ok_out, scf_only, occ_taken_out)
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

    logical :: tobe, tobek, tobemcd, mcorb, x2cmob, sagas_act, x2cpct_act, fndlab, scfonly, sa_conv, ex_sa, mbpt_orb
    logical :: occ_taken, occ_default
    real(8) :: n_default
    external :: fndlab
    integer :: lukrmc_loc, lumcd, jrdmo, ndim_c1, ish, ifsym, i, iopen, ivec(2), joff
    integer :: nbasi, nashi, norbi, juno, icmoa, lwork_q, ierr_q
    integer :: nish_mc(2), nash_mc(2), nssh_mc(2), iash_mc(2), nasht_mc, nesht_mc
    integer :: kp_idx, g_idx, iz, n_po_tot
    real(8) :: toterg, df0
    real(8), allocatable :: cso(:), cso_bak(:), eig(:), occ(:), cao(:), cbuf(:), ebuf(:), obuf(:)
    real(8), allocatable :: dv_mc(:,:,:), uno_mc(:,:,:), eig_act(:), work_q(:)
    integer, allocatable :: ibeig(:), shid(:), sbuf(:), kp_to_iorb_sa(:)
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
             ! only for callers that report the energy (.QTAIM, .WFX), not for the plain checkpoint sync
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
             if (nz == 1) then
                uno_mc(:, :, 1) = 0.5d0 * (dv_mc(:, :, 1) + transpose(dv_mc(:, :, 1)))
                call dsyev('V', 'U', nasht_mc, uno_mc(1, 1, 1), nasht_mc, eig_act, work_q, lwork_q, ierr_q)
             else
                call qdiag(nz, nasht_mc, dv_mc, nasht_mc, nasht_mc, eig_act, 1, uno_mc, nasht_mc, nasht_mc, work_q, lwork_q, ierr_q)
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

    ! A run without an SCF whose input gives no occupation (a properties-only restart without .CLOSED SHELL or
    ! .OPEN SHELL) has only DIRAC's default: no electrons at all with two fermion irreps, so that an analysis
    ! finds N = 0 on every atom; with one irrep every electron at the charge the molecule input declares (an odd
    ! one in an open shell), or a tabulated occupation for an atom, however the orbitals were occupied. Take the
    ! occupations that the sync after the SCF stored with these orbitals, or refuse.
    occ_taken = .false.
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
          if (present(toterg_out)) write(lupri, '(A,F12.4,A,F12.4)') &
               ' * PGA: this run gives no occupations; those stored after the SCF are used. Electrons:', &
               2.0d0 * sum(occ(1:norbt)), '   DIRAC default:', n_default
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
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            npsh, ivec, joff, nfsym, ntbas(0), norbt, nzc1)
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            nish, ivec, joff, nfsym, ntbas(0), norbt, nzc1)
       do iopen = 1, nopen
          call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
               nacsh(1, iopen), ivec, joff, nfsym, ntbas(0), norbt, nzc1)
       end do
       call merge_fermion_class(cbuf, ebuf, obuf, sbuf, cao, eig, occ, shid, &
            nssh, ivec, joff, nfsym, ntbas(0), norbt, nzc1)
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

    call checkpoint_write(mobasis_grp//'/eigenvalues_C1', rdata=eig(1:norbt))
    call checkpoint_write(mobasis_grp//'/orbitals_C1',    rdata=cao(1:ndim_c1))
    call checkpoint_write(mobasis_grp//'/occupations_C1', rdata=occ(1:norbt))
    call checkpoint_write(mobasis_grp//'/shell_id_C1',    idata=shid(1:norbt))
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
    if (present(toterg_out)) toterg_out = toterg
    if (present(nao_c1_out)) nao_c1_out = ntbas(0)
    if (present(nmo_c1_out)) nmo_c1_out = norbt
    if (present(nzc1_out))   nzc1_out   = nzc1
    if (present(ok_out))     ok_out     = .true.

    deallocate(cso, eig, occ, ibeig, shid, cao)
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

  subroutine pga_export_wfx_impl(wf)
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
    logical :: ok, has_small, occ_taken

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
    real(8), allocatable :: tmp1(:,:), tmp2(:,:), work_lap(:), rdm_flat(:)
    integer, allocatable :: keep_idx(:)
    integer :: nao_l, nao_s, n_orth, n_occ_no, lwork_lap, info_lap, i, j
    real(8), allocatable :: ql_prim(:,:), qs_prim(:,:)

    integer, allocatable :: iunique_to_all(:,:)
    real(8), allocatable :: all_coord(:,:), all_charge(:)
    character(len=8), allocatable :: all_names(:)
    character(len=32) :: ham_str, model_str
    real(8) :: efield(3), bfield(3)
    integer :: lu, npert

    ! KR-SA-GASSCF: the density is the state-averaged spinor 1-RDM of /result/krmcscf_sagasscf
    ! (off-diagonal elements included), as in utils/dirac_to_expanded_wfx.py
    logical :: sagas_act, sa_conv_t, has_conv_t
    integer :: iconv_t(1), n_act_no_2rdm
    integer, allocatable :: act_no_1based(:)
    real(8), allocatable :: p2_no_flat(:)
    type(sagas_ensemble_t) :: ens
    complex(8), allocatable :: xa_l(:,:), xb_l(:,:), xa_s(:,:), xb_s(:,:), droot(:,:)
    real(8), allocatable :: occ_sp(:), sc_proj(:,:), d_root_ao(:,:), rdm_sc(:,:)
    integer, allocatable :: sp_class(:)
    integer :: n_sp, ir, ks

    call pga_sync_c1_checkpoint_impl(cao, eig, occ, shid, toterg, nao_c1, nmo_c1, nzc1_act, ok, occ_taken_out=occ_taken)
    if (.not. ok) then
       write(lupri, '(A)') ' * PGA_EXPORT_WFX WARNING: No wave function available on CHECKPOINT.'
       return
    end if
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)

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
    allocate(c_elec(nao_c1, n_kp, 4), eig_elec(n_kp), occ_elec(n_kp), shid_elec(n_kp))
    c_elec = 0.0d0
    q = 0
    do p = 1, nmo_c1
       if (shid(p) == -2) cycle
       q = q + 1
       eig_elec(q)  = eig(p)
       occ_elec(q)  = 2.0d0 * occ(p) ! total electron occupation of Kramers pair p (0..2)
       shid_elec(q) = shid(p)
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
       allocate(xa_l(n_sp, nao_l), xb_l(n_sp, nao_l))
       call quat_to_spinor_rows(nao_l, n_kp, c_elec(1:nao_l, :, :), xa_l, xb_l)
       if (has_small) then
          allocate(xa_s(n_sp, nao_s), xb_s(n_sp, nao_s))
          call quat_to_spinor_rows(nao_s, n_kp, c_elec(nao_l+1:nao_l+nao_s, :, :), xa_s, xb_s)
       end if
       do p = 1, n_kp
          occ_elec(p) = real(ens%dbar(2*p-1, 2*p-1) + ens%dbar(2*p, 2*p), kind=8)
          sp_class(p) = ens%kp_igas(p)
       end do
       do ks = 1, n_sp
          occ_sp(ks) = real(ens%dbar(ks, ks), kind=8)
       end do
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
    if (sagas_act) then
       ! Integrals with the full state-averaged 1-RDM (off-diagonal elements included)
       q_large = spinor_rdm_integral(n_sp, nao_l, xa_l, xb_l, ens%dbar, sao_l)
       q_small = 0.0d0
       if (has_small) q_small = spinor_rdm_integral(n_sp, nao_s, xa_s, xb_s, ens%dbar, sao_s)
    end if
    q_osmotic   = q_large + q_small
    q_dirac_bar = q_large - q_small

    ! Construct real orthonormal Large-component scalar natural orbitals
    allocate(d_ao_l(nao_l, nao_l), f_ao_l(nao_l, nao_l))
    d_ao_l = 0.0d0
    f_ao_l = 0.0d0
    do p = 1, n_kp
       do iq = 1, 4
          do nu = 1, nao_l
             do mu = 1, nao_l
                if ((.not. sagas_act) .and. occ_elec(p) > 0.0d0) then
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
       no_occ(j) = max(0.0d0, no_eval(i))
       c_no_ao(:, j) = matmul(x_orth, d_orth(:, i))
       no_ene(j) = dot_product(c_no_ao(:, j), matmul(tmp1, c_no_ao(:, j)))
    end do
    c_no_prim = matmul(prim_l%prim_to_ao, c_no_ao)
    n_occ_no = count(no_occ > 1.0d-12)
    if (n_occ_no == 0) n_occ_no = min(1, n_orth)

    ! Gather nuclear coordinates & Hamiltonian metadata
    allocate(iunique_to_all(2, nucind), all_coord(3, nucdep), all_charge(nucdep), all_names(nucdep))
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield)
    ! The KR-SA-GASSCF field (PGA_DIRAC_BZ) is not an .OPERATOR field; take it as the converter does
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
    if (maxval(dabs(efield)) > 1.0d-14 .or. maxval(dabs(bfield)) > 1.0d-14) then
       npert = 3
    else
       npert = 0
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

    open(newunit=lu, file='DIRAC.wfx', status='replace', action='write', form='formatted')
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
          write(lu, '(1X,A,A,A,I0,A)') 'DIRAC ', trim(model_str), &
               ' PGA-WFX-2.0 Wavefunction (state-averaged density of ', ens%n_roots, ' roots)'
       else
          write(lu, '(1X,A,A,A,I0,A)') 'DIRAC ', trim(model_str), &
               ' PGA-WFX-2.0 Wavefunction (state-averaged density of ', ens%n_roots, ' roots) NOT CONVERGED'
          write(lupri, '(A)') ' * PGA_EXPORT_WFX WARNING: KR-SA-GASSCF NOT CONVERGED; DIRAC.wfx is labelled so'
       end if
    else
       write(lu, '(1X,A,A,A,A)') 'DIRAC ', trim(model_str), ' PGA-WFX-2.0 Wavefunction (WF=', trim(wf)//')'
    end if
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

    write(lu, '(A)') '<Nuclear Names>'
    do i = 1, nucdep
       write(lu, '(1X,A)') trim(all_names(i))
    end do
    write(lu, '(A)') '</Nuclear Names>'
    write(lu, '(A)') '<Atomic Numbers>'
    do i = 1, nucdep
       write(lu, '(1X,I0)') nint(all_charge(i))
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
    write(lu, '(A)') '<Virial Ratio (-V/T)>'
    write(lu, '(1X,ES23.15)') 2.0d0
    write(lu, '(A)') '</Virial Ratio (-V/T)>'

    ! Extended PGA-WFX-2.0 / QTAIM-WFX-3.0 Blocks
    write(lu, '(A)') '<QTAIM Extended WFX Version>'
    write(lu, '(A)') ' QTAIM-WFX-3.0  DIRAC'
    write(lu, '(A)') '</QTAIM Extended WFX Version>'
    write(lu, '(A)') '<PGA Extended WFX Version>'
    write(lu, '(A)') ' PGA-WFX-2.0  DIRAC'
    write(lu, '(A)') '</PGA Extended WFX Version>'
    if (prim_l%n_prim > 0) then
       if (maxval(prim_l%lx + prim_l%ly + prim_l%lz) >= 5) then
          write(lu, '(A)') '<Primitive Exponents Lx Ly Lz>'
          do i = 1, prim_l%n_prim
             write(lu, '(3(1X,I6))') prim_l%lx(i), prim_l%ly(i), prim_l%lz(i)
          end do
          write(lu, '(A)') '</Primitive Exponents Lx Ly Lz>'
       end if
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
    write(lu, '(6(1X,ES23.15))') 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0
    write(lu, '(A)') '</External Electromagnetic Fields>'

    allocate(rdm_flat(n_orth * n_orth))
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
       write(lu, '(A)') ' 1  CI_UNRELAXED'
       call write_real_block_5(lu, rdm_flat, n_orth * n_orth)
       write(lu, '(A)') '</RDM Block>'
       write(lu, '(A)') '</State Specific 1-RDMs>'
    else
       ! KR-SA-GASSCF: every root with its weight and energy, and each root's spinor 1-RDM projected
       ! on the scalar natural orbitals of the state-averaged density (as utils/dirac_to_expanded_wfx.py).
       ! The multiplicity is the placeholder (N mod 2) + 1 of the converter.
       write(lu, '(A)') '<State Ensemble Metadata>'
       write(lu, '(1X,I0)') ens%n_roots
       do ir = 1, ens%n_roots
          write(lu, '(1X,I0,1X,I0,1X,I0,1X,ES23.15,1X,ES23.15,1X,A,I0)') &
               ir, mod(n_elec_int, 2) + 1, ens%root_irrep(ir), ens%weights(ir), ens%energies(ir), &
               'KR_SA_GASSCF_R', ir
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
             do i = 1, n_orth
                do j = 1, n_orth
                   rdm_flat((i - 1) * n_orth + j) = rdm_sc(i, j)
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
          deallocate(act_no_1based, p2_no_flat)
       end if
       deallocate(sc_proj, d_root_ao, rdm_sc, droot)
    end if
    deallocate(rdm_flat)

    write(lu, '(A)') '<Relativistic 4c and X2C Spinor Blocks>'
    write(lu, '(A)') '<Relativistic Hamiltonian>'
    write(lu, '(1X,A,1X,ES23.15)') trim(ham_str), cval
    write(lu, '(A)') '</Relativistic Hamiltonian>'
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
    write(lu, '(A)') '<Kramers Spinor Quaternion Coefficients>'
    do p = 1, n_kp
       ql_prim = matmul(prim_l%prim_to_ao, c_elec(1:nao_l, p, 1:4))
       write(lu, '(A)') '<Kramers Pair>'
       write(lu, '(1X,I0,1X,ES23.15,1X,ES23.15,1X,I0)') p, eig_elec(p), occ_elec(p), shid_elec(p)
       write(lu, '(A)') '<Large Quaternion Q0 Q1 Q2 Q3>'
       do i = 1, prim_l%n_prim
          write(lu, '(4(1X,ES23.15))') ql_prim(i, 1), ql_prim(i, 2), ql_prim(i, 3), ql_prim(i, 4)
       end do
       write(lu, '(A)') '</Large Quaternion Q0 Q1 Q2 Q3>'
       if (prim_s%n_prim > 0) then
          qs_prim = matmul(prim_s%prim_to_ao, c_elec(nao_l+1:nao_l+nao_s, p, 1:4))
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
       end do
       write(lu, '(A)') '</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       if (prim_s%n_prim > 0) then
          write(lu, '(A)') '<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
          do i = 1, prim_s%n_prim
             write(lu, '(4(1X,ES23.15))') qs_prim(i, 1), qs_prim(i, 2), -qs_prim(i, 3), qs_prim(i, 4)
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
       end do
       write(lu, '(A)') '</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       if (prim_s%n_prim > 0) then
          write(lu, '(A)') '<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
          do i = 1, prim_s%n_prim
             write(lu, '(4(1X,ES23.15))') qs_prim(i, 3), qs_prim(i, 4), qs_prim(i, 1), -qs_prim(i, 2)
          end do
          write(lu, '(A)') '</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>'
       end if
    end do
    write(lu, '(A)') '</Quaternion Kramers Spinor Basis>'
    deallocate(ql_prim)
    if (allocated(qs_prim)) deallocate(qs_prim)

    ! Emit KR-SA-GASSCF blocks (<GAS Subspace Specification>, <KRDM>, <KTDM>) if active
    call write_sagasscf_wfx_blocks_fortran(lu)

    write(lu, '(A)') '<Relativistic Density Invariants Summary>'
    write(lu, '(A,1X,ES23.15)') ' Integrated_PsiDag_Psi', q_osmotic
    write(lu, '(A,1X,ES23.15)') ' Integrated_PsiBar_Psi', q_dirac_bar
    write(lu, '(A,1X,ES23.15)') ' Integrated_Large_RhoL', q_large
    write(lu, '(A,1X,ES23.15)') ' Integrated_Small_RhoS', q_small
    write(lu, '(A,1X,ES23.15)') ' Max_Spinor_Orthonormality_Error', max_ortho_err
    write(lu, '(A)') '</Relativistic Density Invariants Summary>'
    write(lu, '(A)') '<Relativistic Response Properties>'
    write(lu, '(A)') '</Relativistic Response Properties>'
    write(lu, '(A)') '</Relativistic 4c and X2C Spinor Blocks>'
    write(lu, '(A)') '<End of WFX File>'
    close(lu)

    write(lupri, '(A/)') ' * PGA-WFX-2.0 native Fortran file written to DIRAC.wfx'

    deallocate(cao, eig, occ, shid, smat_l, sao_l, c_elec, eig_elec, occ_elec, shid_elec)
    if (allocated(smat_s)) deallocate(smat_s, sao_s)
    deallocate(d_ao_l, f_ao_l, u_s, s_eval, keep_idx, x_orth, tmp1, tmp2, d_orth, no_eval, work_lap)
    deallocate(c_no_ao, c_no_prim, no_occ, no_ene, iunique_to_all, all_coord, all_charge, all_names)
  end subroutine pga_export_wfx_impl

  subroutine write_sagasscf_wfx_blocks_fortran(lu)
    integer, intent(in) :: lu
    logical :: sagas_act
    integer :: iv1(1), n_gas, n_inact, n_aelec, n_sp, n_roots, n_ktdm, has_zvec, k, n2
    integer, allocatable :: gas_tbl(:), ktdm_p(:)
    real(8), allocatable :: rdm_re(:), rdm_im(:), rdm_rrel(:), rdm_irel(:), tdm_re(:), tdm_im(:)
    logical :: has_k2_dset, has_conv, conv_ok
    character(len=256) :: conv_txt
    integer :: has_k2, n_act_k2, n4, i4, off4
    integer, allocatable :: k2_map(:)
    real(8), allocatable :: p2_re(:), p2_im(:)

    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)
    if (.not. sagas_act) return

    call checkpoint_read('/result/krmcscf_sagasscf/n_gas',         idata=iv1); n_gas   = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_inactive_kp', idata=iv1); n_inact = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_active_elec', idata=iv1); n_aelec = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_spinors',     idata=iv1); n_sp    = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_roots',       idata=iv1); n_roots = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/n_ktdm',        idata=iv1); n_ktdm  = iv1(1)
    call checkpoint_read('/result/krmcscf_sagasscf/has_zvec',      idata=iv1); has_zvec = iv1(1)

    ! Convergence of the KR-SA-GASSCF orbital optimization (an unconverged run is still exported, but
    ! labelled; also in the title)
    conv_ok  = .true.
    conv_txt = 'converged'
    call checkpoint_query('/result/krmcscf_sagasscf/converged', exist=has_conv)
    if (has_conv) then
       call checkpoint_read('/result/krmcscf_sagasscf/converged', idata=iv1)
       conv_ok = (iv1(1) == 1)
       call checkpoint_query('/result/krmcscf_sagasscf/convergence', exist=has_conv)
       if (has_conv) call checkpoint_read('/result/krmcscf_sagasscf/convergence', sdata=conv_txt)
    end if
    write(lu, '(A)') '<KR-SA-GASSCF Convergence>'
    if (conv_ok) then
       write(lu, '(A)') ' CONVERGED'
    else
       write(lu, '(A)') ' NOT CONVERGED'
    end if
    write(lu, '(1X,A)') trim(conv_txt)
    write(lu, '(A)') '</KR-SA-GASSCF Convergence>'

    allocate(gas_tbl(4 * n_gas))
    call checkpoint_read('/result/krmcscf_sagasscf/gas_table', idata=gas_tbl)
    write(lu, '(A)') '<GAS Subspace Specification>'
    write(lu, '(1X,I0,2X,I0,2X,I0)') n_gas, n_inact, n_aelec
    do k = 1, n_gas
       write(lu, '(1X,I0,2X,I0,2X,I0,2X,I0)') gas_tbl(4*k-3), gas_tbl(4*k-2), gas_tbl(4*k-1), gas_tbl(4*k)
    end do
    write(lu, '(A)') '</GAS Subspace Specification>'
    deallocate(gas_tbl)

    n2 = n_sp * n_sp
    allocate(rdm_re(n2 * n_roots), rdm_im(n2 * n_roots))
    allocate(rdm_rrel(n2 * n_roots), rdm_irel(n2 * n_roots))
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_re', rdata=rdm_re)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_unrel_im', rdata=rdm_im)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_re',   rdata=rdm_rrel)
    call checkpoint_read('/result/krmcscf_sagasscf/krdm_rel_im',   rdata=rdm_irel)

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
    deallocate(rdm_re, rdm_im, rdm_rrel, rdm_irel)

    if (n_ktdm > 0) then
       allocate(ktdm_p(2 * n_ktdm), tdm_re(n2 * n_ktdm), tdm_im(n2 * n_ktdm))
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_pairs', idata=ktdm_p)
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_re',    rdata=tdm_re)
       call checkpoint_read('/result/krmcscf_sagasscf/ktdm_im',    rdata=tdm_im)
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
        deallocate(ktdm_p, tdm_re, tdm_im)
     end if

    ! Optional state-specific ACTIVE-space 2-RDMs (only when run with DIRAC_PGA_EXPORT_2RDM=1)
    has_k2 = 0
    call checkpoint_query('/result/krmcscf_sagasscf/has_kdm2', exist=has_k2_dset)
    if (has_k2_dset) then
       call checkpoint_read('/result/krmcscf_sagasscf/has_kdm2', idata=iv1)
       has_k2 = iv1(1)
    end if
    if (has_k2 == 1) then
       call checkpoint_read('/result/krmcscf_sagasscf/kdm2_n_act', idata=iv1)
       n_act_k2 = iv1(1)
       n4 = n_act_k2**4
       allocate(k2_map(n_act_k2), p2_re(n4 * n_roots), p2_im(n4 * n_roots))
       call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_map', idata=k2_map)
       call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_re',  rdata=p2_re)
       call checkpoint_read('/result/krmcscf_sagasscf/kdm2_act_im',  rdata=p2_im)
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
       deallocate(k2_map, p2_re, p2_im)
    end if
  end subroutine write_sagasscf_wfx_blocks_fortran

  !----------------------------------------------------------------------------
  ! Project state-1 active spinor 2-RDM Gamma(p,q,r,s) = <a+_p a+_r a_s a_q>
  ! from /result/krmcscf_sagasscf onto the active scalar natural orbitals of
  ! c_no_ao (via sc_proj = S_ao * c_no_ao) for QTAIM-WFX-3.0 <Active 2-RDMs>
  ! and direct in-memory qtaim_wfn_set_active_2rdm cumulant 3D IQA.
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

  !----------------------------------------------------------------------------
  ! Direct in-memory QTAIM + 3D Punctured-Maxwell IQA driver (.QTAIM under
  ! **PROPERTIES). Constructs qtaim_wfn* directly in RAM via iso_c_binding
  ! without writing a .wfx file. For four-component wave functions, merges the
  ! C1 Large- and Small-component raw Cartesian primitives and exports
  ! unit-normalized channel orbitals of the full density J0 = rho_L + rho_S by
  ! default (as in pyscf_bridge.py); .QTAIM LARGE exports the large-component
  ! natural orbitals of rho_L alone.
  !----------------------------------------------------------------------------
  subroutine pga_run_qtaim_impl(wf)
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
    real(8), allocatable, target :: c_no_prim(:,:), rdm1_qtaim(:), prim_exp_use(:)
    integer, allocatable :: keep_idx(:)
    integer :: n_orth, n_occ_no, lwork_lap, info_lap
    real(8) :: q_large, q_small

    integer, allocatable :: iunique_to_all(:,:)
    real(8), allocatable :: all_coord(:,:), all_charge(:)
    character(len=8), allocatable :: all_names(:)
    character(len=32) :: ham_str, model_str
    character(len=64) :: dens_desc
    real(8) :: efield(3), bfield(3), tot_z, tot_elec, net_chg

    type(sagas_ensemble_t) :: ens
    complex(8), allocatable :: xa_l(:,:), xb_l(:,:), xa_s(:,:), xb_s(:,:), droot(:,:), d_empty(:,:)
    real(8), allocatable :: sc_proj(:,:), d_root_ao(:,:), rdm_sc(:,:)
    integer :: n_act_no_2rdm
    integer, allocatable :: act_no_1based(:), is_act_mask(:)
    real(8), allocatable :: p2_no_flat(:), d1_act_flat(:)

    integer(c_int32_t) :: n_atoms_c, n_prims_c, n_mo_c, check_unit_c, perm_rep_c, status_c, rc_c
    integer(c_int32_t) :: n_theta_c, n_phi_c, n_rad_c, max_cps_c, n_cps_c, euler_c, counts_nbrc(4)
    integer(c_int32_t) :: n_inact_c, n_act_c
    integer(c_int32_t), allocatable :: ctr0_c(:), ptype_c(:)
    integer(c_int32_t), allocatable, target :: lxyz_c(:), inact_idx0_c(:), act_idx0_c(:)
    real(c_double), allocatable :: mo_occ_c(:)
    real(c_double) :: ortho_err_c, summary_c(4)
    real(c_double), allocatable :: report_c(:,:)
    integer(c_int32_t) :: n_unique_c, n_unconv_c
    type(c_ptr) :: ctx_ptr, wfn_ptr, ptr_lxyz, ptr_inact, ptr_rdm1
    type(qtaim_atom_result_c), allocatable :: atoms_c(:)
    type(qtaim_cp_c), allocatable :: cps_c(:)
    character(len=32) :: env_buf
    integer :: env_len, env_stat, tmp_grid, max_l_use
    character(len=8) :: cp_label

    qtaim_requested_in_run = .true.
    call pga_sync_c1_checkpoint_impl(cao, eig, occ, shid, toterg, nao_c1, nmo_c1, nzc1_act, ok)
    if (.not. ok) then
       write(lupri, '(A)') ' * PGA_RUN_QTAIM WARNING: No wave function available on CHECKPOINT.'
       return
    end if
    call checkpoint_query('/result/krmcscf_sagasscf/active', exist=sagas_act)

    has_small   = (mc == 2 .and. (.not. nosmlv) .and. (.not. levyle) .and. nsmlsh > 0 .and. ntbas(2) > 0)
    use_full_j0 = (has_small .and. (.not. qtaim_large_only))
    nao_l = ntbas(1)
    if (mc == 2) then
       nao_s = ntbas(2)
    else
       nao_s = 0
    end if

    call build_c1_raw_primitives(.false., prim_l)
    if (prim_l%n_prim <= 0 .or. nao_l <= 0) then
       write(lupri, '(A)') ' * PGA_RUN_QTAIM WARNING: Empty primitive basis.'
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
          write(lupri, '(A,I0,A,I0)') ' * PGA_RUN_QTAIM WARNING: /result/krmcscf_sagasscf has ', &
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
          dens_desc = 'rho_L (large-component density only, .QTAIM LARGE)'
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

       ! Build exact 1-RDM override matching QTAIM-WFX-3.0 (<State Specific 1-RDMs>)
       allocate(rdm1_qtaim(n_orth * n_orth))
       rdm1_qtaim = 0.0d0
       if (.not. sagas_act) then
          do i = 1, n_orth
             rdm1_qtaim((i - 1) * n_orth + i) = max(0.0d0, no_eval(n_orth - i + 1))
          end do
       else
          allocate(sc_proj(nao_l, n_orth), d_root_ao(nao_l, nao_l), rdm_sc(n_orth, n_orth))
          sc_proj = matmul(0.5d0 * (sao_l + transpose(sao_l)), c_no_ao)
          call spinor_rdm_to_ao(n_sp, nao_l, xa_l, xb_l, droot, d_root_ao)
          rdm_sc = matmul(transpose(sc_proj), matmul(d_root_ao, sc_proj))
          do i = 1, n_orth
             do j = 1, n_orth
                rdm1_qtaim((i - 1) * n_orth + j) = rdm_sc(i, j)
             end do
          end do
          call build_sagas_active_2rdm_no(n_sp, nao_l, n_orth, ens%n_inact_kp, &
               xa_l, xb_l, sc_proj, n_act_no_2rdm, act_no_1based, p2_no_flat)
          deallocate(sc_proj, d_root_ao, rdm_sc)
       end if

       n_prims_c    = int(prim_l%n_prim, c_int32_t)
       n_mo_c       = int(n_orth, c_int32_t)
       check_unit_c = 1_c_int32_t
       ptr_rdm1     = c_loc(rdm1_qtaim(1))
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
    call get_all_nuc_bohr(iunique_to_all, all_coord, all_charge, all_names)
    call get_hamiltonian_and_fields(ham_str, model_str, efield, bfield)
    tot_z    = sum(all_charge)
    tot_elec = sum(occ_elec)
    net_chg  = tot_z - tot_elec

    n_atoms_c = int(nucdep, c_int32_t)

    wfn_ptr = qtaim_wfn_create_raw_prims( &
         n_atoms_c, all_charge, all_coord, &
         n_prims_c, ctr0_c, ptype_c, ptr_lxyz, prim_exp_use, &
         n_mo_c, mo_occ_c, c_no_prim, ptr_rdm1, check_unit_c, &
         ortho_err_c, perm_rep_c, status_c)

    if ((.not. c_associated(wfn_ptr)) .or. status_c /= QTAIM_OK) then
       write(lupri, '(A,I0)') ' * PGA_RUN_QTAIM ERROR: qtaim_wfn_create_raw_prims failed with status ', status_c
       if (c_associated(wfn_ptr)) call qtaim_wfn_destroy(wfn_ptr)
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
          if (rdm1_qtaim((i - 1) * n_orth + i) > 1.90d0) then
             n_inact_c = n_inact_c + 1_c_int32_t
             inact_idx0_c(n_inact_c) = int(i - 1, c_int32_t)
          end if
       end do
       do u = 1, n_act_no_2rdm
          do v = 1, n_act_no_2rdm
             d1_act_flat((u - 1) * n_act_no_2rdm + v) = &
                  rdm1_qtaim((act_no_1based(u) - 1) * n_orth + act_no_1based(v))
          end do
       end do
       n_act_c   = int(n_act_no_2rdm, c_int32_t)
       ptr_inact = c_loc(inact_idx0_c(1))
       rc_c = qtaim_wfn_set_active_2rdm( &
            wfn_ptr, n_inact_c, ptr_inact, n_act_c, c_loc(act_idx0_c(1)), &
            c_loc(c_no_prim(1, 1)), d1_act_flat, p2_no_flat)
       if (rc_c /= QTAIM_OK) then
          write(lupri, '(A,I0)') ' * PGA_RUN_QTAIM WARNING: the active-space 2-RDM was refused, status ', rc_c
       end if
       deallocate(is_act_mask, inact_idx0_c, act_idx0_c, d1_act_flat, act_no_1based, p2_no_flat)
    end if

    if (qtaim_has_openmp() /= 0_c_int32_t) then
       ctx_ptr = qtaim_ctx_create(QTAIM_EXEC_OPENMP, 0_c_int32_t)
    else
       ctx_ptr = qtaim_ctx_create(QTAIM_EXEC_OSTHREAD, 0_c_int32_t)
    end if

    n_theta_c = 24_c_int32_t
    n_phi_c   = 48_c_int32_t
    n_rad_c   = 64_c_int32_t
    call get_environment_variable('DIRAC_QTAIM_NTHETA', env_buf, env_len, env_stat)
    if (env_stat == 0 .and. env_len > 0) then
       read(env_buf(1:env_len), *, iostat=env_stat) tmp_grid
       if (env_stat == 0 .and. tmp_grid >= 6) n_theta_c = int(tmp_grid, c_int32_t)
    end if
    call get_environment_variable('DIRAC_QTAIM_NPHI', env_buf, env_len, env_stat)
    if (env_stat == 0 .and. env_len > 0) then
       read(env_buf(1:env_len), *, iostat=env_stat) tmp_grid
       if (env_stat == 0 .and. tmp_grid >= 8) n_phi_c = int(tmp_grid, c_int32_t)
    end if
    call get_environment_variable('DIRAC_QTAIM_NRAD', env_buf, env_len, env_stat)
    if (env_stat == 0 .and. env_len > 0) then
       read(env_buf(1:env_len), *, iostat=env_stat) tmp_grid
       if (env_stat == 0 .and. tmp_grid >= 12) n_rad_c = int(tmp_grid, c_int32_t)
    end if

    max_cps_c = int(max(64, 16 * nucdep * nucdep), c_int32_t)
    allocate(cps_c(max_cps_c), atoms_c(nucdep))
    counts_nbrc = 0_c_int32_t
    euler_c     = 0_c_int32_t
    n_cps_c     = qtaim_find_critical_points(ctx_ptr, wfn_ptr, max_cps_c, cps_c, counts_nbrc, euler_c)
    if (n_cps_c < 0) then
       write(lupri, '(A,I0)') ' * PGA_RUN_QTAIM WARNING: critical-point search failed, status ', n_cps_c
    else if (euler_c /= 1) then
       write(lupri, '(A)') ' * PGA_RUN_QTAIM WARNING: Poincare-Hopf sum is not 1: critical points are missing'
    end if
    allocate(report_c(9, nucdep))
    ! every atom is integrated by itself (no symmetry reuse), to tol_E = 3e-4 hartree, keeping each report
    rc_c        = qtaim_host_integrate_basins(ctx_ptr, wfn_ptr, all_charge, all_coord, n_theta_c, n_phi_c, n_rad_c, &
         1_c_int32_t, QTAIM_SYM_MAXIMAL, 1_c_int32_t, atoms_c, n_unique_c, c_null_ptr, summary_c, report_c, n_unconv_c)

    write(lupri, '(/A)') ' * Direct In-Memory QTAIM & 3D Punctured-Maxwell IQA Summary (ISO C17 Bridge):'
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
    write(lupri, '(A,I0,A,I0,A,I0,A,I0)') '   Basin Grid (N_theta, N_phi, N_rad)   : (', &
         n_theta_c, ', ', n_phi_c, ', ', n_rad_c, ')   Threads = ', qtaim_ctx_num_threads(ctx_ptr)
    write(lupri, '(A,I0,A,I0,A,I0,A,I0,A,I0)') &
         '   Poincare-Hopf Topology (n-b+r-c=chi) : ', &
         counts_nbrc(1), ' - ', counts_nbrc(2), ' + ', counts_nbrc(3), ' - ', counts_nbrc(4), ' = ', euler_c

    if (n_cps_c > 0) then
       write(lupri, '(/A)') '   Certified Critical Points (Bohr, Gaussian a.u.):'
       write(lupri, '(A)')  '     #   (r, s)    X(bohr)       Y(bohr)       Z(bohr)         rho(r_c)       nabla^2 rho    Cert'
       do i = 1, n_cps_c
          select case (cps_c(i)%cp_type)
          case (QTAIM_CP_ATTRACTOR); cp_label = '(3,-3)  '
          case (QTAIM_CP_BOND);      cp_label = '(3,-1)  '
          case (QTAIM_CP_RING);      cp_label = '(3,+1)  '
          case (QTAIM_CP_CAGE);      cp_label = '(3,+3)  '
          case default;              cp_label = 'degen   '
          end select
          write(lupri, '(3X,I3,3X,A8,3F14.8,2ES16.8,3X,I1)') &
               i, cp_label, cps_c(i)%xyz(1), cps_c(i)%xyz(2), cps_c(i)%xyz(3), &
               cps_c(i)%rho, cps_c(i)%laplacian, cps_c(i)%certified
       end do
    end if

    if (rc_c == QTAIM_ERR_UNSUPPORTED) then
       write(lupri, '(/A)') ' * PGA_RUN_QTAIM WARNING: IQA not available (status -8): the data do not determine the'
       write(lupri, '(A)')  '   pair density (e.g. four-component or spin-orbit spinor channels, large-component'
       write(lupri, '(A)')  '   occupations, or fractional occupations without an active 2-RDM). V_IQA and E_IQA are NaN.'
    end if

    if (rc_c == QTAIM_OK .or. rc_c == QTAIM_ERR_UNSUPPORTED) then
       write(lupri, '(/A)') '   Atomic Basin Populations, Kinetic Integrals, & 3D Punctured-Maxwell IQA (a.u.):'
       write(lupri, '(A)')  '   Atom      Z        N(Omega)          Q(Omega)          G(Omega)          L(Omega)        V_IQA(Omega)      E_IQA(Omega)'
       do i = 1, nucdep
          write(lupri, '(3X,A6,F6.1,6F18.10)') &
               trim(all_names(i)), atoms_c(i)%nuclear_charge, &
               atoms_c(i)%pop_n, atoms_c(i)%charge_q, atoms_c(i)%kin_g, &
               atoms_c(i)%lag_l, atoms_c(i)%v_iqa, atoms_c(i)%e_iqa
       end do
       write(lupri, '(A,F18.10,A,ES14.6)') '   Sum N(Omega) / Closure dN            : ', &
            sum(atoms_c(1:nucdep)%pop_n), '   dN = ', summary_c(1)
       write(lupri, '(A,F18.10,A,ES14.6)') '   Sum Q(Omega) / Net Charge Residual   : ', &
            sum(atoms_c(1:nucdep)%charge_q), '   dQ = ', sum(atoms_c(1:nucdep)%charge_q) - net_chg
       write(lupri, '(A,ES18.10,A,ES14.6)') '   Sum L(Omega) / Max |L(Omega_A)|      : ', &
            summary_c(2), '   max|L| = ', summary_c(4)
       write(lupri, '(A,F18.10,A,F18.10)') '   Sum E_IQA(Omega) / DIRAC E_tot (Ha)  : ', &
            summary_c(3), '   E_tot = ', toterg
       do i = 1, nucdep
          write(lupri, '(A,I0,6(1X,ES23.15))') '   [QTAIM-ATOM-IEEE] ', i, &
               atoms_c(i)%pop_n, atoms_c(i)%charge_q, atoms_c(i)%kin_g, &
               atoms_c(i)%lag_l, atoms_c(i)%v_iqa, atoms_c(i)%e_iqa
       end do
       write(lupri, '(/A)') '   Basin convergence (tol_N = 5.0E-05 e, tol_E = 3.0E-04 Ha, max. 400000 rays per atom):'
       write(lupri, '(A)') '   Atom  Conv   AngErr N    AngErr E    RadErr N    RadErr L    RadErr E   BadPanels      Rays'
       do i = 1, nucdep
          write(lupri, '(3X,A6,1X,L2,5ES12.2,I12,I10)') trim(all_names(i)), report_c(9, i) > 0.5d0, &
               report_c(4, i), report_c(5, i), report_c(1, i), report_c(2, i), report_c(3, i), &
               nint(report_c(8, i)), nint(report_c(6, i))
       end do
       if (sum(report_c(8, 1:nucdep)) > 0.5d0) then
          write(lupri, '(A,I0,A)') '   NOTE: ', nint(sum(report_c(8, 1:nucdep))), &
               ' radial panels (or rays with over 16 segments) were accepted unconverged'
       end if
       if (n_unconv_c > 0) then
          write(lupri, '(A,I0,A)') ' * PGA_RUN_QTAIM WARNING: ', n_unconv_c, &
               ' atomic basins did NOT converge; their values and the sums are outside tolerance'
       else
          write(lupri, '(A)') '   All atomic basins met the angular tolerances'
       end if
    else
       write(lupri, '(A,I0)') ' * PGA_RUN_QTAIM ERROR: basin integration returned ', rc_c
    end if
    write(lupri, '(A)') ''

    if (c_associated(ctx_ptr)) call qtaim_ctx_destroy(ctx_ptr)
    call qtaim_wfn_destroy(wfn_ptr)

    deallocate(cps_c, atoms_c, ctr0_c, ptype_c, prim_exp_use, report_c)
    if (allocated(lxyz_c)) deallocate(lxyz_c)
    if (allocated(xa_l)) deallocate(xa_l, xb_l)
    if (allocated(xa_s)) deallocate(xa_s, xb_s)
    if (allocated(smat_s)) deallocate(smat_s, sao_s)
    if (allocated(smat_m)) deallocate(smat_m)
    if (allocated(idx_l)) deallocate(idx_l, idx_s)
    deallocate(cao, eig, occ, shid, smat_l, sao_l, c_elec, eig_elec, occ_elec, shid_elec)
    if (allocated(d_ao_l)) then
       deallocate(d_ao_l, u_s, s_eval, keep_idx, x_orth, tmp1, tmp2, d_orth, no_eval, work_lap)
       deallocate(c_no_ao, rdm1_qtaim)
    end if
    deallocate(c_no_prim, mo_occ_c)
    deallocate(iunique_to_all, all_coord, all_charge, all_names)
  end subroutine pga_run_qtaim_impl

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

subroutine pga_set_qtaim_large_only(flag)
  use pga_wfx_export_mod, only: pga_set_qtaim_large_only_impl
  implicit none
  logical, intent(in) :: flag
  call pga_set_qtaim_large_only_impl(flag)
end subroutine pga_set_qtaim_large_only

subroutine pga_parse_qtaim_input(lucmd, lupri)
  use pga_wfx_export_mod, only: pga_parse_qtaim_input_impl
  implicit none
  integer, intent(in) :: lucmd, lupri
  call pga_parse_qtaim_input_impl(lucmd, lupri)
end subroutine pga_parse_qtaim_input

subroutine pga_export_wfx(wf)
  use pga_wfx_export_mod, only: pga_export_wfx_impl
  implicit none
#include "infpar.h"
  character(len=4), intent(in) :: wf
  if (mytid /= 0) return
  call pga_export_wfx_impl(wf)
end subroutine pga_export_wfx

subroutine pga_run_qtaim(wf)
  use pga_wfx_export_mod, only: pga_run_qtaim_impl
  implicit none
#include "infpar.h"
  character(len=4), intent(in) :: wf
  if (mytid /= 0) return
  call pga_run_qtaim_impl(wf)
end subroutine pga_run_qtaim

logical function pga_qtaim_requested()
  implicit none
#include "mxcent.h"
#include "dcbprp.h"
  pga_qtaim_requested = doqtaim
end function pga_qtaim_requested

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
