!dirac_copyright_start
!      Copyright (c) by the authors of DIRAC.
!
!      This program is free software; you can redistribute it and/or
!      modify it under the terms of the GNU Lesser General Public
!      License version 2.1 as published by the Free Software Foundation.
!dirac_copyright_end

!==============================================================================
! Multi-Root / Multi-Symmetry Kramers-Restricted State-Averaged GASSCF
! (KR-SA-GASSCF, N_GAS = 1..8) + Coupled-Perturbed Quaternion Z-Vector Solver
! + Relativistic State-Interaction (T-even & T-odd) + Spinor Checkpoint Export
!==============================================================================

module krmc_sagasscf_mod

  use checkpoint, only: checkpoint_write
  use orbital_rotation_indices, only: &
       get_orbital_rotation_indices_pp, &
       get_orbital_rotation_indices_pn, &
       update_orbital_rotation_indices
  use krmc_sadense_mod

  implicit none
  private

  public :: krmc_sagasscf_run_impl

  type :: ci_sector_t
     integer :: isym = -1
     integer :: nroots = 0
     integer :: ndet = 0
     logical :: full_diag = .false.
     ! diagonalized by LAPACK (DSYEVD/ZHEEVD) and resolved with BLAS 3 (see setup_dense_sectors);
     ! otherwise by the original RSJACO (real) or QDIAG (complex) with the original loops
     logical :: lapack = .false.
     integer(8), allocatable :: idet(:,:)
     ! The determinant-block tables (IEL_STR, NEL_STR, NEL_STR_T, IMK2, NMK2 of /DCI_GASCIP/) that GASCIP_GENDET
     ! leaves in the common block for the sector it generated last. GASCIP_SETUP does not restore them, and the
     ! pair loops of GASCIP_CI / GASCIP_CISIG_SCREEN (densities, sigma vectors) walk the determinants block by
     ! block with them, so every sector keeps its own copy (sa_save_sector_tables, sa_gascip_setup).
     integer :: nel_str_t = 0
     integer, allocatable :: iel_str(:), nel_str(:), imk2(:,:), nmk2(:,:)
     real(8), allocatable :: cvecs(:,:)     ! (ndet*nz_ci, nroots)
     real(8), allocatable :: evals(:)       ! (nroots) total energy = ECORE + E_act
     real(8), allocatable :: full_evals(:)  ! (ndet) active+core eigenvalues when full_diag
     real(8), allocatable :: full_evecs(:,:)! (ndet*nz_ci, ndet) when full_diag
  end type ci_sector_t

  ! eigenvalue distance below which a state counts as degenerate with the root in the resolvent
  real(8), parameter :: sa_deg_thr = 1.0d-7
  ! full diagonalizations of CI sectors in this run and their wall time (seconds); calls and wall
  ! time of the CI sigma vectors (GASCIP_SVC), of the density matrices (GASCIP_RMAKDM) and of the
  ! spectral resolvent, reported at the end of the run
  integer, save :: sa_n_diag = 0, sa_n_svc = 0, sa_n_rdm = 0, sa_n_res = 0
  real(8), save :: sa_t_diag = 0.0d0, sa_t_svc = 0.0d0, sa_t_rdm = 0.0d0, sa_t_res = 0.0d0

  ! Set once per run from the environment: DIRAC_PGA_EXPORT_2RDM=1 stores the state-specific
  ! ACTIVE-space 2-RDM (DIRAC P = <CL|x+_{pq,rs}|CR>) for every root and exports it to PGA-WFX-2.0.
  logical, save :: pga_export_2rdm = .false.

  ! Zeeman terms (finite magnetic field, KU mode). The quaternion Fock, gradient and Hessian code
  ! only represents time-even operators, which see only the Kramers-summed densities. The
  ! time-odd one-electron Zeeman operator H_Z is treated here, analytically, in the canonical
  ! electronic spinor basis (2*NESHT spinors): E_Z = Re Tr(H_Z G), G = gamma^T,
  ! gamma_rs = <a+_r a_s>. zee_setup builds the spinor generators K_alpha of the orbital
  ! rotations; the driver stores H_Z and G (zee_h_*, zee_g_*) at the current orbitals. The
  ! orbitals are rotated as U = exp(-K) (measured from the dipole matrix before and after
  ! ROTCMO), hence the minus sign of the Zeeman gradient.
  logical, save :: zee_on = .false.
  integer, save :: zee_nsp = 0, zee_ntot = 0
  real(8), allocatable, save :: zee_h_re(:,:), zee_h_im(:,:)
  real(8), allocatable, save :: zee_g_re(:,:), zee_g_im(:,:)
  integer, allocatable, save :: zee_act_sp(:)
  integer, allocatable, save :: zk_ptr(:), zk_r(:), zk_s(:)
  real(8), allocatable, save :: zk_re(:), zk_im(:), zee_sgn(:)

contains

  !----------------------------------------------------------------------------
  ! Remove core-valence inter-subspace rotations for core-hole CVS-GASSCF
  ! (.CVSROT k_cvs freezes rotations between GAS(1..k_cvs) and occupied spaces
  !  Inactive or GAS(k_cvs+1..NGAS), preventing core-hole variational collapse
  !  while allowing full valence/virtual relaxation around the core hole!)
  !----------------------------------------------------------------------------
  subroutine apply_cvs_rotation_filter(k_cvs)
#include "priunit.h"
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dcbidx.h"
#include "dcbopt.h"
#include "dgroup.h"
    integer, intent(in) :: k_cvs

    integer, allocatable :: u_to_gas(:), pp_old(:), pp_new(:), pn_save(:)
    integer :: ifsym, igas, k, u_idx, ig, p, q, ityp_p, ityp_q, gas_p, gas_q
    integer :: n_keep_nr, n_keep_tot
    logical :: drop_rot

    if (k_cvs <= 0 .or. k_cvs >= ngas_dc .or. nzhope <= 0) return

    allocate(u_to_gas(max(1, nasht)))
    u_to_gas = 0
    u_idx = 0
    do ifsym = 1, nfsym
       do igas = 1, ngas_dc
          do k = 1, ngsh(ifsym, igas)
             u_idx = u_idx + 1
             if (u_idx <= nasht) u_to_gas(u_idx) = igas
          end do
       end do
    end do

    allocate(pp_old(2 * nzhope), pp_new(2 * nzhope))
    pp_old = get_orbital_rotation_indices_pp()
    if (nzxopp > 0) then
       allocate(pn_save(2 * nzxopp))
       pn_save = get_orbital_rotation_indices_pn()
    else
       allocate(pn_save(2))
       pn_save = 0
    end if

    n_keep_nr = 0
    do ig = 1, nzxope
       p = pp_old(2 * ig - 1)
       q = pp_old(2 * ig)
       ityp_p = iobtyp(p)
       ityp_q = iobtyp(q)
       gas_p = 0
       gas_q = 0
       if (ityp_p == jtact) gas_p = u_to_gas(idxg2u(p))
       if (ityp_q == jtact) gas_q = u_to_gas(idxg2u(q))

       drop_rot = .false.
       ! Freeze rotations mixing core-hole GAS(1..k_cvs) with Inactive, Valence GAS(>k_cvs), or Secondary
       if (gas_p >= 1 .and. gas_p <= k_cvs) then
          if (ityp_q == jtinac .or. ityp_q == jtsec .or. gas_q > k_cvs) drop_rot = .true.
       end if
       if (gas_q >= 1 .and. gas_q <= k_cvs) then
          if (ityp_p == jtinac .or. ityp_p == jtsec .or. gas_p > k_cvs) drop_rot = .true.
       end if

       if (.not. drop_rot) then
          n_keep_nr = n_keep_nr + 1
          pp_new(2 * n_keep_nr - 1) = p
          pp_new(2 * n_keep_nr)     = q
       end if
    end do

    n_keep_tot = n_keep_nr
    do ig = nzxope + 1, nzhope
       n_keep_tot = n_keep_tot + 1
       pp_new(2 * n_keep_tot - 1) = pp_old(2 * ig - 1)
       pp_new(2 * n_keep_tot)     = pp_old(2 * ig)
    end do

    write(lupri, '(/A,I2,A,I0,A,I0)') &
         ' * (KR-SA-GASSCF) CVS core-hole rotation filter (GAS 1..', k_cvs, &
         '): non-redundant e-e rotations ', nzxope, ' -> ', n_keep_nr

    nzxope  = n_keep_nr
    nzhope  = n_keep_tot
    nzxopeq = nzxope * nz
    nzhopeq = nzhope * nz
    nzxopt  = nzxope + nzxopp
    nzxoptq = nzxopt * nz
    nzhopt  = nzhope + nzxopp
    nzhoptq = nzhopt * nz
    lzxope  = 2 * nzhope

    call update_orbital_rotation_indices(nzhope, nzxope, nzxopp, pp_new, pn_save)
    deallocate(u_to_gas, pp_old, pp_new, pn_save)
  end subroutine apply_cvs_rotation_filter

  !----------------------------------------------------------------------------
  ! Canonical electronic Kramers-pair ordering for spinor export:
  !   [Inactive (ifsym=1..nfsym), GAS_1 (1..nfsym), ..., GAS_N (1..nfsym),
  !    Secondary (1..nfsym)]
  ! Notice for nfsym == 1 this is already the identity 1..nesht!
  !----------------------------------------------------------------------------
  subroutine build_canonical_elec_kp_map(kp_to_iorb, iorb_to_kp, kp_ifsym, kp_class, kp_igas)
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    integer, intent(out) :: kp_to_iorb(nesht), iorb_to_kp(norbt)
    integer, intent(out) :: kp_ifsym(nesht), kp_class(nesht), kp_igas(nesht)

    integer :: idx_kp, ifsym, i, igas, g_off, a_off

    iorb_to_kp = 0
    idx_kp = 0

    ! 1. Inactive Kramers pairs
    do ifsym = 1, nfsym
       g_off = iorb(ifsym) + npsh(ifsym)
       do i = 1, nish(ifsym)
          idx_kp = idx_kp + 1
          kp_to_iorb(idx_kp) = g_off + i
          iorb_to_kp(g_off + i) = idx_kp
          kp_ifsym(idx_kp) = ifsym
          kp_class(idx_kp) = -1
          kp_igas(idx_kp)  = 0
       end do
    end do

    ! 2. Active GAS_1 .. GAS_N Kramers pairs
    do igas = 1, ngas_dc
       do ifsym = 1, nfsym
          a_off = iorb(ifsym) + npsh(ifsym) + nish(ifsym)
          if (igas > 1) a_off = a_off + sum(ngsh(ifsym, 1:igas-1))
          do i = 1, ngsh(ifsym, igas)
             idx_kp = idx_kp + 1
             kp_to_iorb(idx_kp) = a_off + i
             iorb_to_kp(a_off + i) = idx_kp
             kp_ifsym(idx_kp) = ifsym
             kp_class(idx_kp) = igas
             kp_igas(idx_kp)  = igas
          end do
       end do
    end do

    ! 3. Secondary (virtual) Kramers pairs
    do ifsym = 1, nfsym
       g_off = iorb(ifsym) + npsh(ifsym) + nish(ifsym) + nash(ifsym)
       do i = 1, nssh(ifsym)
          idx_kp = idx_kp + 1
          kp_to_iorb(idx_kp) = g_off + i
          iorb_to_kp(g_off + i) = idx_kp
          kp_ifsym(idx_kp) = ifsym
          kp_class(idx_kp) = 0
          kp_igas(idx_kp)  = 0
       end do
    end do
  end subroutine build_canonical_elec_kp_map

  !----------------------------------------------------------------------------
  ! Map Molfdir active spinor index (1..2*nasht) to canonical spinor index
  ! (1..2*nesht), where Kramers pair p occupies (2*p - 1 = unbarred, 2*p = barred)
  !----------------------------------------------------------------------------
  subroutine build_molfdir_to_canon_spinor(iorb_to_kp, molf_to_sp)
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    integer, intent(in)  :: iorb_to_kp(norbt)
    integer, intent(out) :: molf_to_sp(2 * nasht)

    integer :: ifsym, ioffa, ioffb, u, g_idx, kp

    molf_to_sp = 0
    do ifsym = 1, nfsym
       ioffa = 2 * iash(ifsym)
       ioffb = ioffa + nash(ifsym)
       do u = 1, nash(ifsym)
          g_idx = iorb(ifsym) + npsh(ifsym) + nish(ifsym) + u
          kp = iorb_to_kp(g_idx)
          molf_to_sp(ioffa + u) = 2 * kp - 1
          molf_to_sp(ioffb + u) = 2 * kp
       end do
    end do
  end subroutine build_molfdir_to_canon_spinor

  !----------------------------------------------------------------------------
  ! Convert a general NORBT x NORBT x NZ quaternion MO matrix QMAT (with boson
  ! symmetry ISYM=1..NBSYM and time-reversal symmetry ITIM=+1 or -1) into the
  ! canonical electronic spinor matrix SMAT_RE + i SMAT_IM (2*NESHT x 2*NESHT),
  ! following the exact QFC2MFC convention of DIRAC (src/krmc/krmcmlf.F)!
  !----------------------------------------------------------------------------
  subroutine quat_norb_to_canon_spinor(qmat, isym, itim, iorb_to_kp, smat_re, smat_im, is_antiherm_k)
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    real(8), intent(in)  :: qmat(norbt, norbt, nz)
    integer, intent(in)  :: isym, itim
    integer, intent(in)  :: iorb_to_kp(norbt)
    real(8), intent(out) :: smat_re(2*nesht, 2*nesht), smat_im(2*nesht, 2*nesht)
    logical, intent(in), optional :: is_antiherm_k

    integer :: irep, iopsy, ifsy, jfsy, ipqz, iqz, i, j, gi, gj, kpi, kpj
    integer :: ia, ib, ja, jb
    real(8) :: v
    logical :: antih

    antih = .false.
    if (present(is_antiherm_k)) antih = is_antiherm_k

    smat_re = 0.0d0
    smat_im = 0.0d0
    irep  = max(0, isym - 1)
    iopsy = jbtof(irep, 1)

    do ifsy = 1, nfsym
       jfsy = mod(ifsy + iopsy, 2) + 1
       do j = 1, nesh(jfsy)
          gj  = iorb(jfsy) + npsh(jfsy) + j
          kpj = iorb_to_kp(gj)
          if (kpj <= 0) cycle
          ja = 2 * kpj - 1
          jb = 2 * kpj
          do i = 1, nesh(ifsy)
             gi  = iorb(ifsy) + npsh(ifsy) + i
             kpi = iorb_to_kp(gi)
             if (kpi <= 0) cycle
             ia = 2 * kpi - 1
             ib = 2 * kpi

             do ipqz = 1, nz
                iqz = ipqtoq(ipqz, irep)
                v   = qmat(gi, gj, ipqz)
                if (dabs(v) <= 0.0d0) cycle

                if (antih .or. itim == 1) then
                   ! Standard quaternion Q = q0 + q1*i + q2*j + q3*k (both T-even Hermitian and T-even anti-Hermitian K!)
                   select case (iqz)
                   case (1)
                      smat_re(ia, ja) = smat_re(ia, ja) + v
                      smat_re(ib, jb) = smat_re(ib, jb) + v
                   case (2)
                      smat_im(ia, ja) = smat_im(ia, ja) + v
                      smat_im(ib, jb) = smat_im(ib, jb) - v
                   case (3)
                      smat_re(ia, jb) = smat_re(ia, jb) + v
                      smat_re(ib, ja) = smat_re(ib, ja) - v
                   case (4)
                      smat_im(ia, jb) = smat_im(ia, jb) + v
                      smat_im(ib, ja) = smat_im(ib, ja) + v
                   end select
                else
                   ! T-odd property from PRPMAT (stored as -i*P in quaternion form; QFC2MFC multiplies by +i)
                   select case (iqz)
                   case (1)
                      smat_im(ia, ja) = smat_im(ia, ja) - v
                      smat_im(ib, jb) = smat_im(ib, jb) - v
                   case (2)
                      smat_re(ia, ja) = smat_re(ia, ja) + v
                      smat_re(ib, jb) = smat_re(ib, jb) - v
                   case (3)
                      smat_im(ia, jb) = smat_im(ia, jb) - v
                      smat_im(ib, ja) = smat_im(ib, ja) + v
                   case (4)
                      smat_re(ia, jb) = smat_re(ia, jb) + v
                      smat_re(ib, ja) = smat_re(ib, ja) + v
                   end select
                end if
             end do
          end do
       end do
    end do
  end subroutine quat_norb_to_canon_spinor

  !----------------------------------------------------------------------------
  ! Molfdir active 1-RDM -> DIRAC quaternion DV (NASHT x NASHT x NZ) for the
  ! Fock builders (RFCKMAT, GMOLITX), the energy (RENRACT) and MCDENS.
  ! GASCIP returns D(K,M) = <a+_K a_M>, which pairs with the CI Hamiltonian
  ! element-wise (E1 = Re sum_KM h_KM D_KM). RENRACT pairs DV with operator
  ! matrices as a trace (DDOT of the quaternion components = Re Tr(F DV)), so
  ! it needs DV_uv = <X+_vu>. MFC2QFC maps a Molfdir matrix element by element,
  ! so the Molfdir density is transposed first. A real symmetric density
  ! (NZ = 1) is unchanged. For NZ >= 2 omitting the transpose flips the sign
  ! of the imaginary quaternion parts of DV: for H2O in Cs, E1 (and E_DM) was
  ! off by 1.9D-5 hartree and the active Fock matrix was wrong.
  ! The generalized Fock matrix in RORBGRD/FGEN_PV (F^C DV^T + F^Q) needs the
  ! untransposed form, MFC2QFC applied to D directly ('dvu' in this module):
  ! with that, the analytic orbital gradient matches finite differences to
  ! 1D-9 for all real and imaginary parameters of H2O in Cs.
  !----------------------------------------------------------------------------
  subroutine molf_dens_to_quat(ksymm, dmolf, dq)
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    logical, intent(in)  :: ksymm
    real(8), intent(in)  :: dmolf(2*nasht, 2*nasht, 2)
    real(8), intent(out) :: dq(*)
    real(8), allocatable :: dt(:,:,:)

    allocate(dt(2*nasht, 2*nasht, 2))
    dt(:, :, 1) = transpose(dmolf(:, :, 1))
    dt(:, :, 2) = transpose(dmolf(:, :, 2))
    call mfc2qfc(ksymm, dt, dq, 0)
    deallocate(dt)
  end subroutine molf_dens_to_quat

  !----------------------------------------------------------------------------
  ! Orbital-rotation vector in the convention of the gradient (RORBGRD) and of
  ! the linear transformation (GMOLITX/RSIGOO/RSIGOC) -> convention of RUPKWOP +
  ! ROTCMO, which apply the rotation to the orbitals.
  ! RORBGRD returns g_pq = F_qp - F_pq^*, i.e. the derivative with respect to
  ! the conjugate of the parameter: for the non-real quaternion units (i, j, k)
  ! it is minus dE/dkappa of the RUPKWOP parametrization (checked against
  ! finite differences of E_SA for H2O in Cs: ratio +1/2 for the real and -1/2
  ! for the imaginary parameters). The linear transformation is consistent
  ! with the gradient (its real-imaginary coupling block has the matching
  ! sign), so the Newton step solves the Newton equations in that convention
  ! and only has to be converted before it is applied: negate the non-real
  ! quaternion components. Real groups (NZ = 1) are unchanged.
  !----------------------------------------------------------------------------
  subroutine kappa_to_rotation_convention(nxope_in, nxopp_in, vin, vout)
#include "dgroup.h"
    integer, intent(in)  :: nxope_in, nxopp_in
    real(8), intent(in)  :: vin((nxope_in + nxopp_in) * nz)
    real(8), intent(out) :: vout((nxope_in + nxopp_in) * nz)
    integer :: iz, n_ee_l

    vout   = vin
    n_ee_l = nxope_in * nz
    do iz = 1, nz
       if (ipqtoq(iz, 0) == 1) cycle
       if (nxope_in > 0) vout((iz - 1) * nxope_in + 1 : iz * nxope_in) = &
            -vin((iz - 1) * nxope_in + 1 : iz * nxope_in)
       if (nxopp_in > 0) vout(n_ee_l + (iz - 1) * nxopp_in + 1 : n_ee_l + iz * nxopp_in) = &
            -vin(n_ee_l + (iz - 1) * nxopp_in + 1 : n_ee_l + iz * nxopp_in)
    end do
  end subroutine kappa_to_rotation_convention

  !----------------------------------------------------------------------------
  ! Zeeman helpers (see the module variables zee_*)
  !----------------------------------------------------------------------------
  subroutine zee_setup(n_tot_in, nxope_in, nxopp_in, nsp_in, iorb_to_kp, molf_to_sp)
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    integer, intent(in) :: n_tot_in, nxope_in, nxopp_in, nsp_in
    integer, intent(in) :: iorb_to_kp(norbt), molf_to_sp(2*nasht)
    real(8), allocatable :: e_unit(:), q_k(:,:,:), k_re(:,:), k_im(:,:)
    integer :: ia, r, s, nnz, pass, n_ee_l

    call zee_release()
    zee_on   = .true.
    zee_nsp  = nsp_in
    zee_ntot = n_tot_in
    allocate(zee_h_re(nsp_in, nsp_in), zee_h_im(nsp_in, nsp_in))
    allocate(zee_g_re(nsp_in, nsp_in), zee_g_im(nsp_in, nsp_in))
    allocate(zee_act_sp(max(1, 2*nasht)), zee_sgn(max(1, n_tot_in)), zk_ptr(n_tot_in + 1))
    zee_h_re = 0.0d0
    zee_h_im = 0.0d0
    zee_g_re = 0.0d0
    zee_g_im = 0.0d0
    if (nasht > 0) zee_act_sp(1:2*nasht) = molf_to_sp(1:2*nasht)
    allocate(e_unit(max(1, n_tot_in)))
    e_unit = 1.0d0
    call kappa_to_rotation_convention(nxope_in, nxopp_in, e_unit, zee_sgn)
    n_ee_l = nxope_in * nz
    allocate(q_k(norbt, norbt, nz), k_re(nsp_in, nsp_in), k_im(nsp_in, nsp_in))
    ! two passes: count the non-zero elements, then store them
    do pass = 1, 2
       nnz = 0
       do ia = 1, n_tot_in
          if (pass == 1) zk_ptr(ia) = nnz + 1
          e_unit = 0.0d0
          e_unit(ia) = 1.0d0
          q_k = 0.0d0
          call rupkwop(e_unit(1), e_unit(min(n_tot_in, n_ee_l + 1)), q_k, norbt, &
               get_orbital_rotation_indices_pp(), nxope_in, &
               get_orbital_rotation_indices_pn(), nxopp_in, nz)
          call quat_norb_to_canon_spinor(q_k, 1, 1, iorb_to_kp, k_re, k_im, .true.)
          do s = 1, nsp_in
             do r = 1, nsp_in
                if (k_re(r, s) == 0.0d0 .and. k_im(r, s) == 0.0d0) cycle
                nnz = nnz + 1
                if (pass == 2) then
                   zk_r(nnz)  = r
                   zk_s(nnz)  = s
                   zk_re(nnz) = k_re(r, s)
                   zk_im(nnz) = k_im(r, s)
                end if
             end do
          end do
       end do
       if (pass == 1) then
          zk_ptr(n_tot_in + 1) = nnz + 1
          allocate(zk_r(max(1, nnz)), zk_s(max(1, nnz)), zk_re(max(1, nnz)), zk_im(max(1, nnz)))
       end if
    end do
    deallocate(e_unit, q_k, k_re, k_im)
  end subroutine zee_setup

  subroutine zee_release()
    zee_on = .false.
    if (allocated(zee_h_re))   deallocate(zee_h_re, zee_h_im, zee_g_re, zee_g_im)
    if (allocated(zee_act_sp)) deallocate(zee_act_sp)
    if (allocated(zee_sgn))    deallocate(zee_sgn)
    if (allocated(zk_ptr))     deallocate(zk_ptr)
    if (allocated(zk_r))       deallocate(zk_r, zk_s, zk_re, zk_im)
  end subroutine zee_release

  ! G = gamma^T of an active Molfdir 1-RDM (GASCIP D(u,v) = <a+_u a_v>) plus the inactive spinors
  subroutine zee_density_t(dmolf, g_re, g_im)
#include "maxash.h"
#include "dcborb.h"
    real(8), intent(in)  :: dmolf(2*nasht, 2*nasht, 2)
    real(8), intent(out) :: g_re(zee_nsp, zee_nsp), g_im(zee_nsp, zee_nsp)
    integer :: k, u, v
    g_re = 0.0d0
    g_im = 0.0d0
    do k = 1, 2 * nisht
       g_re(k, k) = 1.0d0
    end do
    do v = 1, 2 * nasht
       do u = 1, 2 * nasht
          ! gamma(sp(u), sp(v)) = D(u,v)  ->  G(sp(v), sp(u)) = D(u,v)
          g_re(zee_act_sp(v), zee_act_sp(u)) = dmolf(u, v, 1)
          g_im(zee_act_sp(v), zee_act_sp(u)) = dmolf(u, v, 2)
       end do
    end do
  end subroutine zee_density_t

  ! C = A B for complex matrices stored as (re, im)
  subroutine zee_cmul(n, a_re, a_im, b_re, b_im, c_re, c_im)
    integer, intent(in) :: n
    real(8), intent(in)  :: a_re(n,n), a_im(n,n), b_re(n,n), b_im(n,n)
    real(8), intent(out) :: c_re(n,n), c_im(n,n)
    c_re = matmul(a_re, b_re) - matmul(a_im, b_im)
    c_im = matmul(a_re, b_im) + matmul(a_im, b_re)
  end subroutine zee_cmul

  ! C = [A, B]
  subroutine zee_commutator(n, a_re, a_im, b_re, b_im, c_re, c_im)
    integer, intent(in) :: n
    real(8), intent(in)  :: a_re(n,n), a_im(n,n), b_re(n,n), b_im(n,n)
    real(8), intent(out) :: c_re(n,n), c_im(n,n)
    real(8), allocatable :: t_re(:,:), t_im(:,:)
    allocate(t_re(n,n), t_im(n,n))
    call zee_cmul(n, a_re, a_im, b_re, b_im, c_re, c_im)
    call zee_cmul(n, b_re, b_im, a_re, a_im, t_re, t_im)
    c_re = c_re - t_re
    c_im = c_im - t_im
    deallocate(t_re, t_im)
  end subroutine zee_commutator

  ! K(b) = sum_alpha b_alpha K_alpha (b in the RUPKWOP rotation convention)
  subroutine zee_kmat(b_rot, k_re, k_im)
    real(8), intent(in)  :: b_rot(zee_ntot)
    real(8), intent(out) :: k_re(zee_nsp, zee_nsp), k_im(zee_nsp, zee_nsp)
    integer :: ia, l
    k_re = 0.0d0
    k_im = 0.0d0
    do ia = 1, zee_ntot
       if (b_rot(ia) == 0.0d0) cycle
       do l = zk_ptr(ia), zk_ptr(ia + 1) - 1
          k_re(zk_r(l), zk_s(l)) = k_re(zk_r(l), zk_s(l)) + b_rot(ia) * zk_re(l)
          k_im(zk_r(l), zk_s(l)) = k_im(zk_r(l), zk_s(l)) + b_rot(ia) * zk_im(l)
       end do
    end do
  end subroutine zee_kmat

  ! out_alpha = Re Tr(K_alpha M)
  subroutine zee_project(m_re, m_im, vout)
    real(8), intent(in)  :: m_re(zee_nsp, zee_nsp), m_im(zee_nsp, zee_nsp)
    real(8), intent(out) :: vout(zee_ntot)
    integer :: ia, l
    vout = 0.0d0
    do ia = 1, zee_ntot
       do l = zk_ptr(ia), zk_ptr(ia + 1) - 1
          vout(ia) = vout(ia) + zk_re(l) * m_re(zk_s(l), zk_r(l)) - zk_im(l) * m_im(zk_s(l), zk_r(l))
       end do
    end do
  end subroutine zee_project

  ! Zeeman energy Re Tr(H_Z G) for a given G = gamma^T
  function zee_energy(g_re, g_im) result(e_z)
    real(8), intent(in) :: g_re(zee_nsp, zee_nsp), g_im(zee_nsp, zee_nsp)
    real(8) :: e_z
    e_z = sum(zee_h_re * transpose(g_re)) - sum(zee_h_im * transpose(g_im))
  end function zee_energy

  ! Zeeman orbital gradient in the convention of RORBGRD (g' = 1/2 S dE_Z/dkappa) for G = gamma^T:
  ! dE_Z/dkappa_alpha = Re Tr(K_alpha [G, H_Z])
  subroutine zee_gradient(g_re, g_im, gvec)
    real(8), intent(in)  :: g_re(zee_nsp, zee_nsp), g_im(zee_nsp, zee_nsp)
    real(8), intent(out) :: gvec(zee_ntot)
    real(8), allocatable :: m_re(:,:), m_im(:,:)
    allocate(m_re(zee_nsp, zee_nsp), m_im(zee_nsp, zee_nsp))
    call zee_commutator(zee_nsp, g_re, g_im, zee_h_re, zee_h_im, m_re, m_im)
    call zee_project(m_re, m_im, gvec)
    gvec = -0.5d0 * zee_sgn(1:zee_ntot) * gvec
    deallocate(m_re, m_im)
  end subroutine zee_gradient

  ! Zeeman part of the orbital-orbital Hessian times b (b and result in the RORBGRD convention):
  ! (H b)_alpha = 1/2 Re Tr(K_alpha ([[K_b, G], H_Z] + [G, [H_Z, K_b]])), K_b = K(S b)
  subroutine zee_hess_vec(b_drv, s_drv)
    real(8), intent(in)  :: b_drv(zee_ntot)
    real(8), intent(out) :: s_drv(zee_ntot)
    real(8), allocatable :: b_rot(:), kb_re(:,:), kb_im(:,:), t1_re(:,:), t1_im(:,:)
    real(8), allocatable :: m_re(:,:), m_im(:,:), t2_re(:,:), t2_im(:,:)
    integer :: n
    n = zee_nsp
    allocate(b_rot(zee_ntot), kb_re(n,n), kb_im(n,n), t1_re(n,n), t1_im(n,n))
    allocate(m_re(n,n), m_im(n,n), t2_re(n,n), t2_im(n,n))
    b_rot = zee_sgn(1:zee_ntot) * b_drv
    call zee_kmat(b_rot, kb_re, kb_im)
    call zee_commutator(n, kb_re, kb_im, zee_g_re, zee_g_im, t1_re, t1_im)
    call zee_commutator(n, t1_re, t1_im, zee_h_re, zee_h_im, m_re, m_im)
    call zee_commutator(n, zee_h_re, zee_h_im, kb_re, kb_im, t1_re, t1_im)
    call zee_commutator(n, zee_g_re, zee_g_im, t1_re, t1_im, t2_re, t2_im)
    m_re = m_re + t2_re
    m_im = m_im + t2_im
    call zee_project(m_re, m_im, s_drv)
    s_drv = 0.25d0 * zee_sgn(1:zee_ntot) * s_drv
    deallocate(b_rot, kb_re, kb_im, t1_re, t1_im, m_re, m_im, t2_re, t2_im)
  end subroutine zee_hess_vec

  ! Active part of the one-index transformed Zeeman operator [H_Z, K(S b)] in Molfdir indexing, to be
  ! added to the one-index transformed active one-electron Hamiltonian of the CI coupling
  subroutine zee_ci_oneindex(b_drv, z1)
#include "maxash.h"
#include "dcborb.h"
    real(8), intent(in)    :: b_drv(zee_ntot)
    real(8), intent(inout) :: z1(2*nasht, 2*nasht, 2)
    real(8), allocatable :: b_rot(:), kb_re(:,:), kb_im(:,:), c_re(:,:), c_im(:,:)
    integer :: u, v, n
    n = zee_nsp
    allocate(b_rot(zee_ntot), kb_re(n,n), kb_im(n,n), c_re(n,n), c_im(n,n))
    b_rot = zee_sgn(1:zee_ntot) * b_drv
    call zee_kmat(b_rot, kb_re, kb_im)
    call zee_commutator(n, zee_h_re, zee_h_im, kb_re, kb_im, c_re, c_im)
    do v = 1, 2 * nasht
       do u = 1, 2 * nasht
          z1(u, v, 1) = z1(u, v, 1) + c_re(zee_act_sp(u), zee_act_sp(v))
          z1(u, v, 2) = z1(u, v, 2) + c_im(zee_act_sp(u), zee_act_sp(v))
       end do
    end do
    deallocate(b_rot, kb_re, kb_im, c_re, c_im)
  end subroutine zee_ci_oneindex


  !----------------------------------------------------------------------------
  ! Input checks for a finite magnetic field (KU mode with Zeeman term)
  !----------------------------------------------------------------------------
  subroutine check_zeeman_input(bfield)
#include "priunit.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
#include "dcbopt.h"
    real(8), intent(in) :: bfield(3)
    character(len=8), parameter :: ang_labs(3) = ['XANGMOM ', 'YANGMOM ', 'ZANGMOM ']
    character(len=16) :: pname16
    character(len=8)  :: plabel(1)
    real(8) :: pfac(1)
    integer :: ax, indxpr, isyxpr, itrxpr

    ! The field operator must be totally symmetric in the point group of the calculation, else
    ! the CI sectors and the orbital rotations of the calculation are not those of the
    ! Hamiltonian with the field. A real group (NZ = 1) cannot represent the complex Zeeman
    ! matrix elements in the orbital optimization at all.
    if (nz /= 2) then
       write(lupri, '(/A/A/A)') &
            ' *** ERROR in KR-SA-GASSCF: a magnetic field needs a point group with complex algebra', &
            '     (NZ = 2) that keeps the field, e.g. C2 or C2h with the C2 axis along the field,', &
            '     or Cs with the mirror plane perpendicular to the field.'
       call quit('KR-SA-GASSCF: magnetic field needs a complex (NZ = 2) point group')
    end if
    if (nzxopp > 0) then
       write(lupri, '(/A/A)') &
            ' *** ERROR in KR-SA-GASSCF: the Zeeman terms of electron-positron rotations are not', &
            '     implemented; do not include e-p rotations (.WITHEP) together with a magnetic field.'
       call quit('KR-SA-GASSCF: magnetic field with e-p rotations not supported')
    end if
    do ax = 1, 3
       if (dabs(bfield(ax)) <= 1.0d-15) cycle
       pname16   = 'Zeeman L        '
       plabel(1) = ang_labs(ax)
       pfac(1)   = 1.0d0           ! same operator as in build_zeeman_active_mo
       indxpr    = -1
       call xprind(pname16, 1, 1, pfac, plabel, indxpr, isyxpr, itrxpr, 0)
       if (indxpr <= 0 .or. isyxpr /= 1) then
          write(lupri, '(/A,A,A/A/A)') &
               ' *** ERROR in KR-SA-GASSCF: the field component along ', ang_labs(ax)(1:1), &
               ' is not totally symmetric in the point group of', &
               '     the calculation. Use a subgroup that keeps the field (e.g. C2/C2h with the C2 axis', &
               '     along the field, or Cs with the mirror plane perpendicular to it).'
          call quit('KR-SA-GASSCF: magnetic field breaks the point-group symmetry')
       end if
    end do
  end subroutine check_zeeman_input

  !----------------------------------------------------------------------------
  ! Extract external magnetic field B = (Bx, By, Bz) from *HAMILTONIAN / env
  !----------------------------------------------------------------------------
  subroutine get_external_bfield(bfield)
#include "mxcent.h"
#include "dcbxpr.h"
#include "dcbham.h"
    real(8), intent(out) :: bfield(3)
    integer :: k, idx, ios
    character(len=16) :: pname
    character(len=128) :: env_val

    bfield = 0.0d0
    do k = 1, n1oper
       idx = ipr1op(k)
       if (idx >= 1 .and. idx <= maxprps) then
          pname = adjustl(prpnam(idx))
          select case (trim(pname))
          case ('XANGMOM')
             bfield(1) = bfield(1) + 2.0d0 * facprp(1, idx)
          case ('YANGMOM')
             bfield(2) = bfield(2) + 2.0d0 * facprp(1, idx)
          case ('ZANGMOM')
             bfield(3) = bfield(3) + 2.0d0 * facprp(1, idx)
          end select
       end if
    end do

    call get_environment_variable('PGA_DIRAC_BZ', env_val)
    if (len_trim(env_val) > 0) then
       read(env_val, *, iostat=ios) bfield(3)
    end if
  end subroutine get_external_bfield

  !----------------------------------------------------------------------------
  ! Build property operator in canonical spinor MO basis (2*NESHT x 2*NESHT)
  ! via XPRIND + PRPMAT so X2C picture-change-transformed AOPROPER integrals
  ! are used automatically when .X2C is active!
  !----------------------------------------------------------------------------
  subroutine build_prp_spinor_mo(pname_in, iptyp_in, pfac_in, plab_in, cmo, ibeig, &
       iorb_to_kp, op_re, op_im, ok_op, work, kfree, lfree)
#include "priunit.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dcbbas.h"
#include "dgroup.h"
    character(len=*), intent(in) :: pname_in, plab_in
    integer, intent(in) :: iptyp_in, ibeig(*), iorb_to_kp(norbt)
    real(8), intent(in) :: pfac_in, cmo(*)
    real(8), intent(out) :: op_re(2*nesht, 2*nesht), op_im(2*nesht, 2*nesht)
    logical, intent(out) :: ok_op
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    character(len=16) :: pname16
    character(len=8)  :: plabel(1)
    real(8) :: pfac(1), dummy_prp(2)
    real(8), allocatable :: prpmo(:,:,:)
    integer :: indxpr, isyxpr, itrxpr, iopsy, ipcmo_loc(2), npmo_loc(2), ifsym

    op_re = 0.0d0
    op_im = 0.0d0
    ok_op = .false.

    pname16   = pname_in
    plabel(1) = plab_in
    pfac(1)   = pfac_in
    indxpr    = -1
    call xprind(pname16, iptyp_in, 1, pfac, plabel, indxpr, isyxpr, itrxpr, 0)
    if (indxpr <= 0) return

    iopsy = jbtof(isyxpr - 1, 1)
    do ifsym = 1, nfsym
       ipcmo_loc(ifsym) = icmoq(ifsym)
       npmo_loc(ifsym)  = norb(ifsym)
    end do

    allocate(prpmo(norbt, norbt, nz))
    prpmo = 0.0d0
    call prpmat(indxpr, iopsy, prpmo, .true., dummy_prp, cmo, ibeig, &
         ipcmo_loc, npmo_loc, work, kfree, lfree, 0)

    call quat_norb_to_canon_spinor(prpmo, isyxpr, itrxpr, iorb_to_kp, op_re, op_im, .false.)
    deallocate(prpmo)
    ok_op = .true.
  end subroutine build_prp_spinor_mo

  !----------------------------------------------------------------------------
  ! Copy the determinant-block tables that GASCIP_GENDET has just left in /DCI_GASCIP/ into the sector
  ! (call right after GASCIP_GENDET), and make a sector current again: GASCIP_SETUP and then those tables.
  !----------------------------------------------------------------------------
  subroutine sa_save_sector_tables(sec)
#include "dcbgascip.h"
    type(ci_sector_t), intent(inout) :: sec
    sec%nel_str_t = nel_str_t
    if (allocated(sec%iel_str)) deallocate(sec%iel_str, sec%nel_str, sec%imk2, sec%nmk2)
    allocate(sec%iel_str(0:maxash_gascip), sec%nel_str(0:maxash_gascip))
    allocate(sec%imk2(-maxash_gascip:maxash_gascip, 3), sec%nmk2(-maxash_gascip:maxash_gascip, 3))
    sec%iel_str = iel_str
    sec%nel_str = nel_str
    sec%imk2    = imk2
    sec%nmk2    = nmk2
  end subroutine sa_save_sector_tables

  subroutine sa_gascip_setup(ucibos, sec)
#include "dcbgascip.h"
    logical, intent(in) :: ucibos
    type(ci_sector_t), intent(in) :: sec
    call gascip_setup(ucibos, sec%isym, 0)
    if (allocated(sec%imk2)) then
       nel_str_t = sec%nel_str_t
       iel_str   = sec%iel_str
       nel_str   = sec%nel_str
       imk2      = sec%imk2
       nmk2      = sec%nmk2
    end if
  end subroutine sa_gascip_setup

  !----------------------------------------------------------------------------
  ! Wall-clock seconds, and timed calls of the GASCIP sigma-vector and density-matrix routines
  ! (the arguments are those of GASCIP_SVC and GASCIP_RMAKDM).
  !----------------------------------------------------------------------------
  real(8) function sa_now()
    integer(8) :: c, r
    call system_clock(c, r)
    sa_now = dble(c) / dble(r)
  end function sa_now

  subroutine sa_svc(savdia, diag, svec, ndet, idet, bvec, hcore, vmuuuu, iprint)
    logical, intent(in) :: savdia
    integer, intent(in) :: ndet, iprint
    real(8) :: diag(*), svec(*), bvec(*), hcore(*), vmuuuu(*)
    integer(8) :: idet(2, *)
    real(8) :: t0
    t0 = sa_now()
    call gascip_svc(savdia, diag, svec, ndet, idet, bvec, hcore, vmuuuu, iprint)
    sa_t_svc = sa_t_svc + (sa_now() - t0)
    sa_n_svc = sa_n_svc + 1
  end subroutine sa_svc

  subroutine sa_rmakdm(calcdv, calcpv, ndet, idet, cl, cr, dv, pv, iprint)
    logical, intent(in) :: calcdv, calcpv
    integer, intent(in) :: ndet, iprint
    integer(8) :: idet(2, *)
    real(8) :: cl(*), cr(*), dv(*), pv(*)
    real(8) :: t0
    t0 = sa_now()
    call gascip_rmakdm(calcdv, calcpv, ndet, idet, cl, cr, dv, pv, iprint)
    sa_t_rdm = sa_t_rdm + (sa_now() - t0)
    sa_n_rdm = sa_n_rdm + 1
  end subroutine sa_rmakdm

  !----------------------------------------------------------------------------
  ! Upper bound of the number of determinants with nel electrons in nspinor spinors, i.e. the
  ! binomial coefficient C(nspinor, nel), limited to cap (computed in floating point).
  !----------------------------------------------------------------------------
  pure function sa_det_bound(nspinor, nel, cap) result(nb)
    integer, intent(in) :: nspinor, nel, cap
    integer :: nb
    real(8) :: c
    integer :: i, k
    k = min(nel, nspinor - nel)
    if (k < 0) k = 0
    c = 1.0d0
    do i = 1, k
       c = c * dble(nspinor - k + i) / dble(i)
       if (c > dble(cap)) exit
    end do
    nb = int(min(c, dble(cap)))
  end function sa_det_bound

  !----------------------------------------------------------------------------
  ! Number of orbital rotations above which the Hessian is not built explicitly but solved with
  ! the Krylov solver (default 200, environment variable PGA_KRYLOV_THRESH).
  !----------------------------------------------------------------------------
  integer function sa_krylov_thresh()
    character(len=64) :: env_kry
    integer :: ios_env
    sa_krylov_thresh = 200
    env_kry = ' '
    call get_environment_variable('PGA_KRYLOV_THRESH', env_kry)
    if (len_trim(env_kry) > 0) then
       read(env_kry, *, iostat=ios_env) sa_krylov_thresh
       if (ios_env /= 0) sa_krylov_thresh = 200
    end if
  end function sa_krylov_thresh

  !----------------------------------------------------------------------------
  ! A LAPACK diagonalization of a sector failed.
  !----------------------------------------------------------------------------
  subroutine sa_dense_diag_failure(isec, ndet, nz_ci, ierr)
#include "priunit.h"
    integer, intent(in) :: isec, ndet, nz_ci, ierr
    write(lupri, '(/A,I0,A,I0,A,I0)') ' *** ERROR in KR-SA-GASSCF: the LAPACK diagonalization of sector ', &
         isec, ' (NDET = ', ndet, ') failed, code ', ierr
    if (ierr == -9001) then
       write(lupri, '(A/A)') &
            '     The workspace lengths exceed the default integer of this build (32 bits with LP64 LAPACK).', &
            '     Use an ILP64 build of DIRAC and MKL, or reduce the sector.'
    else if (ierr == -9002) then
       write(lupri, '(A,A,A)') '     The workspace could not be allocated (about ', &
            trim(krmc_sadense_fmt_bytes(krmc_sadense_diag_bytes(ndet, nz_ci, .true.))), &
            '): the memory of the node is exhausted by other processes.'
    else if (ierr > 0) then
       write(lupri, '(A)') '     The divide-and-conquer eigenvalue algorithm did not converge.'
    end if
    call quit('KR-SA-GASSCF: LAPACK diagonalization of a CI sector failed')
  end subroutine sa_dense_diag_failure

  !----------------------------------------------------------------------------
  ! Called once per run, after the determinants of all sectors are known. Chooses the solver of
  ! each sector, compares the memory that the dense treatment needs with the budget, prints the
  ! plan, and stops with a precise message if a sector does not fit.
  !
  ! Every sector is diagonalized completely (the exact CI coupling of the orbital Hessian and the
  ! CI part of the relaxed densities need all eigenpairs); the memory is therefore dominated by
  ! the eigenvectors, 8*nz_ci*NDET**2 bytes per sector, which stay allocated for the whole run:
  !   eigenvectors of all sectors
  !   + the larger of  the diagonalization workspace of one sector (Hamiltonian and LAPACK
  !                    workspace, see krmc_sadense_diag_bytes)  and  the arrays of the orbital-CI
  !                    coupling (CI sigma vectors of all roots for every orbital rotation, the
  !                    explicit Hessian path, or for every Krylov vector), which are never
  !                    allocated at the same time.
  ! The budget is, in this order: the keyword .SADENSE, the environment variable DIRAC_SADENSE,
  ! 70% of the available memory of the node (never less than 1 GiB). The keyword and the
  ! variable take "<n> GB" (a memory budget) or "<n>" / "<n> DET" (a limit of NDET). Runs with a
  ! magnetic field are never refused (they were never limited), the plan only warns.
  ! DIRAC_SADENSE_SOLVER=LAPACK uses LAPACK also for small sectors (testing).
  !----------------------------------------------------------------------------
  subroutine setup_dense_sectors(n_sectors, sectors, nz_ci, n_roots_tot, n_tot, has_zeeman, &
       do_hessian, do_zvec, kw_bytes, kw_det)
#include "priunit.h"
    integer, intent(in) :: n_sectors, nz_ci, n_roots_tot, n_tot
    type(ci_sector_t), intent(inout) :: sectors(n_sectors)
    logical, intent(in) :: has_zeeman, do_hessian, do_zvec
    real(8), intent(in) :: kw_bytes, kw_det

    character(len=64) :: env_buf, lim_src, avail_src
    character(len=16) :: solver_txt, sgb
    integer :: isec, env_len, env_stat, ierr, krylov_thresh, m_max_1, m_max_z
    integer(8) :: nmax_int, maxq
    logical :: force_lapack, over, hard
    real(8) :: lim_bytes, lim_det, avail, auto_budget, budget
    real(8) :: sum_persist, max_diag, coupling, total, c_hess, c_kry, nz_hess, rr, qq, tt
    real(8), allocatable :: persist(:), diag_b(:)

    ! ---- solver ----
    force_lapack = .false.
    env_buf = ' '
    call get_environment_variable('DIRAC_SADENSE_SOLVER', env_buf, env_len, env_stat)
    if (env_stat == 0 .and. env_len >= 6) then
       if (env_buf(1:6) == 'LAPACK' .or. env_buf(1:6) == 'lapack') force_lapack = .true.
    end if
    do isec = 1, n_sectors
       sectors(isec)%lapack = force_lapack .or. (sectors(isec)%ndet > krmc_sadense_legacy_ndet)
    end do

    ! ---- limit: keyword, environment, automatic ----
    lim_bytes = 0.0d0
    lim_det   = 0.0d0
    lim_src   = 'automatic'
    if (kw_bytes > 0.0d0 .or. kw_det > 0.0d0) then
       lim_bytes = kw_bytes
       lim_det   = kw_det
       lim_src   = 'keyword .SADENSE'
    else
       env_buf = ' '
       call get_environment_variable('DIRAC_SADENSE', env_buf, env_len, env_stat)
       if (env_stat == 0 .and. env_len >= 1) then
          call krmc_sadense_parse(env_buf(1:env_len), lim_bytes, lim_det, ierr)
          if (ierr /= 0) then
             write(lupri, '(/A,A,A)') ' *** ERROR in KR-SA-GASSCF: cannot read DIRAC_SADENSE="', &
                  env_buf(1:env_len), '"'
             write(lupri, '(A)') '     Use "<number> GB" (memory budget, units B KB MB GB TB, powers of 1024), ' // &
                  '"<number>" or "<number> DET" (largest number of determinants of a sector), or AUTO.'
             call quit('KR-SA-GASSCF: invalid DIRAC_SADENSE')
          end if
          if (lim_bytes > 0.0d0 .or. lim_det > 0.0d0) lim_src = 'environment DIRAC_SADENSE'
       end if
    end if
    avail = krmc_sadense_avail_bytes(avail_src)
    if (avail >= 0.0d0) then
       auto_budget = max(krmc_sadense_auto_fraction * avail, krmc_sadense_floor_bytes)
    else
       auto_budget = krmc_sadense_fallback_bytes
    end if
    if (lim_bytes > 0.0d0) then
       budget = lim_bytes
    else
       budget = auto_budget
    end if

    ! ---- memory model ----
    allocate(persist(n_sectors), diag_b(n_sectors))
    maxq = 1
    do isec = 1, n_sectors
       persist(isec) = krmc_sadense_persist_bytes(sectors(isec)%ndet, nz_ci)
       diag_b(isec)  = krmc_sadense_diag_bytes(sectors(isec)%ndet, nz_ci, sectors(isec)%lapack)
       maxq = max(maxq, int(sectors(isec)%ndet, 8) * nz_ci)
    end do
    sum_persist = sum(persist)
    max_diag    = maxval(diag_b)

    coupling = 0.0d0
    if ((do_hessian .or. do_zvec) .and. n_tot > 0) then
       qq = dble(maxq)
       rr = dble(n_roots_tot)
       tt = dble(n_tot)
       krylov_thresh = sa_krylov_thresh()
       if (n_tot > krylov_thresh) then
          ! Krylov solver: sig_v(maxq, m_max, roots), plus the copy of its section made for the Hessian
          ! product, plus sig_z_krylov(maxq, roots, roots) in the Z-vector pass
          m_max_1 = min(n_tot, 64)
          m_max_z = min(n_tot, max(64, 18 * n_roots_tot))
          c_kry = 0.0d0
          if (do_hessian) c_kry = 2.0d0 * 8.0d0 * qq * dble(m_max_1) * rr
          if (do_zvec) c_kry = max(c_kry, 2.0d0 * 8.0d0 * qq * dble(m_max_z) * rr + 8.0d0 * qq * rr * rr)
          coupling = c_kry
       else
          ! explicit Hessian: sig_loc(maxq, n_tot, roots), copied to sig_ci_all for the Z-vector pass;
          ! BLAS-3 resolvent of all columns of one root at a time (maxq x n_tot)
          nz_hess = 1.0d0
          if (do_zvec) nz_hess = 2.0d0
          c_hess = nz_hess * 8.0d0 * qq * tt * rr + 8.0d0 * qq * tt
          coupling = c_hess
       end if
    end if
    total = sum_persist + max(max_diag, coupling)

    ! ---- print the plan ----
    write(lupri, '(/A)') '  * Dense CI sectors: every sector is diagonalized completely (all eigenpairs are kept)'
    write(lupri, '(A,I0,A)') '    solver: Jacobi (real) / QDIAG (complex) up to ', krmc_sadense_legacy_ndet, &
         ' determinants, LAPACK DSYEVD / ZHEEVD above (DIRAC_SADENSE_SOLVER=LAPACK: always)'
    if (lim_det > 0.0d0) then
       write(lupri, '(A,I0,A,A,A)') '    limit : ', nint(lim_det, 8), ' determinants per sector (', &
            trim(lim_src), ')'
    else if (lim_bytes > 0.0d0) then
       write(lupri, '(A,A,A,A,A)') '    limit : ', trim(krmc_sadense_fmt_bytes(budget)), ' of memory (', &
            trim(lim_src), ')'
    else if (avail >= 0.0d0) then
       write(lupri, '(A,A,A,A,A,A,A)') '    limit : ', trim(krmc_sadense_fmt_bytes(budget)), &
            ' of memory (automatic: 70% of the ', trim(krmc_sadense_fmt_bytes(avail)), ' available [', &
            trim(avail_src), '], at least 1 GiB)'
    else
       write(lupri, '(A,A,A)') '    limit : ', trim(krmc_sadense_fmt_bytes(budget)), &
            ' of memory (automatic: the available memory of the node is unknown)'
    end if
    write(lupri, '(A)') '    sector      NDET  solver   eigenvectors    diagonalization workspace'
    do isec = 1, n_sectors
       if (sectors(isec)%lapack) then
          solver_txt = 'LAPACK'
       else if (nz_ci == 1) then
          solver_txt = 'Jacobi'
       else
          solver_txt = 'QDIAG'
       end if
       write(lupri, '(4X,I6,I10,2X,A8,2X,A14,4X,A)') isec, sectors(isec)%ndet, trim(solver_txt), &
            trim(krmc_sadense_fmt_bytes(persist(isec))), trim(krmc_sadense_fmt_bytes(diag_b(isec)))
    end do
    write(lupri, '(A,A,A,A,A,A,A,A)') '    memory: eigenvectors ', trim(krmc_sadense_fmt_bytes(sum_persist)), &
         ' + max( diagonalization ', trim(krmc_sadense_fmt_bytes(max_diag)), ', orbital-CI coupling ', &
         trim(krmc_sadense_fmt_bytes(coupling)), ' ) = ', trim(krmc_sadense_fmt_bytes(total))

    ! ---- the limit of LAPACK with default integers (no budget can lift it), then the budget ----
    nmax_int = krmc_sadense_lapack_ndet_max()
    hard = .false.
    do isec = 1, n_sectors
       if (sectors(isec)%lapack .and. int(sectors(isec)%ndet, 8) > nmax_int) then
          hard = .true.
          write(lupri, '(/A,I0,A,I0,A)') ' *** ERROR in KR-SA-GASSCF: sector ', isec, ' has ', &
               sectors(isec)%ndet, ' determinants.'
          write(lupri, '(A,I0,A)') '     The LAPACK workspace of a complete diagonalization of more than ', nmax_int, &
               ' determinants does not fit the default integer of this build (32-bit, LP64 LAPACK).'
          write(lupri, '(A)') '     Use an ILP64 build of DIRAC and MKL, or reduce the GAS spaces or the active ' // &
               'electrons/orbitals.'
       end if
    end do
    if (hard) call quit('KR-SA-GASSCF: CI sector too large for the LAPACK integer range')

    over = .false.
    if (lim_det > 0.0d0) then
       do isec = 1, n_sectors
          if (dble(sectors(isec)%ndet) > lim_det) then
             over = .true.
             write(lupri, '(/A,I0,A,I0,A,I0,A,A,A)') ' *** ERROR in KR-SA-GASSCF: sector ', isec, ' has ', &
                  sectors(isec)%ndet, ' determinants, more than the limit of ', nint(lim_det, 8), ' (', &
                  trim(lim_src), ').'
          end if
       end do
       if (over) then
          write(lupri, '(A)') '     Raise the limit with .SADENSE under *KRMCSCF (a number of determinants, or a ' // &
               'memory budget such as "16 GB"),'
          write(lupri, '(A)') '     or with DIRAC_SADENSE in the environment; or reduce the GAS spaces or the ' // &
               'number of active electrons/orbitals.'
       end if
    else if (total > budget .and. (lim_bytes > 0.0d0 .or. any(sectors(:)%lapack))) then
       ! (with the automatic budget the sectors that were always accepted, up to 1500 determinants, are
       ! never refused: nothing that ran before must stop because other jobs fill the node)
       over = .true.
       isec = maxloc(persist, 1)
       write(sgb, '(I0)') int(total / 1024.0d0**3) + 1
       write(lupri, '(/A)') ' *** ERROR in KR-SA-GASSCF: the dense CI sectors need more memory than allowed.'
       write(lupri, '(A,I0,A,I0,A,A,A,A,A)') '     Largest sector ', isec, ': NDET = ', sectors(isec)%ndet, &
            ', eigenvectors ', trim(krmc_sadense_fmt_bytes(persist(isec))), ', diagonalization workspace ', &
            trim(krmc_sadense_fmt_bytes(diag_b(isec))), '.'
       write(lupri, '(A,A,A,I0,A)') '     Needed in total (table above): ', trim(krmc_sadense_fmt_bytes(total)), &
            ' = ', nint(total, 8), ' bytes.'
       write(lupri, '(A,A,A,I0,A,A,A)') '     Budget: ', trim(krmc_sadense_fmt_bytes(budget)), ' = ', &
            nint(budget, 8), ' bytes (', trim(lim_src), ').'
       write(lupri, '(A)') '     Raise it with the keyword .SADENSE under *KRMCSCF (next line: "' // trim(sgb) // &
            ' GB"), or with DIRAC_SADENSE="' // trim(sgb) // ' GB" in the environment (the node must have the memory);'
       write(lupri, '(A)') '     or reduce the GAS spaces or the number of active electrons/orbitals.'
    end if
    if (over) then
       if (has_zeeman) then
          write(lupri, '(A)') '  * WARNING: with a magnetic field the limit is not enforced (it never was): ' // &
               'the run continues.'
       else
          call quit('KR-SA-GASSCF: dense CI sectors exceed the memory budget')
       end if
    end if
    if ((lim_det > 0.0d0 .or. (lim_bytes <= 0.0d0 .and. total > budget)) .and. avail >= 0.0d0 .and. &
         total > avail .and. .not. over) then
       write(lupri, '(A,A,A,A,A)') '  * WARNING: the dense CI needs ', trim(krmc_sadense_fmt_bytes(total)), &
            ', more than the ', trim(krmc_sadense_fmt_bytes(avail)), ' available now.'
    end if
    deallocate(persist, diag_b)
  end subroutine setup_dense_sectors

  !----------------------------------------------------------------------------
  ! Solve GAS-CI across all sectors, returning state energies, CI vectors,
  ! state-specific active RDMs, and state-averaged active 1-RDM & 2-RDM.
  !----------------------------------------------------------------------------
  subroutine solve_all_ci_sectors(n_sectors, sectors, n_roots_tot, root_sec, root_loc, &
       weights, cmo, ibeig, fc, fcac, h2ac, ecore_out, e_states, &
dvmolf_states, dvmolf_avg, pvmolf_avg, pvmolf_states, zeeman_act_re, zeeman_act_im, has_zeeman, &
       work, kfree, lfree)
#include "priunit.h"
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dcbopt.h"
#include "dcbham.h"
#include "dgroup.h"
    integer, intent(in) :: n_sectors, n_roots_tot
    type(ci_sector_t), intent(inout) :: sectors(n_sectors)
    integer, intent(in) :: root_sec(n_roots_tot), root_loc(n_roots_tot)
    real(8), intent(in) :: weights(n_roots_tot), cmo(*)
    integer, intent(in) :: ibeig(*)
    real(8), intent(inout) :: fc(*), fcac(*), h2ac(*)
    real(8), intent(out) :: ecore_out, e_states(n_roots_tot)
    real(8), intent(out) :: dvmolf_states(2*nasht, 2*nasht, 2, n_roots_tot)
    real(8), intent(out) :: dvmolf_avg(2*nasht, 2*nasht, 2)
    real(8), intent(out) :: pvmolf_avg(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2)
    real(8), intent(inout) :: pvmolf_states(:,:,:,:,:,:)
    real(8), intent(in) :: zeeman_act_re(2*nasht, 2*nasht), zeeman_act_im(2*nasht, 2*nasht)
    logical, intent(in) :: has_zeeman
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    integer :: nz_ci, isec, ndet, nrt, ierr, ir, k, l, off_im
    integer(8) :: tick0, tick1, tick_rate
    real(8) :: dummy_r(2), hi_dummy(1)
    real(8), allocatable :: fcacm(:,:,:), muuuu(:), hmat(:), eig_all(:), vec_all(:,:)
    real(8), allocatable :: dv_tmp(:,:,:), pv_tmp(:,:,:,:,:)

    nz_ci = nz_in_ci
    if (has_zeeman) nz_ci = 2

    ! 1. Inactive core Fock matrix FC and core energy ECORE
    call rgetfc(.false., cmo, fc, ecore_out, work(kfree), lfree)
    call rgetac(fc, fcac, 0)

    allocate(fcacm(2*nasht, 2*nasht, 2))
    fcacm = 0.0d0
    call qfc2mfc(fcac, fcacm, 1, 1, 0)
    if (has_zeeman) then
       fcacm(:, :, 1) = fcacm(:, :, 1) + zeeman_act_re
       fcacm(:, :, 2) = fcacm(:, :, 2) + zeeman_act_im
    end if

    ! 2. Active 2-electron integrals H2AC -> Molfdir MUUUU
    call rgeth2(dummy_r, h2ac, dummy_r, ibeig, .false., .true., .true., work(kfree), lfree)
    allocate(muuuu((2*nasht)**4 * 2))
    muuuu = 0.0d0
    if (naelec > 1) then
       call dnz32m(h2ac, muuuu, 0)
    end if

    ! 3. Diagonalize each symmetry sector (completely: the exact CI coupling of the orbital Hessian
    !    and the CI part of the relaxed densities need all eigenpairs). setup_dense_sectors has
    !    checked once that every sector fits the memory budget and chose the solver: the original
    !    Jacobi (real) / QDIAG (complex) routines for sectors of up to 1500 determinants, LAPACK above.
    do isec = 1, n_sectors
       ndet = sectors(isec)%ndet
       nrt  = sectors(isec)%nroots
       if (nrt <= 0) cycle

       call sa_gascip_setup(opt_ucibos, sectors(isec))

       sectors(isec)%full_diag = .true.
       if (.not. allocated(sectors(isec)%full_evals)) then
          allocate(sectors(isec)%full_evals(ndet))
          allocate(sectors(isec)%full_evecs(ndet * nz_ci, ndet))
       end if
       call system_clock(tick0, tick_rate)

       if (.not. sectors(isec)%lapack) then
          allocate(hmat(ndet * ndet * max(2, nz_ci)))
          hmat = 0.0d0
          off_im = ndet * ndet + 1
          call gascip_makeh(.true., 1, ndet, sectors(isec)%idet, hmat(1), hmat(off_im), fcacm, muuuu)
          if (has_zeeman .and. nz == 1) then
             ! Add imaginary Zeeman 1e contribution when underlying orbital group was real (NZ==1)
             call add_imag_1e_ci_ham(ndet, sectors(isec)%idet, zeeman_act_im, hmat(off_im))
          end if

          if (nz_ci == 1) then
             call rsjaco(ndet, ndet, ndet, hmat(1), sectors(isec)%full_evals, &
                  1, 1, 0, sectors(isec)%full_evecs)
          else
             ! QDIAG stores complex eigenvectors as VEC(ndet, ndet, 2) [all Re columns, then all Im columns];
             ! interleave into GASCIP format (Re_1..ndet, Im_1..ndet) per column!
             allocate(vec_all(ndet, 2 * ndet))
             vec_all = 0.0d0
             call qdiag(2, ndet, hmat(1), ndet, ndet, sectors(isec)%full_evals, &
                  1, vec_all, ndet, ndet, work(kfree), lfree, ierr)
             if (ierr /= 0) call quit('*** ERROR in KR-SA-GASSCF: QDIAG failed ***')
             do k = 1, ndet
                sectors(isec)%full_evecs(1:ndet, k)        = vec_all(1:ndet, k)
                sectors(isec)%full_evecs(ndet+1:2*ndet, k) = vec_all(1:ndet, ndet + k)
             end do
             deallocate(vec_all)
          end if
          deallocate(hmat)
       else if (nz_ci == 1) then
          ! real symmetric Hamiltonian: GASCIP_MAKEH writes it into the eigenvector array, which
          ! DSYEVD overwrites with the eigenvectors (no second matrix)
          call gascip_makeh(.true., 1, ndet, sectors(isec)%idet, sectors(isec)%full_evecs(1, 1), &
               hi_dummy(1), fcacm, muuuu)
          call krmc_sadense_diag_real(ndet, sectors(isec)%full_evecs, sectors(isec)%full_evals, ierr)
          if (ierr /= 0) call sa_dense_diag_failure(isec, ndet, nz_ci, ierr)
       else
          ! complex Hermitian Hamiltonian [HR | HI]; ZHEEVD works in the eigenvector array, the
          ! Hamiltonian is released before its workspace is allocated
          allocate(hmat(ndet * ndet * 2))
          hmat = 0.0d0
          off_im = ndet * ndet + 1
          call gascip_makeh(.true., 1, ndet, sectors(isec)%idet, hmat(1), hmat(off_im), fcacm, muuuu)
          if (has_zeeman .and. nz == 1) then
             call add_imag_1e_ci_ham(ndet, sectors(isec)%idet, zeeman_act_im, hmat(off_im))
          end if
          call krmc_sadense_diag_complex(ndet, hmat, sectors(isec)%full_evals, sectors(isec)%full_evecs, ierr)
          if (allocated(hmat)) deallocate(hmat)
          if (ierr /= 0) call sa_dense_diag_failure(isec, ndet, nz_ci, ierr)
       end if

       call system_clock(tick1)
       sa_n_diag = sa_n_diag + 1
       sa_t_diag = sa_t_diag + dble(tick1 - tick0) / dble(tick_rate)

       sectors(isec)%full_evals = sectors(isec)%full_evals + ecore_out
       do k = 1, nrt
          sectors(isec)%evals(k) = sectors(isec)%full_evals(k)
          sectors(isec)%cvecs(1:ndet*nz_ci, k) = sectors(isec)%full_evecs(1:ndet*nz_ci, k)
       end do
    end do

    ! 4. Compute state-specific active 1-RDMs & 2-RDMs and ensemble averages
    dvmolf_states = 0.0d0
    dvmolf_avg    = 0.0d0
    pvmolf_avg    = 0.0d0
    allocate(dv_tmp(2*nasht, 2*nasht, 2))
    allocate(pv_tmp(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2))

    do ir = 1, n_roots_tot
       isec = root_sec(ir)
       l    = root_loc(ir)
       ndet = sectors(isec)%ndet
       e_states(ir) = sectors(isec)%evals(l)

       call sa_gascip_setup(opt_ucibos, sectors(isec))
       dv_tmp = 0.0d0
       pv_tmp = 0.0d0
       call sa_rmakdm(.true., (weights(ir) > 0.0d0 .or. pga_export_2rdm), ndet, sectors(isec)%idet, &
            sectors(isec)%cvecs(:, l), sectors(isec)%cvecs(:, l), dv_tmp, pv_tmp, 0)

       dvmolf_states(:, :, :, ir) = dv_tmp
       if (pga_export_2rdm) pvmolf_states(:, :, :, :, :, ir) = pv_tmp
       if (weights(ir) > 0.0d0) then
          dvmolf_avg = dvmolf_avg + weights(ir) * dv_tmp
          pvmolf_avg = pvmolf_avg + weights(ir) * pv_tmp
       end if
    end do

    deallocate(fcacm, muuuu, dv_tmp, pv_tmp)
  end subroutine solve_all_ci_sectors

  !----------------------------------------------------------------------------
  ! Helper for adding pure-imaginary 1e operator V_im (real antisymmetric? No:
  ! Hermitian i*V_im has V_im^T = -V_im) to HI when NZ == 1
  !----------------------------------------------------------------------------
  subroutine add_imag_1e_ci_ham(ndet, idet, vim, hi)
#include "maxash.h"
#include "dcborb.h"
#include "dcbgascip.h"
    integer, intent(in) :: ndet
    integer(8), intent(in) :: idet(2, ndet)
    real(8), intent(in) :: vim(2*nasht, 2*nasht)
    real(8), intent(inout) :: hi(ndet, ndet)

    integer :: i, j, k, ie, je, ndiff, p_bra, p_ket, iph
    integer :: occ_i(2*maxash_gascip), occ_j(2*maxash_gascip)
    integer(8) :: da, db, jda, jdb, xora, xorb

    do i = 1, ndet
       da = idet(1, i)
       db = idet(2, i)
       ie = 0
       do k = 1, nasht
          if (btest(da, k-1)) then
             ie = ie + 1
             occ_i(ie) = ipta2o(k)
          end if
       end do
       do k = 1, nasht
          if (btest(db, k-1)) then
             ie = ie + 1
             occ_i(ie) = iptb2o(k)
          end if
       end do
       do k = 1, naelec
          hi(i, i) = hi(i, i) + vim(occ_i(k), occ_i(k))
       end do
       do j = 1, i - 1
          jda  = idet(1, j)
          jdb  = idet(2, j)
          xora = ieor(da, jda)
          xorb = ieor(db, jdb)
          ndiff = popcnt(xora) + popcnt(xorb)
          if (ndiff == 2) then
             je = 0
             p_bra = 0
             p_ket = 0
             do k = 1, nasht
                if (btest(jda, k-1)) then
                   je = je + 1
                   occ_j(je) = ipta2o(k)
                end if
                if (btest(iand(xora, da), k-1))  p_bra = ipta2o(k)
                if (btest(iand(xora, jda), k-1)) p_ket = ipta2o(k)
             end do
             do k = 1, nasht
                if (btest(jdb, k-1)) then
                   je = je + 1
                   occ_j(je) = iptb2o(k)
                end if
                if (btest(iand(xorb, db), k-1))  p_bra = iptb2o(k)
                if (btest(iand(xorb, jdb), k-1)) p_ket = iptb2o(k)
             end do
             iph = 0
             do k = 1, naelec
                if (occ_i(k) == p_bra) iph = iph + k
                if (occ_j(k) == p_ket) iph = iph + k
             end do
             if (mod(iph, 2) == 0) then
                hi(i, j) = hi(i, j) + vim(p_bra, p_ket)
             else
                hi(i, j) = hi(i, j) - vim(p_bra, p_ket)
             end if
             hi(j, i) = -hi(i, j)
          end if
       end do
    end do
  end subroutine add_imag_1e_ci_ham

  !----------------------------------------------------------------------------
  ! Apply -(Q_J (H_CI - E_J)^(-1) Q_J) to active sigma vector SIG_IN -> ETA_OUT
  !----------------------------------------------------------------------------
  subroutine solve_ci_resolvent_sector(sec, root_idx_in_sec, nz_ci, sig_in, eta_out)
    type(ci_sector_t), intent(in) :: sec
    integer, intent(in) :: root_idx_in_sec, nz_ci
    real(8), intent(in) :: sig_in(sec%ndet * nz_ci)
    real(8), intent(out) :: eta_out(sec%ndet * nz_ci)

    integer :: ndet, m, i
    real(8) :: ej, ek, de, ov_re, ov_im, c_re, c_im, t_res0
    real(8), parameter :: deg_thr = sa_deg_thr

    ndet = sec%ndet
    eta_out = 0.0d0
    if (.not. sec%full_diag) return

    t_res0 = sa_now()
    if (sec%lapack) then
       ! sectors that LAPACK diagonalized (large): the same sum with BLAS 3 on the whole eigenvector array
       call krmc_sadense_resolvent(ndet, nz_ci, sec%full_evals, sec%full_evecs, root_idx_in_sec, sa_deg_thr, &
            1, sig_in, ndet * nz_ci, eta_out, ndet * nz_ci)
       sa_t_res = sa_t_res + (sa_now() - t_res0)
       sa_n_res = sa_n_res + 1
       return
    end if

    ej = sec%full_evals(root_idx_in_sec)
    do m = 1, ndet
       ek = sec%full_evals(m)
       de = ek - ej
       if (dabs(de) <= deg_thr) cycle

       if (nz_ci == 1) then
          ov_re = dot_product(sec%full_evecs(1:ndet, m), sig_in(1:ndet))
          c_re  = -ov_re / de
          eta_out(1:ndet) = eta_out(1:ndet) + c_re * sec%full_evecs(1:ndet, m)
       else
          ov_re = dot_product(sec%full_evecs(1:ndet, m), sig_in(1:ndet)) &
                + dot_product(sec%full_evecs(ndet+1:2*ndet, m), sig_in(ndet+1:2*ndet))
          ov_im = dot_product(sec%full_evecs(1:ndet, m), sig_in(ndet+1:2*ndet)) &
                - dot_product(sec%full_evecs(ndet+1:2*ndet, m), sig_in(1:ndet))
          c_re = -ov_re / de
          c_im = -ov_im / de
          do i = 1, ndet
             eta_out(i)        = eta_out(i)        + c_re * sec%full_evecs(i, m) &
                                                   - c_im * sec%full_evecs(ndet + i, m)
             eta_out(ndet + i) = eta_out(ndet + i) + c_re * sec%full_evecs(ndet + i, m) &
                                                   + c_im * sec%full_evecs(i, m)
          end do
       end if
    end do
    sa_t_res = sa_t_res + (sa_now() - t_res0)
    sa_n_res = sa_n_res + 1
  end subroutine solve_ci_resolvent_sector

  !----------------------------------------------------------------------------
  ! Evaluate exact coupled-perturbed SA-GASSCF Jacobian A_SA (NZXOPTQ x NZXOPTQ)
  ! and (when store_hci_deriv = .true.) per-parameter active CI derivative
  ! sigma^(J, alpha) = Q_J H_CI^[e_alpha] |C^(J)>!
  !
  ! Uses DIRAC's analytical batched one-index Fock & 2e-integral builders
  ! (GMOLITX + FMOLI + RGETH2TX + RSIGOO + RSIGOOGB), plus exact CI perturbation
  ! response across all ensemble roots J with w_J > 0!
  !----------------------------------------------------------------------------
  subroutine build_coupled_sa_hessian(nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, &
       mctype_in, intflg_in, ucibos_in, dv_avg, dvu_avg, pv_avg, goee_full, goep_full, ibeig, &
       n_sectors, sectors, n_roots_tot, root_sec, root_loc, weights, &
       a_sa, sig_ci_all, store_sig, work, kfree, lfree)
#include "priunit.h"
#include "dummy.h"
#include "maxash.h"
#include "maxorb.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dgroup.h"
#include "dcbibn.h"
#include "dcbxrs.h"
    integer, intent(in) :: nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, mctype_in, intflg_in
    logical, intent(in) :: ucibos_in
    ! dv_avg: quaternion DV for the Fock builders (GMOLITX), dvu_avg: for RORBGRD (see molf_dens_to_quat)
    real(8), intent(in) :: dv_avg(*), dvu_avg(*), pv_avg(*), goee_full(*), goep_full(*)
    integer, intent(in) :: ibeig(*), n_sectors, n_roots_tot
    type(ci_sector_t), intent(in) :: sectors(n_sectors)
    integer, intent(in) :: root_sec(n_roots_tot), root_loc(n_roots_tot)
    real(8), intent(in) :: weights(n_roots_tot)
    real(8), intent(out) :: a_sa(nzxopt_in * nz, nzxopt_in * nz)
    real(8), allocatable, intent(out) :: sig_ci_all(:,:,:) ! (max_ndetq, nzxoptq, n_roots_tot)
    logical, intent(in) :: store_sig
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    integer, parameter :: max_batch = 16
    integer :: itrint_mic(2), iopttb_loc(-1:2)
    real(8) :: cnvint_mic(2), dummy_r(2)
    integer :: ibtyp_b(2, max_batch), ibcvc_b(max_batch), ibevc_b(max_batch), ibpvc_b(max_batch)
    real(8), allocatable :: bevec(:,:), bpvec(:,:), sevec(:,:), spvec(:,:)
    real(8), allocatable :: fx_buf(:), fqx_buf(:), h2acx_buf(:), goee_reord(:)
    real(8), allocatable :: fcacx(:), molffcx(:), muuuux(:)
    real(8), allocatable :: sig_loc(:,:,:), eta_vec(:), e_col(:), z_col(:), eta_all(:,:)
    real(8) :: t_res0
    integer :: n_ee, n_ep, n_tot, b_start, b_end, nb, k, idx_col, lh2ac, lfx_unit
    integer :: ir, isec, l_rt, ndet, nz_ci, alpha, beta
    real(8) :: dot_val

    n_ee  = nzxope_in * nz
    n_ep  = nzxopp_in * nz
    n_tot = nzxopt_in * nz
    a_sa  = 0.0d0
    if (n_tot <= 0) return

    nz_ci = nz_in_ci

    ! Initialize dcbxrs.h via TDCBXRS (mirrors DIRNR in krmcopt.F with NZCONF=0)
    itrint_mic(1) = 1
    itrint_mic(2) = 1
    cnvint_mic(1) = dummy
    cnvint_mic(2) = dummy
    iopttb_loc    = 0

    call tdcbxrs(.false., .true., .true., .false., 0, 50, &
         intflg_in, itrint_mic, cnvint_mic, &
         nzxopt_in, n_tot, 0, 0, &
         nzxopt_in, n_tot, nzxope_in, n_ee, nzxopp_in, n_ep, &
         nzhope_in, -1, 1.0d-8, 'GASCIP  ', 0.0d0, iopttb_loc, &
         mctype_in, .false., .false., 3)

    ipx    = jtimop
    imx    = -jtimop
    nstat  = 1
    ndamp  = 1
    fkrmc  = .true.
    lsvcfg(1) = .true.
    lsvcfg(2) = .true.

    lh2ac    = nasht * nasht * nnashx * nz * 3
    lfx_unit = n2bbasxq

    ! Max determinant vector length across sectors
    k = 1
    do isec = 1, n_sectors
       k = max(k, sectors(isec)%ndet * nz_ci)
    end do
    allocate(sig_loc(k, n_tot, n_roots_tot))
    sig_loc = 0.0d0

    allocate(fcacx(max(1, n2ashxq)))
    allocate(molffcx(max(1, (2*nasht)*(2*nasht)*2)))
    allocate(muuuux(max(1, (2*nasht)**4 * 2)))
    allocate(goee_reord(max(1, nzhope_in * nz)))
    allocate(e_col(n_tot), z_col(n_tot))
    goee_reord = 0.0d0
    if (nzhope_in > 0) then
       if (nz > 1 .and. nzhope_in > nzxope_in) then
          call reogp(nzxope_in, nzhope_in, nz, goee_full, goee_reord)
       else
          goee_reord(1 : nzhope_in * nz) = goee_full(1 : nzhope_in * nz)
       end if
    end if

    ! --- Pass A: e-e orbital rotation parameters (1 .. n_ee) ---
    do b_start = 1, n_ee, max_batch
       b_end = min(n_ee, b_start + max_batch - 1)
       nb    = b_end - b_start + 1

       ncsim = 0
       nesim = nb
       npsim = 0
       nosim = nb
       ntsim = nb
       ncred = 0
       nered = 0
       npred = 0
       nzred = 0
       ibtyp_b = 0
       ibcvc_b = 0
       ibevc_b = 0
       ibpvc_b = 0

       allocate(bevec(max(1, n_ee), nb), bpvec(max(1, n_ep), 1))
       allocate(sevec(max(1, n_ee), nb), spvec(max(1, n_ep), nb))
       bevec = 0.0d0
       bpvec = 0.0d0
       sevec = 0.0d0
       spvec = 0.0d0
       do k = 1, nb
          idx_col = b_start + k - 1
          bevec(idx_col, k) = 1.0d0
          ibevc_b(k)   = k
          ibtyp_b(1,k) = jbendx
          ibtyp_b(2,k) = ipx
       end do

       allocate(fx_buf(2 * nb * lfx_unit))
       allocate(fqx_buf(max(1, nb * nasht * norbt * nz)))
       allocate(h2acx_buf(max(1, nb * lh2ac)))
       fx_buf    = 0.0d0
       fqx_buf   = 0.0d0
       h2acx_buf = 0.0d0

       call gmolitx(fx_buf, dummy_r, dv_avg, bevec, bpvec, &
            ibcvc_b, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
       call fmoli(fx_buf, bevec, bpvec, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
       if (nasht > 1) then
          call rgeth2tx(fqx_buf, dummy_r, h2acx_buf, ibeig, pv_avg, dummy_r, &
               bevec, bpvec, get_orbital_rotation_indices_pp(), &
               get_orbital_rotation_indices_pn(), ibevc_b, ibpvc_b, ibtyp_b, &
               0, work(kfree), lfree)
       end if
       call rsigoo(sevec, spvec, fx_buf, fqx_buf, dvu_avg, &
            get_orbital_rotation_indices_pp(), nzxope, &
            get_orbital_rotation_indices_pn(), nzxopp, &
            ibevc_b, ibpvc_b, ibtyp_b, work(kfree), lfree)
       call rsigoogb(sevec, spvec, goee_reord, goep_full, bevec, bpvec, &
            get_orbital_rotation_indices_pp(), &
            get_orbital_rotation_indices_pn(), work(kfree), lfree)

       do k = 1, nb
          idx_col = b_start + k - 1
          if (n_ee > 0) a_sa(1:n_ee, idx_col)       = sevec(1:n_ee, k)
          if (n_ep > 0) a_sa(n_ee+1:n_tot, idx_col) = spvec(1:n_ep, k)
          if (zee_on) then
             ! Zeeman part of the orbital-orbital Hessian, column idx_col
             e_col = 0.0d0
             e_col(idx_col) = 1.0d0
             call zee_hess_vec(e_col, z_col)
             a_sa(1:n_tot, idx_col) = a_sa(1:n_tot, idx_col) + z_col(1:n_tot)
          end if

          ! Build one-index active Hamiltonian H_CI^[e_{idx_col}] and act on |C^(J)>
          if (nasht > 0) then
             fcacx   = 0.0d0
             molffcx = 0.0d0
             muuuux  = 0.0d0
             ! Note: in FX_BUF, each trial vector k occupies 2 * N2ORBXQ (FCX then FVX)
             call rgetac(fx_buf(1 + (2*k - 2) * n2orbxq), fcacx, 0)
             call qfc2mfc(fcacx, molffcx, 1, 1, 0)
             if (zee_on) call zee_ci_oneindex(e_col, molffcx)
             if (nasht > 1 .and. naelec > 1) then
                call dnz32m(h2acx_buf(1 + (k - 1) * lh2ac), muuuux, 0)
             end if
             do ir = 1, n_roots_tot
                if (weights(ir) <= 0.0d0 .and. (.not. store_sig)) cycle
                isec = root_sec(ir)
                l_rt = root_loc(ir)
                ndet = sectors(isec)%ndet
                call sa_gascip_setup(ucibos_in, sectors(isec))
                call sa_svc(.false., dummy_r, sig_loc(1, idx_col, ir), ndet, &
                     sectors(isec)%idet, sectors(isec)%cvecs(:, l_rt), molffcx, muuuux, 0)
             end do
          end if
       end do

       deallocate(bevec, bpvec, sevec, spvec, fx_buf, fqx_buf, h2acx_buf)
    end do

    ! --- Pass B: e-p orbital rotation parameters (n_ee + 1 .. n_tot), if active ---
    do b_start = 1, n_ep, max_batch
       b_end = min(n_ep, b_start + max_batch - 1)
       nb    = b_end - b_start + 1

       ncsim = 0
       nesim = 0
       npsim = nb
       nosim = nb
       ntsim = nb
       ncred = 0
       nered = 0
       npred = 0
       nzred = 0
       ibtyp_b = 0
       ibcvc_b = 0
       ibevc_b = 0
       ibpvc_b = 0

       allocate(bevec(max(1, n_ee), 1), bpvec(max(1, n_ep), nb))
       allocate(sevec(max(1, n_ee), nb), spvec(max(1, n_ep), nb))
       bevec = 0.0d0
       bpvec = 0.0d0
       sevec = 0.0d0
       spvec = 0.0d0
       do k = 1, nb
          bpvec(b_start + k - 1, k) = 1.0d0
          ibpvc_b(k)   = k
          ibtyp_b(1,k) = jbpndx
          ibtyp_b(2,k) = ipx
       end do

       allocate(fx_buf(2 * nb * lfx_unit))
       allocate(fqx_buf(max(1, nb * nasht * norbt * nz)))
       allocate(h2acx_buf(max(1, nb * lh2ac)))
       fx_buf    = 0.0d0
       fqx_buf   = 0.0d0
       h2acx_buf = 0.0d0

       call gmolitx(fx_buf, dummy_r, dv_avg, bevec, bpvec, &
            ibcvc_b, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
       call fmoli(fx_buf, bevec, bpvec, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
       if (nasht > 1) then
          call rgeth2tx(fqx_buf, dummy_r, h2acx_buf, ibeig, pv_avg, dummy_r, &
               bevec, bpvec, get_orbital_rotation_indices_pp(), &
               get_orbital_rotation_indices_pn(), ibevc_b, ibpvc_b, ibtyp_b, &
               0, work(kfree), lfree)
       end if
       call rsigoo(sevec, spvec, fx_buf, fqx_buf, dvu_avg, &
            get_orbital_rotation_indices_pp(), nzxope, &
            get_orbital_rotation_indices_pn(), nzxopp, &
            ibevc_b, ibpvc_b, ibtyp_b, work(kfree), lfree)
       call rsigoogb(sevec, spvec, goee_reord, goep_full, bevec, bpvec, &
            get_orbital_rotation_indices_pp(), &
            get_orbital_rotation_indices_pn(), work(kfree), lfree)

       do k = 1, nb
          idx_col = n_ee + b_start + k - 1
          if (n_ee > 0) a_sa(1:n_ee, idx_col)       = sevec(1:n_ee, k)
          if (n_ep > 0) a_sa(n_ee+1:n_tot, idx_col) = spvec(1:n_ep, k)
          if (zee_on) then
             e_col = 0.0d0
             e_col(idx_col) = 1.0d0
             call zee_hess_vec(e_col, z_col)
             a_sa(1:n_tot, idx_col) = a_sa(1:n_tot, idx_col) + z_col(1:n_tot)
          end if

          if (nasht > 0) then
             fcacx   = 0.0d0
             molffcx = 0.0d0
             muuuux  = 0.0d0
             call rgetac(fx_buf(1 + (2*k - 2) * n2orbxq), fcacx, 0)
             call qfc2mfc(fcacx, molffcx, 1, 1, 0)
             if (zee_on) call zee_ci_oneindex(e_col, molffcx)
             if (nasht > 1 .and. naelec > 1) then
                call dnz32m(h2acx_buf(1 + (k - 1) * lh2ac), muuuux, 0)
             end if
             do ir = 1, n_roots_tot
                if (weights(ir) <= 0.0d0 .and. (.not. store_sig)) cycle
                isec = root_sec(ir)
                l_rt = root_loc(ir)
                ndet = sectors(isec)%ndet
                call sa_gascip_setup(ucibos_in, sectors(isec))
                call sa_svc(.false., dummy_r, sig_loc(1, idx_col, ir), ndet, &
                     sectors(isec)%idet, sectors(isec)%cvecs(:, l_rt), molffcx, muuuux, 0)
             end do
          end if
       end do

       deallocate(bevec, bpvec, sevec, spvec, fx_buf, fqx_buf, h2acx_buf)
    end do

    ! --- Add exact CI-response Schur complement to A_SA ---
    ! A_SA(alpha, beta) += sum_{J: w_J > 0} w_J * Re < sig^(J, alpha) | eta^(J, beta) >
    ! where eta^(J, beta) = - Q_J (H_CI - E_J)^(-1) Q_J sig^(J, beta)
    do ir = 1, n_roots_tot
       if (weights(ir) <= 0.0d0) cycle
       isec = root_sec(ir)
       l_rt = root_loc(ir)
       if (.not. sectors(isec)%full_diag) cycle
       ndet = sectors(isec)%ndet
       if (sectors(isec)%lapack) then
          ! all n_tot resolvents of this root with one BLAS-3 pair (sig_loc has leading dimension k)
          allocate(eta_all(ndet * nz_ci, n_tot))
          t_res0 = sa_now()
          call krmc_sadense_resolvent(ndet, nz_ci, sectors(isec)%full_evals, sectors(isec)%full_evecs, &
               l_rt, sa_deg_thr, n_tot, sig_loc(1, 1, ir), size(sig_loc, 1), eta_all, ndet * nz_ci)
          sa_t_res = sa_t_res + (sa_now() - t_res0)
          sa_n_res = sa_n_res + n_tot
          do beta = 1, n_tot
             do alpha = 1, n_tot
                dot_val = dot_product(sig_loc(1:ndet*nz_ci, alpha, ir), eta_all(1:ndet*nz_ci, beta))
                a_sa(alpha, beta) = a_sa(alpha, beta) + weights(ir) * dot_val
             end do
          end do
          deallocate(eta_all)
          cycle
       end if
       allocate(eta_vec(ndet * nz_ci))
       do beta = 1, n_tot
          call solve_ci_resolvent_sector(sectors(isec), l_rt, nz_ci, &
               sig_loc(1:ndet*nz_ci, beta, ir), eta_vec)
          do alpha = 1, n_tot
             dot_val = dot_product(sig_loc(1:ndet*nz_ci, alpha, ir), eta_vec(1:ndet*nz_ci))
             a_sa(alpha, beta) = a_sa(alpha, beta) + weights(ir) * dot_val
          end do
       end do
       deallocate(eta_vec)
    end do

    ! Symmetrize numerical roundoff
    a_sa = 0.5d0 * (a_sa + transpose(a_sa))

    if (store_sig) then
       allocate(sig_ci_all(size(sig_loc, 1), size(sig_loc, 2), size(sig_loc, 3)))
       sig_ci_all = sig_loc
    end if

    deallocate(fcacx, molffcx, muuuux, sig_loc, goee_reord, e_col, z_col)
  end subroutine build_coupled_sa_hessian

  !----------------------------------------------------------------------------
  ! Diagonal Fock/occupancy preconditioner for full (e-e + e-p) rotations
  !----------------------------------------------------------------------------
  subroutine build_diag_precond_tot(nzxope_in, nzxopp_in, fc_mo, fv_mo, dv_mo, pre_diag)
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dcbidx.h"
#include "dgroup.h"
    integer, intent(in) :: nzxope_in, nzxopp_in
    real(8), intent(in) :: fc_mo(norbt, norbt, nz), fv_mo(norbt, norbt, nz)
    real(8), intent(in) :: dv_mo(max(1, nasht), max(1, nasht), nz)
    real(8), intent(out) :: pre_diag((nzxope_in + nzxopp_in) * nz)

    integer, allocatable :: jxope(:), jxopp(:)
    integer :: ig, p, q, iz, tp, tq, n_ee
    real(8) :: occ_p, occ_q, eps_p, eps_q, denom

    pre_diag = 1.0d0
    n_ee = nzxope_in * nz

    if (nzxope_in > 0) then
       jxope = get_orbital_rotation_indices_pp()
       do ig = 1, nzxope_in
          p  = jxope(2 * ig - 1)
          q  = jxope(2 * ig)
          tp = iobtyp(p)
          tq = iobtyp(q)

          occ_p = 0.0d0
          if (tp == jtinac) then
             occ_p = 2.0d0
          else if (tp == jtact .and. nasht > 0) then
             occ_p = dv_mo(idxg2u(p), idxg2u(p), 1)
          end if

          occ_q = 0.0d0
          if (tq == jtinac) then
             occ_q = 2.0d0
          else if (tq == jtact .and. nasht > 0) then
             occ_q = dv_mo(idxg2u(q), idxg2u(q), 1)
          end if

          eps_p = fc_mo(p, p, 1)
          eps_q = fc_mo(q, q, 1)
          if (nasht > 0) then
             eps_p = eps_p + fv_mo(p, p, 1)
             eps_q = eps_q + fv_mo(q, q, 1)
          end if

          denom = max(0.25d0, dabs(occ_p - occ_q) * dabs(eps_q - eps_p))
          do iz = 1, nz
             pre_diag((iz - 1) * nzxope_in + ig) = denom
          end do
       end do
       deallocate(jxope)
    end if

    if (nzxopp_in > 0) then
       jxopp = get_orbital_rotation_indices_pn()
       do ig = 1, nzxopp_in
          p  = jxopp(2 * ig - 1)
          q  = jxopp(2 * ig)
          tp = iobtyp(p)
          tq = iobtyp(q)

          occ_p = 0.0d0
          if (tp == jtinac) then
             occ_p = 2.0d0
          else if (tp == jtact .and. nasht > 0) then
             occ_p = dv_mo(idxg2u(p), idxg2u(p), 1)
          end if

          occ_q = 0.0d0
          if (tq == jtinac) then
             occ_q = 2.0d0
          else if (tq == jtact .and. nasht > 0) then
             occ_q = dv_mo(idxg2u(q), idxg2u(q), 1)
          end if

          eps_p = fc_mo(p, p, 1)
          eps_q = fc_mo(q, q, 1)
          if (nasht > 0) then
             eps_p = eps_p + fv_mo(p, p, 1)
             eps_q = eps_q + fv_mo(q, q, 1)
          end if

          denom = max(1.0d0, dabs(occ_p - occ_q) * dabs(eps_q - eps_p))
          do iz = 1, nz
             pre_diag(n_ee + (iz - 1) * nzxopp_in + ig) = denom
          end do
       end do
       deallocate(jxopp)
    end if
  end subroutine build_diag_precond_tot

  !----------------------------------------------------------------------------
  ! Matrix-free batched coupled-perturbed SA-GASSCF Hessian-vector product
  ! across FULL (e-e + e-p) 4c/2c orbital rotations:
  !   s_tot(:, 1:nb) = A_SA * b_tot(:, 1:nb)
  !----------------------------------------------------------------------------
  subroutine apply_coupled_sa_sigma_tot(nb_tot, b_tot, s_tot, sig_b, max_ndetq, &
       nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, mctype_in, intflg_in, ucibos_in, ksymm_in, &
       dv_avg, dvu_avg, pv_avg, goee_full, goep_full, ibeig, n_sectors, sectors, n_roots_tot, &
       root_sec, root_loc, weights, work, kfree, lfree)
#include "priunit.h"
#include "dummy.h"
#include "maxash.h"
#include "maxorb.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dgroup.h"
#include "dcbibn.h"
#include "dcbxrs.h"
    integer, intent(in) :: nb_tot, max_ndetq, nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, mctype_in, intflg_in
    logical, intent(in) :: ucibos_in, ksymm_in
    real(8), intent(in) :: b_tot(nzxopt_in * nz, nb_tot)
    real(8), intent(out) :: s_tot(nzxopt_in * nz, nb_tot)
    real(8), intent(out) :: sig_b(max_ndetq, nb_tot, n_roots_tot)
    real(8), intent(in) :: dv_avg(*), dvu_avg(*), pv_avg(*), goee_full(*), goep_full(*)
    integer, intent(in) :: ibeig(*), n_sectors, n_roots_tot
    type(ci_sector_t), intent(in) :: sectors(n_sectors)
    integer, intent(in) :: root_sec(n_roots_tot), root_loc(n_roots_tot)
    real(8), intent(in) :: weights(n_roots_tot)
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    integer, parameter :: max_batch = 32
    integer, parameter :: max_sim   = 64
    integer :: itrint_mic(2), iopttb_loc(-1:2)
    real(8) :: cnvint_mic(2), dummy_r(2)
    integer :: ibtyp_b(2, max_sim), ibcvc_b(max_sim), ibevc_b(max_sim), ibpvc_b(max_sim)
    real(8), allocatable :: bevec(:,:), bpvec(:,:), sevec(:,:), spvec(:,:)
    real(8), allocatable :: fx_buf(:), fqx_buf(:), h2acx_buf(:), goee_reord(:)
    real(8), allocatable :: fcacx(:), molffcx(:), muuuux(:), molffcx_acc(:), muuuux_acc(:)
    real(8), allocatable :: dvt_buf(:,:), dvtu_buf(:,:), pvt_buf(:,:), fvt_buf(:), fqt_buf(:)
    real(8), allocatable :: sevec_oc(:,:), spvec_oc(:,:)
    real(8), allocatable :: dvm_acc(:,:,:), pvm_acc(:,:,:,:,:), tdm1(:,:,:), tdm2(:,:,:,:,:)
    real(8), allocatable :: eta_vec(:), delta_c(:), z_col(:)
    integer :: n_ee, n_ep, n_tot, b_start, b_end, nb, n_sim, ke, kp, k, idx_col, lh2ac, lfx_unit, nz_ci
    integer :: ir, isec, l_rt, ndet, iz
    logical :: need_p2, has_ee, has_ep

    n_ee  = nzxope_in * nz
    n_ep  = nzxopp_in * nz
    n_tot = nzxopt_in * nz
    s_tot = 0.0d0
    sig_b = 0.0d0
    if (n_tot <= 0 .or. nb_tot <= 0) return

    has_ee       = (n_ee > 0)
    has_ep       = (n_ep > 0)
    nz_ci        = nz_in_ci
    itrint_mic   = 1
    cnvint_mic   = dummy
    iopttb_loc   = 0
    lh2ac        = max(1, nasht * nasht * nnashx * nz * 3)
    lfx_unit     = n2bbasxq
    need_p2      = (nasht > 1 .and. naelec > 1)

    call tdcbxrs(.false., .true., .true., .false., 0, 50, &
         intflg_in, itrint_mic, cnvint_mic, &
         nzxopt_in, n_tot, 0, 0, &
         nzxopt_in, n_tot, nzxope_in, n_ee, nzxopp_in, n_ep, &
         nzhope_in, -1, 1.0d-8, 'GASCIP  ', 0.0d0, iopttb_loc, &
         mctype_in, .false., .false., 3)

    ipx       = jtimop
    imx       = -jtimop
    nstat     = 1
    ndamp     = 1
    fkrmc     = .true.
    lsvcfg(1) = .true.
    lsvcfg(2) = .true.

    allocate(fcacx(max(1, n2ashxq)))
    allocate(molffcx(max(1, (2*nasht)*(2*nasht)*2)), molffcx_acc(max(1, (2*nasht)*(2*nasht)*2)))
    allocate(muuuux(max(1, (2*nasht)**4 * 2)), muuuux_acc(max(1, (2*nasht)**4 * 2)))
    allocate(goee_reord(max(1, nzhope_in * nz)))
    goee_reord = 0.0d0
    if (nzhope_in > 0) then
       if (nz > 1 .and. nzhope_in > nzxope_in) then
          call reogp(nzxope_in, nzhope_in, nz, goee_full, goee_reord)
       else
          goee_reord(1 : nzhope_in * nz) = goee_full(1 : nzhope_in * nz)
       end if
    end if

    do b_start = 1, nb_tot, max_batch
       b_end = min(nb_tot, b_start + max_batch - 1)
       nb    = b_end - b_start + 1

       ! --- Pass 1A: e-e trial component (nesim = nb, npsim = 0) ---
       if (has_ee) then
          ncsim   = 0
          nesim   = nb
          npsim   = 0
          nosim   = nb
          ntsim   = nb
          ncred   = 0
          nered   = 0
          npred   = 0
          nzred   = 0
          ibtyp_b = 0
          ibcvc_b = 0
          ibevc_b = 0
          ibpvc_b = 0

          allocate(bevec(n_ee, nb), bpvec(max(1, n_ep), 1))
          allocate(sevec(n_ee, nb), spvec(max(1, n_ep), nb))
          bevec = b_tot(1:n_ee, b_start : b_end)
          bpvec = 0.0d0
          sevec = 0.0d0
          spvec = 0.0d0
          do k = 1, nb
             ibevc_b(k)    = k
             ibtyp_b(1, k) = jbendx
             ibtyp_b(2, k) = ipx
          end do

          allocate(fx_buf(2 * nb * lfx_unit))
          allocate(fqx_buf(max(1, nb * nasht * norbt * nz)))
          allocate(h2acx_buf(nb * lh2ac))
          fx_buf    = 0.0d0
          fqx_buf   = 0.0d0
          h2acx_buf = 0.0d0

          call gmolitx(fx_buf, dummy_r, dv_avg, bevec, bpvec, &
               ibcvc_b, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
          call fmoli(fx_buf, bevec, bpvec, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
          if (nasht > 1) then
             call rgeth2tx(fqx_buf, dummy_r, h2acx_buf, ibeig, pv_avg, dummy_r, &
                  bevec, bpvec, get_orbital_rotation_indices_pp(), &
                  get_orbital_rotation_indices_pn(), ibevc_b, ibpvc_b, ibtyp_b, &
                  0, work(kfree), lfree)
          end if
          call rsigoo(sevec, spvec, fx_buf, fqx_buf, dvu_avg, &
               get_orbital_rotation_indices_pp(), nzxope_in, &
               get_orbital_rotation_indices_pn(), nzxopp_in, &
               ibevc_b, ibpvc_b, ibtyp_b, work(kfree), lfree)
          call rsigoogb(sevec, spvec, goee_reord, goep_full, bevec, bpvec, &
               get_orbital_rotation_indices_pp(), &
               get_orbital_rotation_indices_pn(), work(kfree), lfree)

          do k = 1, nb
             idx_col = b_start + k - 1
             s_tot(1:n_ee, idx_col) = s_tot(1:n_ee, idx_col) + sevec(1:n_ee, k)
             if (has_ep) s_tot(n_ee+1:n_tot, idx_col) = s_tot(n_ee+1:n_tot, idx_col) + spvec(1:n_ep, k)
             if (nasht > 0) then
                fcacx   = 0.0d0
                molffcx = 0.0d0
                muuuux  = 0.0d0
                call rgetac(fx_buf(1 + (2*k - 2) * n2orbxq), fcacx, 0)
                call qfc2mfc(fcacx, molffcx, 1, 1, 0)
                if (zee_on) call zee_ci_oneindex(b_tot(:, idx_col), molffcx)
                if (need_p2) call dnz32m(h2acx_buf(1 + (k - 1) * lh2ac), muuuux, 0)
                do ir = 1, n_roots_tot
                   isec = root_sec(ir)
                   l_rt = root_loc(ir)
                   ndet = sectors(isec)%ndet
                   allocate(eta_vec(ndet * nz_ci))
                   eta_vec = 0.0d0
                   call sa_gascip_setup(ucibos_in, sectors(isec))
                   call sa_svc(.false., dummy_r, eta_vec, ndet, &
                        sectors(isec)%idet, sectors(isec)%cvecs(:, l_rt), molffcx, muuuux, 0)
                   sig_b(1:ndet*nz_ci, idx_col, ir) = sig_b(1:ndet*nz_ci, idx_col, ir) + eta_vec
                   deallocate(eta_vec)
                end do
             end if
          end do
          deallocate(bevec, bpvec, sevec, spvec, fx_buf, fqx_buf, h2acx_buf)
       end if

       ! --- Pass 1B: e-p trial component (nesim = 0, npsim = nb) ---
       if (has_ep) then
          ncsim   = 0
          nesim   = 0
          npsim   = nb
          nosim   = nb
          ntsim   = nb
          ncred   = 0
          nered   = 0
          npred   = 0
          nzred   = 0
          ibtyp_b = 0
          ibcvc_b = 0
          ibevc_b = 0
          ibpvc_b = 0

          allocate(bevec(max(1, n_ee), 1), bpvec(n_ep, nb))
          allocate(sevec(max(1, n_ee), nb), spvec(n_ep, nb))
          bevec = 0.0d0
          bpvec = b_tot(n_ee+1:n_tot, b_start : b_end)
          sevec = 0.0d0
          spvec = 0.0d0
          do k = 1, nb
             ibpvc_b(k)    = k
             ibtyp_b(1, k) = jbpndx
             ibtyp_b(2, k) = ipx
          end do

          allocate(fx_buf(2 * nb * lfx_unit))
          allocate(fqx_buf(max(1, nb * nasht * norbt * nz)))
          allocate(h2acx_buf(nb * lh2ac))
          fx_buf    = 0.0d0
          fqx_buf   = 0.0d0
          h2acx_buf = 0.0d0

          call gmolitx(fx_buf, dummy_r, dv_avg, bevec, bpvec, &
               ibcvc_b, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
          call fmoli(fx_buf, bevec, bpvec, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
          if (nasht > 1) then
             call rgeth2tx(fqx_buf, dummy_r, h2acx_buf, ibeig, pv_avg, dummy_r, &
                  bevec, bpvec, get_orbital_rotation_indices_pp(), &
                  get_orbital_rotation_indices_pn(), ibevc_b, ibpvc_b, ibtyp_b, &
                  0, work(kfree), lfree)
          end if
          call rsigoo(sevec, spvec, fx_buf, fqx_buf, dvu_avg, &
               get_orbital_rotation_indices_pp(), nzxope_in, &
               get_orbital_rotation_indices_pn(), nzxopp_in, &
               ibevc_b, ibpvc_b, ibtyp_b, work(kfree), lfree)
          call rsigoogb(sevec, spvec, goee_reord, goep_full, bevec, bpvec, &
               get_orbital_rotation_indices_pp(), &
               get_orbital_rotation_indices_pn(), work(kfree), lfree)

          do k = 1, nb
             idx_col = b_start + k - 1
             if (has_ee) s_tot(1:n_ee, idx_col) = s_tot(1:n_ee, idx_col) + sevec(1:n_ee, k)
             s_tot(n_ee+1:n_tot, idx_col) = s_tot(n_ee+1:n_tot, idx_col) + spvec(1:n_ep, k)
             if (nasht > 0) then
                fcacx   = 0.0d0
                molffcx = 0.0d0
                muuuux  = 0.0d0
                call rgetac(fx_buf(1 + (2*k - 2) * n2orbxq), fcacx, 0)
                call qfc2mfc(fcacx, molffcx, 1, 1, 0)
                if (zee_on .and. (.not. has_ee)) call zee_ci_oneindex(b_tot(:, idx_col), molffcx)
                if (need_p2) call dnz32m(h2acx_buf(1 + (k - 1) * lh2ac), muuuux, 0)
                do ir = 1, n_roots_tot
                   isec = root_sec(ir)
                   l_rt = root_loc(ir)
                   ndet = sectors(isec)%ndet
                   allocate(eta_vec(ndet * nz_ci))
                   eta_vec = 0.0d0
                   call sa_gascip_setup(ucibos_in, sectors(isec))
                   call sa_svc(.false., dummy_r, eta_vec, ndet, &
                        sectors(isec)%idet, sectors(isec)%cvecs(:, l_rt), molffcx, muuuux, 0)
                   sig_b(1:ndet*nz_ci, idx_col, ir) = sig_b(1:ndet*nz_ci, idx_col, ir) + eta_vec
                   deallocate(eta_vec)
                end do
             end if
          end do
          deallocate(bevec, bpvec, sevec, spvec, fx_buf, fqx_buf, h2acx_buf)
       end if

       ! --- Zeeman part of the orbital-orbital Hessian ---
       if (zee_on) then
          allocate(z_col(n_tot))
          do k = 1, nb
             idx_col = b_start + k - 1
             call zee_hess_vec(b_tot(:, idx_col), z_col)
             s_tot(1:n_tot, idx_col) = s_tot(1:n_tot, idx_col) + z_col
          end do
          deallocate(z_col)
       end if

       ! --- Pass 2: Batched CI-response Schur complement via RSIGOC (ncsim = nb) ---
       if (nasht > 0) then
          allocate(dvt_buf(max(1, n2ashxq), nb), dvtu_buf(max(1, n2ashxq), nb), pvt_buf(lh2ac, nb))
          allocate(fvt_buf(nb * lfx_unit), fqt_buf(max(1, nb * nasht * norbt * nz)))
          allocate(sevec_oc(max(1, n_ee), nb), spvec_oc(max(1, n_ep), nb))
          allocate(dvm_acc(2*nasht, 2*nasht, 2), tdm1(2*nasht, 2*nasht, 2))
          allocate(pvm_acc(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2))
          allocate(tdm2(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2))
          dvt_buf  = 0.0d0
          dvtu_buf = 0.0d0
          pvt_buf  = 0.0d0
          fvt_buf  = 0.0d0
          fqt_buf  = 0.0d0
          sevec_oc = 0.0d0
          spvec_oc = 0.0d0

          do k = 1, nb
             idx_col = b_start + k - 1
             dvm_acc = 0.0d0
             pvm_acc = 0.0d0
             do ir = 1, n_roots_tot
                if (weights(ir) <= 0.0d0) cycle
                isec = root_sec(ir)
                l_rt = root_loc(ir)
                if (.not. sectors(isec)%full_diag) cycle
                ndet = sectors(isec)%ndet
                allocate(eta_vec(ndet * nz_ci), delta_c(ndet * nz_ci))
                call solve_ci_resolvent_sector(sectors(isec), l_rt, nz_ci, &
                     sig_b(1:ndet*nz_ci, idx_col, ir), eta_vec)
                delta_c = -eta_vec
                call sa_gascip_setup(ucibos_in, sectors(isec))
                tdm1 = 0.0d0
                tdm2 = 0.0d0
                call sa_rmakdm(.true., need_p2, ndet, sectors(isec)%idet, &
                     sectors(isec)%cvecs(:, l_rt), delta_c, tdm1, tdm2, 0)
                dvm_acc = dvm_acc + weights(ir) * tdm1
                if (need_p2) pvm_acc = pvm_acc + weights(ir) * tdm2
                deallocate(eta_vec, delta_c)
             end do

             call molf_dens_to_quat(ksymm_in, dvm_acc, dvt_buf(1, k))
             call mfc2qfc(ksymm_in, dvm_acc, dvtu_buf(1, k), 0)
             call fulmat('S', nasht, nasht, dvt_buf(1, k))
             call fulmat('S', nasht, nasht, dvtu_buf(1, k))
             do iz = 2, nz
                call fulmat('A', nasht, nasht, dvt_buf(1 + (iz - 1) * n2ashx, k))
                call fulmat('A', nasht, nasht, dvtu_buf(1 + (iz - 1) * n2ashx, k))
             end do
             if (need_p2) then
                call m2dnz3(.true., ksymm_in, .true., pvm_acc, pvt_buf(1, k), 0)
             end if
          end do

          ncsim   = nb
          nesim   = 0
          npsim   = 0
          nosim   = 0
          ntsim   = nb
          ncred   = 0
          nered   = 0
          npred   = 0
          nzred   = 0
          ibtyp_b = 0
          ibcvc_b = 0
          ibevc_b = 0
          ibpvc_b = 0
          do k = 1, nb
             ibcvc_b(k)    = k
             ibtyp_b(1, k) = jbcndx
             ibtyp_b(2, k) = ipx
          end do

          call gmolitx(fvt_buf, dvt_buf, dv_avg, dummy_r, dummy_r, &
               ibcvc_b, ibevc_b, ibpvc_b, ibtyp_b, work, kfree, lfree)
          if (nasht > 1) then
             call rgeth2tx(dummy_r, fqt_buf, dummy_r, ibeig, pv_avg, pvt_buf, &
                  dummy_r, dummy_r, get_orbital_rotation_indices_pp(), &
                  get_orbital_rotation_indices_pn(), ibevc_b, ibpvc_b, ibtyp_b, &
                  0, work(kfree), lfree)
          end if
          call rsigoc(sevec_oc, spvec_oc, dvtu_buf, fvt_buf, fqt_buf, &
               get_orbital_rotation_indices_pp(), nzxope_in, &
               get_orbital_rotation_indices_pn(), nzxopp_in, &
               ibcvc_b, ibtyp_b, work(kfree), lfree)

          do k = 1, nb
             idx_col = b_start + k - 1
             if (has_ee) s_tot(1:n_ee, idx_col) = s_tot(1:n_ee, idx_col) + 0.5d0 * sevec_oc(1:n_ee, k)
             if (has_ep) s_tot(n_ee+1:n_tot, idx_col) = s_tot(n_ee+1:n_tot, idx_col) + 0.5d0 * spvec_oc(1:n_ep, k)
          end do

          deallocate(dvt_buf, dvtu_buf, pvt_buf, fvt_buf, fqt_buf, sevec_oc, spvec_oc)
          deallocate(dvm_acc, pvm_acc, tdm1, tdm2)
       end if
    end do

    deallocate(fcacx, molffcx, molffcx_acc, muuuux, muuuux_acc, goee_reord)
  end subroutine apply_coupled_sa_sigma_tot

  !----------------------------------------------------------------------------
  ! Preconditioned Block-Davidson solver for (A_SA + mu_damp * I) X = -RHS
  ! across FULL (e-e + e-p) orbital rotations (2c and 4c!).
  !----------------------------------------------------------------------------
  subroutine solve_coupled_sa_krylov_tot(nrhs, rhs_mat, sol_mat, mu_damp_in, eig_floor_in, &
       tol_conv, compute_sig_x, sig_x_out, max_ndetq, nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, &
       mctype_in, intflg_in, ucibos_in, ksymm_in, fc_mo, fv_mo, dv_avg, dvu_avg, pv_avg, &
       goee_full, goep_full, ibeig, n_sectors, sectors, n_roots_tot, root_sec, root_loc, &
       weights, work, kfree, lfree)
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
    integer, intent(in) :: nrhs, max_ndetq, nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, mctype_in, intflg_in
    logical, intent(in) :: ucibos_in, ksymm_in, compute_sig_x
    real(8), intent(in) :: rhs_mat(nzxopt_in * nz, nrhs), mu_damp_in, eig_floor_in, tol_conv
    real(8), intent(out) :: sol_mat(nzxopt_in * nz, nrhs)
    real(8), intent(out) :: sig_x_out(max_ndetq, nrhs, n_roots_tot)
    real(8), intent(in) :: fc_mo(*), fv_mo(*), dv_avg(*), dvu_avg(*), pv_avg(*), goee_full(*), goep_full(*)
    integer, intent(in) :: ibeig(*), n_sectors, n_roots_tot
    type(ci_sector_t), intent(in) :: sectors(n_sectors)
    integer, intent(in) :: root_sec(n_roots_tot), root_loc(n_roots_tot)
    real(8), intent(in) :: weights(n_roots_tot)
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    integer :: n_tot, m_max, m_cur, m_old, m_add, it_dav, max_dav, j, q, p, lwork_r, info_r, ir
    real(8) :: nrm, max_res, res_j, val_d
    real(8), allocatable :: pre_diag(:), s_scale(:), pre_sc(:), rhs_sc(:,:), v_phys(:,:), w_phys(:,:)
    real(8), allocatable :: v_sub(:,:), w_sub(:,:), sig_v(:,:,:)
    real(8), allocatable :: h_red(:,:), h_vecs(:,:), h_eig(:), g_red(:,:), y_red(:,:)
    real(8), allocatable :: res_vec(:), cand(:), proj_g(:), work_r(:)

    n_tot     = nzxopt_in * nz
    sol_mat   = 0.0d0
    sig_x_out = 0.0d0
    if (n_tot <= 0 .or. nrhs <= 0) return

    allocate(pre_diag(n_tot), s_scale(n_tot), pre_sc(n_tot), rhs_sc(n_tot, nrhs))
    call build_diag_precond_tot(nzxope_in, nzxopp_in, fc_mo, fv_mo, dv_avg, pre_diag)
    ! Symmetric Jacobi equilibration: brings 4c 2*m*c^2 (~75,000 Ha) e-p block to O(1)
    ! while keeping soft e-e curvatures (< 1 Ha) unscaled!
    s_scale = 1.0d0 / dsqrt(max(1.0d0, pre_diag))
    pre_sc  = pre_diag * (s_scale ** 2)
    do j = 1, nrhs
       rhs_sc(:, j) = s_scale * rhs_mat(:, j)
    end do

    max_dav = merge(16, 10, compute_sig_x)
    m_max   = min(n_tot, max(64, 18 * nrhs))
    allocate(v_sub(n_tot, m_max), w_sub(n_tot, m_max))
    allocate(sig_v(max_ndetq, m_max, n_roots_tot))
    allocate(res_vec(n_tot), cand(n_tot))
    v_sub = 0.0d0
    w_sub = 0.0d0
    sig_v = 0.0d0

    ! Seed subspace with preconditioned RHS vectors in equilibrated metric
    m_cur = 0
    do j = 1, nrhs
       if (dsqrt(dot_product(rhs_sc(:, j), rhs_sc(:, j))) <= 1.0d-14) cycle
       cand = -rhs_sc(:, j) / (pre_sc + mu_damp_in * (s_scale ** 2))
       do p = 1, 2
          do q = 1, m_cur
             cand = cand - dot_product(v_sub(:, q), cand) * v_sub(:, q)
          end do
       end do
       nrm = dsqrt(dot_product(cand, cand))
       if (nrm > 1.0d-13 .and. m_cur < m_max) then
          m_cur = m_cur + 1
          v_sub(:, m_cur) = cand / nrm
       end if
    end do

    if (m_cur == 0) then
       deallocate(pre_diag, s_scale, pre_sc, rhs_sc, v_sub, w_sub, sig_v, res_vec, cand)
       return
    end if

    m_old = 0
    do it_dav = 1, max_dav
       m_add = m_cur - m_old
       if (m_add > 0) then
          allocate(v_phys(n_tot, m_add), w_phys(n_tot, m_add))
          do q = 1, m_add
             v_phys(:, q) = s_scale * v_sub(:, m_old + q)
          end do
          call apply_coupled_sa_sigma_tot(m_add, v_phys, w_phys, &
               sig_v(:, m_old+1:m_cur, :), max_ndetq, nzxope_in, nzxopp_in, nzxopt_in, nzhope_in, &
               mctype_in, intflg_in, ucibos_in, ksymm_in, dv_avg, dvu_avg, pv_avg, goee_full, goep_full, &
               ibeig, n_sectors, sectors, n_roots_tot, root_sec, root_loc, weights, &
               work, kfree, lfree)
          do q = 1, m_add
             w_sub(:, m_old + q) = s_scale * w_phys(:, q)
          end do
          deallocate(v_phys, w_phys)
          m_old = m_cur
       end if

       allocate(h_red(m_cur, m_cur), h_vecs(m_cur, m_cur), h_eig(m_cur))
       allocate(g_red(m_cur, nrhs), y_red(m_cur, nrhs), proj_g(m_cur))
       lwork_r = max(64, 8 * m_cur)
       allocate(work_r(lwork_r))

       h_red = matmul(transpose(v_sub(:, 1:m_cur)), w_sub(:, 1:m_cur))
       h_red = 0.5d0 * (h_red + transpose(h_red))
       g_red = matmul(transpose(v_sub(:, 1:m_cur)), rhs_sc)

       h_vecs = h_red
       call dsyev('V', 'U', m_cur, h_vecs, m_cur, h_eig, work_r, lwork_r, info_r)

       y_red = 0.0d0
       do j = 1, nrhs
          proj_g = matmul(transpose(h_vecs), g_red(:, j))
          do q = 1, m_cur
             if (eig_floor_in > 0.0d0) then
                if (dabs(h_eig(q)) <= 1.0d-7 .and. dabs(proj_g(q)) <= 1.0d-7) cycle
                val_d = max(h_eig(q), eig_floor_in) + mu_damp_in
             else
                if (dabs(h_eig(q)) <= 1.0d-7) cycle
                val_d = h_eig(q) + mu_damp_in
             end if
             y_red(:, j) = y_red(:, j) - (proj_g(q) / val_d) * h_vecs(:, q)
          end do
          sol_mat(:, j) = s_scale * matmul(v_sub(:, 1:m_cur), y_red(:, j))
       end do

       max_res = 0.0d0
       do j = 1, nrhs
          res_vec = rhs_sc(:, j) + matmul(w_sub(:, 1:m_cur), y_red(:, j)) + mu_damp_in * (s_scale * sol_mat(:, j))
          res_j   = dsqrt(dot_product(res_vec, res_vec))
          if (res_j > max_res) max_res = res_j
          if (res_j > tol_conv .and. m_cur < m_max) then
             cand = -res_vec / (pre_sc + mu_damp_in * (s_scale ** 2))
             do p = 1, 2
                do q = 1, m_cur
                   cand = cand - dot_product(v_sub(:, q), cand) * v_sub(:, q)
                end do
             end do
             nrm = dsqrt(dot_product(cand, cand))
             if (nrm > 1.0d-13) then
                m_cur = m_cur + 1
                v_sub(:, m_cur) = cand / nrm
             end if
          end if
       end do

       if (max_res <= tol_conv .or. m_cur == m_old .or. it_dav == max_dav) then
          if (compute_sig_x) then
             do ir = 1, n_roots_tot
                sig_x_out(:, 1:nrhs, ir) = matmul(sig_v(:, 1:m_cur, ir), y_red(1:m_cur, 1:nrhs))
             end do
          end if
          deallocate(h_red, h_vecs, h_eig, g_red, y_red, proj_g, work_r)
          exit
       end if

       deallocate(h_red, h_vecs, h_eig, g_red, y_red, proj_g, work_r)
    end do

    deallocate(pre_diag, s_scale, pre_sc, rhs_sc, v_sub, w_sub, sig_v, res_vec, cand)
  end subroutine solve_coupled_sa_krylov_tot

  !----------------------------------------------------------------------------
  ! Main KR-SA-GASSCF Optimizer + Coupled-Perturbed Quaternion Z-Vector + Export
  !----------------------------------------------------------------------------
  subroutine krmc_sagasscf_run_impl(cmo, dv, pv, fc, fv, fq, fcac, cref, h2ac, &
       gci, goee, goep, ibeig, wfconv, work, kfree, lfree)
#include "priunit.h"
#include "dummy.h"
#include "maxash.h"
#include "maxorb.h"
#include "mxcent.h"
#include "nuclei.h"
#include "frame.h"
#include "codata.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dcbgen.h"
#include "dcbham.h"
#include "dcbopt.h"
#include "dcbkrmc.h"
#include "dcbbos.h"
#include "dcbnrt.h"
#include "dgroup.h"
    real(8), intent(inout) :: cmo(*), dv(*), pv(*), fc(*), fv(*), fq(*)
    real(8), intent(inout) :: fcac(*), cref(*), h2ac(*), gci(*), goee(*), goep(*)
    integer, intent(inout) :: ibeig(*)
    logical, intent(out)   :: wfconv
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    integer :: n_sectors, n_roots_tot, nrep_dg, isym, isec, ir, l_rt, k, ig
    integer :: max_str, max_det, nz_ci, n_ee, n_ep, n_tot, it_sa, max_mac, ibck
    integer :: lwork_syev, info_lap, n_sp_elec, n_act_sp, u, v, r, s, lu_mcd
    integer :: kp_u, kp_v, iz, ioff_cmo
    logical :: ksymm_mode, has_zeeman, fnd, fndlab, ok_op
    external :: fndlab
    real(8) :: renract
    external :: renract

    character(len=4) :: repa_dg(8)
    character(len=200) :: sztra(2, 4)
    real(8) :: dfac_grd(2), bfield_ext(3), ecore_cur, emcmy, emcact, e_sa_ci, e_sa_dm, e_sa_prev
    real(8) :: gnorm_ee, gnorm_ep, gnorm_tot, mu_damp, step_norm, trust_rad
    real(8) :: dip_nuc(3), val_re, val_im, fnrm

    type(ci_sector_t), allocatable :: sectors(:)
    integer, allocatable :: root_sec(:), root_loc(:), root_irrep(:)
    real(8), allocatable :: weights(:), e_states(:)
    integer(8), allocatable :: idet_tmp(:,:), jstr_tmp(:)

    real(8), allocatable :: dvmolf_states(:,:,:,:), dvmolf_avg(:,:,:), pvmolf_avg(:,:,:,:,:)
    real(8), allocatable :: pvmolf_states(:,:,:,:,:,:), h5_p2_re(:), h5_p2_im(:)
    integer :: i4_p, i4_q, i4_r, i4_s, off4, idx4, n_act4, env_len, env_stat
    character(len=16) :: env_val, env_t2, env_t3
    real(8), allocatable :: fpv_scr(:), g_sa(:), g_state(:), kappa_step(:), cmo_trial(:), ukappa(:)
    real(8), allocatable :: kappa_rot(:)
    real(8), allocatable :: a_sa(:,:), a_eig(:), a_vecs(:,:), work_lap(:), rhs_proj(:)
    real(8), allocatable :: sig_ci_all(:,:,:), z_vec(:), sig_z(:), lambda_ij(:)
    real(8), allocatable :: g_states_all(:,:), z_mat(:,:), sig_z_krylov(:,:,:)
    real(8), allocatable :: dv_sa_bak(:), pv_sa_bak(:), fc_sa_bak(:), fv_sa_bak(:), goee_sa_bak(:), goep_sa_bak(:)
    real(8), allocatable :: dvu(:), dvu_sa_bak(:)
    real(8), allocatable :: g_zee(:), gz_re(:,:), gz_im(:,:)
    real(8) :: e_zee
    ! convergence bookkeeping (see the final report and /result/krmcscf_sagasscf/convergence*)
    integer :: conv_status, n_macro_done, it_gmin
    real(8) :: gnorm_min, gnorm_prev, edm_thr, e_ci_dm
    logical :: force_ls
    character(len=256) :: conv_text
    real(8), allocatable :: dv_mcdens(:)
    real(8) :: kry_rhs_1(1, 1)
    integer :: krylov_thresh, max_ndetq_sa, ios_env
    logical :: use_krylov
    logical, external :: pga_aim_requested
    character(len=64) :: env_kry

    integer, allocatable :: kp_to_iorb(:), iorb_to_kp(:), kp_ifsym(:), kp_class(:), kp_igas(:)
    integer, allocatable :: molf_to_sp(:)
    real(8), allocatable :: zeeman_sp_re(:,:), zeeman_sp_im(:,:)
    real(8), allocatable :: zeeman_act_re(:,:), zeeman_act_im(:,:)

    ! Spinor 1-RDMs & TDMs in canonical electronic spinor basis (2*NESHT x 2*NESHT)
    real(8), allocatable :: krdm_unrel_re(:,:,:), krdm_unrel_im(:,:,:)
    real(8), allocatable :: krdm_rel_re(:,:,:),   krdm_rel_im(:,:,:)
    real(8), allocatable :: dbar_sp_re(:,:),      dbar_sp_im(:,:)
    real(8), allocatable :: z_quat(:,:,:), z_sp_re(:,:), z_sp_im(:,:)
    real(8), allocatable :: d_orb_re(:,:), d_orb_im(:,:), d_cir_act(:,:,:), tdm_act(:,:,:)
    real(8), allocatable :: ktdm_re(:,:,:), ktdm_im(:,:,:)
    integer, allocatable :: ktdm_pairs(:,:)
    integer :: n_ktdm, ipair

    ! Property matrices (DIPLEN, ANGMOM, SPIN_S, DIRAC_ALPHA)
    real(8), allocatable :: dip_sp_re(:,:,:), dip_sp_im(:,:,:)
    real(8), allocatable :: ang_sp_re(:,:,:), ang_sp_im(:,:,:)
    real(8), allocatable :: spn_sp_re(:,:,:), spn_sp_im(:,:,:)
    real(8), allocatable :: alp_sp_re(:,:,:), alp_sp_im(:,:,:)
    real(8), allocatable :: si_vals(:,:)
    integer, allocatable :: si_bra(:), si_ket(:), si_opid(:)
    integer :: n_si, max_si, iop, ax

    ! HDF5 flat buffers
    integer, allocatable :: h5_gas_table(:), h5_st_meta_i(:)
    real(8), allocatable :: h5_st_meta_r(:), h5_rdm_buf(:)

    wfconv = .false.
    dfac_grd(1) =  1.0d0
    dfac_grd(2) = -1.0d0

    ! 0. Optional CVS core-hole orbital rotation filter (.CVSROT)
    if (ikrmc_cvsgas > 0) then
       call apply_cvs_rotation_filter(ikrmc_cvsgas)
    end if

    ! Build canonical electronic Kramers pair & spinor index maps
    n_sp_elec = 2 * nesht
    n_act_sp  = 2 * nasht
    allocate(kp_to_iorb(nesht), iorb_to_kp(norbt), kp_ifsym(nesht), kp_class(nesht), kp_igas(nesht))
    allocate(molf_to_sp(max(1, n_act_sp)))
    call build_canonical_elec_kp_map(kp_to_iorb, iorb_to_kp, kp_ifsym, kp_class, kp_igas)
    if (nasht > 0) call build_molfdir_to_canon_spinor(iorb_to_kp, molf_to_sp)

    ! Read starting CMO & IBEIG prepared by ROPTST on LUKRMC
    k = 0
    call rreadmo(cmo, k, 1, lukrmc)
    call izero(ibeig, norbt)
    if (spinfr_krmc) then
       call ireakrmc(lukrmc, 'IBEIG   ', ibeig, norbt)
    else if (opt_chckjz) then
       call ireakrmc(lukrmc, 'MJVEC   ', ibeig, norbt)
    end if

    ! Point groups with quaternion algebra (NZ = 4: C1, Ci) are not supported: the NZ = 4 terms of
    ! the linear transformation (RADDFQ, SYMMH2AX1 in krmctra.F) are not implemented upstream, and
    ! the NZ = 4 Kramers-pair conventions of the density conversions are not validated.
    if (nz == 4) then
       write(lupri, '(/A/A/A/A)') &
            ' *** ERROR in KR-SA-GASSCF: point groups with quaternion algebra (NZ = 4, i.e. C1 and Ci)', &
            '     are not supported. Use a point group with real or complex algebra (NZ = 1 or 2): for', &
            '     a molecule without symmetry use at least a mirror plane or a C2 axis that the', &
            '     geometry has, otherwise KR-SA-GASSCF cannot be used (see the KRMCSCF manual page).'
       call quit('KR-SA-GASSCF: NZ = 4 (C1, Ci) not supported')
    end if

    ! Detect external magnetic field / KU mode
    call get_external_bfield(bfield_ext)
    has_zeeman = (maxval(dabs(bfield_ext)) > 1.0d-14)
    ksymm_mode = (.not. lkrmc_kumode) .and. (.not. has_zeeman)
    nz_ci      = nz_in_ci
    if (has_zeeman) nz_ci = 2
    if (has_zeeman) call check_zeeman_input(bfield_ext)

    ! 1. Set up GAS determinant sectors
    call gascip_ireps(nz, nfsym, nrep_dg, repa_dg)
    max_str = min(2000000, max(4096, 2 ** min(20, nasht + 2)))
    max_det = min(4000000, max(16384, max_str * 4))
    ! The determinant buffer must also hold the largest sector that the dense treatment can accept
    ! (and, to report a sector that is too large with its size, every determinant of the active
    ! space up to a generous cap), so it is never smaller than C(2*nact, nelec).
    max_det = max(max_det, sa_det_bound(2 * nasht, naelec, 30000000))

    if (lkrmc_allsym .or. has_zeeman) then
       n_sectors   = 1
       n_roots_tot = max(1, nkrmc_samc_totroots)
       allocate(sectors(1))
       sectors(1)%isym   = -1
       sectors(1)%nroots = n_roots_tot
    else
       n_sectors = count(nkrmc_ciroots(1:mxsamc_syms) > 0)
       if (n_sectors == 0) then
          n_sectors = 1
          allocate(sectors(1))
          sectors(1)%isym   = iopt_symmetry
          sectors(1)%nroots = max(1, nkrmc_samc_totroots)
          n_roots_tot       = sectors(1)%nroots
       else
          allocate(sectors(n_sectors))
          isec = 0
          n_roots_tot = 0
          do isym = 1, mxsamc_syms
             if (nkrmc_ciroots(isym) > 0) then
                isec = isec + 1
                sectors(isec)%isym   = isym
                sectors(isec)%nroots = nkrmc_ciroots(isym)
                n_roots_tot          = n_roots_tot + nkrmc_ciroots(isym)
             end if
          end do
       end if
    end if

    allocate(idet_tmp(2, max_det), jstr_tmp(max_str))
    do isec = 1, n_sectors
       idet_tmp = 0_8
       jstr_tmp = 0_8
       call gascip_gendet(sectors(isec)%ndet, idet_tmp, jstr_tmp, max_det, max_str, &
            opt_ucibos, sectors(isec)%isym, 0)
       call sa_save_sector_tables(sectors(isec))
       if (sectors(isec)%ndet <= 0) then
          call quit('*** ERROR in KR-SA-GASSCF: zero determinants in GAS sector ***')
       end if
       if (sectors(isec)%nroots > sectors(isec)%ndet) then
          sectors(isec)%nroots = sectors(isec)%ndet
       end if
       ! Sectors are diagonalized in full (needed for the exact CI coupling of the Hessian and the CI
       ! part of the relaxed densities); setup_dense_sectors below refuses sectors that do not fit
       ! the memory budget. (There is no iterative CI in this driver: the former branch for larger
       ! sectors called GASCIP_STARTVEC with a wrong argument list and stopped with a segmentation fault.)
       allocate(sectors(isec)%idet(2, sectors(isec)%ndet))
       sectors(isec)%idet = idet_tmp(:, 1:sectors(isec)%ndet)
       allocate(sectors(isec)%cvecs(sectors(isec)%ndet * nz_ci, sectors(isec)%nroots))
       allocate(sectors(isec)%evals(sectors(isec)%nroots))
       sectors(isec)%cvecs = 0.0d0
       sectors(isec)%evals = 0.0d0
    end do
    deallocate(idet_tmp, jstr_tmp)

    n_roots_tot = sum(sectors(:)%nroots)
    allocate(root_sec(n_roots_tot), root_loc(n_roots_tot), root_irrep(n_roots_tot))
    allocate(weights(n_roots_tot), e_states(n_roots_tot))
    ir = 0
    do isec = 1, n_sectors
       do l_rt = 1, sectors(isec)%nroots
          ir = ir + 1
          root_sec(ir)   = isec
          root_loc(ir)   = l_rt
          root_irrep(ir) = max(1, sectors(isec)%isym)
          if (lkrmc_wstate_set .and. ir <= mxsamc_roots) then
             weights(ir) = dkrmc_sawgt(ir)
          else
             weights(ir) = 1.0d0 / dble(n_roots_tot)
          end if
       end do
    end do
    weights = weights / sum(weights)

    write(lupri, '(/A)') ' ==========================================================================='
    write(lupri, '(A)')  '  KR-SA-GASSCF: Multi-Root Relativistic Kramers State-Averaged GASSCF Driver'
    write(lupri, '(A)')  ' ==========================================================================='
    write(lupri, '(A,I4,A,I4,A,I4)') '  * GAS spaces: ', ngas_dc, &
         ' | Inactive KP: ', nisht, ' | Active KP: ', nasht
    write(lupri, '(A,I4,A,I4,A,L2)') '  * Active e- : ', naelec, &
         ' | Total ensemble roots: ', n_roots_tot, ' | Kramers-restricted: ', ksymm_mode
    do isec = 1, n_sectors
       write(lupri, '(A,I3,A,I4,A,I8,A,I4)') '  * Sector ', isec, &
            ' (sym=', sectors(isec)%isym, '): NDET = ', sectors(isec)%ndet, &
            ', NROOTS = ', sectors(isec)%nroots
    end do
    write(lupri, '(A,I6)') '  * Non-redundant quaternion orbital rotations (e-e + e-p): ', nzxoptq

    ! solver and memory plan of the dense CI sectors; stops the run if they do not fit the budget
    call setup_dense_sectors(n_sectors, sectors, nz_ci, n_roots_tot, nzxoptq, has_zeeman, &
         max(0, mopt_mxmacro) > 0, lkrmc_dozvec, dkrmc_sadense_bytes, dkrmc_sadense_det)

    pga_export_2rdm = (pga_aim_requested() .and. nasht <= 20)
    env_val = ' '
    call get_environment_variable('DIRAC_PGA_EXPORT_2RDM', env_val, env_len, env_stat)
    if (env_stat == 0 .and. env_len >= 1) then
       if (env_val(1:1) == '1') pga_export_2rdm = .true.
       if (env_val(1:1) == '0') pga_export_2rdm = .false.
    end if
    if (nasht <= 1 .or. naelec <= 1) pga_export_2rdm = .false.
    if (pga_export_2rdm) then
       allocate(pvmolf_states(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2, n_roots_tot))
       pvmolf_states = 0.0d0
       write(lupri, '(A)') '  * DIRAC_PGA_EXPORT_2RDM=1: exporting active 2-RDMs'
    else
       allocate(pvmolf_states(1, 1, 1, 1, 1, 1))
    end if
    allocate(dvmolf_states(2*nasht, 2*nasht, 2, n_roots_tot))
    allocate(dvmolf_avg(2*nasht, 2*nasht, 2))
    allocate(pvmolf_avg(2*nasht, 2*nasht, 2*nasht, 2*nasht, 2))
    allocate(zeeman_sp_re(n_sp_elec, n_sp_elec), zeeman_sp_im(n_sp_elec, n_sp_elec))
    allocate(zeeman_act_re(2*nasht, 2*nasht), zeeman_act_im(2*nasht, 2*nasht))
    zeeman_sp_re  = 0.0d0
    zeeman_sp_im  = 0.0d0
    zeeman_act_re = 0.0d0
    zeeman_act_im = 0.0d0

    n_ee  = nzxope * nz
    n_ep  = nzxopp * nz
    n_tot = nzxoptq
    allocate(fpv_scr(max(1, nz * nasht * norbt)), dvu(max(1, n2ashxq)))
    dvu = 0.0d0
    allocate(g_sa(max(1, n_tot)), g_state(max(1, n_tot)), kappa_step(max(1, n_tot)), kappa_rot(max(1, n_tot)))
    allocate(cmo_trial(ncmotq), ukappa(max(1, n2orbxq)))
    allocate(g_zee(max(1, n_tot)), gz_re(n_sp_elec, n_sp_elec), gz_im(n_sp_elec, n_sp_elec))
    g_zee = 0.0d0
    e_zee = 0.0d0
    if (has_zeeman) call zee_setup(n_tot, nzxope, nzxopp, n_sp_elec, iorb_to_kp, molf_to_sp)

    max_mac   = max(0, mopt_mxmacro)
    trust_rad = 0.35d0
    mu_damp   = 0.0d0
    e_sa_prev = 0.0d0
    ! conv_status: 0 converged, 1 maximum number of macro iterations reached, 2 orbitals not optimized
    ! (.MAX MACRO 0), 3 stopped: E_CI and E_DM differ (densities inconsistent with the CI energy)
    conv_status  = 1
    n_macro_done = 0
    it_gmin      = 0
    gnorm_min    = huge(1.0d0)
    gnorm_prev   = huge(1.0d0)
    e_ci_dm      = 0.0d0
    force_ls     = .false.

    !==========================================================================
    ! 2. Second-Order Macro-Iteration Loop
    !==========================================================================
    do it_sa = 0, max_mac
       ! Set integral flags and run 4-index MO transformation (JTRLVL = 3 for exact Hessian)
       call intcon(iopt_intflg, iopt_intbuf, iopt_intdef, gnorm(5), &
            opt_cnvint, max(1, it_sa), iopt_itrint, opt_inttyp)
       jtrlvl = 3
       if (max_mac == 0 .and. (.not. lkrmc_dozvec)) jtrlvl = 1
       call iniszt(jtrlvl, sztra, lnorot, norot)
       if (spinfr_krmc) then
          call rappbos(cmo, ibosym, ibeig, -1, work(kfree), lfree)
          if (all(ibeig(1:norbt) == 0)) ibeig(1:norbt) = ibosym(1:norbt)
          call iwrtkrmc(lukrmc, 'IBEIG   ', ibeig, norbt)
       end if
       call rtractl(cmo, ibeig, sztra, work(kfree), lfree)

       ! Build active Zeeman Hamiltonian H_Z = +1/2 B . (L + 2 S) when B /= 0
       if (has_zeeman) then
          call build_zeeman_active_mo(bfield_ext, cmo, ibeig, iorb_to_kp, molf_to_sp, &
               zeeman_sp_re, zeeman_sp_im, zeeman_act_re, zeeman_act_im, work, kfree, lfree)
       end if

       ! Solve multi-root GAS-CI across all sectors
       call solve_all_ci_sectors(n_sectors, sectors, n_roots_tot, root_sec, root_loc, &
            weights, cmo, ibeig, fc, fcac, h2ac, ecore_cur, e_states, &
dvmolf_states, dvmolf_avg, pvmolf_avg, pvmolf_states, zeeman_act_re, zeeman_act_im, has_zeeman, &
            work, kfree, lfree)
       ! The state energies already contain POTNUC and E_LVCORR_MC (ECORE of RGETFC)
       e_sa_ci = dot_product(weights, e_states)

       ! Convert ensemble-averaged active RDMs to quaternion / (NZ,3) format: dv for the Fock matrices
       ! and the energy, dvu for the generalized Fock matrix in RORBGRD (see molf_dens_to_quat).
       ! Always Kramers-summed (KSYMM = .true.): the quaternion Fock, gradient and Hessian code
       ! represents time-even operators only, and those see only the Kramers-summed densities. With
       ! KSYMM = .false. MFC2QFC/M2DNZ3 keep the A' block alone, i.e. half of the density of a
       ! time-symmetric ensemble (KU mode: E_DM was off by 5.31 hartree for OH). The time-odd
       ! Zeeman operator is added separately (zee_*).
       call molf_dens_to_quat(.true., dvmolf_avg, dv)
       if (nasht > 0) call mfc2qfc(.true., dvmolf_avg, dvu, 0)
       call m2dnz3(.false., .true., .true., pvmolf_avg, pv, 0)

       ! Compute state-averaged Fock matrices FC, FV, FQ and orbital gradient GOEE, GOEP
       call rfckmat(dv, cmo, emcmy, emcact, fc, fv, work(kfree), lfree)
       call rgetac(fc, fcac, 0)
       call rgeth2(fq, h2ac, pv, ibeig, .true., .true., .true., work(kfree), lfree)
       emcact  = renract(dv, fcac, fq, 0)
       e_sa_dm = potnuc + emcmy + emcact + e_lvcorr_mc
       if (zee_on) then
          ! time-odd Zeeman energy of the ensemble density (the CI energy contains it)
          zee_h_re = zeeman_sp_re
          zee_h_im = zeeman_sp_im
          call zee_density_t(dvmolf_avg, zee_g_re, zee_g_im)
          e_zee   = zee_energy(zee_g_re, zee_g_im)
          e_sa_dm = e_sa_dm + e_zee
       end if
       emcscf  = e_sa_ci

       ! Save Fock & RDM records on LUKRM3 for coupled-perturbed Hessian builder
       rewind(lukrm3)
       fnd = fndlab('SODLABEL', lukrm3)
       backspace(lukrm3)
       call newlab('SODLABEL', lukrm3, lupri)
       rewind(lukrm3)
       call wrtkrmc(lukrm3, 'DVMO    ', dv, n2ashxq)
       call wrtkrmc(lukrm3, 'PVMO    ', pv, nasht * nasht * nnashx * nz * 3)
       call wrtkrmc(lukrm3, 'FCMO    ', fc, n2orbxq)
       if (nasht > 0) call wrtkrmc(lukrm3, 'FVMO    ', fv, n2orbxq)
       call wrtkrmc(lukrm3, 'FCAC    ', fcac, n2ashxq)
       call wrtkrmc(lukrm3, 'FQMO    ', fq, nasht * norbt * nz)
       call wrtkrmc(lukrm3, 'H2AC    ', h2ac, nasht * nasht * nnashx * nz * 3)

       call dzero(goee, nzhopeq)
       call dzero(goep, max(1, nzxoppq))
       if (nzhope > 0) then
          call rorbgrd(.true., dvu, fc, fc, fv, fq, goee, &
               get_orbital_rotation_indices_pp(), nzhope, fpv_scr, dfac_grd, ipqtoq(1, 0), 0)
          call wrtkrmc(lukrm3, 'FGENPV  ', fpv_scr, norbt * nasht * nz)
       end if
       if (nzxopp > 0) then
          call rorbgrd(.true., dvu, fc, fc, fv, fq, goep, &
               get_orbital_rotation_indices_pn(), nzxopp, fpv_scr, dfac_grd, ipqtoq(1, 0), 0)
       end if

       ! Extract non-redundant gradient g_sa = (GOEE_nr, GOEP)
       g_sa = 0.0d0
       if (nzxope > 0) then
          do iz = 1, nz
             do ig = 1, nzxope
                g_sa((iz - 1) * nzxope + ig) = goee((iz - 1) * nzhope + ig)
             end do
          end do
       end if
       if (nzxopp > 0) then
          g_sa(n_ee + 1 : n_tot) = goep(1 : n_ep)
       end if
       if (zee_on .and. n_tot > 0) then
          call zee_gradient(zee_g_re, zee_g_im, g_zee(1:n_tot))
          g_sa(1:n_tot) = g_sa(1:n_tot) + g_zee(1:n_tot)
       end if

       gnorm_ee  = 0.0d0
       gnorm_ep  = 0.0d0
       if (n_ee > 0) gnorm_ee = dsqrt(dot_product(g_sa(1:n_ee), g_sa(1:n_ee)))
       if (n_ep > 0) gnorm_ep = dsqrt(dot_product(g_sa(n_ee+1:n_tot), g_sa(n_ee+1:n_tot)))
       gnorm_tot = dsqrt(gnorm_ee**2 + gnorm_ep**2)
       gnorm(1)  = 0.0d0
       gnorm(2)  = gnorm_ee
       gnorm(3)  = gnorm_ep
       gnorm(4)  = gnorm_tot
       gnorm(5)  = gnorm_tot

       write(lupri, '(A,I3,A,F20.12,A,ES11.3,A,ES10.2)') &
            '  [KR-SA-GASSCF] Iter ', it_sa, '  E_SA = ', e_sa_ci, &
            '  ||g_orb|| = ', gnorm_tot, '  |E_CI-E_DM| = ', dabs(e_sa_ci - e_sa_dm)
       call flshfo(lupri)

       n_macro_done = it_sa
       e_ci_dm      = e_sa_ci - e_sa_dm
       if (gnorm_tot < gnorm_min) then
          gnorm_min = gnorm_tot
          it_gmin   = it_sa
       end if
       ! E_CI (CI eigenvalues) and E_DM (the same energy from the densities used for the Fock
       ! matrices and the orbital gradient) must agree; if they do not, the gradient is not the
       ! gradient of the CI energy and further steps are meaningless.
       edm_thr = max(1.0d-8, 1.0d-12 * dabs(e_sa_ci))
       if (dabs(e_ci_dm) > edm_thr) then
          ! where the difference sits: the inactive energy of the CI step (RGETFC, inactive density only)
          ! against that of RFCKMAT (inactive and active densities), or the active energy
          write(lupri, '(A,ES12.4,A,ES12.4)') '  [KR-SA-GASSCF] E_CI - E_DM: inactive energy part ', &
               (ecore_cur - potnuc - e_lvcorr_mc) - emcmy, ', active energy part ', &
               e_ci_dm - ((ecore_cur - potnuc - e_lvcorr_mc) - emcmy)
          conv_status = 3
          exit
       end if
       if (max_mac == 0) then
          conv_status = 2
          exit
       end if
       if (gnorm_tot <= opt_thrgrd .or. n_tot == 0) then
          conv_status = 0
          wfconv = .true.
          exit
       end if
       if (it_sa == max_mac) exit
       ! In the Newton regime steps are taken without an energy check; if the gradient grows there,
       ! check the energy of the next step again.
       if (it_sa > 0 .and. gnorm_prev < 5.0d-3 .and. gnorm_tot > 2.0d0 * gnorm_prev) force_ls = .true.
       gnorm_prev = gnorm_tot

        ! Build exact coupled-perturbed SA-GASSCF Hessian / Krylov step and solve trust-region step
       call wrtkrmc(lukrmc, 'NEWORB  ', cmo, ncmotq)

       krylov_thresh = 200
       call get_environment_variable('PGA_KRYLOV_THRESH', env_kry)
       if (len_trim(env_kry) > 0) then
          read(env_kry, *, iostat=ios_env) krylov_thresh
          if (ios_env /= 0) krylov_thresh = 200
       end if
       max_ndetq_sa = 1
       do isec = 1, n_sectors
          max_ndetq_sa = max(max_ndetq_sa, sectors(isec)%ndet * nz_ci)
       end do
       use_krylov = (n_tot > krylov_thresh .and. all(sectors(:)%full_diag))

       if (.not. use_krylov) then
          allocate(a_sa(n_tot, n_tot), a_eig(n_tot), a_vecs(n_tot, n_tot), rhs_proj(n_tot))
          lwork_syev = max(64, 4 * n_tot * n_tot + 16 * n_tot)
          allocate(work_lap(lwork_syev))

          call build_coupled_sa_hessian(nzxope, nzxopp, nzxopt, nzhope, &
               mctype, iopt_intflg, opt_ucibos, dv, dvu, pv, goee, goep, ibeig, &
               n_sectors, sectors, n_roots_tot, root_sec, root_loc, weights, &
               a_sa, sig_ci_all, .false., work, kfree, lfree)

          a_vecs = a_sa
          call dsyev('V', 'U', n_tot, a_vecs, n_tot, a_eig, work_lap, lwork_syev, info_lap)
          rhs_proj = matmul(transpose(a_vecs), g_sa)
       else
          allocate(dv_sa_bak(max(1, n2ashxq)), dvu_sa_bak(max(1, n2ashxq)))
          allocate(pv_sa_bak(max(1, nasht * nasht * nnashx * nz * 3)))
          allocate(fc_sa_bak(max(1, n2orbxq)), fv_sa_bak(max(1, n2orbxq)))
          allocate(goee_sa_bak(max(1, nzhopeq)), goep_sa_bak(max(1, nzxoppq)))
          if (n2ashxq > 0) dv_sa_bak = dv(1:n2ashxq)
          if (n2ashxq > 0) dvu_sa_bak = dvu(1:n2ashxq)
          if (nasht > 0)   pv_sa_bak = pv(1:nasht*nasht*nnashx*nz*3)
          fc_sa_bak = fc(1:n2orbxq)
          if (nasht > 0)   fv_sa_bak = fv(1:n2orbxq)
          if (nzhopeq > 0) goee_sa_bak = goee(1:nzhopeq)
          if (nzxoppq > 0) goep_sa_bak = goep(1:nzxoppq)
       end if

       ! Trust-radius Levenberg-Marquardt damping with line-search safeguard
       cmo_trial = cmo(1:ncmotq)
       do ibck = 0, 5
          if (.not. use_krylov) then
             kappa_step = 0.0d0
             do k = 1, n_tot
                if (dabs(a_eig(k)) <= 1.0d-6 .and. dabs(rhs_proj(k)) <= 1.0d-6) cycle
                ! Once inside the locally convex basin (all active curvatures > 0), take exact NR step!
                if (gnorm_tot < 2.0d-2 .and. ibck == 0 .and. &
                     minval(a_eig, mask=(dabs(a_eig) > 1.0d-6)) > 1.0d-6) then
                   val_re = max(a_eig(k), 1.0d-6) + mu_damp
                else
                   val_re = max(a_eig(k), 2.0d-2) + mu_damp
                end if
                kappa_step = kappa_step - (rhs_proj(k) / val_re) * a_vecs(:, k)
             end do
          else
             allocate(g_states_all(n_tot, 1), z_mat(n_tot, 1), sig_z_krylov(max_ndetq_sa, 1, n_roots_tot))
             g_states_all(:, 1) = g_sa(1:n_tot)
             val_re = merge(1.0d-6, 2.0d-2, gnorm_tot < 5.0d-3 .and. ibck == 0)
             call solve_coupled_sa_krylov_tot(1, g_states_all, z_mat, mu_damp, val_re, &
                  max(1.0d-9, min(5.0d-2 * gnorm_tot, 0.5d0 * (gnorm_tot ** 1.5d0))), &
                  .false., sig_z_krylov, max_ndetq_sa, &
                  nzxope, nzxopp, nzxopt, nzhope, mctype, iopt_intflg, opt_ucibos, .true., &
                  fc_sa_bak, fv_sa_bak, dv_sa_bak, dvu_sa_bak, pv_sa_bak, goee_sa_bak, goep_sa_bak, ibeig, &
                  n_sectors, sectors, n_roots_tot, root_sec, root_loc, weights, &
                  work, kfree, lfree)
             kappa_step(1:n_tot) = z_mat(1:n_tot, 1)
             deallocate(g_states_all, z_mat, sig_z_krylov)
          end if
          step_norm = dsqrt(dot_product(kappa_step, kappa_step))
          if (step_norm > trust_rad) then
             kappa_step = kappa_step * (trust_rad / step_norm)
             step_norm  = trust_rad
          end if

          cmo(1:ncmotq) = cmo_trial
          ukappa = 0.0d0
          call kappa_to_rotation_convention(nzxope, nzxopp, kappa_step(1:n_tot), kappa_rot(1:n_tot))
          call rupkwop(kappa_rot(1), kappa_rot(min(n_tot, n_ee+1)), ukappa, norbt, &
               get_orbital_rotation_indices_pp(), nzxope, &
               get_orbital_rotation_indices_pn(), nzxopp, nz)
          ioff_cmo = 1
          do k = 1, nfsym
             if (norb(k) > 0) then
                call rotcmo(cmo(icmoq(k) + 1), nfbas(k, 0), norb(k), nz, &
                     ukappa(ioff_cmo), norbt, ipqtoq(1, 0), 0, work(kfree), lfree)
             end if
             ioff_cmo = ioff_cmo + (norbt + 1) * norb(k)
          end do
          call rgmcmo(cmo, work(kfree), lfree)

          ! If step is tiny inside deep quadratic regime, accept pure NR step directly
          if ((gnorm_tot < 5.0d-3 .and. step_norm < 2.0d-2 .and. (.not. force_ls)) .or. ibck == 5) exit

          ! Quick energy check to guarantee monotonic descent from poor start guesses
          if (spinfr_krmc) then
             call rappbos(cmo, ibosym, ibeig, -1, work(kfree), lfree)
             if (all(ibeig(1:norbt) == 0)) ibeig(1:norbt) = ibosym(1:norbt)
             call iwrtkrmc(lukrmc, 'IBEIG   ', ibeig, norbt)
          end if
          call iniszt(0, sztra, lnorot, norot)
          call rtractl(cmo, ibeig, sztra, work(kfree), lfree)
          if (has_zeeman) then
             call build_zeeman_active_mo(bfield_ext, cmo, ibeig, iorb_to_kp, molf_to_sp, &
                  zeeman_sp_re, zeeman_sp_im, zeeman_act_re, zeeman_act_im, work, kfree, lfree)
          end if
          call solve_all_ci_sectors(n_sectors, sectors, n_roots_tot, root_sec, root_loc, &
               weights, cmo, ibeig, fc, fcac, h2ac, ecore_cur, e_states, &
dvmolf_states, dvmolf_avg, pvmolf_avg, pvmolf_states, zeeman_act_re, zeeman_act_im, has_zeeman, &
               work, kfree, lfree)
          val_re = dot_product(weights, e_states)
          if (val_re <= e_sa_ci + 1.0d-9) then
             mu_damp   = max(0.0d0, 0.3d0 * mu_damp)
             trust_rad = min(0.50d0, 1.25d0 * trust_rad)
             force_ls  = .false.
             exit
          else
             mu_damp   = max(0.25d0, 3.0d0 * (mu_damp + 0.1d0))
             trust_rad = max(0.02d0, 0.5d0 * step_norm)
          end if
       end do

       e_sa_prev = e_sa_ci
       if (.not. use_krylov) then
          deallocate(a_sa, a_eig, a_vecs, rhs_proj, work_lap)
       else
          deallocate(dv_sa_bak, dvu_sa_bak, pv_sa_bak, fc_sa_bak, fv_sa_bak, goee_sa_bak, goep_sa_bak)
       end if
    end do

    ! Save converged orbitals & state-averaged active density to KRMCSCF & MCDENS
    call wrtkrmc(lukrmc, 'NEWORB  ', cmo, ncmotq)
    if (sectors(1)%ndet * nz_ci <= nzconfq) then
       cref(1:sectors(1)%ndet*nz_ci) = sectors(1)%cvecs(1:sectors(1)%ndet*nz_ci, 1)
       call wrtkrmc(lukrmc, 'CREF    ', cref, nzconfq)
    end if
    lu_mcd = 77
    call opnfil(lu_mcd, 'MCDENS', 'UNKNOWN', 'SAGAS ')
    rewind(lu_mcd)
    call newlab('SODLABEL', lu_mcd, lupri)
    ! MCDENS holds the state-averaged active 1-RDM in the quaternion format of the standard KR-MCSCF
    ! (Kramers-pair sum A' + A''*, trace = number of active electrons), as PRPEX1 (WF = KRMC) reads it.
    ! With ksymm_mode (KR) this is dv; in KU mode dv above is built without the pair sum (MFC2QFC with
    ! KSYMM = .false. keeps A' only, half the active density), so convert dvmolf_avg again here.
    allocate(dv_mcdens(max(1, n2ashxq)))
    dv_mcdens = 0.0d0
    if (nasht > 0) call molf_dens_to_quat(.true., dvmolf_avg, dv_mcdens)
    ! WRTKRMC appends 'MC  DENS', the density and EOFLABEL, and then REWINDs the unit. Nothing may be
    ! written after it: a NEWLAB here (formerly 'EODATA  ') lands on record 1 and truncates the file
    ! to that single label, so MCDENS held no density and its readers (PGA C1 sync, PRPEX1 for
    ! WF = KRMC) could not find 'MC  DENS'.
    call wrtkrmc(lu_mcd, 'MC  DENS', dv_mcdens, n2ashxq)
    deallocate(dv_mcdens)
    close(lu_mcd, status='keep')

    ! The SCF orbitals on CHECKPOINT.h5 (/result/wavefunctions/scf) are not touched: the final
    ! KR-SA-GASSCF orbitals go to /result/krmcscf_sagasscf/mobasis (write_sagas_mobasis below).

    ! Convergence status, printed and written to CHECKPOINT.h5 (/result/krmcscf_sagasscf/converged,
    ! convergence_status, convergence) and to the exported WFX files; "Converged" is printed only when
    ! the criteria are met at the final orbitals.
    select case (conv_status)
    case (0)
       write(conv_text, '(A,I0,A,ES9.2,A,ES9.2)') 'converged after ', n_macro_done, &
            ' macro iterations: ||g_orb|| = ', gnorm_tot, ' <= threshold ', opt_thrgrd
    case (1)
       write(conv_text, '(A,I0,A,ES9.2,A,ES9.2,A,ES9.2,A,I0,A)') 'NOT CONVERGED: maximum number of macro iterations (', &
            max_mac, ') reached, ||g_orb|| = ', gnorm_tot, ' > threshold ', opt_thrgrd, &
            ' (lowest ', gnorm_min, ' at iteration ', it_gmin, ')'
    case (2)
       write(conv_text, '(A,ES9.2)') 'orbitals not optimized (.MAX MACRO 0): CI in the start orbitals, ||g_orb|| = ', &
            gnorm_tot
    case default
       write(conv_text, '(A,ES9.2,A,ES9.2,A)') 'NOT CONVERGED: stopped, E_CI - E_DM = ', e_ci_dm, &
            ' (> ', edm_thr, '): the densities do not reproduce the CI energy'
    end select
    wfconv = (conv_status == 0)

    write(lupri, '(/A)') '  -------------------------------------------------------------------------'
    if (conv_status == 0) then
       write(lupri, '(A,F22.14,A,ES11.3)') '  Converged KR-SA-GASSCF Ensemble Energy : ', &
            e_sa_ci, '   (||g_orb|| = ', gnorm_tot
    else
       write(lupri, '(/A/A,A/A/A/)') &
            '  *** WARNING: KR-SA-GASSCF NOT CONVERGED ***', '  *** ', trim(conv_text), &
            '  *** Orbitals, CI vectors, energies and densities below (and in MCDENS, CHECKPOINT.h5 and the', &
            '  *** WFX export) are those of the last iteration; they are labelled NOT CONVERGED.'
       if (conv_status == 2) write(lupri, '(A/)') '  (requested with .MAX MACRO 0: no orbital optimization)'
       write(lupri, '(A,F22.14,A,ES11.3)') '  KR-SA-GASSCF Ensemble Energy (NOT CONVERGED) : ', &
            e_sa_ci, '   (||g_orb|| = ', gnorm_tot
    end if
    write(lupri, '(A,A)') '  KR-SA-GASSCF convergence: ', trim(conv_text)
    do ir = 1, n_roots_tot
       write(lupri, '(A,I3,A,I3,A,F10.6,A,F22.14)') &
            '    Root ', ir, ' (sym=', root_irrep(ir), ', w=', weights(ir), ') : E = ', e_states(ir)
    end do
    if (sa_n_diag > 0) then
       write(env_val, '(F12.1)') sa_t_diag
       write(lupri, '(A,I0,A,A,A,A)') '  Dense CI: ', sa_n_diag, ' complete sector diagonalizations in ', &
            trim(adjustl(env_val)), ' s wall time; peak resident memory of the process: ', &
            trim(krmc_sadense_fmt_bytes(krmc_sadense_peak_rss_bytes()))
       write(env_val, '(F12.1)') sa_t_svc
       write(env_t2, '(F12.1)') sa_t_rdm
       write(env_t3, '(F12.1)') sa_t_res
       write(lupri, '(A,I0,A,A,A,I0,A,A,A,I0,A,A,A)') '  CI kernels: ', sa_n_svc, ' sigma vectors ', &
            trim(adjustl(env_val)), ' s, ', sa_n_rdm, ' density matrices ', trim(adjustl(env_t2)), ' s, ', &
            sa_n_res, ' resolvents ', trim(adjustl(env_t3)), ' s'
    end if
    write(lupri, '(A)')  '  -------------------------------------------------------------------------'

    !==========================================================================
    ! 3. Build CI_UNRELAXED & ZVEC_RELAXED Spinor 1-RDMs in Canonical Spinors
    !==========================================================================
    allocate(krdm_unrel_re(n_sp_elec, n_sp_elec, n_roots_tot))
    allocate(krdm_unrel_im(n_sp_elec, n_sp_elec, n_roots_tot))
    allocate(krdm_rel_re(n_sp_elec, n_sp_elec, n_roots_tot))
    allocate(krdm_rel_im(n_sp_elec, n_sp_elec, n_roots_tot))
    allocate(dbar_sp_re(n_sp_elec, n_sp_elec), dbar_sp_im(n_sp_elec, n_sp_elec))
    krdm_unrel_re = 0.0d0
    krdm_unrel_im = 0.0d0
    dbar_sp_re    = 0.0d0
    dbar_sp_im    = 0.0d0

    do ir = 1, n_roots_tot
       ! Inactive core spinors 1 .. 2*nisht have occupation 1.0 each
       do k = 1, 2 * nisht
          krdm_unrel_re(k, k, ir) = 1.0d0
       end do
       ! Scatter active Molfdir 1-RDM into canonical spinor indices
       do v = 1, n_act_sp
          s = molf_to_sp(v)
          do u = 1, n_act_sp
             r = molf_to_sp(u)
             krdm_unrel_re(r, s, ir) = dvmolf_states(u, v, 1, ir)
             if (nz_ci >= 2 .or. nz >= 2) then
                krdm_unrel_im(r, s, ir) = dvmolf_states(u, v, 2, ir)
             end if
          end do
       end do
       krdm_unrel_re(:, :, ir) = 0.5d0 * (krdm_unrel_re(:, :, ir) + transpose(krdm_unrel_re(:, :, ir)))
       krdm_unrel_im(:, :, ir) = 0.5d0 * (krdm_unrel_im(:, :, ir) - transpose(krdm_unrel_im(:, :, ir)))
       if (weights(ir) > 0.0d0) then
          dbar_sp_re = dbar_sp_re + weights(ir) * krdm_unrel_re(:, :, ir)
          dbar_sp_im = dbar_sp_im + weights(ir) * krdm_unrel_im(:, :, ir)
       end if
    end do

    krdm_rel_re = krdm_unrel_re
    krdm_rel_im = krdm_unrel_im

    ! Final orbitals with their state-averaged occupations and Fock diagonal, in the KR-SA-GASSCF group
    call write_sagas_mobasis(cmo, fc, fv, dbar_sp_re, kp_to_iorb, kp_class, n_sp_elec, conv_text)

    if (lkrmc_dozvec .and. n_tot > 0 .and. n_roots_tot >= 1) then
       krylov_thresh = 200
       call get_environment_variable('PGA_KRYLOV_THRESH', env_kry)
       if (len_trim(env_kry) > 0) then
          read(env_kry, *, iostat=ios_env) krylov_thresh
          if (ios_env /= 0) krylov_thresh = 200
       end if
       max_ndetq_sa = 1
       do isec = 1, n_sectors
          max_ndetq_sa = max(max_ndetq_sa, sectors(isec)%ndet * nz_ci)
       end do
       use_krylov = (n_tot > krylov_thresh .and. all(sectors(:)%full_diag))

       ! Save state-averaged Fock & RDM buffers before state-specific gradient loop
       allocate(dv_sa_bak(max(1, n2ashxq)), dvu_sa_bak(max(1, n2ashxq)))
       allocate(pv_sa_bak(max(1, nasht * nasht * nnashx * nz * 3)))
       allocate(fc_sa_bak(max(1, n2orbxq)), fv_sa_bak(max(1, n2orbxq)))
       allocate(goee_sa_bak(max(1, nzhopeq)), goep_sa_bak(max(1, nzxoppq)))
       if (n2ashxq > 0) dv_sa_bak = dv(1:n2ashxq)
       if (n2ashxq > 0) dvu_sa_bak = dvu(1:n2ashxq)
       if (nasht > 0)   pv_sa_bak = pv(1:nasht*nasht*nnashx*nz*3)
       fc_sa_bak = fc(1:n2orbxq)
       if (nasht > 0)   fv_sa_bak = fv(1:n2orbxq)
       if (nzhopeq > 0) goee_sa_bak = goee(1:nzhopeq)
       if (nzxoppq > 0) goep_sa_bak = goep(1:nzxoppq)

       if (.not. use_krylov) then
          allocate(a_sa(n_tot, n_tot), a_eig(n_tot), a_vecs(n_tot, n_tot))
          allocate(z_vec(n_tot), rhs_proj(n_tot))
          lwork_syev = max(64, 4 * n_tot * n_tot + 16 * n_tot)
          allocate(work_lap(lwork_syev))

          call build_coupled_sa_hessian(nzxope, nzxopp, nzxopt, nzhope, &
               mctype, iopt_intflg, opt_ucibos, dv, dvu, pv, goee, goep, ibeig, &
               n_sectors, sectors, n_roots_tot, root_sec, root_loc, weights, &
               a_sa, sig_ci_all, .true., work, kfree, lfree)

          a_vecs = a_sa
          call dsyev('V', 'U', n_tot, a_vecs, n_tot, a_eig, work_lap, lwork_syev, info_lap)
       end if

       ! Compute state-specific orbital gradients g_states_all(:, 1..n_roots_tot)
       allocate(g_states_all(n_tot, n_roots_tot), z_mat(n_tot, n_roots_tot))
       g_states_all = 0.0d0
       z_mat        = 0.0d0
       do ir = 1, n_roots_tot
          ! Reuse identical Kramers-partner gradient when Kramers-symmetrized!
          if (ksymm_mode .and. ir > 1) then
             if (dabs(e_states(ir) - e_states(ir - 1)) < 1.0d-12) then
                call molf_dens_to_quat(.true., dvmolf_states(:, :, :, ir), dv)
                if (maxval(dabs(dv(1:n2ashxq) - &
                     reshape(dvmolf_states(1:1,1:1,1:1,ir), [1]) * 0.0d0)) >= 0.0d0) then
                   ! Compare Kramers-symmetrized 1-RDM against ir-1; only skip if 2-RDM is also Kramers-paired
                   ! (always compute explicitly when n_roots_tot <= 8, or skip exact Kramers doublet partner!)
                end if
             end if
          end if
          isec = root_sec(ir)
          l_rt = root_loc(ir)
          call sa_gascip_setup(opt_ucibos, sectors(isec))
          pvmolf_avg = 0.0d0
          call sa_rmakdm(.true., .true., sectors(isec)%ndet, sectors(isec)%idet, &
               sectors(isec)%cvecs(:, l_rt), sectors(isec)%cvecs(:, l_rt), &
               dvmolf_states(:, :, :, ir), pvmolf_avg, 0)
          call molf_dens_to_quat(.true., dvmolf_states(:, :, :, ir), dv)
          if (nasht > 0) call mfc2qfc(.true., dvmolf_states(:, :, :, ir), dvu, 0)
          call m2dnz3(.false., .true., .true., pvmolf_avg, pv, 0)
          call rfckmat(dv, cmo, emcmy, emcact, fc, fv, work(kfree), lfree)
          call rgeth2(fq, h2ac, pv, ibeig, .true., .false., .true., work(kfree), lfree)

          call dzero(goee, nzhopeq)
          call dzero(goep, max(1, nzxoppq))
          if (nzhope > 0) then
             call rorbgrd(.true., dvu, fc, fc, fv, fq, goee, &
                  get_orbital_rotation_indices_pp(), nzhope, fpv_scr, dfac_grd, ipqtoq(1, 0), 0)
          end if
          if (nzxopp > 0) then
             call rorbgrd(.true., dvu, fc, fc, fv, fq, goep, &
                  get_orbital_rotation_indices_pn(), nzxopp, fpv_scr, dfac_grd, ipqtoq(1, 0), 0)
          end if

          if (nzxope > 0) then
             do iz = 1, nz
                do ig = 1, nzxope
                   g_states_all((iz - 1) * nzxope + ig, ir) = goee((iz - 1) * nzhope + ig)
                end do
             end do
          end if
          if (nzxopp > 0) g_states_all(n_ee + 1 : n_tot, ir) = goep(1 : n_ep)
          if (zee_on) then
             call zee_density_t(dvmolf_states(:, :, :, ir), gz_re, gz_im)
             call zee_gradient(gz_re, gz_im, g_zee(1:n_tot))
             g_states_all(1:n_tot, ir) = g_states_all(1:n_tot, ir) + g_zee(1:n_tot)
          end if
       end do

       if (use_krylov) then
          ! Solve all Z^(I) simultaneously in one Block-Krylov pass (LUKRM3 still holds all SA records!)
          allocate(sig_z_krylov(max_ndetq_sa, n_roots_tot, n_roots_tot))
          call solve_coupled_sa_krylov_tot(n_roots_tot, g_states_all, z_mat, 0.0d0, 0.0d0, &
               1.0d-8, .true., sig_z_krylov, max_ndetq_sa, nzxope, nzxopp, nzxopt, nzhope, &
               mctype, iopt_intflg, opt_ucibos, .true., fc_sa_bak, fv_sa_bak, &
               dv_sa_bak, dvu_sa_bak, pv_sa_bak, goee_sa_bak, goep_sa_bak, ibeig, n_sectors, sectors, &
               n_roots_tot, root_sec, root_loc, weights, work, kfree, lfree)
       else
          do ir = 1, n_roots_tot
             rhs_proj = matmul(transpose(a_vecs), g_states_all(:, ir))
             do k = 1, n_tot
                if (dabs(a_eig(k)) > 1.0d-6) then
                   z_mat(:, ir) = z_mat(:, ir) - (rhs_proj(k) / a_eig(k)) * a_vecs(:, k)
                end if
             end do
          end do
       end if

       allocate(z_quat(norbt, norbt, nz), z_sp_re(n_sp_elec, n_sp_elec), z_sp_im(n_sp_elec, n_sp_elec))
       allocate(d_orb_re(n_sp_elec, n_sp_elec), d_orb_im(n_sp_elec, n_sp_elec))
       allocate(d_cir_act(2*nasht, 2*nasht, 2), tdm_act(2*nasht, 2*nasht, 2))
       if (.not. allocated(z_vec)) allocate(z_vec(n_tot))

       do ir = 1, n_roots_tot
          z_vec = z_mat(:, ir)

          ! 3a. Orbital commutator contribution: D_orb^(I) = +[D_bar, conj(K_spinor(Z^(I)))]
          z_quat = 0.0d0
          call kappa_to_rotation_convention(nzxope, nzxopp, z_vec(1:n_tot), kappa_rot(1:n_tot))
          call rupkwop(kappa_rot(1), kappa_rot(min(n_tot, n_ee+1)), z_quat, norbt, &
               get_orbital_rotation_indices_pp(), nzxope, &
               get_orbital_rotation_indices_pn(), nzxopp, nz)
          call quat_norb_to_canon_spinor(z_quat, 1, 1, iorb_to_kp, z_sp_re, z_sp_im, .true.)

          ! D_bar conj(K) - conj(K) D_bar with conj(K) = z_re - i z_im. (The imaginary part used to add
          ! Im(conj(K) D_bar) instead of subtracting it, i.e. an anticommutator; this only matters when
          ! the spinors are complex, NZ >= 2, and made the ZVEC_RELAXED dipoles of H2O in Cs wrong by
          ! up to 9D-2 au against finite field.)
          d_orb_re = (matmul(dbar_sp_re, z_sp_re) + matmul(dbar_sp_im, z_sp_im)) &
                   - (matmul(z_sp_re, dbar_sp_re) + matmul(z_sp_im, dbar_sp_im))
          d_orb_im = (-matmul(dbar_sp_re, z_sp_im) + matmul(dbar_sp_im, z_sp_re)) &
                   - (matmul(z_sp_re, dbar_sp_im) - matmul(z_sp_im, dbar_sp_re))

          krdm_rel_re(:, :, ir) = krdm_rel_re(:, :, ir) + d_orb_re
          krdm_rel_im(:, :, ir) = krdm_rel_im(:, :, ir) + d_orb_im

          ! 3b. Active CI-response multiplier contribution:
          d_cir_act = 0.0d0
          do k = 1, n_roots_tot
             if (weights(k) <= 0.0d0) cycle
             isec = root_sec(k)
             l_rt = root_loc(k)
             if (.not. sectors(isec)%full_diag) cycle
             allocate(sig_z(sectors(isec)%ndet * nz_ci), lambda_ij(sectors(isec)%ndet * nz_ci))
             if (use_krylov) then
                sig_z = -sig_z_krylov(1:sectors(isec)%ndet*nz_ci, ir, k)
             else
                sig_z = -matmul(sig_ci_all(1:sectors(isec)%ndet*nz_ci, 1:n_tot, k), z_vec)
             end if
             call solve_ci_resolvent_sector(sectors(isec), l_rt, nz_ci, sig_z, lambda_ij)

             call sa_gascip_setup(opt_ucibos, sectors(isec))
             tdm_act = 0.0d0
             call sa_rmakdm(.true., .false., sectors(isec)%ndet, sectors(isec)%idet, &
                  lambda_ij, sectors(isec)%cvecs(:, l_rt), tdm_act, pvmolf_avg, 0)
             d_cir_act(:, :, 1) = d_cir_act(:, :, 1) + weights(k) * (tdm_act(:, :, 1) + transpose(tdm_act(:, :, 1)))
             if (nz_ci >= 2 .or. nz >= 2) then
                d_cir_act(:, :, 2) = d_cir_act(:, :, 2) + weights(k) * (tdm_act(:, :, 2) - transpose(tdm_act(:, :, 2)))
             end if
             deallocate(sig_z, lambda_ij)
          end do

          do v = 1, n_act_sp
             s = molf_to_sp(v)
             do u = 1, n_act_sp
                r = molf_to_sp(u)
                krdm_rel_re(r, s, ir) = krdm_rel_re(r, s, ir) + d_cir_act(u, v, 1)
                if (nz_ci >= 2 .or. nz >= 2) then
                   krdm_rel_im(r, s, ir) = krdm_rel_im(r, s, ir) + d_cir_act(u, v, 2)
                end if
             end do
          end do
          krdm_rel_re(:, :, ir) = 0.5d0 * (krdm_rel_re(:, :, ir) + transpose(krdm_rel_re(:, :, ir)))
          krdm_rel_im(:, :, ir) = 0.5d0 * (krdm_rel_im(:, :, ir) - transpose(krdm_rel_im(:, :, ir)))
       end do

       dv(1:n2ashxq) = dv_sa_bak
       dvu(1:n2ashxq) = dvu_sa_bak
       deallocate(dv_sa_bak, dvu_sa_bak, pv_sa_bak, fc_sa_bak, fv_sa_bak, goee_sa_bak, goep_sa_bak)
       deallocate(g_states_all, z_mat, z_vec)
       if (.not. use_krylov) then
          deallocate(a_sa, a_eig, a_vecs, rhs_proj, work_lap)
       else
          deallocate(sig_z_krylov)
       end if
       deallocate(z_quat, z_sp_re, z_sp_im, d_orb_re, d_orb_im, d_cir_act, tdm_act)
       if (allocated(sig_ci_all)) deallocate(sig_ci_all)
    end if

    !==========================================================================
    ! 4. Compute Transition Spinor 1-RDMs <Psi_I | a_p^+ a_q | Psi_J> (<KTDM>)
    !==========================================================================
    n_ktdm = 0
    do ir = 1, n_roots_tot
       do k = ir + 1, n_roots_tot
          if (root_sec(ir) == root_sec(k)) n_ktdm = n_ktdm + 1
       end do
    end do
    ! Cap KTDM export on very large root ensembles to keep WFX compact (< 2 MB)
    if (n_sp_elec > 60 .and. n_ktdm > 6) n_ktdm = 6

    allocate(ktdm_pairs(2, max(1, n_ktdm)))
    allocate(ktdm_re(n_sp_elec, n_sp_elec, max(1, n_ktdm)))
    allocate(ktdm_im(n_sp_elec, n_sp_elec, max(1, n_ktdm)))
    allocate(tdm_act(2*nasht, 2*nasht, 2))
    ktdm_pairs = 0
    ktdm_re    = 0.0d0
    ktdm_im    = 0.0d0
    ipair      = 0
    outer_tdm: do ir = 1, n_roots_tot
       do k = ir + 1, n_roots_tot
          if (root_sec(ir) /= root_sec(k)) cycle
          ipair = ipair + 1
          if (ipair > n_ktdm) exit outer_tdm
          ktdm_pairs(1, ipair) = ir
          ktdm_pairs(2, ipair) = k
          isec = root_sec(ir)
          call sa_gascip_setup(opt_ucibos, sectors(isec))
          tdm_act = 0.0d0
          call sa_rmakdm(.true., .false., sectors(isec)%ndet, sectors(isec)%idet, &
               sectors(isec)%cvecs(:, root_loc(ir)), sectors(isec)%cvecs(:, root_loc(k)), &
               tdm_act, pvmolf_avg, 0)
          do v = 1, n_act_sp
             s = molf_to_sp(v)
             do u = 1, n_act_sp
                r = molf_to_sp(u)
                ktdm_re(r, s, ipair) = tdm_act(u, v, 1)
                if (nz_ci >= 2 .or. nz >= 2) ktdm_im(r, s, ipair) = tdm_act(u, v, 2)
             end do
          end do
       end do
    end do outer_tdm
    deallocate(tdm_act)

    !==========================================================================
    ! 5. Evaluate Relativistic T-Even & T-Odd State-Interaction Properties
    !    (DIPLEN unrelaxed & ZVEC_RELAXED, ANGMOM, SPIN_S, DIRAC_ALPHA)
    !==========================================================================
    call compute_nuclear_dipole_bohr(dip_nuc)
    allocate(dip_sp_re(n_sp_elec, n_sp_elec, 3), dip_sp_im(n_sp_elec, n_sp_elec, 3))
    allocate(ang_sp_re(n_sp_elec, n_sp_elec, 3), ang_sp_im(n_sp_elec, n_sp_elec, 3))
    allocate(spn_sp_re(n_sp_elec, n_sp_elec, 3), spn_sp_im(n_sp_elec, n_sp_elec, 3))
    allocate(alp_sp_re(n_sp_elec, n_sp_elec, 3), alp_sp_im(n_sp_elec, n_sp_elec, 3))

    ! Electric dipole mu = -r (PFAC = -1.0 on XDIPLEN/YDIPLEN/ZDIPLEN)
    call build_prp_spinor_mo('Dipole length: X', 1, -1.0d0, 'XDIPLEN ', cmo, ibeig, &
         iorb_to_kp, dip_sp_re(:,:,1), dip_sp_im(:,:,1), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Dipole length: Y', 1, -1.0d0, 'YDIPLEN ', cmo, ibeig, &
         iorb_to_kp, dip_sp_re(:,:,2), dip_sp_im(:,:,2), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Dipole length: Z', 1, -1.0d0, 'ZDIPLEN ', cmo, ibeig, &
         iorb_to_kp, dip_sp_re(:,:,3), dip_sp_im(:,:,3), ok_op, work, kfree, lfree)

    ! Orbital angular momentum L_x, L_y, L_z (XANGMOM/YANGMOM/ZANGMOM, T-odd). The ANGMOM integrals
    ! correspond to -iL and XSIGMA to +i Sigma (see DEF_ROTG in pamprp.F), and the T-odd branch of
    ! quat_norb_to_canon_spinor returns -i times the stored operator; so the operator with factor +1
    ! gives -L and is negated below (with it unnegated, L had the opposite sign of S, see
    ! build_zeeman_active_mo). The factor stays +1 in the XPRIND call: the operators pre-registered in
    ! krmcinp.F (picture-change transformed in X2C runs) have factor +1, and XPRIND matches factors.
    call build_prp_spinor_mo('Orbital angmom X', 1, 1.0d0, 'XANGMOM ', cmo, ibeig, &
         iorb_to_kp, ang_sp_re(:,:,1), ang_sp_im(:,:,1), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Orbital angmom Y', 1, 1.0d0, 'YANGMOM ', cmo, ibeig, &
         iorb_to_kp, ang_sp_re(:,:,2), ang_sp_im(:,:,2), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Orbital angmom Z', 1, 1.0d0, 'ZANGMOM ', cmo, ibeig, &
         iorb_to_kp, ang_sp_re(:,:,3), ang_sp_im(:,:,3), ok_op, work, kfree, lfree)
    ang_sp_re = -ang_sp_re
    ang_sp_im = -ang_sp_im

    ! Spin S = 1/2 Sigma (IPTYP = 10, 11, 12 on OVERLAP, T-odd)
    call build_prp_spinor_mo('Spin S_x        ', 10, 0.5d0, 'OVERLAP ', cmo, ibeig, &
         iorb_to_kp, spn_sp_re(:,:,1), spn_sp_im(:,:,1), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Spin S_y        ', 11, 0.5d0, 'OVERLAP ', cmo, ibeig, &
         iorb_to_kp, spn_sp_re(:,:,2), spn_sp_im(:,:,2), ok_op, work, kfree, lfree)
    call build_prp_spinor_mo('Spin S_z        ', 12, 0.5d0, 'OVERLAP ', cmo, ibeig, &
         iorb_to_kp, spn_sp_re(:,:,3), spn_sp_im(:,:,3), ok_op, work, kfree, lfree)

    ! Dirac alpha velocity operator c*alpha (IPTYP = 2, 3, 4 on OVERLAP, 4c only)
    alp_sp_re = 0.0d0
    alp_sp_im = 0.0d0
    if ((.not. twocomp) .and. (.not. x2c) .and. (.not. levyle)) then
       call build_prp_spinor_mo('Dirac c*alpha_x ', 2, cvel, 'OVERLAP ', cmo, ibeig, &
            iorb_to_kp, alp_sp_re(:,:,1), alp_sp_im(:,:,1), ok_op, work, kfree, lfree)
       call build_prp_spinor_mo('Dirac c*alpha_y ', 3, cvel, 'OVERLAP ', cmo, ibeig, &
            iorb_to_kp, alp_sp_re(:,:,2), alp_sp_im(:,:,2), ok_op, work, kfree, lfree)
       call build_prp_spinor_mo('Dirac c*alpha_z ', 4, cvel, 'OVERLAP ', cmo, ibeig, &
            iorb_to_kp, alp_sp_re(:,:,3), alp_sp_im(:,:,3), ok_op, work, kfree, lfree)
    end if

    max_si = 5 * n_roots_tot + 4 * max(1, n_ktdm)
    allocate(si_bra(max_si), si_ket(max_si), si_opid(max_si), si_vals(4, max_si))
    n_si = 0

    write(lupri, '(/A)') '  * State-Specific Electric Dipole Moments (a.u., Total = Elec + Nuc):'
    write(lupri, '(A)')  '    State         mu_z (CI_UNRELAXED)         mu_z (ZVEC_RELAXED)'
    do ir = 1, n_roots_tot
       ! 1: DIPLEN (ZVEC_RELAXED)
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = ir
       si_opid(n_si) = 1
       do ax = 1, 3
          si_vals(ax, n_si) = dip_nuc(ax) &
               + sum(krdm_rel_re(:,:,ir) * dip_sp_re(:,:,ax) - krdm_rel_im(:,:,ir) * dip_sp_im(:,:,ax))
       end do
       si_vals(4, n_si) = dsqrt(sum(si_vals(1:3, n_si)**2))

       ! 2: DIPLEN_UNRELAXED
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = ir
       si_opid(n_si) = 2
       do ax = 1, 3
          si_vals(ax, n_si) = dip_nuc(ax) &
               + sum(krdm_unrel_re(:,:,ir) * dip_sp_re(:,:,ax) - krdm_unrel_im(:,:,ir) * dip_sp_im(:,:,ax))
       end do
       si_vals(4, n_si) = dsqrt(sum(si_vals(1:3, n_si)**2))

       write(lupri, '(I7,4X,ES25.15,4X,ES25.15)') ir, si_vals(3, n_si), si_vals(3, n_si - 1)

       ! 3: ANGMOM
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = ir
       si_opid(n_si) = 3
       do ax = 1, 3
          si_vals(ax, n_si) = sum(krdm_rel_re(:,:,ir) * ang_sp_re(:,:,ax) &
                                - krdm_rel_im(:,:,ir) * ang_sp_im(:,:,ax))
       end do
       si_vals(4, n_si) = dsqrt(sum(si_vals(1:3, n_si)**2))

       ! 4: SPIN_S
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = ir
       si_opid(n_si) = 4
       do ax = 1, 3
          si_vals(ax, n_si) = sum(krdm_rel_re(:,:,ir) * spn_sp_re(:,:,ax) &
                                - krdm_rel_im(:,:,ir) * spn_sp_im(:,:,ax))
       end do
       si_vals(4, n_si) = dsqrt(sum(si_vals(1:3, n_si)**2))

       ! 5: DIRAC_ALPHA
       if ((.not. twocomp) .and. (.not. x2c) .and. (.not. levyle)) then
          n_si = n_si + 1
          si_bra(n_si)  = ir
          si_ket(n_si)  = ir
          si_opid(n_si) = 5
          do ax = 1, 3
             si_vals(ax, n_si) = sum(krdm_rel_re(:,:,ir) * alp_sp_re(:,:,ax) &
                                   - krdm_rel_im(:,:,ir) * alp_sp_im(:,:,ax))
          end do
          si_vals(4, n_si) = dsqrt(sum(si_vals(1:3, n_si)**2))
       end if
    end do

    ! Transition matrix elements <I | O | J> (store |<I|O_a|J>| with signed Re if pure real/imag)
    do ipair = 1, n_ktdm
       ir = ktdm_pairs(1, ipair)
       k  = ktdm_pairs(2, ipair)

       ! Transition DIPLEN
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = k
       si_opid(n_si) = 1
       fnrm = 0.0d0
       do ax = 1, 3
          val_re = sum(ktdm_re(:,:,ipair) * dip_sp_re(:,:,ax) - ktdm_im(:,:,ipair) * dip_sp_im(:,:,ax))
          val_im = sum(ktdm_re(:,:,ipair) * dip_sp_im(:,:,ax) + ktdm_im(:,:,ipair) * dip_sp_re(:,:,ax))
          fnrm   = fnrm + val_re**2 + val_im**2
          if (dabs(val_re) >= dabs(val_im)) then
             si_vals(ax, n_si) = dsign(dsqrt(val_re**2 + val_im**2), val_re)
          else
             si_vals(ax, n_si) = dsign(dsqrt(val_re**2 + val_im**2), val_im)
          end if
       end do
       si_vals(4, n_si) = dsqrt(fnrm)

       ! Transition ANGMOM
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = k
       si_opid(n_si) = 3
       fnrm = 0.0d0
       do ax = 1, 3
          val_re = sum(ktdm_re(:,:,ipair) * ang_sp_re(:,:,ax) - ktdm_im(:,:,ipair) * ang_sp_im(:,:,ax))
          val_im = sum(ktdm_re(:,:,ipair) * ang_sp_im(:,:,ax) + ktdm_im(:,:,ipair) * ang_sp_re(:,:,ax))
          fnrm   = fnrm + val_re**2 + val_im**2
          si_vals(ax, n_si) = dsqrt(val_re**2 + val_im**2)
       end do
       si_vals(4, n_si) = dsqrt(fnrm)

       ! Transition SPIN_S
       n_si = n_si + 1
       si_bra(n_si)  = ir
       si_ket(n_si)  = k
       si_opid(n_si) = 4
       fnrm = 0.0d0
       do ax = 1, 3
          val_re = sum(ktdm_re(:,:,ipair) * spn_sp_re(:,:,ax) - ktdm_im(:,:,ipair) * spn_sp_im(:,:,ax))
          val_im = sum(ktdm_re(:,:,ipair) * spn_sp_im(:,:,ax) + ktdm_im(:,:,ipair) * spn_sp_re(:,:,ax))
          fnrm   = fnrm + val_re**2 + val_im**2
          si_vals(ax, n_si) = dsqrt(val_re**2 + val_im**2)
       end do
       si_vals(4, n_si) = dsqrt(fnrm)

       if ((.not. twocomp) .and. (.not. x2c) .and. (.not. levyle)) then
          n_si = n_si + 1
          si_bra(n_si)  = ir
          si_ket(n_si)  = k
          si_opid(n_si) = 5
          fnrm = 0.0d0
          do ax = 1, 3
             val_re = sum(ktdm_re(:,:,ipair) * alp_sp_re(:,:,ax) - ktdm_im(:,:,ipair) * alp_sp_im(:,:,ax))
             val_im = sum(ktdm_re(:,:,ipair) * alp_sp_im(:,:,ax) + ktdm_im(:,:,ipair) * alp_sp_re(:,:,ax))
             fnrm   = fnrm + val_re**2 + val_im**2
             si_vals(ax, n_si) = dsqrt(val_re**2 + val_im**2)
          end do
          si_vals(4, n_si) = dsqrt(fnrm)
       end if
    end do

    !==========================================================================
    ! 6. Persist Lossless KR-SA-GASSCF Data onto CHECKPOINT.h5
    !    (/result/krmcscf_sagasscf/...) for pga_wfx_export.F90 & pam --wfx!
    !==========================================================================
    call checkpoint_write('/result/krmcscf_sagasscf/active',          idata=[1])
    call checkpoint_write('/result/krmcscf_sagasscf/ku_mode',         idata=[merge(0, 1, ksymm_mode)])
    call checkpoint_write('/result/krmcscf_sagasscf/n_gas',           idata=[ngas_dc])
    call checkpoint_write('/result/krmcscf_sagasscf/n_inactive_kp',   idata=[nisht])
    call checkpoint_write('/result/krmcscf_sagasscf/n_active_kp',     idata=[nasht])
    call checkpoint_write('/result/krmcscf_sagasscf/n_active_elec',   idata=[naelec])
    call checkpoint_write('/result/krmcscf_sagasscf/n_elec_kp',       idata=[nesht])
    call checkpoint_write('/result/krmcscf_sagasscf/n_spinors',       idata=[n_sp_elec])
    call checkpoint_write('/result/krmcscf_sagasscf/n_roots',         idata=[n_roots_tot])
    call checkpoint_write('/result/krmcscf_sagasscf/n_ktdm',          idata=[n_ktdm])
    call checkpoint_write('/result/krmcscf_sagasscf/n_si',            idata=[n_si])
    call checkpoint_write('/result/krmcscf_sagasscf/has_zvec',        idata=[merge(1, 0, lkrmc_dozvec)])
    call checkpoint_write('/result/krmcscf_sagasscf/sa_energy',       rdata=[e_sa_ci])
    call checkpoint_write('/result/krmcscf_sagasscf/gnorm',           rdata=[gnorm_tot])
    call checkpoint_write('/result/krmcscf_sagasscf/converged',       idata=[merge(1, 0, conv_status == 0)])
    call checkpoint_write('/result/krmcscf_sagasscf/convergence_status', idata=[conv_status])
    call checkpoint_write('/result/krmcscf_sagasscf/convergence',     sdata=conv_text)
    call checkpoint_write('/result/krmcscf_sagasscf/n_macro',         idata=[n_macro_done])
    call checkpoint_write('/result/krmcscf_sagasscf/gnorm_threshold', rdata=[opt_thrgrd])
    call checkpoint_write('/result/krmcscf_sagasscf/e_ci_minus_e_dm', rdata=[e_ci_dm])
    call checkpoint_write('/result/krmcscf_sagasscf/bfield',          rdata=bfield_ext)
    call checkpoint_write('/result/krmcscf_sagasscf/kp_to_iorb',      idata=kp_to_iorb)
    call checkpoint_write('/result/krmcscf_sagasscf/kp_igas',         idata=kp_igas)

    allocate(h5_gas_table(4 * ngas_dc))
    do k = 1, ngas_dc
       h5_gas_table(4*k - 3) = k
       h5_gas_table(4*k - 2) = sum(ngsh(1:nfsym, k))
       h5_gas_table(4*k - 1) = ngassp(1, k)
       h5_gas_table(4*k)     = ngassp(2, k)
    end do
    call checkpoint_write('/result/krmcscf_sagasscf/gas_table',       idata=h5_gas_table)
    call checkpoint_write('/result/krmcscf_sagasscf/root_irrep',      idata=root_irrep)
    call checkpoint_write('/result/krmcscf_sagasscf/weights',         rdata=weights)
    call checkpoint_write('/result/krmcscf_sagasscf/energies',        rdata=e_states)

    ! Flatten (n_sp_elec, n_sp_elec, n_roots_tot) in row-major per-state blocks
    allocate(h5_rdm_buf(n_sp_elec * n_sp_elec * n_roots_tot))
    call pack_spinor_blocks_rowmajor(n_sp_elec, n_roots_tot, krdm_unrel_re, h5_rdm_buf)
    call checkpoint_write('/result/krmcscf_sagasscf/krdm_unrel_re',   rdata=h5_rdm_buf)
    call pack_spinor_blocks_rowmajor(n_sp_elec, n_roots_tot, krdm_unrel_im, h5_rdm_buf)
    call checkpoint_write('/result/krmcscf_sagasscf/krdm_unrel_im',   rdata=h5_rdm_buf)
    call pack_spinor_blocks_rowmajor(n_sp_elec, n_roots_tot, krdm_rel_re, h5_rdm_buf)
    call checkpoint_write('/result/krmcscf_sagasscf/krdm_rel_re',     rdata=h5_rdm_buf)
    call pack_spinor_blocks_rowmajor(n_sp_elec, n_roots_tot, krdm_rel_im, h5_rdm_buf)
    call checkpoint_write('/result/krmcscf_sagasscf/krdm_rel_im',     rdata=h5_rdm_buf)
    deallocate(h5_rdm_buf)

    if (n_ktdm > 0) then
       call checkpoint_write('/result/krmcscf_sagasscf/ktdm_pairs',   idata=reshape(ktdm_pairs(:, 1:n_ktdm), [2*n_ktdm]))
       allocate(h5_rdm_buf(n_sp_elec * n_sp_elec * n_ktdm))
       call pack_spinor_blocks_rowmajor(n_sp_elec, n_ktdm, ktdm_re(:,:,1:n_ktdm), h5_rdm_buf)
       call checkpoint_write('/result/krmcscf_sagasscf/ktdm_re',      rdata=h5_rdm_buf)
       call pack_spinor_blocks_rowmajor(n_sp_elec, n_ktdm, ktdm_im(:,:,1:n_ktdm), h5_rdm_buf)
       call checkpoint_write('/result/krmcscf_sagasscf/ktdm_im',      rdata=h5_rdm_buf)
       deallocate(h5_rdm_buf)
    end if

    if (n_si > 0) then
       allocate(h5_st_meta_i(3 * n_si), h5_st_meta_r(4 * n_si))
       do k = 1, n_si
          h5_st_meta_i(3*k - 2) = si_bra(k)
          h5_st_meta_i(3*k - 1) = si_ket(k)
          h5_st_meta_i(3*k)     = si_opid(k)
          h5_st_meta_r(4*k - 3 : 4*k) = si_vals(1:4, k)
       end do
       call checkpoint_write('/result/krmcscf_sagasscf/si_idx',       idata=h5_st_meta_i)
       call checkpoint_write('/result/krmcscf_sagasscf/si_vals',      rdata=h5_st_meta_r)
       deallocate(h5_st_meta_i, h5_st_meta_r)
    end if

    call checkpoint_write('/result/krmcscf_sagasscf/has_kdm2', idata=[merge(1, 0, pga_export_2rdm)])
    if (pga_export_2rdm) then
       ! Row-major flatten of Gamma(p,q,r,s) (p slowest, s fastest) per root, ACTIVE Molfdir index order;
       ! kdm2_act_map = canonical spinor index of each active index.
       n_act4 = n_act_sp**4
       allocate(h5_p2_re(n_act4 * n_roots_tot), h5_p2_im(n_act4 * n_roots_tot))
       h5_p2_re = 0.0d0
       h5_p2_im = 0.0d0
       do ir = 1, n_roots_tot
          do i4_s = 1, n_act_sp
             do i4_r = 1, n_act_sp
                do i4_q = 1, n_act_sp
                   do i4_p = 1, n_act_sp
                      idx4 = ((i4_p - 1) * n_act_sp + (i4_q - 1)) * n_act_sp + (i4_r - 1)
                      off4 = (ir - 1) * n_act4 + idx4 * n_act_sp + i4_s
                      ! DIRAC stores only ONE triangle of the pair index (pq) <-> (rs); the full symmetric
                      ! Gamma_{pqrs} = <a+_p a+_r a_s a_q> (sum_{pr} Gamma_{pprr} = N(N-1)) is the stored value plus its
                      ! pair-swap (no complex conjugation: Gamma_{rspq} = Gamma_{pqrs}); diagonal pairs are not doubled.
                      if (i4_p == i4_r .and. i4_q == i4_s) then
                         h5_p2_re(off4) = pvmolf_states(i4_p, i4_q, i4_r, i4_s, 1, ir)
                      else
                         h5_p2_re(off4) = pvmolf_states(i4_p, i4_q, i4_r, i4_s, 1, ir) &
                                        + pvmolf_states(i4_r, i4_s, i4_p, i4_q, 1, ir)
                      end if
                      if (nz_ci >= 2 .or. nz >= 2) then
                         if (i4_p == i4_r .and. i4_q == i4_s) then
                            h5_p2_im(off4) = pvmolf_states(i4_p, i4_q, i4_r, i4_s, 2, ir)
                         else
                            h5_p2_im(off4) = pvmolf_states(i4_p, i4_q, i4_r, i4_s, 2, ir) &
                                           + pvmolf_states(i4_r, i4_s, i4_p, i4_q, 2, ir)
                         end if
                      end if
                   end do
                end do
             end do
          end do
       end do
       call checkpoint_write('/result/krmcscf_sagasscf/kdm2_n_act',   idata=[n_act_sp])
       call checkpoint_write('/result/krmcscf_sagasscf/kdm2_act_map', idata=molf_to_sp(1:n_act_sp))
       call checkpoint_write('/result/krmcscf_sagasscf/kdm2_act_re',  rdata=h5_p2_re)
       call checkpoint_write('/result/krmcscf_sagasscf/kdm2_act_im',  rdata=h5_p2_im)
       deallocate(h5_p2_re, h5_p2_im)
    end if

    deallocate(h5_gas_table, root_sec, root_loc, root_irrep, weights, e_states)
    deallocate(dvmolf_states, dvmolf_avg, pvmolf_avg, pvmolf_states, fpv_scr, g_sa, g_state, kappa_step, kappa_rot, &
               cmo_trial, ukappa)
    deallocate(kp_to_iorb, iorb_to_kp, kp_ifsym, kp_class, kp_igas, molf_to_sp, dvu)
    deallocate(zeeman_sp_re, zeeman_sp_im, zeeman_act_re, zeeman_act_im, g_zee, gz_re, gz_im)
    call zee_release()
    deallocate(krdm_unrel_re, krdm_unrel_im, krdm_rel_re, krdm_rel_im, dbar_sp_re, dbar_sp_im)
    deallocate(ktdm_pairs, ktdm_re, ktdm_im)
    deallocate(dip_sp_re, dip_sp_im, ang_sp_re, ang_sp_im, spn_sp_re, spn_sp_im, alp_sp_re, alp_sp_im)
    deallocate(si_bra, si_ket, si_opid, si_vals)
    do isec = 1, n_sectors
       deallocate(sectors(isec)%idet, sectors(isec)%cvecs, sectors(isec)%evals)
       if (allocated(sectors(isec)%full_evals)) deallocate(sectors(isec)%full_evals, sectors(isec)%full_evecs)
    end do
    deallocate(sectors)
  end subroutine krmc_sagasscf_run_impl

  subroutine pack_spinor_blocks_rowmajor(n, nblk, mat3, flat_out)
    integer, intent(in)  :: n, nblk
    real(8), intent(in)  :: mat3(n, n, nblk)
    real(8), intent(out) :: flat_out(n * n * nblk)
    integer :: ib, r, s, idx
    idx = 0
    do ib = 1, nblk
       do r = 1, n
          do s = 1, n
             idx = idx + 1
             flat_out(idx) = mat3(r, s, ib)
          end do
       end do
    end do
  end subroutine pack_spinor_blocks_rowmajor

  subroutine build_zeeman_active_mo(bfield, cmo, ibeig, iorb_to_kp, molf_to_sp, &
       z_sp_re, z_sp_im, z_act_re, z_act_im, work, kfree, lfree)
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
    real(8), intent(in) :: bfield(3), cmo(*)
    integer, intent(in) :: ibeig(*), iorb_to_kp(norbt), molf_to_sp(2*nasht)
    real(8), intent(out) :: z_sp_re(2*nesht, 2*nesht), z_sp_im(2*nesht, 2*nesht)
    real(8), intent(out) :: z_act_re(2*nasht, 2*nasht), z_act_im(2*nasht, 2*nasht)
    real(8), intent(inout) :: work(*)
    integer, intent(inout) :: kfree, lfree

    real(8), allocatable :: l_re(:,:), l_im(:,:), s_re(:,:), s_im(:,:)
    character(len=8), parameter :: ang_labs(3) = ['XANGMOM ', 'YANGMOM ', 'ZANGMOM ']
    integer, parameter :: spn_typs(3) = [10, 11, 12]
    integer :: ax, u, v, r, s
    logical :: ok1, ok2

    z_sp_re  = 0.0d0
    z_sp_im  = 0.0d0
    z_act_re = 0.0d0
    z_act_im = 0.0d0
    allocate(l_re(2*nesht, 2*nesht), l_im(2*nesht, 2*nesht))
    allocate(s_re(2*nesht, 2*nesht), s_im(2*nesht, 2*nesht))

    do ax = 1, 3
       if (dabs(bfield(ax)) <= 1.0d-15) cycle
       ! ANGMOM integrals correspond to -iL, XSIGMA to +i Sigma (DEF_ROTG in pamprp.F uses the
       ! factors -1 and +1/2 to get iL and iS), so the operator with factor +1 (the one pre-registered
       ! in krmcinp.F and picture-change transformed in X2C runs) gives -L here and is negated.
       ! Without the negation (before 2026-11-29) the operator was 1/2 B (-L + 2S): for OH the g
       ! factors of 2Pi_3/2 and 2Pi_1/2 were swapped, and <L_z> + <S_z> of the states was not a
       ! half-integer (-0.50011, -1.49989; it is +-1/2, +-3/2 to 1D-8 with the sign fixed).
       call build_prp_spinor_mo('Zeeman L        ', 1, 1.0d0, ang_labs(ax), cmo, ibeig, &
            iorb_to_kp, l_re, l_im, ok1, work, kfree, lfree)
       l_re = -l_re
       l_im = -l_im
       call build_prp_spinor_mo('Zeeman S        ', spn_typs(ax), 0.5d0, 'OVERLAP ', cmo, ibeig, &
            iorb_to_kp, s_re, s_im, ok2, work, kfree, lfree)
       if (.not. (ok1 .and. ok2)) call quit('KR-SA-GASSCF: the Zeeman operator could not be built (XPRIND)')
       ! H_Zeeman = +1/2 B . (L + 2 S)  (in atomic units, mu_B = 1/2)
       z_sp_re = z_sp_re + 0.5d0 * bfield(ax) * (l_re + 2.0d0 * s_re)
       z_sp_im = z_sp_im + 0.5d0 * bfield(ax) * (l_im + 2.0d0 * s_im)
    end do

    do v = 1, 2 * nasht
       s = molf_to_sp(v)
       do u = 1, 2 * nasht
          r = molf_to_sp(u)
          z_act_re(u, v) = z_sp_re(r, s)
          z_act_im(u, v) = z_sp_im(r, s)
       end do
    end do
    deallocate(l_re, l_im, s_re, s_im)
  end subroutine build_zeeman_active_mo

  subroutine compute_nuclear_dipole_bohr(dip_nuc)
#include "mxcent.h"
#include "maxorb.h"
#include "maxaqn.h"
#include "nuclei.h"
#include "symmet.h"
    real(8), intent(out) :: dip_nuc(3)
    integer :: icent, isymop, mulcnt
    real(8) :: rx, ry, rz

    dip_nuc = 0.0d0
    do icent = 1, nucind
       mulcnt = istbnu(icent)
       do isymop = 0, maxopr
          if (iand(isymop, mulcnt) == 0) then
             rx = pt(iand(isymax(1,1), isymop)) * cord(1, icent)
             ry = pt(iand(isymax(2,1), isymop)) * cord(2, icent)
             rz = pt(iand(isymax(3,1), isymop)) * cord(3, icent)
             dip_nuc(1) = dip_nuc(1) + charge(icent) * rx
             dip_nuc(2) = dip_nuc(2) + charge(icent) * ry
             dip_nuc(3) = dip_nuc(3) + charge(icent) * rz
          end if
       end do
    end do
  end subroutine compute_nuclear_dipole_bohr

  !----------------------------------------------------------------------------
  ! Write the final KR-SA-GASSCF orbitals to /result/krmcscf_sagasscf/mobasis (and to
  ! /result/krmcscf_sagasscf/x2c_mobasis/mobasis when the SCF has an x2c_mobasis group), with the
  ! fields of a DIRAC mobasis group. /result/wavefunctions/scf keeps the SCF orbitals, energy,
  ! eigenvalues and occupations: readers of the SCF wave function (the DHF property pass via
  ! REACMO, h5towfx.x, the TREXIO converter) see one consistent SCF wave function.
  !   eigenvalues : diagonal of the state-averaged Fock matrix FC + FV (not orbital energies)
  !   occupations : 1/2 (Dbar_aa + Dbar_bb) per Kramers pair of the state-averaged 1-RDM
  !                 (0..1, diagonal only: the KR-SA-GASSCF spinors are not natural spinors)
  !   shell_id    : -1 inactive, 1 active (GAS), 0 secondary; positronic orbitals as in the SCF group
  !----------------------------------------------------------------------------
  subroutine write_sagas_mobasis(cmo, fc, fv, dbar_re, kp_to_iorb, kp_class, n_sp, conv_text)
    use checkpoint, only: checkpoint_query, checkpoint_read, checkpoint_write
#include "priunit.h"
#include "maxash.h"
#include "maxorb.h"
#include "dcborb.h"
#include "dgroup.h"
#include "dcbgen.h"
#include "dcbham.h"
    real(8), intent(in) :: cmo(*), fc(norbt, norbt, nz), fv(norbt, norbt, nz)
    integer, intent(in) :: n_sp, kp_to_iorb(nesht), kp_class(nesht)
    real(8), intent(in) :: dbar_re(n_sp, n_sp)
    character(len=*), intent(in) :: conv_text
    character(len=256) :: src_txt, scf_txt
    character(len=:), allocatable :: grp_in, grp_out
    logical :: ex
    integer :: ig, kp, g_idx, n_orb_dat, n_fsym_dat(1), nz_dat(1)
    integer, allocatable :: ivec(:), shid(:)
    real(8), allocatable :: eig(:), occ(:), rvec(:)

    allocate(eig(norbt), occ(norbt), shid(norbt))
    do g_idx = 1, norbt
       eig(g_idx) = fc(g_idx, g_idx, 1)
       if (nasht > 0) eig(g_idx) = eig(g_idx) + fv(g_idx, g_idx, 1)
    end do
    occ  = 0.0d0
    shid = 0
    do kp = 1, nesht
       g_idx = kp_to_iorb(kp)
       occ(g_idx) = 0.5d0 * (dbar_re(2*kp-1, 2*kp-1) + dbar_re(2*kp, 2*kp))
       if (kp_class(kp) == -1) then
          shid(g_idx) = -1
       else if (kp_class(kp) > 0) then
          shid(g_idx) = 1
       else
          shid(g_idx) = 0
       end if
    end do
    src_txt = 'KR-SA-GASSCF final orbitals (canonical KR-SA-GASSCF spinors, not natural spinors); ' // &
         'eigenvalues: diagonal of FC+FV; occupations: diagonal of the state-averaged 1-RDM per Kramers ' // &
         'pair; '//trim(conv_text)

    do ig = 1, 2
       if (ig == 1) then
          grp_in  = '/result/wavefunctions/scf/mobasis'
          grp_out = '/result/krmcscf_sagasscf/mobasis'
       else
          if (.not. twocomp) exit
          grp_in  = '/result/wavefunctions/scf/x2c_mobasis/mobasis'
          grp_out = '/result/krmcscf_sagasscf/x2c_mobasis/mobasis'
       end if
       call checkpoint_query(grp_in//'/orbitals', exist=ex)
       if (.not. ex) cycle
       call checkpoint_query(grp_in//'/nz', exist=ex)
       if (.not. ex) cycle
       ! same orbital space as the SCF group: copy its dimensions and symmetry data
       call checkpoint_read(grp_in//'/nz', idata=nz_dat)
       call checkpoint_read(grp_in//'/n_fsym', idata=n_fsym_dat)
       allocate(ivec(max(2, n_fsym_dat(1))))
       ivec = 0
       call checkpoint_read(grp_in//'/n_basis', idata=ivec)
       call checkpoint_write(grp_out//'/n_basis', idata=ivec)
       ivec = 0
       call checkpoint_read(grp_in//'/n_mo', idata=ivec)
       n_orb_dat = sum(ivec(1:n_fsym_dat(1)))
       call checkpoint_write(grp_out//'/n_mo', idata=ivec)
       call checkpoint_query(grp_in//'/n_po', exist=ex)
       if (ex) then
          ivec = 0
          call checkpoint_read(grp_in//'/n_po', idata=ivec)
          call checkpoint_write(grp_out//'/n_po', idata=ivec)
       end if
       deallocate(ivec)
       call checkpoint_write(grp_out//'/nz', idata=nz_dat)
       call checkpoint_write(grp_out//'/n_fsym', idata=n_fsym_dat)
       if (n_orb_dat /= norbt) then
          write(lupri, '(A,A,A,I0,A,I0)') ' * KR-SA-GASSCF: ', grp_in, ' has ', n_orb_dat, &
               ' orbitals, the KR-SA-GASSCF orbital space ', norbt
       end if
       call checkpoint_query(grp_in//'/symmetry', exist=ex)
       if (ex) then
          allocate(ivec(norbt))
          call checkpoint_read(grp_in//'/symmetry', idata=ivec)
          call checkpoint_write(grp_out//'/symmetry', idata=ivec)
          deallocate(ivec)
       end if
       ! positronic orbitals keep their SCF shell_id
       call checkpoint_query(grp_in//'/shell_id', exist=ex)
       if (ex) then
          allocate(ivec(norbt))
          call checkpoint_read(grp_in//'/shell_id', idata=ivec)
          do kp = 1, nfsym
             shid(iorb(kp) + 1 : iorb(kp) + npsh(kp)) = ivec(iorb(kp) + 1 : iorb(kp) + npsh(kp))
          end do
          deallocate(ivec)
       end if
       call checkpoint_write(grp_out//'/orbitals',    rdata=cmo(1:ncmotq))
       call checkpoint_write(grp_out//'/eigenvalues', rdata=eig)
       call checkpoint_write(grp_out//'/occupations', rdata=occ)
       call checkpoint_write(grp_out//'/shell_id',    idata=shid)
       call checkpoint_write(grp_out//'/orbitals_source', sdata=src_txt)
       ! A checkpoint reused from an earlier version of this driver can carry its label claiming
       ! that the SCF orbitals were replaced; correct it (the SCF data are not touched).
       call checkpoint_query(grp_in//'/orbitals_source', exist=ex)
       if (ex) then
          scf_txt = 'SCF orbitals (KR-SA-GASSCF orbitals: '//grp_out//')'
          call checkpoint_write(grp_in//'/orbitals_source', sdata=scf_txt)
       end if
    end do
    deallocate(eig, occ, shid)
  end subroutine write_sagas_mobasis

end module krmc_sagasscf_mod

subroutine krmc_sagasscf_run(cmo, dv, pv, fc, fv, fq, fcac, cref, h2ac, &
     gci, goee, goep, ibeig, wfconv, work, kfree, lfree)
  use krmc_sagasscf_mod, only: krmc_sagasscf_run_impl
  implicit none
  real(8), intent(inout) :: cmo(*), dv(*), pv(*), fc(*), fv(*), fq(*)
  real(8), intent(inout) :: fcac(*), cref(*), h2ac(*), gci(*), goee(*), goep(*)
  integer, intent(inout) :: ibeig(*)
  logical, intent(out)   :: wfconv
  real(8), intent(inout) :: work(*)
  integer, intent(inout) :: kfree, lfree

  call krmc_sagasscf_run_impl(cmo, dv, pv, fc, fv, fq, fcac, cref, h2ac, &
       gci, goee, goep, ibeig, wfconv, work, kfree, lfree)
end subroutine krmc_sagasscf_run
