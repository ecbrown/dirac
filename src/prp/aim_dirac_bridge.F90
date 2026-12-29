!dirac_copyright_start
!      Copyright (c) by the authors of DIRAC.
!
!      This program is free software; you can redistribute it and/or
!      modify it under the terms of the GNU Lesser General Public
!      License version 2.1 as published by the Free Software Foundation.
!dirac_copyright_end

!==============================================================================
! ISO_C_BINDING Bridge to the Amalgamated ISO C17 AIM Library (src/aim/aim.h)
!
! Binds reentrant AIM context management, direct in-memory raw-primitive
! wavefunction construction (eliminating mandatory .wfx disk I/O while
! maintaining exact bit-parity with AIM-WFX-3.0), correlated active-space
! 2-RDM cumulant attachment, <EDF> core primitives, Krawczyk-certified
! critical-point topology, and 3D punctured-Maxwell IQA basin integration.
!==============================================================================

module aim_dirac_bridge

  use, intrinsic :: iso_c_binding, only: &
       c_ptr, c_null_ptr, c_loc, c_associated, c_int32_t, c_double, c_char, c_null_char

  implicit none
  private

  public :: c_ptr, c_null_ptr, c_loc, c_associated, c_int32_t, c_double, c_char, c_null_char

  integer(c_int32_t), parameter, public :: AIM_EXEC_SERIAL   = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_OPENMP   = 1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_OSTHREAD = 2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_EXEC_CUSTOM   = 3_c_int32_t

  integer(c_int32_t), parameter, public :: AIM_SYM_C1        = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_SYM_MAXIMAL   = 1_c_int32_t

  integer(c_int32_t), parameter, public :: AIM_OK            = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_ERR_UNSUPPORTED = -8_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_HOST_REFUSED    = -101_c_int32_t ! aim_host_basins.c
  integer(c_int32_t), parameter, public :: AIM_HOST_NO_SHELL   = -102_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_HOST_NOT_ZERO_FLUX = -103_c_int32_t

  integer(c_int32_t), parameter, public :: AIM_CP_DEGENERATE = 0_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_ATTRACTOR  = 1_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_BOND       = 2_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_RING       = 3_c_int32_t
  integer(c_int32_t), parameter, public :: AIM_CP_CAGE       = 4_c_int32_t

  type, bind(C), public :: aim_cp_c
     real(c_double)     :: xyz(3)
     real(c_double)     :: rho
     real(c_double)     :: grad_norm
     real(c_double)     :: hess_eig(3)
     real(c_double)     :: laplacian
     real(c_double)     :: krawczyk_radius
     integer(c_int32_t) :: rank
     integer(c_int32_t) :: signature
     integer(c_int32_t) :: cp_type
     integer(c_int32_t) :: local_test_passed
  end type aim_cp_c

  type, bind(C), public :: aim_atom_result_c
     integer(c_int32_t) :: atom_index
     real(c_double)     :: nuclear_charge
     real(c_double)     :: center(3)
     real(c_double)     :: pop_n
     real(c_double)     :: charge_q
     real(c_double)     :: dipole(3)
     real(c_double)     :: volume
     real(c_double)     :: kin_g
     real(c_double)     :: kin_k
     real(c_double)     :: lag_l
     real(c_double)     :: reserved_energy
     real(c_double)     :: v_iqa
     real(c_double)     :: e_iqa
     real(c_double)     :: dv_surf
     real(c_double)     :: lambda_loc
     integer(c_int32_t) :: host_basin
  end type aim_atom_result_c

  public :: aim_has_openmp
  public :: aim_linalg_tier
  public :: aim_ctx_create
  public :: aim_ctx_num_threads
  public :: aim_ctx_destroy
  public :: aim_wfn_create_raw_prims
  public :: aim_wfn_set_active_2rdm
  public :: aim_wfn_set_edf_primitives
  public :: aim_wfn_load_file
  public :: aim_h5_run_project
  public :: aim_wfn_destroy
  public :: aim_host_integrate_basins, aim_integrate_basins
  public :: aim_find_critical_points
  public :: aim_certify_cp_flat

  interface

     function aim_has_openmp() result(flag) bind(C, name='aim_has_openmp')
       import :: c_int32_t
       integer(c_int32_t) :: flag
     end function aim_has_openmp

     function aim_linalg_tier() result(tier) bind(C, name='aim_linalg_tier')
       import :: c_int32_t
       integer(c_int32_t) :: tier
     end function aim_linalg_tier

     function aim_ctx_create(backend, n_threads) result(ctx) bind(C, name='aim_ctx_create')
       import :: c_ptr, c_int32_t
       integer(c_int32_t), value :: backend
       integer(c_int32_t), value :: n_threads
       type(c_ptr) :: ctx
     end function aim_ctx_create

     function aim_ctx_num_threads(ctx) result(nt) bind(C, name='aim_ctx_num_threads')
       import :: c_ptr, c_int32_t
       type(c_ptr), value :: ctx
       integer(c_int32_t) :: nt
     end function aim_ctx_num_threads

     subroutine aim_ctx_destroy(ctx) bind(C, name='aim_ctx_destroy')
       import :: c_ptr
       type(c_ptr), value :: ctx
     end subroutine aim_ctx_destroy

     function aim_wfn_create_raw_prims( &
          n_atoms, atomic_z, atom_xyz, &
          n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit, prim_exponents, &
          n_mo, mo_occ, mo_prim_coeffs, rdm1_mo_optional, check_unit_mos, &
          ortho_err_out, perm_repaired_out, status_out) &
          result(wfn) bind(C, name='aim_wfn_create_raw_prims')
       import :: c_ptr, c_int32_t, c_double
       integer(c_int32_t), value :: n_atoms
       real(c_double), intent(in) :: atomic_z(*)
       real(c_double), intent(in) :: atom_xyz(*)
       integer(c_int32_t), value :: n_prims
       integer(c_int32_t), intent(in) :: prim_center_0based(*)
       integer(c_int32_t), intent(in) :: prim_keith_type(*)
       type(c_ptr), value :: prim_lxyz_explicit
       real(c_double), intent(in) :: prim_exponents(*)
       integer(c_int32_t), value :: n_mo
       real(c_double), intent(in) :: mo_occ(*)
       real(c_double), intent(in) :: mo_prim_coeffs(*)
       type(c_ptr), value :: rdm1_mo_optional
       integer(c_int32_t), value :: check_unit_mos
       real(c_double), intent(out) :: ortho_err_out
       integer(c_int32_t), intent(out) :: perm_repaired_out
       integer(c_int32_t), intent(out) :: status_out
       type(c_ptr) :: wfn
     end function aim_wfn_create_raw_prims

     function aim_wfn_set_active_2rdm( &
          wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_c, rdm1_act, rdm2_act_chem) &
          result(rc) bind(C, name='aim_wfn_set_active_2rdm')
       import :: c_ptr, c_int32_t, c_double
       type(c_ptr), value :: wfn
       integer(c_int32_t), value :: n_inact
       type(c_ptr), value :: inact_mo_idx
       integer(c_int32_t), value :: n_act
       type(c_ptr), value :: act_mo_idx
       type(c_ptr), value :: ref_mo_c
       real(c_double), intent(in) :: rdm1_act(*)
       real(c_double), intent(in) :: rdm2_act_chem(*)
       integer(c_int32_t) :: rc
     end function aim_wfn_set_active_2rdm

     function aim_wfn_set_edf_primitives( &
          wfn, n_edf, edf_atom, edf_type, edf_exp, edf_coeff) &
          result(rc) bind(C, name='aim_wfn_set_edf_primitives')
       import :: c_ptr, c_int32_t, c_double
       type(c_ptr), value :: wfn
       integer(c_int32_t), value :: n_edf
       integer(c_int32_t), intent(in) :: edf_atom(*)
       integer(c_int32_t), intent(in) :: edf_type(*)
       real(c_double), intent(in) :: edf_exp(*)
       real(c_double), intent(in) :: edf_coeff(*)
       integer(c_int32_t) :: rc
     end function aim_wfn_set_edf_primitives

     function aim_wfn_load_file( &
          path, format_out, ortho_err_out, perm_repaired_out, status_out) &
          result(wfn) bind(C, name='aim_wfn_load_file')
       import :: c_ptr, c_char, c_int32_t, c_double
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int32_t), intent(out) :: format_out
       real(c_double), intent(out) :: ortho_err_out
       integer(c_int32_t), intent(out) :: perm_repaired_out
       integer(c_int32_t), intent(out) :: status_out
       type(c_ptr) :: wfn
     end function aim_wfn_load_file

     function aim_h5_run_project( &
          ctx, h5_path, compute_iqa, populate_integrals, n_cps_out, n_atoms_out) &
          result(rc) bind(C, name='aim_h5_run_project')
       import :: c_ptr, c_char, c_int32_t
       type(c_ptr), value :: ctx
       character(kind=c_char), intent(in) :: h5_path(*)
       integer(c_int32_t), value :: compute_iqa, populate_integrals
       integer(c_int32_t), intent(out) :: n_cps_out, n_atoms_out
       integer(c_int32_t) :: rc
     end function aim_h5_run_project

     subroutine aim_wfn_destroy(wfn) bind(C, name='aim_wfn_destroy')
       import :: c_ptr
       type(c_ptr), value :: wfn
     end subroutine aim_wfn_destroy

     function aim_integrate_basins( &
          ctx, wfn, compute_iqa, atoms_out, delta_pair_out, summary_out) &
          result(rc) bind(C, name='aim_integrate_basins')
       import :: c_ptr, c_int32_t, c_double, aim_atom_result_c
       type(c_ptr), value :: ctx
       type(c_ptr), value :: wfn
       integer(c_int32_t), value :: compute_iqa
       type(aim_atom_result_c), intent(out) :: atoms_out(*)
       type(c_ptr), value :: delta_pair_out
       real(c_double), intent(out) :: summary_out(*)
       integer(c_int32_t) :: rc
     end function aim_integrate_basins

     function aim_find_critical_points( &
          ctx, wfn, max_cps, cps_out, counts_nbrc_out, euler_out) &
          result(n_found) bind(C, name='aim_find_critical_points')
       import :: c_ptr, c_int32_t, aim_cp_c
       type(c_ptr), value :: ctx
       type(c_ptr), value :: wfn
       integer(c_int32_t), value :: max_cps
       type(aim_cp_c), intent(out) :: cps_out(*)
       integer(c_int32_t), intent(out) :: counts_nbrc_out(*)
       integer(c_int32_t), intent(out) :: euler_out
       integer(c_int32_t) :: n_found
     end function aim_find_critical_points

     function aim_certify_cp_flat( &
          wfn, seed_xyz, krawczyk_box_halfwidth, out_buf14) &
          result(rc) bind(C, name='aim_certify_cp_flat')
       import :: c_ptr, c_int32_t, c_double
       type(c_ptr), value :: wfn
       real(c_double), intent(in) :: seed_xyz(*)
       real(c_double), value :: krawczyk_box_halfwidth
       real(c_double), intent(out) :: out_buf14(*)
       integer(c_int32_t) :: rc
     end function aim_certify_cp_flat

     function aim_host_integrate_basins( &
          ctx, wfn, atomic_Z, atom_xyz, compute_iqa, sym_mode, unfold_full_orbit, &
          atoms_out, n_unique_computed_out, delta_pair_out, summary_out, report_out9, n_unconverged_atoms_out, &
          atomic_number, core_replaced, n_cps, cps, nucleus_gap, shell, max_extra, extra, n_extra) &
          bind(C, name='aim_host_integrate_basins') result(rc)
       import :: c_ptr, c_int32_t, c_double, aim_atom_result_c, aim_cp_c
       type(c_ptr), value :: ctx, wfn
       real(c_double), intent(in) :: atomic_Z(*), atom_xyz(*)
       integer(c_int32_t), value :: compute_iqa, sym_mode, unfold_full_orbit
       type(aim_atom_result_c), intent(out) :: atoms_out(*)
       integer(c_int32_t), intent(out) :: n_unique_computed_out
       type(c_ptr), value :: delta_pair_out
       real(c_double), intent(out) :: summary_out(4), report_out9(9, *)
       integer(c_int32_t), intent(out) :: n_unconverged_atoms_out
       integer(c_int32_t), intent(in) :: atomic_number(*), core_replaced(*)
       integer(c_int32_t), value :: n_cps
       type(aim_cp_c), intent(in) :: cps(*)
       real(c_double), intent(out) :: nucleus_gap(4, *), shell(4, *)
       integer(c_int32_t), value :: max_extra
       real(c_double), intent(out) :: extra(4, *)
       integer(c_int32_t), intent(out) :: n_extra
       integer(c_int32_t) :: rc
     end function aim_host_integrate_basins

  end interface

end module aim_dirac_bridge
