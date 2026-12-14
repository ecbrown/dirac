! State-specific GASCIP 1-RDM checkpoint handoff for standalone KR-CI.
!
! This producer is intentionally opt-in: it runs only for a requested WFX or
! AIM density, or when DIRAC_PGA_EXPORT_KRCI_1RDM=1 is set. It is not used by
! KR-MCSCF, KR-SA-GASSCF, or LUCIAREL.

logical function krci_gascip_export_requested()
  implicit none
#include "mxcent.h"
#include "dcbprp.h"
  character(len=32) :: env_value
  integer :: env_length, env_status

  krci_gascip_export_requested = dowfx .or. doaim
  env_value = ' '
  call get_environment_variable('DIRAC_PGA_EXPORT_KRCI_1RDM', env_value, &
       env_length, env_status)
  if (env_status == 0 .and. env_length >= 1) then
     if (env_value(1:1) == '1') krci_gascip_export_requested = .true.
  end if
end function krci_gascip_export_requested

subroutine krci_gascip_checkpoint_begin(ci_program, n_sym)
  use checkpoint, only: checkpoint_write
  implicit none
  character(len=*), intent(in) :: ci_program
  integer, intent(in) :: n_sym
  logical :: krci_gascip_export_requested
  integer :: isym
  character(len=128) :: group

  if (.not. krci_gascip_export_requested()) return
  call checkpoint_write('/result/krci_gascip/active', idata=[0])
  ! Checkpoint string scalar widths are fixed by their first write. Keep enough
  ! room for the final "complete" state written after all symmetry blocks.
  call checkpoint_write('/result/krci_gascip/status', sdata='incomplete')
  call checkpoint_write('/result/krci_gascip/n_states', idata=[0])
  call checkpoint_write('/result/krci_gascip/n_spinors', idata=[0])
  call checkpoint_write('/result/krci_gascip/program', sdata=trim(ci_program))
  call checkpoint_write('/result/krci_gascip/density_type', &
       sdata='CI_UNRELAXED; state-specific GASCIP one-particle density')
  call checkpoint_write('/result/krci_gascip/density_convention', &
       sdata='D(p,q)=<a_p^+ a_q>; row-major per root; q is fastest')
  call checkpoint_write('/result/krci_gascip/energy_convention', &
       sdata='total CI energy in hartree: inactive core including nuclear ' // &
       'repulsion and LVCORR when enabled, plus active-sector GASCIP eigenvalue')
  call checkpoint_write('/result/krci_gascip/basis_order', &
       sdata='electronic Kramers pairs: inactive by symmetry, GAS 1..N by symmetry, ' // &
       'secondary by symmetry; spinors 2k-1 unbarred, 2k barred')
  call checkpoint_write('/result/krci_gascip/orbital_map_semantics', &
       sdata='kp_to_iorb maps canonical Kramers pairs to DIRAC MO indices; ' // &
       'molfdir_to_spinor maps active GASCIP spinors to canonical full-spinor ' // &
       'indices; cmo_c1 carries the exact C1COEF-expanded CI input CMO')
  call checkpoint_write('/result/krci_gascip/c1_mo_index_order', &
       sdata='cmo_c1 is flattened with C1 AO index fastest, original DIRAC MO index next, ' // &
       'and C1 quaternion component outermost; rows concatenate the large-component /input/aobasis/3 ' // &
       'then the small-component /input/aobasis/4 AO order')

  do isym = 1, n_sym
     write(group, '(A,I0)') '/result/krci_gascip/symmetry_results/', isym
     call checkpoint_write(trim(group)//'/n_roots', idata=[0])
  end do
end subroutine krci_gascip_checkpoint_begin

subroutine krci_gascip_checkpoint_finish(ci_program, n_sym, requested_roots, run_level)
  use checkpoint, only: checkpoint_read, checkpoint_write
  implicit none
  character(len=*), intent(in) :: ci_program
  integer, intent(in) :: n_sym, run_level, requested_roots(n_sym)
  logical :: krci_gascip_export_requested
  integer :: isym, iroot, n_states, state_offset
  integer :: n_root_one(1), active_one(1)
  integer, allocatable :: roots_by_sym(:), state_symmetry(:), state_root(:)
  character(len=128) :: group
  logical :: complete

  if (.not. krci_gascip_export_requested()) return
  if (trim(ci_program) /= 'GASCIP' .or. run_level == 5) then
     call checkpoint_write('/result/krci_gascip/active', idata=[0])
     call checkpoint_write('/result/krci_gascip/status', sdata='incomplete')
     return
  end if

  allocate(roots_by_sym(n_sym))
  do isym = 1, n_sym
     write(group, '(A,I0)') '/result/krci_gascip/symmetry_results/', isym
     call checkpoint_read(trim(group)//'/n_roots', idata=n_root_one)
     roots_by_sym(isym) = n_root_one(1)
  end do
  n_states = sum(roots_by_sym)
  complete = all(roots_by_sym == requested_roots)
  call checkpoint_write('/result/krci_gascip/n_symmetry', idata=[n_sym])
  call checkpoint_write('/result/krci_gascip/root_count_by_symmetry', &
       idata=roots_by_sym)
  call checkpoint_write('/result/krci_gascip/requested_roots_by_symmetry', &
       idata=requested_roots)
  call checkpoint_write('/result/krci_gascip/n_states', idata=[n_states])

  if (n_states > 0) then
     allocate(state_symmetry(n_states), state_root(n_states))
     state_offset = 0
     do isym = 1, n_sym
        do iroot = 1, roots_by_sym(isym)
           state_offset = state_offset + 1
           state_symmetry(state_offset) = isym
           state_root(state_offset) = iroot
        end do
     end do
     call checkpoint_write('/result/krci_gascip/state_symmetry', &
          idata=state_symmetry)
     call checkpoint_write('/result/krci_gascip/state_root', idata=state_root)
     active_one = merge(1, 0, complete)
  else
     active_one = 0
  end if
  call checkpoint_write('/result/krci_gascip/active', idata=active_one)
  if (complete .and. n_states > 0) then
     ! Match the fixed-width scalar dataset created by "incomplete" above.
     call checkpoint_write('/result/krci_gascip/status', sdata='complete  ')
  else
     call checkpoint_write('/result/krci_gascip/status', sdata='incomplete')
  end if

  deallocate(roots_by_sym)
  if (allocated(state_symmetry)) deallocate(state_symmetry, state_root)
end subroutine krci_gascip_checkpoint_finish

subroutine krci_gascip_checkpoint_dens(cmo, cvecs, eci, idet, ndet, ndetq, &
     n_roots, symmetry, root_converged)
  use checkpoint, only: checkpoint_write
  implicit none
#include "maxash.h"
#include "maxorb.h"
#include "dcbbas.h"
#include "dcborb.h"
#include "dgroup.h"
  integer, intent(in) :: ndet, ndetq, n_roots, symmetry
  integer, intent(in) :: root_converged(n_roots)
  real(8), intent(in) :: cmo(*)
  real(8), intent(in) :: cvecs(ndetq, n_roots), eci(n_roots)
  integer(8), intent(in) :: idet(2, ndet)

  integer :: n_sp, n_act_sp, isym, i, igas, jgas, kp, idx_kp
  integer :: g_off, a_off, g_idx, ioffa, ioffb, u, v, r, s, ir, p, q
  integer :: idx, n_matrix
  integer, allocatable :: kp_to_iorb(:), iorb_to_kp(:), kp_ifsym(:), kp_class(:), kp_igas(:)
  integer, allocatable :: molfdir_to_spinor(:), roots(:)
  real(8), allocatable :: dv_molf(:,:,:), pv_dummy(:)
  real(8), allocatable :: dm_re(:,:), dm_im(:,:), flat_re(:), flat_im(:), cmo_c1(:)
  character(len=128) :: group

  n_sp = 2 * nesht
  n_act_sp = 2 * nasht
  if (n_sp <= 0 .or. n_act_sp <= 0 .or. n_roots <= 0) return
  if (ndet <= 0 .or. ndetq < ndet) return
  if (nz == 4) return
  if (ntbas(0) <= 0 .or. norbt <= 0 .or. nzc1 <= 0) return

  allocate(kp_to_iorb(nesht), iorb_to_kp(norbt), kp_ifsym(nesht), &
       kp_class(nesht), kp_igas(nesht))
  allocate(molfdir_to_spinor(n_act_sp))

  ! Match the KR-SA-GASSCF canonical map exactly: inactive pairs, GAS 1..N
  ! pairs, and then secondary pairs; within each block, symmetry is fastest.
  idx_kp = 0
  iorb_to_kp = 0
  do isym = 1, nfsym
     g_off = iorb(isym) + npsh(isym)
     do i = 1, nish(isym)
        idx_kp = idx_kp + 1
        kp_to_iorb(idx_kp) = g_off + i
        iorb_to_kp(g_off + i) = idx_kp
        kp_ifsym(idx_kp) = isym
        kp_class(idx_kp) = -1
        kp_igas(idx_kp) = 0
     end do
  end do

  do igas = 1, ngas_dc
     do isym = 1, nfsym
        a_off = iorb(isym) + npsh(isym) + nish(isym)
        do jgas = 1, igas - 1
           a_off = a_off + ngsh(isym, jgas)
        end do
        do i = 1, ngsh(isym, igas)
           idx_kp = idx_kp + 1
           kp_to_iorb(idx_kp) = a_off + i
           iorb_to_kp(a_off + i) = idx_kp
           kp_ifsym(idx_kp) = isym
           kp_class(idx_kp) = igas
           kp_igas(idx_kp) = igas
        end do
     end do
  end do
  do isym = 1, nfsym
     g_off = iorb(isym) + npsh(isym) + nish(isym) + nash(isym)
     do i = 1, nssh(isym)
        idx_kp = idx_kp + 1
        kp_to_iorb(idx_kp) = g_off + i
        iorb_to_kp(g_off + i) = idx_kp
        kp_ifsym(idx_kp) = isym
        kp_class(idx_kp) = 0
        kp_igas(idx_kp) = 0
     end do
  end do
  if (idx_kp /= nesht) then
     call quit('KRCI GASCIP checkpoint: inconsistent electronic orbital map')
  end if

  ! Preserve the actual CMO consumed by the CI, expanded to the same C1 AO
  ! basis later used by PGA's WFX sync. Columns retain their original DIRAC MO
  ! indices so kp_to_iorb addresses them without the SCF C1 energy merge.
  allocate(cmo_c1(ntbas(0) * norbt * nzc1))
  cmo_c1 = 0.0d0
  call c1coef(cmo, cmo_c1, norb, 0, norbt, 1)

  do isym = 1, nfsym
     ioffa = 2 * iash(isym)
     ioffb = ioffa + nash(isym)
     do u = 1, nash(isym)
        g_idx = iorb(isym) + npsh(isym) + nish(isym) + u
        kp = iorb_to_kp(g_idx)
        if (kp <= 0) then
           call quit('KRCI GASCIP checkpoint: active spinor has no canonical index')
        end if
        molfdir_to_spinor(ioffa + u) = 2 * kp - 1
        molfdir_to_spinor(ioffb + u) = 2 * kp
     end do
  end do

  allocate(dv_molf(n_act_sp, n_act_sp, 2), pv_dummy(1))
  allocate(dm_re(n_sp, n_sp), dm_im(n_sp, n_sp))
  n_matrix = n_sp * n_sp
  allocate(flat_re(n_matrix * n_roots), flat_im(n_matrix * n_roots))
  allocate(roots(n_roots))
  pv_dummy = 0.0d0

  do ir = 1, n_roots
     dv_molf = 0.0d0
     call gascip_rmakdm(.true., .false., ndet, idet, cvecs(:, ir), &
          cvecs(:, ir), dv_molf, pv_dummy, 0)

     dm_re = 0.0d0
     dm_im = 0.0d0
     do kp = 1, nisht
        dm_re(2*kp-1, 2*kp-1) = 1.0d0
        dm_re(2*kp,   2*kp)   = 1.0d0
     end do
     do v = 1, n_act_sp
        s = molfdir_to_spinor(v)
        do u = 1, n_act_sp
           r = molfdir_to_spinor(u)
           dm_re(r, s) = 0.5d0 * (dv_molf(u, v, 1) + dv_molf(v, u, 1))
           if (nz_in_ci >= 2 .or. nz >= 2) then
              dm_im(r, s) = 0.5d0 * (dv_molf(u, v, 2) - dv_molf(v, u, 2))
           end if
        end do
     end do

     roots(ir) = ir
     do p = 1, n_sp
        do q = 1, n_sp
           idx = (ir - 1) * n_matrix + (p - 1) * n_sp + q
           flat_re(idx) = dm_re(p, q)
           flat_im(idx) = dm_im(p, q)
        end do
     end do
  end do

  write(group, '(A,I0)') '/result/krci_gascip/symmetry_results/', symmetry
  call checkpoint_write('/result/krci_gascip/n_spinors', idata=[n_sp])
  call checkpoint_write('/result/krci_gascip/n_active_spinors', idata=[n_act_sp])
  call checkpoint_write('/result/krci_gascip/n_inactive_kramers_pairs', &
       idata=[nisht])
  call checkpoint_write('/result/krci_gascip/electron_count', &
       idata=[2 * nisht + naelec])
  call checkpoint_write('/result/krci_gascip/n_active_electrons', &
       idata=[naelec])
  call checkpoint_write('/result/krci_gascip/n_ao_c1', idata=[ntbas(0)])
  call checkpoint_write('/result/krci_gascip/n_ao_c1_large', idata=[ntbas(1)])
  call checkpoint_write('/result/krci_gascip/n_ao_c1_small', idata=[ntbas(2)])
  call checkpoint_write('/result/krci_gascip/n_mo_c1', idata=[norbt])
  call checkpoint_write('/result/krci_gascip/nzc1', idata=[nzc1])
  call checkpoint_write('/result/krci_gascip/cmo_c1', rdata=cmo_c1)
  call checkpoint_write('/result/krci_gascip/kp_to_iorb', idata=kp_to_iorb)
  call checkpoint_write('/result/krci_gascip/kp_ifsym', idata=kp_ifsym)
  call checkpoint_write('/result/krci_gascip/kp_class', idata=kp_class)
  call checkpoint_write('/result/krci_gascip/kp_igas', idata=kp_igas)
  call checkpoint_write('/result/krci_gascip/molfdir_to_spinor', &
       idata=molfdir_to_spinor)
  call checkpoint_write(trim(group)//'/symmetry_index', idata=[symmetry])
  call checkpoint_write(trim(group)//'/state_root', idata=roots)
  call checkpoint_write(trim(group)//'/state_energy', rdata=eci)
  call checkpoint_write(trim(group)//'/state_converged', idata=root_converged)
  call checkpoint_write(trim(group)//'/dm1_re', rdata=flat_re)
  call checkpoint_write(trim(group)//'/dm1_im', rdata=flat_im)
  call checkpoint_write(trim(group)//'/n_roots', idata=[n_roots])

  deallocate(kp_to_iorb, iorb_to_kp, kp_ifsym, kp_class, kp_igas, molfdir_to_spinor)
  deallocate(dv_molf, pv_dummy, dm_re, dm_im, flat_re, flat_im, cmo_c1)
  deallocate(roots)
end subroutine krci_gascip_checkpoint_dens
