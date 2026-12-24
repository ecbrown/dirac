!dirac_copyright_start
!      Copyright (c) by the authors of DIRAC.
!
!      This program is free software; you can redistribute it and/or
!      modify it under the terms of the GNU Lesser General Public
!      License version 2.1 as published by the Free Software Foundation.
!dirac_copyright_end
!
! (C) 2026 Eric C. Brown

!==============================================================================
! Dense CI sectors of the KR-SA-GASSCF driver (src/krmc/krmc_sagasscf.F90).
!
! The driver diagonalizes every CI sector completely: the exact CI coupling of the
! orbital Hessian and the CI part of the relaxed densities need all eigenpairs
! (spectral resolvent). This module holds the pieces that decide whether a sector
! can be handled that way and that do the work for the sectors that the original
! Jacobi/QDIAG routines (NDET <= KRMC_SADENSE_LEGACY_NDET) cannot:
!
!   * parser of the *KRMCSCF keyword .SADENSE and of the variable DIRAC_SADENSE
!   * memory available to the process (MemAvailable, cgroup limits), peak RSS
!   * memory model of the dense path (eigenvectors, LAPACK workspace)
!   * full diagonalization of a sector by LAPACK ?SYEVD (real) / ZHEEVD (complex),
!     eigenvectors in the layout of the driver
!   * spectral resolvent  -Q_J (H - E_J)^(-1) Q_J  of a sector by BLAS 3
!
! The module uses no DIRAC include file, so that it can be compiled and tested alone.
! All integers handed to BLAS/LAPACK have the default kind, as everywhere in DIRAC
! (LP64 or, with -i8, ILP64 libraries); sizes are computed in 64-bit arithmetic
! and range-checked before they are converted.
!==============================================================================
module krmc_sadense_mod

  use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer, c_double_complex
  implicit none
  private

  ! Sectors up to this many determinants are diagonalized exactly as before this module
  ! existed (Jacobi RSJACO for real, QDIAG for complex CI vectors), so that the results
  ! of every earlier run are reproduced bit for bit. Larger sectors use LAPACK.
  integer, parameter, public :: krmc_sadense_legacy_ndet = 1500

  ! The automatic memory budget is this fraction of the available memory, but never less
  ! than krmc_sadense_floor_bytes: the sectors that were always accepted (<= 1500
  ! determinants, below 0.2 GiB) must not be refused because other jobs fill the machine.
  real(8), parameter, public :: krmc_sadense_auto_fraction = 0.70d0
  real(8), parameter, public :: krmc_sadense_floor_bytes   = 1073741824.0d0
  ! budget used when the memory of the machine cannot be determined (no /proc/meminfo)
  real(8), parameter, public :: krmc_sadense_fallback_bytes = 4294967296.0d0

  public :: krmc_sadense_parse
  public :: krmc_sadense_avail_bytes
  public :: krmc_sadense_peak_rss_bytes
  public :: krmc_sadense_fmt_bytes
  public :: krmc_sadense_persist_bytes
  public :: krmc_sadense_diag_bytes
  public :: krmc_sadense_lapack_ndet_max
  public :: krmc_sadense_diag_real
  public :: krmc_sadense_diag_complex
  public :: krmc_sadense_resolvent

  interface
     subroutine dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
       character(len=1), intent(in) :: jobz, uplo
       integer, intent(in)    :: n, lda, lwork, liwork
       real(8), intent(inout) :: a(lda, *)
       real(8), intent(out)   :: w(*), work(*)
       integer, intent(out)   :: iwork(*), info
     end subroutine dsyevd
     subroutine zheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
       import :: c_double_complex
       character(len=1), intent(in) :: jobz, uplo
       integer, intent(in)    :: n, lda, lwork, lrwork, liwork
       complex(c_double_complex), intent(inout) :: a(lda, *)
       real(8), intent(out)   :: w(*), rwork(*)
       complex(c_double_complex), intent(out)   :: work(*)
       integer, intent(out)   :: iwork(*), info
     end subroutine zheevd
     subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
       character(len=1), intent(in) :: transa, transb
       integer, intent(in)    :: m, n, k, lda, ldb, ldc
       real(8), intent(in)    :: alpha, beta
       real(8), intent(in)    :: a(lda, *), b(ldb, *)
       real(8), intent(inout) :: c(ldc, *)
     end subroutine dgemm
  end interface

contains

  !----------------------------------------------------------------------------
  ! Parse the value of .SADENSE / DIRAC_SADENSE: "<number> [unit]".
  !   unit B, KB, MB, GB, TB (also K, M, G, T, KiB, ..., powers of 1024): memory budget in bytes
  !   unit DET (or none): largest number of determinants of a sector
  !   0 or AUTO: automatic budget
  ! nbytes and ndet are 0 when not set. ierr: 0 ok, 1 empty, 2 number, 3 negative or
  ! too small, 4 unit, 5 trailing text.
  !----------------------------------------------------------------------------
  subroutine krmc_sadense_parse(text, nbytes, ndet, ierr)
    character(len=*), intent(in) :: text
    real(8), intent(out) :: nbytes, ndet
    integer, intent(out) :: ierr

    character(len=len(text)+1) :: s
    character(len=len(text)+1) :: rest
    character(len=24) :: unit
    character(len=64) :: numtxt
    integer :: i, j, n, nd, ios, k
    real(8) :: val, fac
    character(len=1) :: c
    logical :: is_det

    nbytes = 0.0d0
    ndet   = 0.0d0
    ierr   = 0

    s = text
    do i = 1, len(s)
       c = s(i:i)
       if (c == ',' .or. c == achar(9) .or. c == ';') s(i:i) = ' '
    end do
    k = index(s, '!')
    if (k > 0) s(k:) = ' '
    s = adjustl(s)
    n = len_trim(s)
    if (n == 0) then
       ierr = 1
       return
    end if

    if (upper(s(1:min(4, n))) == 'AUTO') then
       rest = adjustl(s(5:))
       if (len_trim(rest) > 0) ierr = 5
       return
    end if

    ! numeric prefix: sign, digits, point, optional exponent (E or D) followed by digits
    i = 1
    if (s(i:i) == '+' .or. s(i:i) == '-') i = i + 1
    nd = 0
    do while (i <= n)
       c = s(i:i)
       if (c >= '0' .and. c <= '9') then
          nd = nd + 1
          i = i + 1
       else if (c == '.') then
          i = i + 1
       else
          exit
       end if
    end do
    if (nd == 0) then
       ierr = 2
       return
    end if
    if (i <= n) then
       c = s(i:i)
       if (c == 'e' .or. c == 'E' .or. c == 'd' .or. c == 'D') then
          j = i + 1
          if (j <= n) then
             if (s(j:j) == '+' .or. s(j:j) == '-') j = j + 1
          end if
          if (j <= n) then
             if (s(j:j) >= '0' .and. s(j:j) <= '9') then
                do while (j <= n)
                   if (s(j:j) < '0' .or. s(j:j) > '9') exit
                   j = j + 1
                end do
                i = j
             end if
          end if
       end if
    end if
    if (i - 1 > len(numtxt)) then
       ierr = 2
       return
    end if
    numtxt = s(1:i-1)
    do j = 1, len_trim(numtxt)
       if (numtxt(j:j) == 'd' .or. numtxt(j:j) == 'D') numtxt(j:j) = 'e'
    end do
    read(numtxt, *, iostat=ios) val
    if (ios /= 0) then
       ierr = 2
       return
    end if
    if (.not. (val < huge(1.0d0))) then
       ierr = 2
       return
    end if
    if (val < 0.0d0) then
       ierr = 3
       return
    end if

    ! unit: glued to the number or the next word
    rest = adjustl(s(i:))
    unit = ' '
    k = index(rest, ' ')
    if (k == 0) k = len(rest) + 1
    if (k > 1) unit = upper(rest(1:min(k - 1, len(unit))))
    if (k - 1 > len(unit)) then
       ierr = 4
       return
    end if
    if (k <= len(rest)) then
       if (len_trim(rest(k:)) > 0) ierr = 5
    end if
    if (ierr /= 0) return

    is_det = .false.
    select case (trim(unit))
    case ('')
       is_det = .true.
       fac = 1.0d0
    case ('DET', 'DETS', 'DETERMINANTS')
       is_det = .true.
       fac = 1.0d0
    case ('B')
       fac = 1.0d0
    case ('K', 'KB', 'KIB')
       fac = 1024.0d0
    case ('M', 'MB', 'MIB')
       fac = 1024.0d0**2
    case ('G', 'GB', 'GIB')
       fac = 1024.0d0**3
    case ('T', 'TB', 'TIB')
       fac = 1024.0d0**4
    case default
       ierr = 4
       return
    end select

    if (val == 0.0d0) return       ! automatic
    if (is_det) then
       if (val < 1.0d0) then
          ierr = 3
          return
       end if
       ndet = dble(nint(min(val, 1.0d15), 8))
    else
       nbytes = val * fac
    end if
  end subroutine krmc_sadense_parse

  pure function upper(str) result(res)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: res
    integer :: i, ic
    res = str
    do i = 1, len(str)
       ic = iachar(str(i:i))
       if (ic >= iachar('a') .and. ic <= iachar('z')) res(i:i) = achar(ic - 32)
    end do
  end function upper

  !----------------------------------------------------------------------------
  ! First line of a small text file, ok = .false. when it cannot be read.
  !----------------------------------------------------------------------------
  subroutine first_line(path, line, ok)
    character(len=*), intent(in) :: path
    character(len=*), intent(out) :: line
    logical, intent(out) :: ok
    integer :: u, ios
    line = ' '
    ok = .false.
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    read(u, '(A)', iostat=ios) line
    close(u)
    ok = (ios == 0)
  end subroutine first_line

  !----------------------------------------------------------------------------
  ! Value (kB converted to bytes) of a "Key:   value kB" line of a /proc file, -1 when absent.
  !----------------------------------------------------------------------------
  function proc_kb_value(path, key) result(bytes)
    character(len=*), intent(in) :: path, key
    real(8) :: bytes
    character(len=256) :: line
    integer :: u, ios, lk
    real(8) :: v
    bytes = -1.0d0
    lk = len_trim(key)
    open(newunit=u, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
       read(u, '(A)', iostat=ios) line
       if (ios /= 0) exit
       if (line(1:lk) == key(1:lk)) then
          read(line(lk+1:), *, iostat=ios) v
          if (ios == 0) bytes = v * 1024.0d0
          exit
       end if
    end do
    close(u)
  end function proc_kb_value

  !----------------------------------------------------------------------------
  ! Bytes of memory that the process can still use: MemAvailable of /proc/meminfo, reduced
  ! by the headroom left under the memory limit of its cgroup v2 (and of the parents of that
  ! cgroup), which is what a batch system sets. -1 when /proc/meminfo is not available.
  ! src describes where the number comes from.
  !----------------------------------------------------------------------------
  function krmc_sadense_avail_bytes(src) result(avail)
    character(len=*), intent(out) :: src
    real(8) :: avail
    real(8) :: v, lim, cur, cg
    character(len=512) :: line, dir, cgpath
    character(len=600) :: f1, f2
    logical :: ok, found_cg
    integer :: u, ios, k, kk, ntry

    src = 'none'
    avail = proc_kb_value('/proc/meminfo', 'MemAvailable:')
    if (avail >= 0.0d0) then
       src = 'MemAvailable'
    else
       v = proc_kb_value('/proc/meminfo', 'MemFree:')
       if (v >= 0.0d0) then
          avail = v
          lim = proc_kb_value('/proc/meminfo', 'Buffers:')
          if (lim > 0.0d0) avail = avail + lim
          lim = proc_kb_value('/proc/meminfo', 'Cached:')
          if (lim > 0.0d0) avail = avail + lim
          src = 'MemFree+Buffers+Cached'
       end if
    end if
    if (avail < 0.0d0) return

    ! cgroup of this process (v2: the line "0::/path" of /proc/self/cgroup)
    cgpath = ' '
    found_cg = .false.
    open(newunit=u, file='/proc/self/cgroup', status='old', action='read', iostat=ios)
    if (ios == 0) then
       do
          read(u, '(A)', iostat=ios) line
          if (ios /= 0) exit
          if (line(1:3) == '0::') then
             cgpath = trim(line(4:))
             found_cg = .true.
             exit
          end if
       end do
       close(u)
    end if
    if (.not. found_cg) return

    cg = -1.0d0
    dir = '/sys/fs/cgroup' // trim(cgpath)
    do ntry = 1, 64
       f1 = trim(dir) // '/memory.max'
       f2 = trim(dir) // '/memory.current'
       call first_line(trim(f1), line, ok)
       if (ok) then
          if (index(line, 'max') == 0) then
             read(line, *, iostat=ios) lim
             if (ios == 0) then
                call first_line(trim(f2), line, ok)
                cur = 0.0d0
                if (ok) then
                   read(line, *, iostat=ios) cur
                   if (ios /= 0) cur = 0.0d0
                end if
                v = max(0.0d0, lim - cur)
                if (cg < 0.0d0) then
                   cg = v
                else
                   cg = min(cg, v)
                end if
             end if
          end if
       end if
       ! parent directory
       k = len_trim(dir)
       kk = index(dir(1:k), '/', back=.true.)
       if (kk <= 1 .or. dir(1:k) == '/sys/fs/cgroup') exit
       dir = dir(1:kk-1)
       if (len_trim(dir) < len('/sys/fs/cgroup')) exit
    end do
    if (cg >= 0.0d0 .and. cg < avail) then
       avail = cg
       src = 'cgroup memory limit'
    end if
  end function krmc_sadense_avail_bytes

  !----------------------------------------------------------------------------
  ! Peak resident set size (VmHWM) of this process in bytes, -1 when unknown.
  !----------------------------------------------------------------------------
  function krmc_sadense_peak_rss_bytes() result(b)
    real(8) :: b
    b = proc_kb_value('/proc/self/status', 'VmHWM:')
  end function krmc_sadense_peak_rss_bytes

  !----------------------------------------------------------------------------
  ! "12.34 GiB"-like text for a number of bytes.
  !----------------------------------------------------------------------------
  function krmc_sadense_fmt_bytes(b) result(s)
    real(8), intent(in) :: b
    character(len=16) :: s
    character(len=12) :: t
    if (b < 0.0d0) then
       s = 'unknown'
    else if (b >= 1024.0d0**4) then
       write(t, '(F10.2)') b / 1024.0d0**4
       s = trim(adjustl(t)) // ' TiB'
    else if (b >= 1024.0d0**3) then
       write(t, '(F10.2)') b / 1024.0d0**3
       s = trim(adjustl(t)) // ' GiB'
    else if (b >= 1024.0d0**2) then
       write(t, '(F10.2)') b / 1024.0d0**2
       s = trim(adjustl(t)) // ' MiB'
    else
       write(t, '(F10.1)') b / 1024.0d0
       s = trim(adjustl(t)) // ' KiB'
    end if
  end function krmc_sadense_fmt_bytes

  !----------------------------------------------------------------------------
  ! Storage that stays allocated for a sector: all eigenvectors (nz_ci = 1 real, 2 complex
  ! as Re/Im halves of each column) and eigenvalues.
  !----------------------------------------------------------------------------
  pure function krmc_sadense_persist_bytes(ndet, nz_ci) result(b)
    integer, intent(in) :: ndet, nz_ci
    real(8) :: b
    b = 8.0d0 * dble(nz_ci) * dble(ndet)**2 + 8.0d0 * dble(ndet)
  end function krmc_sadense_persist_bytes

  !----------------------------------------------------------------------------
  ! Extra storage while a sector is diagonalized (on top of the persistent storage).
  !   lapack = .false.: Hamiltonian ndet*ndet*max(2,nz_ci) doubles, RSJACO packed triangle
  !                     (real) or the QDIAG eigenvector array of ndet*2*ndet doubles (complex)
  !   lapack = .true. : DSYEVD workspace 1+6n+2n^2 doubles (real); ZHEEVD workspace 2n+n^2
  !                     complex and 1+5n+2n^2 doubles (complex), the Hamiltonian is packed
  !                     into the eigenvector array and released before the call
  !----------------------------------------------------------------------------
  pure function krmc_sadense_diag_bytes(ndet, nz_ci, lapack) result(b)
    integer, intent(in) :: ndet, nz_ci
    logical, intent(in) :: lapack
    real(8) :: b
    real(8) :: n
    n = dble(ndet)
    if (.not. lapack) then
       b = 8.0d0 * n * n * dble(max(2, nz_ci))
       if (nz_ci == 1) then
          b = b + 4.0d0 * n * n + 8.0d0 * n                 ! packed triangle of RSJACO
       else
          b = b + 16.0d0 * n * n                            ! eigenvector array of QDIAG
       end if
    else if (nz_ci == 1) then
       b = 8.0d0 * (1.0d0 + 6.0d0 * n + 2.0d0 * n * n) + 4.0d0 * (3.0d0 + 5.0d0 * n)
    else
       b = 16.0d0 * (2.0d0 * n + n * n) + 8.0d0 * (1.0d0 + 5.0d0 * n + 2.0d0 * n * n) &
         + 4.0d0 * (3.0d0 + 5.0d0 * n)
    end if
  end function krmc_sadense_diag_bytes

  !----------------------------------------------------------------------------
  ! Largest sector for which the LAPACK workspace lengths 1+6n+2n^2 (real) and
  ! 1+5n+2n^2 (complex) fit the default integer of the build (32 bits for LP64 libraries).
  !----------------------------------------------------------------------------
  function krmc_sadense_lapack_ndet_max() result(nmax)
    integer(8) :: nmax
    real(8) :: lim
    lim = dble(huge(1))
    nmax = int((-6.0d0 + sqrt(36.0d0 + 8.0d0 * (lim - 1.0d0))) / 4.0d0, 8)
    do while (1_8 + 6_8 * nmax + 2_8 * nmax * nmax > int(huge(1), 8))
       nmax = nmax - 1
    end do
  end function krmc_sadense_lapack_ndet_max

  !----------------------------------------------------------------------------
  ! Real symmetric Hamiltonian -> eigenpairs with LAPACK DSYEVD (divide and conquer).
  !   a(n,n): on entry the symmetric matrix (both triangles; the upper one is used),
  !           on exit the eigenvectors, column k belongs to w(k); w is ascending.
  ! Every eigenvector is made to have a positive component of largest modulus (the
  ! sign is otherwise arbitrary). info: 0 ok, >0 LAPACK failure, -9001 workspace
  ! lengths beyond the default integer, -9002 allocation of the workspace failed.
  !----------------------------------------------------------------------------
  subroutine krmc_sadense_diag_real(n, a, w, info)
    integer, intent(in) :: n
    real(8), intent(inout) :: a(n, n)
    real(8), intent(out) :: w(n)
    integer, intent(out) :: info

    real(8), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    real(8) :: wq(1)
    integer :: iq(1), lwork, liwork, ios, i, j, k
    integer(8) :: lwork8, liwork8
    real(8) :: s

    info = 0
    if (n < 1) return
    wq = 0.0d0
    iq = 0
    call dsyevd('V', 'U', n, a, n, w, wq, -1, iq, -1, info)
    if (info /= 0) return
    lwork8  = max(int(wq(1), 8), 1_8 + 6_8 * n + 2_8 * n * n)
    liwork8 = max(int(iq(1), 8), 3_8 + 5_8 * n)
    if (lwork8 > int(huge(1), 8) .or. liwork8 > int(huge(1), 8)) then
       info = -9001
       return
    end if
    lwork  = int(lwork8)
    liwork = int(liwork8)
    allocate(work(lwork), iwork(liwork), stat=ios)
    if (ios /= 0) then
       info = -9002
       return
    end if
    call dsyevd('V', 'U', n, a, n, w, work, lwork, iwork, liwork, info)
    deallocate(work, iwork)
    if (info /= 0) return

    do j = 1, n
       k = 1
       s = abs(a(1, j))
       do i = 2, n
          if (abs(a(i, j)) > s) then
             s = abs(a(i, j))
             k = i
          end if
       end do
       if (a(k, j) < 0.0d0) a(1:n, j) = -a(1:n, j)
    end do
  end subroutine krmc_sadense_diag_real

  !----------------------------------------------------------------------------
  ! Complex Hermitian Hamiltonian H = HR + i HI -> eigenpairs with LAPACK ZHEEVD.
  !   hmat2(2*n*n): [HR | HI], two n*n column-major blocks as GASCIP_MAKEH writes them
  !                 (deallocated here as soon as it is copied, before the workspace of
  !                 ZHEEVD is allocated)
  !   evec(2*n,n) : eigenvectors, the layout of the driver: column k = [Re v_k ; Im v_k]
  !                 for the eigenvalue w(k) (ascending). The array is also the complex
  !                 matrix of ZHEEVD (Re, Im interleaved) and is rearranged in place.
  ! Every eigenvector is rotated by a phase so that its component of largest modulus is
  ! real and positive. info as in krmc_sadense_diag_real.
  !----------------------------------------------------------------------------
  subroutine krmc_sadense_diag_complex(n, hmat2, w, evec, info)
    integer, intent(in) :: n
    real(8), allocatable, intent(inout) :: hmat2(:)
    real(8), intent(out) :: w(n)
    real(8), intent(inout), target :: evec(2*n, n)
    integer, intent(out) :: info

    complex(c_double_complex), pointer, contiguous :: ac(:,:)
    complex(c_double_complex), allocatable :: cwork(:)
    complex(c_double_complex) :: cq(1)
    real(8), allocatable :: rwork(:), tmp(:)
    integer, allocatable :: iwork(:)
    real(8) :: rq(1), s, t, pr, pi
    integer :: iq(1), lwork, lrwork, liwork, ios, i, j, k
    integer(8) :: lwork8, lrwork8, liwork8, nn, ip

    info = 0
    if (n < 1) return
    nn = int(n, 8) * int(n, 8)

    ! pack [HR | HI] into the interleaved complex matrix stored in evec
    do j = 1, n
       do i = 1, n
          ip = int(i, 8) + int(j - 1, 8) * int(n, 8)
          evec(2*i-1, j) = hmat2(ip)
          evec(2*i,   j) = hmat2(nn + ip)
       end do
    end do
    deallocate(hmat2)

    call c_f_pointer(c_loc(evec), ac, [n, n])

    cq = (0.0d0, 0.0d0)
    rq = 0.0d0
    iq = 0
    call zheevd('V', 'U', n, ac, n, w, cq, -1, rq, -1, iq, -1, info)
    if (info /= 0) return
    lwork8  = max(int(dble(cq(1)), 8), 2_8 * n + nn)
    lrwork8 = max(int(rq(1), 8), 1_8 + 5_8 * n + 2_8 * nn)
    liwork8 = max(int(iq(1), 8), 3_8 + 5_8 * n)
    if (lwork8 > int(huge(1), 8) .or. lrwork8 > int(huge(1), 8) .or. liwork8 > int(huge(1), 8)) then
       info = -9001
       return
    end if
    lwork  = int(lwork8)
    lrwork = int(lrwork8)
    liwork = int(liwork8)
    allocate(cwork(lwork), rwork(lrwork), iwork(liwork), stat=ios)
    if (ios /= 0) then
       info = -9002
       return
    end if
    call zheevd('V', 'U', n, ac, n, w, cwork, lwork, rwork, lrwork, iwork, liwork, info)
    deallocate(cwork, rwork, iwork)
    if (info /= 0) return

    ! interleaved (Re_1, Im_1, Re_2, ...) -> [Re_1..Re_n, Im_1..Im_n] column by column
    allocate(tmp(2*n), stat=ios)
    if (ios /= 0) then
       info = -9002
       return
    end if
    do j = 1, n
       do i = 1, n
          tmp(i)     = evec(2*i-1, j)
          tmp(n + i) = evec(2*i,   j)
       end do
       ! phase: largest component real and positive
       k = 1
       s = tmp(1)**2 + tmp(n + 1)**2
       do i = 2, n
          t = tmp(i)**2 + tmp(n + i)**2
          if (t > s) then
             s = t
             k = i
          end if
       end do
       if (s > 0.0d0) then
          s  = sqrt(s)
          pr = tmp(k) / s
          pi = tmp(n + k) / s
          do i = 1, n
             t = tmp(i) * pr + tmp(n + i) * pi
             tmp(n + i) = tmp(n + i) * pr - tmp(i) * pi
             tmp(i) = t
          end do
          tmp(n + k) = 0.0d0
       end if
       evec(1:2*n, j) = tmp(1:2*n)
    end do
    deallocate(tmp)
  end subroutine krmc_sadense_diag_complex

  !----------------------------------------------------------------------------
  ! Spectral resolvent of a fully diagonalized sector:
  !   eta = - sum_{m: |E_m - E_root| > thr} |v_m> <v_m|sig> / (E_m - E_root)
  ! for nvec vectors at once (BLAS 3). The eigenvectors evecs(ndet*nz_ci, ndet) are in the layout
  ! of krmc_sadense_diag_*; sig and eta are (ndet*nz_ci) long, in the same Re/Im-halves
  ! layout, with leading dimensions ldsig, ldeta.
  !----------------------------------------------------------------------------
  subroutine krmc_sadense_resolvent(ndet, nz_ci, evals, evecs, root, thr, nvec, sig, ldsig, eta, ldeta)
    integer, intent(in) :: ndet, nz_ci, root, nvec, ldsig, ldeta
    real(8), intent(in) :: evals(ndet), evecs(ndet*nz_ci, ndet), thr
    real(8), intent(in) :: sig(ldsig, *)
    real(8), intent(inout) :: eta(ldeta, *)

    real(8), allocatable :: cr(:,:), ci(:,:), fac(:)
    real(8) :: de
    integer :: m, j, ldv

    ldv = ndet * nz_ci
    ! -1/(E_m - E_root); zero for the states degenerate with the root (they are projected out)
    allocate(fac(ndet))
    do m = 1, ndet
       de = evals(m) - evals(root)
       if (abs(de) <= thr) then
          fac(m) = 0.0d0
       else
          fac(m) = -1.0d0 / de
       end if
    end do
    if (nz_ci == 1) then
       allocate(cr(ndet, nvec))
       call dgemm('T', 'N', ndet, nvec, ndet, 1.0d0, evecs, ldv, sig, ldsig, 0.0d0, cr, ndet)
       do j = 1, nvec
          cr(1:ndet, j) = cr(1:ndet, j) * fac(1:ndet)
       end do
       call dgemm('N', 'N', ndet, nvec, ndet, 1.0d0, evecs, ldv, cr, ndet, 0.0d0, eta, ldeta)
       deallocate(cr)
    else
       allocate(cr(ndet, nvec), ci(ndet, nvec))
       ! <v_m|sig>: Re = Vr.Sr + Vi.Si, Im = Vr.Si - Vi.Sr
       call dgemm('T', 'N', ndet, nvec, ndet, 1.0d0, evecs(1, 1), ldv, sig(1, 1), ldsig, 0.0d0, cr, ndet)
       call dgemm('T', 'N', ndet, nvec, ndet, 1.0d0, evecs(ndet+1, 1), ldv, sig(ndet+1, 1), ldsig, &
            1.0d0, cr, ndet)
       call dgemm('T', 'N', ndet, nvec, ndet, 1.0d0, evecs(1, 1), ldv, sig(ndet+1, 1), ldsig, 0.0d0, ci, ndet)
       call dgemm('T', 'N', ndet, nvec, ndet, -1.0d0, evecs(ndet+1, 1), ldv, sig(1, 1), ldsig, &
            1.0d0, ci, ndet)
       do j = 1, nvec
          cr(1:ndet, j) = cr(1:ndet, j) * fac(1:ndet)
          ci(1:ndet, j) = ci(1:ndet, j) * fac(1:ndet)
       end do
       ! eta = sum_m c_m v_m: Re = Vr.cr - Vi.ci, Im = Vi.cr + Vr.ci
       call dgemm('N', 'N', ndet, nvec, ndet, 1.0d0, evecs(1, 1), ldv, cr, ndet, 0.0d0, eta(1, 1), ldeta)
       call dgemm('N', 'N', ndet, nvec, ndet, -1.0d0, evecs(ndet+1, 1), ldv, ci, ndet, &
            1.0d0, eta(1, 1), ldeta)
       call dgemm('N', 'N', ndet, nvec, ndet, 1.0d0, evecs(ndet+1, 1), ldv, cr, ndet, 0.0d0, &
            eta(ndet+1, 1), ldeta)
       call dgemm('N', 'N', ndet, nvec, ndet, 1.0d0, evecs(1, 1), ldv, ci, ndet, 1.0d0, &
            eta(ndet+1, 1), ldeta)
       deallocate(cr, ci)
    end if
    deallocate(fac)
  end subroutine krmc_sadense_resolvent

end module krmc_sadense_mod
