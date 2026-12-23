! Copyright (C) 2026 Eric Brown
subroutine dirac_neo_store(model, cartesian, energy, c, residual, cycles, ns, dimensions, large, &
                          centers, mass, charge, nsh, shell_species, shell_centers, angular, &
                          shell_group, shell_cartesian, shell_normalized, count, nprim, alpha, &
                          coefficients, nm, pr, pi, sr, si) bind(c)
  use iso_c_binding, only: c_int, c_double
  use checkpoint
  implicit none
  integer(c_int), value :: model, cartesian, cycles, ns, nsh, nprim, nm
  real(c_double), value :: energy, c, residual
  integer(c_int), intent(in) :: dimensions(ns), large(ns), centers(ns)
  integer(c_int), intent(in) :: shell_species(nsh), shell_centers(nsh), angular(nsh), count(nsh)
  integer(c_int), intent(in) :: shell_group(nsh), shell_cartesian(nsh), shell_normalized(nsh)
  real(c_double), intent(in) :: mass(ns), charge(ns), alpha(nprim), coefficients(nprim)
  real(c_double), intent(in) :: pr(nm), pi(nm), sr(nm), si(nm)
  character(*), parameter :: g='/result/wavefunctions/neo/'
  call checkpoint_write(g//'model', idata=int(model))
  call checkpoint_write(g//'cartesian_spin_orbitals', idata=int(cartesian))
  call checkpoint_write(g//'energy', rdata=energy)
  call checkpoint_write(g//'speed_of_light', rdata=c)
  call checkpoint_write(g//'residual', rdata=residual)
  call checkpoint_write(g//'cycles', idata=int(cycles))
  call checkpoint_write(g//'dimensions', idata=int(dimensions))
  call checkpoint_write(g//'large_dimensions', idata=int(large))
  call checkpoint_write(g//'centers', idata=int(centers))
  call checkpoint_write(g//'mass', rdata=mass)
  call checkpoint_write(g//'charge', rdata=charge)
  call checkpoint_write(g//'shell_species', idata=int(shell_species))
  call checkpoint_write(g//'shell_centers', idata=int(shell_centers))
  call checkpoint_write(g//'shell_angular', idata=int(angular))
  call checkpoint_write(g//'shell_group', idata=int(shell_group))
  call checkpoint_write(g//'shell_cartesian', idata=int(shell_cartesian))
  call checkpoint_write(g//'shell_coefficients_are_normalized', idata=int(shell_normalized))
  call checkpoint_write(g//'shell_nprim', idata=int(count))
  call checkpoint_write(g//'exponents', rdata=alpha)
  call checkpoint_write(g//'contractions', rdata=coefficients)
  call checkpoint_write(g//'density_real', rdata=pr)
  call checkpoint_write(g//'density_imag', rdata=pi)
  call checkpoint_write(g//'overlap_real', rdata=sr)
  call checkpoint_write(g//'overlap_imag', rdata=si)
  call checkpoint_write(g//'active', idata=1)
end subroutine

! Export-ready arrays of the AIM primitive representation (src/neo/neo_export.cpp).
! The group /result/wavefunctions/neo/aim holds them; its active flag is written last.
subroutine dirac_neo_store_aim_real(name, nname, n, data) bind(c)
  use iso_c_binding, only: c_int, c_double, c_char
  use checkpoint
  implicit none
  integer(c_int), value :: nname, n
  character(kind=c_char), intent(in) :: name(nname)
  real(c_double), intent(in) :: data(n)
  character(len=nname) :: key
  integer :: i
  do i = 1, nname
    key(i:i) = name(i)
  end do
  call checkpoint_write('/result/wavefunctions/neo/aim/'//key, rdata=data)
end subroutine

subroutine dirac_neo_store_aim_int(name, nname, n, data) bind(c)
  use iso_c_binding, only: c_int, c_char
  use checkpoint
  implicit none
  integer(c_int), value :: nname, n
  character(kind=c_char), intent(in) :: name(nname)
  integer(c_int), intent(in) :: data(n)
  character(len=nname) :: key
  integer :: i
  do i = 1, nname
    key(i:i) = name(i)
  end do
  call checkpoint_write('/result/wavefunctions/neo/aim/'//key, idata=int(data))
end subroutine

subroutine neo_validate_keywords()
  use iso_fortran_env, only: iostat_end
  implicit none
  character(512) :: line
  character(7) :: section, key
  integer :: unit, status, comment
  open(newunit=unit,file='DIRAC.INP',status='old',action='read')
  section = ''
  do
    read(unit,'(a)',iostat=status) line
    if (status == iostat_end) exit
    if (status /= 0) call quit('Cannot read NEO input')
    comment = scan(line,'!#')
    if (comment > 0) line(comment:) = ''
    line = adjustl(line)
    key = line(1:7)
    call upcase(key)
    if (key == '*END OF') exit
    if (key(1:2) == '**') then
      section = key
    else if (key(1:1) == '*') then
      if (section == '**HAMIL' .or. (section == '**WAVE ' .and. key /= '*SCF')) &
        call quit('Unsupported NEO subsection '//trim(line))
      section = key
    else if (key(1:1) == '.') then
      ! Only accept electronic operators and occupations evaluated by the native driver.
      select case(section)
      case ('**GENER')
        select case(key)
        case ('.CVALUE', '.CODATA', '.SPHTRA', '.PRINT ', '.LOGMEM')
        case default
          call quit('Unsupported NEO general option '//trim(line))
        end select
      case ('**HAMIL')
        select case(key)
        case ('.PRINT ', '.NONREL', '.LEVY-L', '.X2C', '.NOAMFI', '.DOSSSS')
        case default
          call quit('Unsupported NEO Hamiltonian option '//trim(line))
        end select
      case ('**WAVE ')
        if (key /= '.SCF') call quit('NEO requires a single-point HF wave function')
      case ('**INTEG')
        if (key /= '.NUCMOD' .and. key /= '.PRINT ') &
          call quit('Unsupported NEO integral option '//trim(line))
      case ('*SCF')
        select case(key)
        case ('.CLOSED', '.OPEN S', '.PRINT ')
        case default
          call quit('Unsupported NEO SCF option '//trim(line))
        end select
      end select
    end if
  end do
  close(unit)
end subroutine
