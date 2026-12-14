
! Module to work with a checkpoint file that contains all essential and
! some optional data. Only data defined in the schema can be read or written.
! For non-standard data one may define other (hdf5 or simple Fortran) files.

! Written by Lucas Visscher, fall 2021

module checkpoint

  use labeled_storage

  implicit none

  private

  ! A type to store the schema
  type :: label_t
      character(len=:),allocatable:: label,type,rank,use,description
      integer :: parent
  end type label_t

  ! Constants
  logical,parameter            :: VALID = .true.                   ! defined for convenience
  character(len=10), parameter :: CHECKPOINT_NAME="CHECKPOINT"     ! name of the checkpoint file
  character(len=17), parameter :: SCHEMA_NAME="schema_labels.txt"  ! pathname of the file that contains the labels (created from DIRACschema.txt by a python function)

  ! The file object that is stored in global memory
  type(file_info_t), save      :: checkpoint_file

  ! Keep also the schema in the modules (private) global memory
  type(label_t), allocatable, save :: labels(:)

  ! These 5 functions should provide all functionality needed to write/read data defined in the schema.

  public checkpoint_open
  public checkpoint_close
  public checkpoint_write
  public checkpoint_read
  public checkpoint_query

  interface checkpoint_write
      module procedure checkpoint_write
      module procedure write_single_int
      module procedure write_single_real
      module procedure write_string_array
  end interface

  interface checkpoint_read
      module procedure checkpoint_read
      module procedure read_single_int
      module procedure read_single_real
      module procedure read_string_array
  end interface

  interface checkpoint_query
      module procedure checkpoint_query
  end interface

  contains

!------- Public procedures ----

  subroutine checkpoint_open

      use mh5, only : mh5_is_available

      ! Open a new or existing file and initialize or check data sets defined in the schema
      ! After this step individual data sets can be written (or read in case of restart)

      logical           :: restart,restart_noh5

      ! Read the schema to define all allowed labels
      call get_labels

      ! Checkpoint_file should not be used before when calling this routine, check this
      if (checkpoint_file%status /= -1) then
          stop " Error in checkpoint_open: file is already in use"
      end if

      ! Inquire whether (a yet unopened) checkpoint file is present and attempt a restart if it is
      inquire (file=CHECKPOINT_NAME//'.h5',exist=restart)
      if (restart.and..not.mh5_is_available()) then
         ! a hdf5 restart file is available, but we are not able to use it
         ! will be deleted to not create confusion when postprocessing the fallback file
         restart = .false. 
         call unlink(CHECKPOINT_NAME//'.h5')
      end if
      inquire (file=CHECKPOINT_NAME//'.noh5/.initialized',exist=restart_noh5)

      if (restart) then
         checkpoint_file%name = CHECKPOINT_NAME//'.h5'
         checkpoint_file%type = 2
         print*,"   - Existing hdf5 checkpoint file: check contents"
         if (checkpoint_valid()) then
            print*, "   - Checkpoint file is valid, will be used for restart"
            return
         else 
            print*, "   - Checkpoint file is not valid, will be overwritten"
            call lab_close(checkpoint_file)
            call unlink(checkpoint_file%name)
            checkpoint_file%status = -1
         endif
      elseif (restart_noh5) then
         checkpoint_file%name = CHECKPOINT_NAME//'.noh5'
         checkpoint_file%type = 3
         print*,"   - Existing checkpoint directory: check contents"
         if (checkpoint_valid()) then
            print*, "   - Checkpoint directory is valid, will be used for restart"
            return
         else 
            print*, "   - Checkpoint directory is not valid, will be overwritten"
            call execute_command_line('rm -r '//CHECKPOINT_NAME//'.noh5')
            checkpoint_file%status = -1
         endif
      endif 

      ! If we come this far we are dealing with a pristine directory and need to create and init a checkpoint file
      if (mh5_is_available()) then
         checkpoint_file%name = CHECKPOINT_NAME//'.h5'
         checkpoint_file%type = 2
      else
         checkpoint_file%name = CHECKPOINT_NAME//'.noh5'
         checkpoint_file%type = 3
      end if
      call create_new_checkpoint
      print*, "   - New checkpoint file created"

      call checkpoint_write ('/result/execution/status',idata=0)

  end subroutine checkpoint_open

  subroutine checkpoint_close

      ! Close the checkpoint file after having checked that all required data is written

      logical           :: restart

      call checkpoint_write ('/result/execution/status',idata=2)

      if (checkpoint_valid()) then
            print*, "   - Checkpoint file contains all required data, can be used for restarts"
      else
            print*, "   - Checkpoint file does not contains all required data, can not be used for restarts"
      end if

      call lab_close(checkpoint_file)
      print*, "   - Checkpoint file closed"

  end subroutine checkpoint_close

  subroutine checkpoint_write(label,rdata,idata,sdata)

      character*(*),intent(in)               :: label
      real(8),intent(in), optional           :: rdata(:)
      integer,intent(in), optional           :: idata(:)
      character*(*),intent(in), optional     :: sdata

      logical valid

      if (present(rdata)) then
         valid = check_label(label,'real')
         if (valid) then
             call lab_write(checkpoint_file,label,rdata=rdata)
         else
             print*,"WARNING: skipped writing invalid real data ",label
         end if
      elseif (present(idata)) then
         valid =  check_label(label,'integer')
         if (valid) then
             call lab_write(checkpoint_file,label,idata=idata)
         else
             print*,"WARNING: skipped writing invalid integer data ",label
         end if
      elseif (present(sdata)) then
         valid = check_label(label,'string')
         if (valid) then
             call lab_write(checkpoint_file,label,sdata=sdata)
         else
             print*,"WARNING: skipped writing invalid string data ",label
         end if
      end if

  end subroutine checkpoint_write

  subroutine checkpoint_read(label,rdata,idata,sdata)

      character*(*),intent(in)               :: label
      real(8),intent(out), optional          :: rdata(:)
      integer,intent(out), optional          :: idata(:)
      character*(*),intent(out), optional    :: sdata

      character(len=100)                     :: verbose_message
      logical                                :: exist

      call  checkpoint_query(label,exist,verbose_message=verbose_message)
      if (.not.exist) then
         print*," WARNING: ",trim(label)," could not be read"
         print*," REASON: ",trim(verbose_message)
         return
      end if

      if (present(rdata)) then
         call lab_read(checkpoint_file,label,rdata=rdata)
      elseif (present(idata)) then
         call lab_read(checkpoint_file,label,idata=idata)
      elseif (present(sdata)) then
         call lab_read(checkpoint_file,label,sdata=sdata)
      end if

  end subroutine checkpoint_read

  subroutine checkpoint_query(label,exist,data_size,verbose_message)

      character*(*),intent(in)               :: label
      logical, intent(out)                   :: exist
      integer,intent(out), optional          :: data_size
      character*(*),intent(out), optional    :: verbose_message


      if (present(data_size)) then
          call lab_query(checkpoint_file,label,exist,data_size)
      else
          call lab_query(checkpoint_file,label,exist)
      end if

      ! We're already done, but the caller may want us to be more verbose
      if (present(verbose_message)) then
         if (exist) verbose_message = label//' found on '//checkpoint_file%name
         if (.not.exist) verbose_message = label//' not found on '//checkpoint_file%name
      end if

  end subroutine checkpoint_query

  subroutine write_single_real (label,rdata)
      ! Wrapper to allow writing of single numbers
      character*(*),intent(in)               :: label
      real(8),intent(in)                     :: rdata
      real(8)                                :: rdata_array(1)

      rdata_array(1) = rdata
      call checkpoint_write (label,rdata=rdata_array)

  end subroutine write_single_real

  subroutine read_single_real (label,rdata)
      ! Wrapper to allow reading of single numbers
      character*(*),intent(in)               :: label
      real(8),intent(out)                    :: rdata
      real(8)                                :: rdata_array(1)

      call checkpoint_read (label,rdata=rdata_array)
      rdata = rdata_array(1)

  end subroutine read_single_real

  subroutine write_single_int (label,idata)
      ! Wrapper to allow writing of single numbers
      character*(*),intent(in)               :: label
      integer,intent(in)                     :: idata
      integer                                :: idata_array(1)

      idata_array(1) = idata
      call checkpoint_write (label,idata=idata_array)

  end subroutine write_single_int

  subroutine read_single_int (label,idata)
      ! Wrapper to allow reading of single numbers
      character*(*),intent(in)               :: label
      integer,intent(out)                    :: idata
      integer                                :: idata_array(1)

      call checkpoint_read (label,idata=idata_array)
      idata = idata_array(1)

  end subroutine read_single_int

  subroutine write_string_array (label,sarray,slen)
      ! Wrapper to write string arrays
      character*(*),intent(in)               :: label
      integer                                :: slen
      character(len=slen),intent(in)         :: sarray(:)
      logical                                :: valid

      valid = check_label(label,'string')
      if (valid) then
         call lab_write(checkpoint_file,label,sarray=sarray,slen=slen)
      else
         print*,"WARNING: skipped writing invalid string array ",label
      end if

  end subroutine write_string_array

  subroutine read_string_array (label,sarray,slen)
      ! Wrapper to read string arrays
      character*(*),intent(in)               :: label
      integer                                :: slen
      character(len=slen),intent(out)        :: sarray(:)

      call lab_read(checkpoint_file,label,sarray=sarray,slen=slen)

  end subroutine read_string_array

!------- Private procedures ----

  logical function checkpoint_valid()

      ! Check whether the file given as argument is a valid checkpoint file
      ! Criteria used for checking:
      ! - file should be readable (hdf5 formatted)
      ! - file contains all required datasets (this data should be present)

      ! function is called at the end of a run to check the integrity of the file
      ! and can also be called at the beginning of a run to see if restart is possible

      integer         :: i, parent
      logical         :: check,label_exists

      checkpoint_valid = VALID

      ! check the existence of all required data
      do i = 1, size(labels)

         ! first find out whether this label belongs to an existing group
         parent = labels(i)%parent
         if (parent == 0) then
            check = .true. ! always check for presence of the top level groups
         else
            ! only check in case the parent group is present
            ! the group itself is checked as well as it is also among the labels
            call lab_query(checkpoint_file,labels(parent)%label,check)
         end if
            
         if (check .and. index(labels(i)%use,'required').ne.0) then
             call lab_query(checkpoint_file,labels(i)%label,label_exists)
             if (.not.label_exists) then
                print*, "   - Required data set ",trim(labels(i)%label)," is missing"
                ! dataset does not exist
                checkpoint_valid = .NOT. VALID
             end if
         end if
      end do

  end function checkpoint_valid

  subroutine create_new_checkpoint

      ! Part of initialization procedure, hdf5 requires that a group is created
      ! before attempting to write data that is part of this group. We need to
      ! create the top level groups at this stage, optional groups are created
      ! when needed.

      integer :: i,n_top
      character(len=80), allocatable :: top_labels(:)

      ! Count the number of top groups that should be passed on to the initializer
      n_top = 0
      do i = 1, size(labels)
         if (labels(i)%parent == 0) n_top = n_top + 1
      end do

      if (n_top == 0) then
         print*, "ERROR: no top labels defined for checkpoint"
         stop "error in create_new_checkpoint"
      end if
      allocate(top_labels(n_top))

      n_top = 0
      do i = 1, size(labels)
         if (labels(i)%parent == 0) then
            n_top = n_top + 1
            top_labels(n_top) = labels(i)%label
         end if
      end do

      call lab_init(checkpoint_file,top_labels)

  end subroutine create_new_checkpoint

  subroutine get_labels

      ! Read the allowed labels from the schema file and store them.

      integer :: unit, lengths(5), i, n_labels=0, iostatus=0
      character(len=300):: line

      open(newunit=unit,form='formatted',file=SCHEMA_NAME)
      read(unit,*) lengths
      if (sum(lengths)>300) stop " fix module checkpoint to read long lines"

      ! Do a first pass to determine the number of labels
      do
         read(unit,'(A)',iostat=iostatus) line(1:sum(lengths))
         if (iostatus < 0) exit
         n_labels=n_labels+1
      end do

      ! Allocate the labels and read them in
      if (allocated(labels)) deallocate(labels) ! If the routine was called before, we simply delete the old set of labels
      allocate(labels(n_labels))
      iostatus = 0
      rewind(unit)
      read(unit,*) lengths
      do i = 1, n_labels
         read(unit,'(A)') line
         labels(i)%label        = trim(line(1                  :lengths(1)))
         labels(i)%type         = trim(line(lengths(1)+1       :sum(lengths(1:2))))
         labels(i)%rank         = trim(line(sum(lengths(1:2))+1:sum(lengths(1:3))))
         labels(i)%use          = trim(line(sum(lengths(1:3))+1:sum(lengths(1:4))))
         labels(i)%description  = trim(line(sum(lengths(1:4))+1:sum(lengths(1:5))))
      end do
      close(unit)

      do i = 1, n_labels
         call get_parent(labels(i))
      end do

  end subroutine get_labels

  subroutine get_parent(label)

     type(label_t),intent(inout) :: label

     character(:),allocatable    :: group
     integer :: i

     group = group_from_label(label%label)
     if (label%label == group_from_label(label%label)) then
         label%parent = 0 ! group is his own parent (top level groups like /input and /result)
         return
     end if
        
     do i = 1, size(labels)
        if (group == trim(labels(i)%label)) then
           label%parent = i
           exit
        end if
     end do

  end subroutine get_parent

  logical function check_label(mylabel,mytype)

      ! Check whether the label is known and refers to the right type of data

      character*(*), intent(in) :: mylabel, mytype
      logical :: found = .false.
      integer :: i, i_start, i_end, j
      character(:),allocatable  :: mylabel1
      character(:),allocatable  :: normalized_label
      logical :: numeric_component

      ! Normalize numeric components of composite-array paths to the schema's
      ! first instance (for example, /group/12/value -> /group/1/value).
      ! Numeric components are handled as full path segments, so array indices
      ! are not limited to one digit.
      mylabel1 = trim(mylabel)
      normalized_label = ''
      i_start = 1
      do while (i_start <= len_trim(mylabel1))
         if (mylabel1(i_start:i_start) == '/') then
            i_start = i_start + 1
            cycle
         end if
         i_end = index(mylabel1(i_start:), '/')
         if (i_end == 0) then
            i_end = len_trim(mylabel1)
         else
            i_end = i_start + i_end - 2
         end if
         numeric_component = i_end >= i_start
         do j = i_start, i_end
            if (mylabel1(j:j) < '0' .or. mylabel1(j:j) > '9') then
               numeric_component = .false.
               exit
            end if
         end do
         if (numeric_component) then
            normalized_label = normalized_label // '/1'
         else
            normalized_label = normalized_label // '/' // mylabel1(i_start:i_end)
         end if
         i_start = i_end + 1
      end do
      mylabel1 = normalized_label

      ! Try to find the label in the list of allowed labels
      do i = 1, size(labels)
         ! if this label is generic, only the groups need to match
         if (trim(labels(i)%use) == 'generic') then
            found = index(group_from_label(mylabel1),group_from_label(labels(i)%label)).ne.0
            if (found) exit
         end if
         ! normal case: a complete match is required
         found = trim(labels(i)%label) == mylabel1
         if (found) exit
      end do

      ! Check whether the type matches
      if (found) then
         if (index(labels(i)%type,mytype).ne.0) then
            check_label = VALID
         else
            check_label = .not.VALID
         end if
      else
         check_label = .not.VALID
      end if

  end function check_label

end module
