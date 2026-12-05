!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  submodule subdcdmod  --  read and write dcd trajectories  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     based on libdcdfort: https://github.com/wesbarnett/dcdfort
!
!> @file dcdio.f90
!> @brief Reading and writing of CHARMM-style binary dcd trajectory files.
!
!> @brief Implementation of the dcd file routines declared in module dcdmod.
!>
!> Based on libdcdfort: https://github.com/wesbarnett/dcdfort
!> @ingroup io
submodule(dcdmod) subdcdmod
   implicit none

contains

!> @brief Appends the current frame (xwrite, ywrite, zwrite and the box) to
!> the dcd trajectory file filename//suffix//.dcd.
!>
!> The first frame written by a run opens the file: an existing file is
!> opened in append mode after checking its header, otherwise a new file is
!> created with a CHARMM (version 24) header. The coordinates are written
!> in single precision, and the number of frames and last step of the
!> header are updated after each frame.
!> @param[in,out] dcdinfo state of the dcd file (unit, header values)
!> @param[in] istep current step, stored as the first step of a new file
!> @param[in] suffix string appended to the base file name before .dcd
!> @ingroup io
   module subroutine dcdio_write(dcdinfo,istep,suffix)
      use atmtyp
      use atoms
      use boxes
      use domdec
      use iounit
      use files
      use inform
      use iso_c_binding, only: C_NULL_CHAR
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      character(*), intent(in) :: suffix
      integer, intent(in) :: istep
      integer i,idcd,iunit
      integer(kind=4) :: coord_size
      real(kind=4), allocatable :: posw(:)
      real(kind=8) :: box(6)
      logical init,exist,is_open
      character (len=79) :: info1,info2
      character (len=8) :: date
      character (len=10) :: time

      dcdinfo%natoms     = n
      coord_size = 4*dcdinfo%natoms
      dcdinfo%timestep   = istep
      
      dcdinfo%filename = filename(1:leng)//trim(suffix)//'.dcd'
!
!     the first frame written by this run opens the file (appending to an
!     existing trajectory or creating it); this does not assume that the
!     first frame is at step iwrite, frames can be saved at any step
!
      inquire (file=trim(dcdinfo%filename),opened=is_open,number=iunit)
      init = .not.is_open
      if (is_open) then
         idcd = iunit
         dcdinfo%idcd = idcd
      end if
!
      if (init) then
!
!     check if dcd trajectory file exists
!
         inquire (file=trim(dcdinfo%filename),exist=exist)
         if (exist) then
            open (newunit=idcd,file=trim(dcdinfo%filename)&
            &,access="stream",status='old',position='append')
            dcdinfo%idcd=idcd
!
!     check header
!
            call dcdfile_read_header(dcdinfo,.true.)
!
!       nevery: frequency output in timesteps
!
            dcdinfo%nevery = iwrite
!
         else
!
!     open dcd trajectory file
!
            open(newunit=idcd, file=trim(dcdinfo%filename)&
            &, form="unformatted",access="stream", status="replace")

            dcdinfo%idcd=idcd
!
!     create the header
!
            do i = 1, 79
               info1(i:i) = ' '
               info2(i:i) = ' '
            end do
            info1 = "Created by Tinker-HP development version"
            call date_and_time(date=date,time=time)
            info2 = "Created on "//date//" "//time

            dcdinfo%nframes = 0
!
!       istart: first timestep
!
            dcdinfo%istart = istep
            dcdinfo%iend = dcdinfo%istart
!
!       nevery: frequency output in timesteps
!
            dcdinfo%nevery = iwrite

            write(idcd) 84
            write(idcd) "CORD"

            inquire(unit=idcd, pos=dcdinfo%nframes_pos)

! Number of snapshots in file
            write(idcd) dcdinfo%nframes
!
! Timestep of first snapshot
            write(idcd) dcdinfo%istart
!
! Save snapshots every this many steps
            write(idcd) dcdinfo%nevery
!
            inquire(unit=idcd, pos=dcdinfo%iend_pos)
! Timestep ! of ! last ! snapshot
            write(idcd) dcdinfo%iend

            do i = 1, 5
               write(idcd) 0
            end do

! Simulation timestep
            write(idcd) dcdinfo%timestep

! Has unit cell
            write(idcd) 1

            do i = 1, 8
               write(idcd) 0
            end do
            ! Pretend to be CHARMM version 24
            write(idcd) 24
            write(idcd) 84
            write(idcd) 164

            write(idcd) 2
            write(idcd) info1//C_NULL_CHAR
            write(idcd) info2//C_NULL_CHAR

            write(idcd) 164
            write(idcd) 4

            ! Number of atoms in each snapshot
            write(idcd) dcdinfo%natoms
            write(idcd) 4

            flush(idcd)
         end if
      end if

      allocate (posw(dcdinfo%natoms))

      write(idcd) 48

      box(1) = xbox
      write(idcd) box(1) ! A
      box(6) = gamma
      write(idcd) box(6) ! gamma
      box(2) = ybox
      write(idcd) box(2) ! B
      box(5) = beta
      write(idcd) box(5) ! beta
      box(4) = alpha
      write(idcd) box(4) ! alpha
      box(3) = zbox
      write(idcd) box(3) ! C


      write(idcd) 48
      write(idcd) coord_size

      do i = 1,dcdinfo%natoms; posw(i) = real(xwrite(i),4); end do
      write(idcd) posw(:)

      write(idcd) coord_size
      write(idcd) coord_size

      do i = 1,dcdinfo%natoms; posw(i) = real(ywrite(i),4); end do
      write(idcd) posw(:)

      write(idcd) coord_size
      write(idcd) coord_size

      do i = 1,dcdinfo%natoms; posw(i) = real(zwrite(i),4); end do
      write(idcd) posw(:)

      write(idcd) coord_size

      inquire(unit=idcd, pos=dcdinfo%curr_pos)

      dcdinfo%nframes = dcdinfo%nframes+1
!     timestep of the last frame, as expected by dcd readers
      dcdinfo%iend = dcdinfo%istart + (dcdinfo%nframes-1)*dcdinfo%nevery

      ! Go back and update header
      write(idcd, pos=9) dcdinfo%nframes
      write(idcd, pos=21) dcdinfo%iend
      write(idcd, pos=dcdinfo%curr_pos)

      flush(idcd)

      deallocate (posw)
      return
   end
!
!> @brief Opens a dcd file to read a trajectory from and checks its format.
!>
!> Stops with fatal if the file does not exist, is not a CHARMM-style dcd
!> file, has no unit cell block or has four dimensions.
!> @param[in,out] dcdinfo state of the dcd file (name, size and unit set)
!> @param[in] dcdfile name of the dcd file
!> @ingroup io
   module subroutine dcdfile_open(dcdinfo,dcdfile)
      use domdec
      use files
      use inform
      use iounit
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      character(*), intent(in) :: dcdfile
      character(len=*), parameter :: magic_string = "CORD"
      integer(kind=4), parameter :: magic_number = 84
      integer(kind=4) :: line1, charmm_version, has_extra_block,&
      &four_dimensions
      integer :: freeunit,idcd
      character(len=4) :: line2
      logical :: ex
!
      ! Does file exist?
      dcdinfo%filename = trim(dcdfile)
      inquire(file=trim(dcdfile), exist=ex, size=dcdinfo%filesize)
      if (.not.ex) then
         if (rank.eq.0) write(iout,*) 'The specified DCD file ',&
         &trim(dcdfile), ' does not exist'
         call fatal
      end if

      ! Open file in native endinness
      idcd = freeunit()
      open(unit=idcd, file=trim(dcdfile), form="unformatted",&
      &access="stream", status="old")
      dcdinfo%idcd = idcd

      ! Read in magic number of magic string
      read(idcd,pos=1) line1
      read(idcd) line2

      ! Ensure the magic number and string are correct
      if (line1 .ne. magic_number .or. line2 .ne. magic_string) then
         if (rank.eq.0) write(iout,*) 'This DCD file format is not ',&
         &'supported, or the file header is corrupt.'
         call fatal
      end if

      ! Check if the file identifies as CHARMM (LAMMPS pretends to be CHARMM v. 24)
      read(idcd, pos=85) charmm_version
      if (charmm_version .eq. 0) then
         if (rank.eq.0) write(iout,*) 'DCD file indicated it is ',&
         &'not CHARMM. Only CHARMM-style DCD files are supported'
         call fatal
      end if

      ! We only support files with the extra unitcell block
      read(idcd, pos=49) has_extra_block
      if (has_extra_block .ne. 1) then
         if (rank.eq.0) write(iout,*) 'DCD file indicated it does not ',&
         &'have unit information. Only DCD files with unit cell ',&
         &'information are supported'
         call fatal
      end if

      ! We don't support files with four dimensions
      read(idcd) four_dimensions
      if (four_dimensions .eq. 1) then
         if (rank.eq.0) write(iout,*) 'DCD file indicates it has four ',&
         &'dimensions Only DCD files with three dimensions'
         call fatal
      end if
      return
   end
!
!> @brief Reads the header of an open dcd file into dcdinfo.
!>
!> Reads the number of frames, first step, output frequency, last step,
!> time step and titles, and checks that the number of atoms equals n.
!> When reading, the number of frames is corrected from the file size if
!> it disagrees with the header; when appending, the file is positioned
!> after the last frame.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] dowrite the file is opened to append frames
!> @param[in] verbose print the titles (default true)
!> @ingroup io
   module subroutine dcdfile_read_header(dcdinfo,dowrite,verbose)
      use atoms,only :n
      use domdec
      use iounit
      use iso_c_binding, only: C_NULL_CHAR
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      logical, intent(in) :: dowrite
      logical, intent(in), optional :: verbose
      integer(kind=4) :: i, ntitle, m, dummy, pos
      integer(kind=8) :: nframes2,newpos
      character(len=80) :: title_string
      integer :: idcd
      logical :: verbose_

      verbose_=.true.
      if(present(verbose)) verbose_=verbose

      idcd = dcdinfo%idcd
      read(idcd, pos=9) dcdinfo%nframes, dcdinfo%istart&
      &, dcdinfo%nevery, dcdinfo%iend

      read(idcd, pos=45) dcdinfo%timestep

      read(idcd, pos=97) ntitle
      if (ntitle > 0 .and. verbose_) then
         if (rank.eq.0) write(iout,*) "The following titles were found:"
      end if
      if (allocated(dcdinfo%titlesdcd)) deallocate(dcdinfo%titlesdcd)
      allocate(dcdinfo%titlesdcd(ntitle))
      do i = 1, ntitle
         read(idcd) title_string
         m = 1
         do while (m .le. 80 .and. title_string(m:m) .ne. C_NULL_CHAR)
            m = m + 1
         end do
         dcdinfo%titlesdcd(i) = trim(title_string(1:m-1))
         if (rank.eq.0 .and. verbose_)&
         &write(iout,*) dcdinfo%titlesdcd(i)
      end do

      read(idcd) dummy, dummy
      if (dummy .ne. 4) then
         if (rank.eq.0) write(iout,*) 'This DCD file format is not ',&
         &'supported or the file header is corrupt.'
         call fatal
      end if

      ! Number of atoms in each snapshot
      read(idcd) dcdinfo%natoms, dummy
!
!    check if the number of atoms is the one of the "topology" xyz file
!
      if (dcdinfo%natoms.ne.n) then
         if (rank.eq.0) write(iout,*) 'number of atoms in the ',&
         &'trajectory is not the same as in the xyz file'
         if (rank.eq.0) write(iout,*) 'respectively ',dcdinfo%natoms,n
         call fatal
      end if

      if (dummy .ne. 4) then
         if (rank.eq.0) write(iout,*) 'This DCD file format is not ',&
         &'supported or the file header is corrupt.'
         call fatal
      end if

      inquire(unit=idcd, pos=pos)
      pos = pos - 1

      ! Each frame has natoms*3 (4 bytes each) = natoms*12
      ! plus 6 box dimensions (8 bytes each) = 48
      ! Additionally there are 32 bytes of file information in each frame
      dcdinfo%framesize = dcdinfo%natoms*12 + 80
      ! Header is typically 276 bytes, but inquire gives us exact size
      ! Only check size if we are reading and not if we are appending a
      ! file
      if (dowrite) then
         ! Where are we?
         inquire(unit=idcd, pos=pos)
         newpos = pos + dcdinfo%framesize*dcdinfo%nframes - 4
         read(idcd, pos=newpos) dummy
         return
      end if
      nframes2 = (dcdinfo%filesize-pos)/dcdinfo%framesize
      if ( nframes2 .ne. dcdinfo%nframes) then
         write(iout,'(a,i0,a,i0,a)') "WARNING:&
         &         Header indicates ", dcdinfo%nframes,&
         &" frames, but file size indicates ", nframes2, "."
         dcdinfo%nframes = int(nframes2)
      end if
   end subroutine dcdfile_read_header
!
!> @brief Closes a dcd file and frees its titles.
!> @param[in,out] dcdinfo state of the dcd file
!> @ingroup io
   module subroutine dcdfile_close(dcdinfo)
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      deallocate(dcdinfo%titlesdcd)
      close(dcdinfo%idcd)
   end subroutine dcdfile_close

!> @brief Reads the next frame of a dcd file into the box (xbox, ybox, zbox,
!> alpha, beta, gamma) and the coordinates x, y, z.
!>
!> The single precision coordinates are rounded to 6 decimals through a
!> text conversion, for reproducibility. Sets abort and returns without
!> reading when the end of the frames is reached.
!> @param[in,out] dcdinfo state of the dcd file
!> @ingroup io
   module subroutine dcdfile_read_next(dcdinfo)
      use atoms
      use boxes, only : xbox,ybox,zbox,alpha,beta,gamma
      use domdec
      use inform,only: abort
      use iounit
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      integer(kind=4) :: dummy(6), nbytes, ndims, i
      integer(kind=8) :: pos,newpos
      real(kind=4), allocatable :: xd(:),yd(:),zd(:)
      real(kind=8) :: box(6)
      character*120 :: linepos
      integer :: idcd
!
!     abort if we are past the end of the file
!
      ! Where are we?
      idcd = dcdinfo%idcd
      inquire(unit=idcd, pos=pos)

      ! We subtract 4 bytes so that the next read of the 4-byte integer will line things up properly for the next read
      newpos = pos - 4
      if (newpos.ge.(dcdinfo%framesize*dcdinfo%nframes)) then
         abort = .true.
         return
      end if

      allocate(xd(dcdinfo%natoms))
      allocate(yd(dcdinfo%natoms))
      allocate(zd(dcdinfo%natoms))
      nbytes = size(xd)*4
      ndims  = 3

      if (ndims /= 3) then
         if (rank.eq.0) write(iout,*) 'Number of dimensions of xyz ',&
         &'array is incorrect'
         call fatal
      end if

      read(idcd) dummy(1)
      if (dummy(1) /= 48) then
         if (rank.eq.0) write(iout,*) 'Problem reading in DCD snapshot'
         call fatal
      end if

      !            A       gamma   B       beta    alpha   C
      read(idcd) box(1), box(6), box(2), box(5), box(4), box(3)
      if (box(1) < 0 .or. box(2) < 0 .or. box(3) < 0) then
         if (rank.eq.0) write(iout,*) 'Problm reading in DCD snapshot',&
         &' box dimensions.'
         call fatal
      end if
!
!     put size of the box in global Tinker variables
!
      xbox = box(1)
      ybox = box(2)
      zbox = box(3)
      alpha = box(4)
      beta  = box(5)
      gamma = box(6)


      ! 48, then no. of bytes for x coordinates, x coordinates (repeat for y and z coordinates)
      read(idcd) dummy(1:2), xd(:), dummy(3:4), yd(:), dummy(5:6), zd(:)


      if (dummy(1) /= 48) then
         if (rank.eq.0) write(iout,*) 'Problem reading in DCD snapshot ',&
         &'coordinates'
         call fatal
      end if

      do i = 2, 6
         if (dummy(i) /= nbytes) then
            write(iout,*) 'Number of bytes in DCD snapshot is incorrect',&
            &' for size of xyz array passed'
            call fatal
         end if
      end do

      read(idcd) dummy(1)
      if (dummy(1) .ne. nbytes) then
         if (rank.eq.0) write(iout,*) 'Problem reading in DCD snapshot'
         call fatal
      end if
!
!     put coordinates in global Tinker arrays
!
!     for reproducibility: first write truncated value in a char and then read them
!
      do i = 1, dcdinfo%natoms
         write(linepos,'(3F16.6)') xd(i),yd(i),zd(i)
         read(linepos,'(3F16.6)') x(i),y(i),z(i)
      end do

      deallocate(xd,yd,zd)
   end subroutine dcdfile_read_next
!
!> @brief Moves the read position of a dcd file forward by n frames.
!>
!> The position is moved to 4 bytes before the target and these 4 bytes
!> are read, so that n = 0 leaves the position unchanged.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] n number of frames to skip (default 1)
!> @ingroup io
   module subroutine dcdfile_skip_next(dcdinfo,n)
      implicit none
      type(dcdinfo_t), intent(inout) :: dcdinfo
      integer(kind=4) :: dummy
      integer(kind=8) :: pos, newpos
      integer(kind=4), intent(in), optional :: n

      ! Where are we?
      inquire(unit=dcdinfo%idcd, pos=pos)

      ! We subtract 4 bytes so that the next read of the 4-byte integer will line things up properly for the next read
      if (.not. present(n)) then
         newpos = pos + dcdinfo%framesize - 4
      else
         newpos = pos + dcdinfo%framesize*n - 4
      end if

      read(dcdinfo%idcd, pos=newpos) dummy

   end subroutine dcdfile_skip_next

end submodule

