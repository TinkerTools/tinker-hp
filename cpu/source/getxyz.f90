!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine getxyz  --  get Cartesian coordinate structure  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file getxyz.f90
!> @brief Reading of the Cartesian coordinates file.
!
!> @brief Gets the Cartesian coordinate file name (the base name with the
!> .xyz suffix) and reads the coordinates with readxyz.
!>
!> Stops with an error if the file contains no atoms.
!> @ingroup setup
subroutine getxyz
   use files
   use inform
   use iounit
   use output
   implicit none
   integer ixyz
   integer freeunit
   character*240 xyzfile
!
   if (deb_Path) write(iout,*), 'getxyz '
!
   call get_xyz_filename(xyzfile)
!
!     first open and then read the Cartesian coordinates file
!
   coordtype = 'CARTESIAN'
   ixyz = freeunit ()
   open (unit=ixyz,file=xyzfile,status='old')
   rewind (unit=ixyz)
   call readxyz (ixyz)
   close (unit=ixyz)
!
!     quit if the Cartesian coordinates file contains no atoms
!
   if (abort) then
      write (iout,30)
30    format (/,' GETXYZ  --  Cartesian Coordinates File',&
      &' does not Contain Any Atoms')
      call fatal
   end if
end

!> @brief Sets the Cartesian coordinate file name from filename, with the
!> .xyz suffix, reading the keyfile first if this was not done yet.
!> @param[in,out] xyzfile name of the coordinate file
!> @ingroup setup
subroutine get_xyz_filename(xyzfile)
   use iounit
   use files
   implicit none
   character*240, intent(inout) :: xyzfile

   if(.not. keys_already_read) then
      call init_keys
   endif

   xyzfile = filename
   call suffix (xyzfile,'xyz','old')

end subroutine
