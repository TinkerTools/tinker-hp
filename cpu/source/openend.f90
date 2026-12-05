!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine openend  --  open a file positioned for append  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file openend.f90
!> @brief Opening of an existing file positioned for append.
!
!> @brief Opens an existing file on a Fortran unit with the position set
!> to the end of the file, for appending.
!>
!> This routine is system dependent since the Fortran 90 standard is not
!> supported by many Fortran 77 compilers; only one of the various
!> implementations in the body should be activated by removing comment
!> characters.
!> @param[in] iunit Fortran unit number
!> @param[in] name name of the file
!> @ingroup io
subroutine openend (iunit,name)
   implicit none
   integer iunit
   character*240 name
!
!
!     standard Fortran 90, unavailable in some Fortran 77 compilers
!
   open (unit=iunit,file=name,status='old',position='append')
!
!     common extension supported by many Fortran 77 compilers
!
!     open (unit=iunit,file=name,status='old',access='append')
!
!     some Fortran 77 compilers open files for append by default
!
!     open (unit=iunit,file=name,status='old')
!
!     manually read to the end of file, slow but always correct
!
!     open (unit=iunit,file=name,status='old')
!     do while (.true.)
!        read (iunit,10,err=20,end=20)
!  10    format ()
!     end do
!  20 continue
   return
end
