!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine chkxyz  --  check for coincident coordinates  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file chkxyz.f90
!> @brief Check for atoms with identical coordinates.
!
!> @brief Finds any pairs of atoms with identical Cartesian coordinates and
!> prints a warning message.
!>
!> Two atoms coincide when their squared distance is below 1.0e-6
!> Angstrom^2; the loop runs over all n*(n-1)/2 pairs.
!> @param[out] clash true if at least one pair of coincident atoms was found
!> @ingroup setup
subroutine chkxyz (clash)
   use sizes
   use atoms
   use inform
   use iounit
   implicit none
   integer i,j
   real*8 xi,yi,zi
   real*8 eps,r2
   logical clash
   logical header
!
   if (deb_Path) write(iout,*), 'chkxyz '
!
!
!     initialize atom collision flag and distance tolerance
!
   clash = .false.
   eps = 0.000001d0
!
!     loop over atom pairs testing for identical coordinates
!
   header = .true.
   do i = 1, n-1
      xi = x(i)
      yi = y(i)
      zi = z(i)
      do j = i+1, n
         r2 = (x(j)-xi)**2 + (y(j)-yi)**2 + (z(j)-zi)**2
         if (r2 .lt. eps) then
            clash = .true.
            if (header) then
               header = .false.
               write (iout,10)
10             format ()
            end if
            write (iout,20)  i,j
20          format (' CHKXYZ  --  Warning, Atoms',i6,' and',i6,&
            &' have Identical Coordinates')
         end if
      end do
   end do
   return
end
