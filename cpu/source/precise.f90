!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #########################################################
!     ##                                                     ##
!     ##  function precise  --  determine machine precision  ##
!     ##                                                     ##
!     #########################################################
!
!
!> @file precise.f90
!> @brief Determination of machine precision values.
!
!> @brief Finds a machine precision value selected by the input argument.
!>
!> The smallest positive value is bounded below by 0.24d-307, a patch
!> for some platforms.
!> @param[in] i 1 for the smallest positive floating point value, 2 for
!>              the smallest relative floating point spacing, 3 for the
!>              largest relative floating point spacing
!> @return the requested precision value (1.0 if i is not 1, 2 or 3)
!> @ingroup utils
function precise (i)
   implicit none
   integer i
   real*8 precise,value
   real*8 zero,one,delta
!
!
!     set values for zero, one and multiplicative factor
!
   zero = 0.0d0
   one = 1.0d0
   delta = 1.1d0
   precise = one
!
!     find the smallest positive floating point value;
!     minimum of 0.24x10-307 is a patch for some SGI's,
!     for Sparc cpu's under Linux, etc.
!
   if (i .eq. 1) then
!        do while (precise .ne. zero)
      do while (precise .ge. 0.24d-307)
         value = precise
         precise = precise / delta
      end do
      precise = value
!
!     find the smallest relative floating point spacing
!
   else if (i .eq. 2) then
      do while (one+precise .ne. one)
         value = precise
         precise = precise / delta
      end do
      precise = value
!
!     find the largest relative floating point spacing
!
   else if (i .eq. 3) then
      do while (one+precise .ne. precise)
         value = precise
         precise = precise * delta
      end do
      precise = value
   end if
   return
end
