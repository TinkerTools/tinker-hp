!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################
!     ##  COPYRIGHT (C)  1991  by  Jay William Ponder  ##
!     ##              All Rights Reserved              ##
!     ###################################################
!
!     ############################################################
!     ##                                                        ##
!     ##  function nexttext  --  find next non-blank character  ##
!     ##                                                        ##
!     ############################################################
!
!
!> @file nexttext.f90
!> @brief Location of the first non-blank character of a string.
!
!> @brief Finds the location of the first non-blank character within an
!> input text string.
!> @param[in] string input text string
!> @return position of the first non-blank character, zero if there is none
!> @ingroup utils
function nexttext (string)
   implicit none
   integer i,size
   integer len,nexttext
   character*(*) string
!
!
!     move forward through the string, one character
!     at a time, looking for first non-blank character
!
   nexttext = 0
   size = len(string)
   do i = 1, size
      if (string(i:i) .gt. ' ') then
         nexttext = i
         goto 10
      end if
   end do
10 continue
   return
end
