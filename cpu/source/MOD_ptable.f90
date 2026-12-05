!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module ptable  --  atomic symbols for the chemical elements  ##
!     ##                                                               ##
!     ###################################################################
!
!
!
!> @file MOD_ptable.f90
!> @brief Atomic symbols of the chemical elements.
!
!> @brief Atomic symbol of each chemical element of the periodic table.
!> @ingroup data
module ptable
   use sizes
   implicit none
   character*3 :: elemnt(maxele) !<atomic symbol for each chemical element
   save
end
