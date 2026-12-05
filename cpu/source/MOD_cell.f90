!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module cell  --  periodic boundaries using replicated cells  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file MOD_cell.f90
!> @brief Dimensions of the replicated periodic cell.
!
!> @brief Axis lengths (Angstrom) of the complete cell made of the replicated
!> periodic boxes.
!> @ingroup data
module cell
   implicit none
   real*8 :: xcell !<length of the a-axis of the complete replicated cell
   real*8 :: ycell !<length of the b-axis of the complete replicated cell
   real*8 :: zcell !<length of the c-axis of the complete replicated cell
   real*8 :: xcell2 !<half the length of the a-axis of the replicated cell
   real*8 :: ycell2 !<half the length of the b-axis of the replicated cell
   real*8 :: zcell2 !<half the length of the c-axis of the replicated cell
   save
end
