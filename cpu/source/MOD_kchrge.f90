!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module kchrge  --  forcefield parameters for partial charges  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_kchrge.f90
!> @brief Force field parameters of the partial charges.
!
!> @brief Partial charge parameter of each atom type.
!> @ingroup params
module kchrge
   use sizes
   implicit none
   real*8 :: chg(maxtyp) !<partial charge parameters for each atom type
   save
end
