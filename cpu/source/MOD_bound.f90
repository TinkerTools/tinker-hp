!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module bound  --  control of periodic boundary conditions  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file MOD_bound.f90
!> @brief Control of the periodic boundary conditions.
!
!> @brief Flags for periodic boundary conditions and infinite polymers.
!> @ingroup data
module bound
   implicit none
   logical :: use_bounds !<flag to use periodic boundary conditions
   logical :: use_polymer !<flag to mark presence of infinite polymer
   save
end
