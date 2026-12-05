!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module minima  --  general parameters for minimizations  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file MOD_minima.f90
!> @brief General parameters of the minimizations.
!
!> @brief Iteration limits and convergence threshold of the minimizers.
!> @ingroup optimization
module minima
   implicit none
   integer :: maxiter !<maximum number of iterations during optimization
   integer :: nextiter !<iteration number to use for the first iteration (0 means 1)
   real*8 :: fctmin !<value below which function is deemed optimized
   save
end
