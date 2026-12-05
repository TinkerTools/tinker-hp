!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module scales  --  parameter scale factors for optimization  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file MOD_scales.f90
!> @brief Scale factors of the optimization parameters.
!
!> @brief Multiplicative scale factors of the optimization parameters.
!> @ingroup optimization
module scales
   implicit none
   logical :: set_scale !<logical flag to show if scale factors have been set
   real*8, pointer :: scale(:) !<multiplicative factor for each optimization parameter
   save
end
