!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module ewald  --  parameters and options for Ewald summation  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_ewald.f90
!> @brief Ewald convergence coefficients and boundary condition.
!
!> @brief Ewald convergence coefficients of the electrostatic, polarization
!> and dispersion sums and the Ewald boundary condition.
!> @ingroup ewald
module ewald
   implicit none
   real*8 :: aewald !<Ewald convergence coefficient value (Ang-1)
   real*8 :: adewald !<Ewald convergence coefficient value (Ang-1) for dispersion
   real*8 :: aeewald !<Ewald convergence coefficient value (Ang-1) for electrostatics
   real*8 :: apewald !<Ewald convergence coefficient value (Ang-1) for polarization
   character*7 :: boundary !<Ewald boundary condition; none, tinfoil or vacuum
   save
end
