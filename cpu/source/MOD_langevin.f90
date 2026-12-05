!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ########################################################################
!     ##                                                                    ##
!     ##  module langevin  --  parameters and arrays for langevin dynamics  ##
!     ##                                                                    ##
!     ########################################################################
!
!> @file MOD_langevin.f90
!> @brief Friction and random forces of the Langevin integrators.
!
!> @brief Friction coefficients and white noise of the Langevin (BAOAB)
!> integrators.
!> @ingroup dynamics
module langevin
   implicit none
   real*8 gamma !< friction coefficient (ps-1), keyword FRICTION, default 1
   real*8, allocatable :: gamma_friction(:) !< friction coefficient of each normal mode
                                            !< (ps-1) in PIMD, max(gamma, lambda_trpmd*omkpi)
   real*8, allocatable :: Rn(:,:) !< gaussian random numbers (3,nloc), drawn in mdinit for the BAOAB
                                  !< integrators without QTB
   save
end
