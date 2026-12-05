!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module urypot  --  specifics of Urey-Bradley functional form  ##
!     ##                                                                ##
!     ####################################################################
!
!> @file MOD_urypot.f90
!> @brief Specifics of the Urey-Bradley functional form.
!
!> @brief Anharmonic coefficients and energy unit of the Urey-Bradley term.
!> @ingroup bonded
module urypot
   implicit none
   real*8 :: cury !<cubic coefficient in Urey-Bradley potential
   real*8 :: qury !<quartic coefficient in Urey-Bradley potential
   real*8 :: ureyunit !<convert Urey-Bradley energy to kcal/mole
   save
end
