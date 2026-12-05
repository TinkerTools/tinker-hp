!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module ctrpot  --  charge transfer functional form details  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_ctrpot.f90
!> @brief Functional form of the charge transfer term.
!
!> @brief Type of charge transfer term, SEPARATE or COMBINED.
!> @ingroup nonbonded
module ctrpot
   character*8 :: ctrntyp !<type of charge transfer term (SEPARATE or COMBINED)
   save
end
