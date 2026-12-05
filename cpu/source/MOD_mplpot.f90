!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module mplpot  --  specifics of atomic multipole functions  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file MOD_mplpot.f90
!> @brief Scale factors and penetration damping of the multipole interactions.
!
!> @brief Scale factors of the bonded-neighbor multipole interactions and type
!> of charge penetration damping.
!> @ingroup nonbonded
module mplpot
   implicit none
   real*8 :: m2scale !<scale factor for 1-2 multipole energy interactions
   real*8 :: m3scale !<scale factor for 1-3 multipole energy interactions
   real*8 :: m4scale !<scale factor for 1-4 multipole energy interactions
   real*8 :: m5scale !<scale factor for 1-5 multipole energy interactions
   character*7 :: pentyp !<type of penetration damping (NONE, GORDON1, GORDON2)
   save
end
