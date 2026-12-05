!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  module reppot  --  repulsion interaction scale factors  ##
!     ##                                                          ##
!     ##############################################################
!
!
!
!> @file MOD_reppot.f90
!> @brief Scale factors of the Pauli repulsion interactions.
!
!> @brief Scale factors of the 1-2 to 1-5 Pauli repulsion interactions.
!> @ingroup nonbonded
module reppot
   implicit none
   real*8 r2scale !<scale factor for 1-2 repulsion energy interactions
   real*8 r3scale !<scale factor for 1-3 repulsion energy interactions
   real*8 r4scale !<scale factor for 1-4 repulsion energy interactions
   real*8 r5scale !<scale factor for 1-5 repulsion energy interactions
   save
end
