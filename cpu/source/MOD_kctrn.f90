!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module kctrn  --  charge transfer forcefield parameters  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file MOD_kctrn.f90
!> @brief Force field parameters of the charge transfer.
!
!> @brief Charge transfer magnitude and damping parameter of each atom class.
!> @ingroup params
module kctrn
   use sizes
   implicit none
   real*8 :: ctchg(maxtyp) !<charge transfer magnitude for each atom class
   real*8 :: ctdmp(maxtyp) !<alpha charge transfer parameter for each atom class
   save
end
