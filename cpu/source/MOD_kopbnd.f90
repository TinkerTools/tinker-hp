!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module kopbnd  --  forcefield parameters for out-of-plane bend  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_kopbnd.f90
!> @brief Force field parameters of the out-of-plane bending.
!
!> @brief Out-of-plane bending force constants, the strings of atom classes
!> they apply to and the classes using them.
!> @ingroup params
module kopbnd
   implicit none
   integer :: maxnopb !<maximum number of out-of-plane bending entries
   parameter (maxnopb=500)
   logical, allocatable :: jopb(:) !<atom classes used by out-of-plane bending parameters
   real*8 :: opbn(maxnopb) !<force constant parameters for out-of-plane bending
   character*16 :: kopb(maxnopb) !<string of atom classes for out-of-plane bending
end
