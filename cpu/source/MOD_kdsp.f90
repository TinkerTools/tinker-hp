!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  module kdsp  --  damped dispersion forcefield parameters  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file MOD_kdsp.f90
!> @brief Force field parameters of the damped dispersion.
!
!> @brief C6 coefficient and damping parameter of the dispersion of each atom
!> class.
!> @ingroup params
module kdsp
   use sizes
   implicit none
   real*8 dspsix(maxtyp) !<C6 dispersion coefficient for each atom class
   real*8 dspdmp(maxtyp) !<alpha dispersion parameter for each atom class
   save
end
