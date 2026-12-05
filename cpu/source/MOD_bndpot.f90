!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module bndpot  --  specifics of bond stretch functional forms  ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file MOD_bndpot.f90
!> @brief Functional form and coefficients of the bond stretch term.
!
!> @brief Bond stretch functional forms, anharmonic coefficients and energy
!> unit conversion.
!> @ingroup bonded
module bndpot
   implicit none
   integer :: winbndtyp !<window object for bndtyp
   real*8 :: cbnd !<cubic coefficient in bond stretch potential
   real*8 :: qbnd !<quartic coefficient in bond stretch potential
   real*8 :: bndunit !<convert bond stretch energy to kcal/mole
   real*8 :: flatbottom_delta !<default extent (Angstrom) of the flat region of FLATBTM bonds beyond the ideal length
   character*8 :: bndtyp_default !<default bond stretch potential energy function
   character*8, pointer :: bndtyp(:)  !<type of bond stretch potential energy function
   save
end
