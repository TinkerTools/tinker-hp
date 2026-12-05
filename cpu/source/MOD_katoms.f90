!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module katoms    --  forcefield parameters for the atom types  ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file MOD_katoms.f90
!> @brief Force field parameters of the atom types.
!
!> @brief Class, atomic number, valence, mass, symbol and description of each
!> atom type of the force field.
!> @ingroup params
module katoms
   use sizes
   implicit none
   integer :: atmcls(maxtyp) !<atom class number for each of the atom types
   integer :: atmnum(maxtyp) !<atomic number for each of the atom types
   integer :: ligand(maxtyp) !<number of atoms to be attached to each atom type
   real*8 :: weight(maxtyp) !<average atomic mass of each atom type
   character*3 :: symbol(maxtyp) !<modified atomic symbol for each atom type
   character*24 :: describe(maxtyp) !<string identifying each of the atom types
   save
end
