!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module fields  --  molecular mechanics force field description  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_fields.f90
!> @brief Name of the force field and atom types of the biopolymer types.
!
!> @brief Force field description: its name and the force field atom type of
!> each biopolymer type.
!> @ingroup params
module fields
   use sizes
   implicit none
   integer :: biotyp(maxbio) !<force field atom type of each biopolymer type
   character*20 :: forcefield !<string used to describe the current forcefield
   save
end
