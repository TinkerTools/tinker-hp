!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module improp  --  improper dihedrals in the current structure  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_improp.f90
!> @brief Improper dihedrals of the current structure.
!
!> @brief Improper dihedral angles: atoms, force constants and ideal values.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module improp
   implicit none
   integer niprop,niproploc !<total and local numbers of improper dihedral angles
   integer, pointer :: iiprop(:,:),nbimprop(:) !<atoms of each improper dihedral; count before each atom
   real*8, pointer :: kprop(:),vprop(:) !<force constant, ideal angle (degrees)
   integer :: winiiprop,winnbimprop,winkprop,winvprop !<windows of these arrays
   save
end
