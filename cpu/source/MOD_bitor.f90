!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module bitor  --  bitorsions within the current structure  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file MOD_bitor.f90
!> @brief Bitorsions of the current structure.
!
!> @brief Bitorsions (pairs of adjacent torsions, five atoms) of the system.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles)
!> shared by the processes of a node.
!> @ingroup bonded
module bitor
   implicit none
   integer :: nbitor !<total number of bitorsions in the system
   integer :: nbitorloc !<local number of bitorsions in the system
   integer :: winibitor !< window object corresponding to ibitor
   integer :: winnbbitors !< window object corresponding to nbbitors
   integer, pointer :: ibitor(:,:) !<numbers of the atoms in each bitorsion
   integer, pointer :: nbbitors(:) !< number of bitorsions before each angle in the global index
   save
end
