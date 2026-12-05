!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module tortor  --  torsion-torsions in the current structure  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_tortor.f90
!> @brief Torsion-torsion terms of the current structure.
!
!> @brief Torsion-torsion interactions: atoms and parameter indices.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module tortor
   implicit none
   integer :: ntortor !<total number of torsion-torsion interactions
   integer :: ntortorloc !<local number of torsion-torsion interactions
   integer :: winitt !<window object corresponding to itt
   integer :: winnbtortor !<window object corresponding to nbtortor
   integer, pointer :: itt(:,:) !<atoms and parameter indices for torsion-torsion
   integer, pointer :: nbtortor(:) !<number of torsion-torsions before each bitorsion
   save
   integer*1, allocatable :: ttcnt(:) !<terms of each torsion-torsion found by ktortor_update,
                                  !< -1 before the first search
end
