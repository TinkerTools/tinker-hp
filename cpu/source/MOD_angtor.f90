!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  module angtor  --  angle-torsions in current structure  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file MOD_angtor.f90
!> @brief Angle-torsion coupling terms of the current structure.
!
!> @brief Angle-torsion coupling terms: torsion and angles involved and the
!> 1-, 2- and 3-fold force constants.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles)
!> shared by the processes of a node.
!> @ingroup bonded
module angtor
   implicit none
   integer :: nangtor!<total number of angle-torsion interactions
   integer :: nangtorloc!<local number of angle-torsion interactions
   integer, pointer :: iat(:,:)!<torsion and angle numbers used in angle-torsion
   integer, pointer :: nbangtor(:)!<number of angle-torsion interactions before each atom
   real*8, pointer :: kant(:,:)!<1-, 2- and 3-fold angle-torsion force constants
   integer :: winiat!<window object corresponding to iat
   integer :: winnbangtor!<window object corresponding to nbangtor
   integer :: winkant!<window object corresponding to kant
   save
   integer*1, allocatable :: atcnt(:) !<terms of each torsion found by kangtor_update, -1 before the first search
end
