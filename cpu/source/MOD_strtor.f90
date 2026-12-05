!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module strtor  --  stretch-torsions in the current structure  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_strtor.f90
!> @brief Stretch-torsion terms of the current structure and their force constants.
!
!> @brief Stretch-torsion interactions: torsion and bond numbers and force constants.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module strtor
   implicit none
   integer, pointer :: ist(:,:) !<torsion and bond numbers used in stretch-torsion
   integer, pointer :: nbstrtor(:) !<number of stretch-torsion terms before each torsion
   integer :: nstrtor !<total number of stretch-torsion interactions
   integer :: nstrtorloc !<local number of stretch-torsion interactions
   integer :: winist !<window object corresponding to ist
   integer :: winnbstrtor !<window object corresponding to nbstrtor
   integer :: winkst !<window object corresponding to kst
   real*8, pointer :: kst(:,:) !<1-, 2- and 3-fold stretch-torsion force constants
   save
   integer*1, allocatable :: btcnt(:) !<terms of each torsion found by kstrtor_update,
                                  !< -1 before the first search
end
