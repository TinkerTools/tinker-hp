!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module strbnd  --  stretch-bends in the current structure  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file MOD_strbnd.f90
!> @brief Stretch-bend terms of the current structure and their force constants.
!
!> @brief Stretch-bend interactions: angle and bond numbers and force constants.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module strbnd
   implicit none
   integer :: nstrbnd !<total number of stretch-bend interactions
   integer :: nstrbndloc !<local number of stretch-bend interactions
   integer, pointer :: isb(:,:) !<angle and bond numbers used in stretch-bend
   integer, pointer :: nbstrbnd(:) !<number of stretch-bend terms before each bond angle
   integer :: winisb !<window object corresponding to isb
   integer :: winnbstrbnd !<window object corresponding to nbstrbnd
   integer :: winsbk !<window object corresponding to sbk
   real*8, pointer :: sbk(:,:) !<force constants for stretch-bend terms
   save
   integer*1, allocatable :: sbcnt(:) !<terms of each angle found by kstrbnd_update,
                                  !< -1 before the first search
end
