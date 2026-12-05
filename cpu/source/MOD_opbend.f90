!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module opbend  --  out-of-plane bends in the current structure  ##
!     ##                                                                  ##
!     ######################################################################
!
!> @file MOD_opbend.f90
!> @brief Out-of-plane bends of the current structure.
!
!> @brief Out-of-plane bending terms: bond angles involved and force constants,
!> filled by kopbend.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module opbend
   implicit none
   integer :: nopbend !<total number of out-of-plane bends in the system
   integer :: nopbendloc !<number of out-of-plane bends in the local domain
   integer :: winiopb !<window object corresponding to iopb
   integer :: winnbopbend !<window object corresponding to nbopbend
   integer :: winopbk !<window object corresponding to opbk
   integer, pointer :: iopb(:) !<bond angle numbers used in out-of-plane bending
   integer, pointer :: nbopbend(:) !<number of out-of-plane bends before each bond angle
   real*8, pointer ::  opbk(:) !<force constant values for out-of-plane bending
   save
   integer*1, allocatable :: opbcnt(:) !<terms of each angle found by kopbend_update, -1 before the
                                          !< first search
end
