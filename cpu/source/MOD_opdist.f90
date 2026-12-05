!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module opdist  --  out-of-plane distances in current structure  ##
!     ##                                                                  ##
!     ######################################################################
!
!> @file MOD_opdist.f90
!> @brief Out-of-plane distances of the current structure.
!
!> @brief Out-of-plane distance terms: atoms involved and force constants,
!> filled by kopdist.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module opdist
   implicit none
   integer :: nopdist !<total number of out-of-plane distances in the system
   integer :: nopdistloc !<number of out-of-plane distances in the local domain
   integer :: winiopd !<window object corresponding to iopd
   integer :: winnbopdist !<window object corresponding to nbopdist
   integer :: winopdk !<window object corresponding to opdk
   integer, pointer :: iopd(:,:) !<numbers of the atoms in each out-of-plane distance
   integer, pointer :: nbopdist(:) !<number of out-of-plane distances before each atom
   real*8, pointer ::  opdk(:) !<force constant values for out-of-plane distance
   save
end
