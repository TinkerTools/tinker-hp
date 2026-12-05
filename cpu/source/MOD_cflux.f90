!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##########################################################
!     ##  COPYRIGHT (C) 2020 by Chengwen Liu & Jay W. Ponder  ##
!     ##                 All Rights Reserved                  ##
!     ##########################################################
!
!     #############################################################
!     ##                                                         ##
!     ##  module cflux  --  charge flux terms in current system  ##
!     ##                                                         ##
!     #############################################################
!
!
!> @file MOD_cflux.f90
!> @brief Bond and angle charge flux parameters of the current structure.
!
!> @brief Charge flux interactions: numbers of bond and angle terms and their
!> constants, used by alterchg and dcflux to change the partial charges with
!> the geometry.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup nonbonded
module cflux
   implicit none
   integer :: nbflx !<total number of bond charge flux interactions
   integer :: naflx !<total number of angle charge flux interactions
   integer :: winbflx !<window object corresponding to bflx
   integer :: winaflx !<window object corresponding to aflx
   integer :: winabflx !<window object corresponding to abflx
   real*8, pointer :: bflx(:) !<bond stretching charge flux constant (electrons/Ang)
   real*8, pointer :: aflx(:,:) !<angle bending charge flux constant (electrons/radian)
   real*8, pointer :: abflx(:,:) !<asymmetric stretch charge flux constant (electrons/Ang)
   save
end
