!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module tors  --  torsional angles within the current structure  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_tors.f90
!> @brief Torsional angles of the current structure and their Fourier parameters.
!
!> @brief Torsional angles: atoms and 1- to 6-fold amplitudes and phases.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module tors
   implicit none
   integer :: ntors !<total number of torsional angles in the system
   integer :: ntorsloc !<local number of torsional angles in the system
   integer, pointer :: nbtors(:) !<number of torsional angles before each bond (global numbering)
   integer, pointer :: itors(:,:) !<numbers of the atoms in each torsional angle
   integer :: winnbtors !<window object corresponding to nbtors
   integer :: winitors !<window object corresponding to itors
   integer :: wintors1 !<window object corresponding to tors1
   integer :: wintors2 !<window object corresponding to tors2
   integer :: wintors3 !<window object corresponding to tors3
   integer :: wintors4 !<window object corresponding to tors4
   integer :: wintors5 !<window object corresponding to tors5
   integer :: wintors6 !<window object corresponding to tors6
   real*8, pointer :: tors1(:,:) !<1-fold amplitude and phase for each torsional angle
   real*8, pointer :: tors2(:,:) !<2-fold amplitude and phase for each torsional angle
   real*8, pointer :: tors3(:,:) !<3-fold amplitude and phase for each torsional angle
   real*8, pointer :: tors4(:,:) !<4-fold amplitude and phase for each torsional angle
   real*8, pointer :: tors5(:,:) !<5-fold amplitude and phase for each torsional angle
   real*8, pointer :: tors6(:,:) !<6-fold amplitude and phase for each torsional angle
   save
end
