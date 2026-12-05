!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module repel  --  Pauli repulsion for current structure  ##
!     ##                                                           ##
!     ###############################################################
!
!
!
!> @file MOD_repel.f90
!> @brief Global data of the Pauli repulsion term.
!
!> @brief Pauli repulsion sites and their size, damping and valence electron
!> parameters.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup nonbonded
module repel
   implicit none
   integer :: nrep !<total number of repulsion sites in the system
   integer :: nreploc !<unused
   real*8, pointer :: sizpr(:) !<Pauli repulsion size parameter value at each site
   real*8, pointer :: dmppr(:) !<Pauli repulsion alpha damping value at each site
   real*8, pointer :: elepr(:) !<Pauli repulsion valence electrons at each site
   integer :: winsizpr !<window object corresponding to sizpr
   integer :: windmppr !<window object corresponding to dmppr
   integer :: winelepr !<window object corresponding to elepr
   save
end
