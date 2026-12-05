!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #######################################################################
!     ##                                                                   ##
!     ##  module pitors  --  pi-orbital torsions in the current structure  ##
!     ##                                                                   ##
!     #######################################################################
!
!
!> @file MOD_pitors.f90
!> @brief Global data of the pi-orbital torsion term.
!
!> @brief Pi-orbital torsions of the current structure: atoms, force constants and
!> per-bond term counts.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module pitors
   implicit none
   integer :: npitors !<total number of pi-orbital torsional interactions
   integer :: npitorsloc !<local number of pi-orbital torsional interactions
   integer :: winipit !<window object corresponding to ipit
   integer :: winnbpitors !<window object corresponding to nbpitors
   integer :: winkpit !<window object corresponding to kpit
   integer, pointer :: ipit(:,:) !<numbers of the atoms in each pi-orbital torsion
   integer, pointer :: nbpitors(:) !<number of pi-orbital torsional interactions before each atom
   real*8, pointer :: kpit(:) !<2-fold pi-orbital torsional force constants
   save
   integer*1, allocatable :: ptcnt(:) !< pi-orbital torsion terms per bond (kpitors_update), -1
                                      !< before the first search
end
