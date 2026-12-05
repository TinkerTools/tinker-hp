!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module atoms  --  number, position and type of current atoms  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_atoms.f90
!> @brief Number, positions and types of the atoms of the current system.
!
!> @brief Number of atoms, atom types and coordinates (Angstrom), with the
!> previous and the printed (possibly unwrapped) coordinates.
!> @ingroup data
module atoms
   implicit none
   integer :: n !<total number of atoms in the current system
   logical :: pbcunwrap !< print unwrapped coordinates (keyword PBCUNWRAP)
   integer, allocatable :: type(:) !<atom type number for each atom in the system
   integer, allocatable :: pbcwrapindex(:,:) !< numbers of lattice vectors a, b, c by which bounds moved each atom back (wrap_index_shift turns them into a translation)
   real*8, allocatable, target :: x(:)  !<current x-coordinate for each atom in the system
   real*8, allocatable, target :: y(:)  !<current y-coordinate for each atom in the system
   real*8, allocatable, target :: z(:)  !<current z-coordinate for each atom in the system
   real*8, allocatable :: xwrite(:) !<x-coordinate to be printed (potentially unwrapped) for each atom in the system
   real*8, allocatable :: ywrite(:) !<y-coordinate to be printed (potentially unwrapped) for each atom in the system
   real*8, allocatable :: zwrite(:) !<z-coordinate to be printed (potentially unwrapped) for each atom in the system
   real*8, allocatable :: xold(:) !<last x-coordinate for each atom in the system
   real*8, allocatable :: yold(:) !<last y-coordinate for each atom in the system
   real*8, allocatable :: zold(:) !<last z-coordinate for each atom in the system
   save
end
