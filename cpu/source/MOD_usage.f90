!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  module usage  --  atoms active during energy computation  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file MOD_usage.f90
!> @brief Atoms active during the energy computation.
!
!> @brief Number, list and flags of the active atoms.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup data
module usage
   implicit none
   integer :: nuse !<total number of active atoms in energy calculation
   integer :: winuse !<window object corresponding to use
   integer :: winiuse !<window object corresponding to iuse
   integer, pointer :: iuse(:) !<numbers of the atoms active in energy calculation
   logical, pointer :: use(:) !<true if an atom is active, false if inactive
   save
end
