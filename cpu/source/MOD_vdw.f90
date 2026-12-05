!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module vdw  --  van der Waals parameters for current structure  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_vdw.f90
!> @brief Global data of the van der Waals term: active sites, types and pair parameters.
!
!> @brief Van der Waals sites, their types or classes and the pair parameters
!> (minimum energy distance and well depth) for the current structure.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles),
!> filled by kvdw.
!> @ingroup nonbonded
module vdw
   implicit none
   integer :: nvdw !< total number of van der Waals active sites in the system
   integer :: nvt !< number of distinct vdw types or classes in the system
   integer :: nvdwloc !< number of van der Waals sites on the local domain
   integer :: nvdwbloc !< number of van der Waals sites on the local domain and its neighbors
   integer :: nvdwlocnl!< number of van der Waals sites in the local neighbor list region
   integer :: winjvdw !< window object corresponding to jvdw
   integer :: winivdw !< window object corresponding to ivdw
   integer :: winired !< window object corresponding to ired
   integer :: winivt !< window object corresponding to ivt
   integer :: winjvt !< window object corresponding to jvt
   integer :: winnbvdw !< window object corresponding to nbvdw
   integer, pointer :: jvdw(:) !< type or class index into vdw parameters for each atom
   integer, pointer :: ivdw(:) !< number of the atom for each van der Waals active site
   integer, pointer :: ired(:) !< attached atom from which reduction factor is applied
   integer, pointer :: ivt(:) !< type/class index for each distinct vdw type or class
   integer, pointer :: jvt(:) !< frequency of each vdw type or class in the system
   integer, pointer :: nbvdw(:) !< number of vdw sites before each atom (global numbering)
   integer :: winradmin !< window object corresponding to radmin
   integer :: winepsilon !< window object corresponding to epsilon
   integer :: winradmin4 !< window object corresponding to radmin4
   integer :: winepsilon4 !< window object corresponding to epsilon4
   integer :: winkred !< window object corresponding to kred
   integer :: nvdwblocloop !< unused
   integer, allocatable :: vdwlocnl(:) !< index in the neighbor list numbering of each global vdw site
   real*8, pointer :: radmin(:,:) !< minimum energy distance for each atom class pair
   real*8, pointer :: epsilon(:,:) !< well depth parameter for each atom class pair
   real*8, pointer :: radmin4(:,:) !< minimum energy distance for 1-4 interaction pairs
   real*8, pointer :: epsilon4(:,:) !< well depth parameter for 1-4 interaction pairs
   real*8, pointer :: kred(:) !< value of reduction factor parameter for each atom
   logical :: vcorrok = .false. !< the long range correction tables (evcorr_table) are up to date
   character*11 :: vcorrmode !< switching mode (see switch) of the long range correction tables
   real*8 :: vcorrcut !< taper start (cut) of the long range correction tables
   real*8 :: vcorroff !< cutoff (off) of the long range correction tables
   integer, allocatable :: vcorrmvt(:) !< number of mutated atoms of each distinct vdw type or class (rank 0)
   real*8, allocatable :: vcorretot(:) !< long range energy integral of each pair of distinct types, i<=k by rows (rank 0)
   real*8, allocatable :: vcorrvtot(:) !< long range virial integral of each pair of distinct types, i<=k by rows (rank 0)
   save
end
