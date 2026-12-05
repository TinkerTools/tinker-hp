!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module chgpen  --  charge penetration in current structure  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_chgpen.f90
!> @brief Charge penetration parameters of the multipole sites.
!
!> @brief Charge penetration: core and valence electrons and damping
!> coefficient at each multipole site.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup nonbonded
module chgpen
   implicit none
   integer :: ncp  !<total number of charge penetration sites in system
   integer :: winpcore !<window corresponding to pcore array
   integer :: winpval !<window corresponding to pval array
   integer :: winpval0 !<window corresponding to pval0
   integer :: winpalpha !<window corresponding to palpha array
   real*8, pointer :: pcore(:) !<number of core electrons at each multipole site
   real*8, pointer :: pval(:) !<number of valence electrons at each multipole site
   real*8, pointer :: pval0(:) !<valence electrons of each multipole site before charge flux
   real*8, pointer :: palpha(:) !<charge penetration damping at each multipole site
   save
end
