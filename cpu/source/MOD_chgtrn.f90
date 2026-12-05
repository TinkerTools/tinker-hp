!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  module chgtrn  --  charge transfer for current structure  ##
!     ##                                                            ##
!     ################################################################
!
!> @file MOD_chgtrn.f90
!> @brief Charge transfer parameters of the current structure.
!
!> @brief Charge transfer: number of sites, charge and damping factor at each
!> multipole site.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup nonbonded
module chgtrn
   implicit none
   integer :: nct !<total number of charge transfer sites in the system
   integer :: winchgct !<window associated to chgct array
   integer :: windmpct !<window associated to dmpct array
   real*8, pointer :: chgct(:) !<charge for charge transfer at each multipole site
   real*8, pointer :: dmpct(:) !<charge transfer damping factor at each multipole site
   save
end
