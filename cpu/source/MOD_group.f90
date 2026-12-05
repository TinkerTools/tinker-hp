!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module group  --  partitioning of system into atom groups  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file MOD_group.f90
!> @brief Partitioning of the system into atom groups and the polarization
!> of a group.
!
!> @brief Atom groups, the weights of the group-group interactions and the
!> numbering, induced dipoles and polarization energy and gradient of the
!> group whose polarization is computed alone (switch_group, epolar1_group).
!> @ingroup freeenergy
module group
   use sizes
   implicit none
   integer :: ngrp !<total number of atom groups in the system
   integer, allocatable :: kgrp(:) !<contiguous list of the atoms in each group
   integer, allocatable, target :: grplist(:) !<number of the group to which each atom belongs
   integer, allocatable :: igrp(:,:) !<first and last atom of each group in the list
   real*8, allocatable :: grpmass(:) !<total mass of all the atoms in each group
   real*8, allocatable :: wgrp(:,:) !<weight for each set of group-group interactions
   logical :: use_group !<flag to use partitioning of system into groups
   logical :: use_intra !<flag to include only intragroup interactions
   logical :: use_inter !<flag to include only intergroup interactions
   integer :: natgroup !<number of atoms involved in a group
   integer :: nlocatgroup !<number of local atoms involved in a group
   integer :: npolegroup !<number of multipoles involved in a group
   integer :: npolelocgroup !<number of local multipoles involved in a group
   integer, allocatable :: globglobgroup(:) !<global atom index of each atom of the group
   integer, allocatable :: loclocgroup(:) !<index in the group of each global atom
   integer, allocatable :: globgroup(:) !<group index of each local atom of the group
   integer, allocatable :: locgroup(:) !<global group - local group correspondance
   integer, allocatable :: poleglobgroup(:) !<local-global correspondance for the multipoles in the group frame
   integer, allocatable :: polelocgroup(:) !<global-local correspondance in the group frame
   integer, allocatable :: domlengroup(:) !<number of atoms in the group per domain
   integer, allocatable :: ipolegroup(:) !<group atom index of each multipole of the group
   integer, allocatable :: domlenpolegroup(:) !<number of multipoles in the group per domain
   integer, allocatable :: bufbegpolegroup(:) !<"bufbegpole" equivalent in the group frame
   integer, allocatable :: bufbeggroup(:) !<"bufbeg" equivalent in the group frame
   integer, allocatable :: pollistgroup(:) !<atoms-multipoles correspondance in the group frame
   real*8, allocatable :: depgroup(:,:) !<polarization energy derivatives associated to the group
   real*8, allocatable :: uindgroup(:,:) !<induced dipoles of the multipoles of the group
   real*8, allocatable :: uinpgroup(:,:) !<p-field induced dipoles (uinp) of the group
   real*8 :: vir_group(3,3) !<virial associated to the polarization energy of the group
   real*8 :: epgroup !<polarization energy associated to the group
   save
end
