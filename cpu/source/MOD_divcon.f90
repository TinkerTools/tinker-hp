!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################
!     ##  COPYRIGHT (C)  1992  by  Jay William Ponder  ##
!     ##              All Rights Reserved              ##
!     ###################################################
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module divcon  --  specifics of DC-JI/DIIS polarization solver  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_divcon.f90
!> @brief Blocks and matrices of the divide-and-conquer polarization solver.
!
!> @brief Blocks of polarizable sites, their clustering and the block
!> matrices (zmat) of the DC-JI/DIIS polarization solver, set by cluster.f90.
!> @ingroup polarization
module divcon
   implicit none
   integer :: maxdim !<3 times the largest number of atoms in a block
   integer :: km !<number of blocks
   integer :: zdim !<allocated size of zmat
   integer :: natprblk !<target number of atoms per block
   integer :: clsttype !<clustering algorithm (1 k-means, otherwise a dcx by dcy by dcz grid)
   integer :: dcx !<number of grid blocks along x (grid clustering)
   integer :: dcy !<number of grid blocks along y (grid clustering)
   integer :: dcz !<number of grid blocks along z (grid clustering)
   integer :: precomp !<rely on precomputation
   integer :: nocomdiis !<diis extrapolation without MPI communications
   integer, allocatable :: grplst(:) !<block of each atom
   integer, allocatable :: atmofst(:) !<rank of each atom in its block
   integer, allocatable :: kofst(:)  !<where each Zmat begins in the array
   integer, allocatable :: npergrp(:) !<number of atoms in each block
   integer, allocatable :: knblist(:) !<neighbor list indexing
   integer, allocatable :: point(:) !<neighbor list indexing
   integer, allocatable :: klst(:,:) !<local polarizable sites of each block
   real*8, allocatable :: zmat(:) !<Z matrix
   real*8, allocatable :: means(:,:) !<centers of the k-means blocks
   real*8, allocatable :: oldmeans(:,:) !<centers of the k-means blocks at the previous iteration
   save
end
