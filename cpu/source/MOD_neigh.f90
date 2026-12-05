!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module neigh  --  pairwise neighbor list indices and storage  ##
!     ##                                                                ##
!     ####################################################################
!
!> @file MOD_neigh.f90
!> @brief Pairwise neighbor lists, cell lists and list buffers.
!
!> @brief Pairwise neighbor lists of the nonbonded terms (full and short range),
!> the cells of the cell-list method and the squared list cutoffs including the
!> buffer, set in cutoffs.
!> @ingroup neighbors
module neigh
   implicit none
   integer :: ineigup !<number of time steps between each neighbor list update
   integer :: ncell_tot !<number of cells corresponding to the unit cell: cell-list method
   integer :: ncell_nl !<number of cells to be included for neighbor search, cell-list method
   integer :: ncella,ncellb,ncellc !<number of cells along each axis, cell-list method
   real*8 :: cellwa,cellwb,cellwc !<width of the cells across each axis, cell-list method
   integer, allocatable :: nvlst(:) !<number of sites in list for each vdw site
   integer, allocatable :: vlst(:,:) !<site numbers in neighbor list of each vdw site
   integer, allocatable :: nelst(:) !<number of sites in list for each electrostatic site
   integer, allocatable :: elst(:,:) !<site numbers in list of each electrostatic site
   integer, allocatable :: nshortvlst(:)!<number of sites in list for each short vdw site
   integer, allocatable :: shortvlst(:,:) !<site numbers in neighbor list of each short vdw site
   integer, allocatable :: ndlst(:) !<number of sites in list for each dispersion site
   integer, allocatable :: dlst(:,:) !<site numbers in neighbor list of each dispersion site
   integer, allocatable :: nshortdlst(:) !<number of sites in list for each short dispersion site
   integer, allocatable :: shortdlst(:,:) !< site numbers in neighbor list of each short dispersion
                                          !< site
   integer, allocatable :: nshortelst(:)!<number of sites in list for each short electrostatic site
   integer, allocatable :: shortelst(:,:) !<site numbers in list of each short electrostatic site
   integer, allocatable :: nclst(:) !<number of sites in list for each charge site
   integer, allocatable :: clst(:,:) !<site numbers in list of each charge site
   integer, allocatable :: nshortclst(:) !<number of sites in list for each short charge site
   integer, allocatable :: shortclst(:,:) !<site numbers in list of each short charge site
   integer, allocatable :: ineignl(:)!<global number of each atom in the local neighbor list region
   integer, allocatable :: neigcell(:,:) !<neighboring cells, cell-list method
   integer, allocatable :: numneigcell(:) !<number of neighboring cells, cell-list method
   integer, allocatable :: repartcell(:) !< index of the cell corresponding to each atom, cell-list
                                         !< method
   integer, allocatable :: cell_len(:) !<number of atoms in each cell, cell-list method
   integer, allocatable :: indcell(:) !<global number of the atoms, sorted by cell
   integer, allocatable :: bufbegcell(:) !<position in indcell of the first atom of each cell
   integer, allocatable :: lcell_nl(:) !< list of cells to be included for neighbor search, cell-
                                       !< list method
   real*8 :: lbuffer !<width of the neighbor list buffer region
   real*8 :: lbuf2 !<square of half the neighbor list buffer width
   real*8 :: vbuf2 !<square of vdw cutoff plus neighbor list buffer
   real*8 :: cbuf2 !<square of charge cutoff plus neighbor list buffer
   real*8 :: mbuf2 !<square of the largest of the multipole, repulsion and charge transfer
                    !< cutoffs plus neighbor list buffer
   real*8 :: torquebuf2 !<unused
   real*8 :: dbuf2 !<square of dispersion cutoff plus neighbor list buffer
   real*8 :: vshortbuf2 !<square of short range vdw cutoff plus neighbor list buffer
   real*8 :: cshortbuf2 !<square of short range charge cutoff plus neighbor list buffer
   real*8 :: mshortbuf2 !<square of the largest short range multipole, repulsion and charge
                    !< transfer cutoffs plus neighbor list buffer
   real*8 :: torqueshortbuf2 !<unused
   real*8 :: dshortbuf2 !<square of short range dispersion cutoff plus neighbor list buffer
   save
end
