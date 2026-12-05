!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###########################################################################
!     ##                                                                       ##
!     ##  module tmatcache  --  cache of the dipole-dipole interaction matrix  ##
!     ##                                                                       ##
!     ###########################################################################
!
!
!> @file MOD_tmatcache.f90
!> @brief Cache of the direct space dipole-dipole matrix of the polarization solvers.
!
!> @brief Cache of the direct space dipole-dipole interaction matrix of the
!> polarization solvers: the T products of one energy or gradient evaluation
!> reuse the 3x3 blocks of the pairs instead of recomputing the damping
!> functions (see tmat_build and tmatxb in polstuff.f90), and the lists of
!> the sites exchanged with the neighbouring processes (pol_halo_setup).
!> @ingroup polarization
module tmatcache
   implicit none
   logical :: tmc_valid = .false. !<the cached blocks are those of the current evaluation
   integer :: tmc_npair = 0 !<number of cached pairs
   integer, allocatable :: tmc_i(:) !<local (poleloc) index of the first site of each pair
   integer, allocatable :: tmc_k(:) !<local (poleloc) index of the second site of each pair
   real*8, allocatable :: tmc_t(:,:) !<xx, xy, xz, yy, yz, zz of the block of each pair
   integer :: tmc_nprec = 0 !<number of cached pairs within usolvcut
                            !< (sparse PCG preconditioner)
   integer, allocatable :: tmc_pi(:) !<local (poleloc) index of the first site of these pairs
   integer, allocatable :: tmc_pk(:) !<local (poleloc) index of the second site of these pairs
   real*8, allocatable :: tmc_m(:,:) !<their blocks times the polarizabilities of the two sites
   logical :: tmc_halo = .false. !<the exchange lists below are those of the current evaluation
   integer, allocatable :: tmc_sndbeg(:) !<start in tmc_snd of the sites sent to p_send1(i)
   integer, allocatable :: tmc_snd(:) !<local (poleloc) indexes of the sites sent
                                      !< to the p_send1 processes
   integer, allocatable :: tmc_rcvbeg(:) !<start in tmc_rcv of the sites received from p_recep1(i)
   integer, allocatable :: tmc_rcv(:) !<poleloc indexes of the sites received
                                      !< from the p_recep1 processes
   logical, allocatable :: tmc_held(:) !<the local and received sites, whose dipoles are up to date
end module
