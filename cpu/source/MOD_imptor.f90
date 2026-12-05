!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module imptor  --  improper torsions in the current structure  ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file MOD_imptor.f90
!> @brief Improper torsions of the current structure.
!
!> @brief Improper torsional angles: atoms and the amplitudes and phases of
!> their 1-, 2- and 3-fold terms.
!>
!> The pointer arrays are MPI-3 shared memory windows (the win* handles).
!> @ingroup bonded
module imptor
   implicit none
   integer :: nitors !<total number of improper torsional angles in the system
   integer :: nitorsloc !<local number of improper torsional angles
   integer :: winiitors !<window corresponding to iitors
   integer :: winnbimptor !<window corresponding to nbimptor
   integer :: winitors1 !<window corresponding to itors1
   integer :: winitors2 !<window corresponding to itors2
   integer :: winitors3 !<window corresponding to itors3
   integer, pointer :: iitors(:,:) !<numbers of the atoms in each improper torsional angle
   integer, pointer :: nbimptor(:) !<number of improper torsions before each atom
   real*8, pointer :: itors1(:,:) !<1-fold amplitude and phase for each improper torsion
   real*8, pointer :: itors2(:,:) !<2-fold amplitude and phase for each improper torsion
   real*8, pointer :: itors3(:,:) !<3-fold amplitude and phase for each improper torsion
   save
end
