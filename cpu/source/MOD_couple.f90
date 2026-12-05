!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module couple  --  near-neighbor atom connectivity lists   ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file MOD_couple.f90
!> @brief Lists of the atoms 1-2 to 1-5 connected to each atom, and setup of
!> the scale factor arrays of the non-bonded kernels.
!
!> @brief Near-neighbor connectivity lists (atoms 1-2, 1-3, 1-4 and 1-5
!> connected to each atom) and the setup of the persistent scale factor
!> and marker arrays of the non-bonded kernels.
!>
!> n12 and i12 are ordinary arrays; the 1-3, 1-4 and 1-5 lists are MPI-3
!> shared memory windows (the win* handles).
!> @ingroup data
module couple
   use sizes
   implicit none
   integer :: maxn13 !<maximum number of atoms 1-3 connected to an atom
   integer :: maxn14 !<maximum number of atoms 1-4 connected to an atom
   integer :: maxn15 !<maximum number of atoms 1-5 connected to an atom
   parameter (maxn13=3*maxvalue)
   parameter (maxn14=3*maxvalue)
   parameter (maxn15=3*maxvalue)
   integer, allocatable :: n12(:) !<number of atoms directly bonded to each atom
   integer, allocatable :: i12(:,:) !<atom numbers of atoms 1-2 connected to each atom
   integer, pointer :: n13(:) !<number of atoms in a 1-3 relation to each atom
   integer, pointer :: i13(:,:) !<atom numbers of atoms 1-3 connected to each atom
   integer, pointer ::  n14(:) !<number of atoms in a 1-4 relation to each atom
   integer, pointer :: i14(:,:) !<atom numbers of atoms 1-4 connected to each atom
   integer, pointer :: n15(:) !<number of atoms in a 1-5 relation to each atom
   integer, pointer :: i15(:,:) !<atom numbers of atoms 1-5 connected to each atom
   integer :: winn13 !<window object corresponding to n13
   integer :: wini13 !<window object corresponding to i13
   integer :: winn14 !<window object corresponding to n14
   integer :: wini14 !<window object corresponding to i14
   integer :: winn15 !<window object corresponding to n15
   integer :: wini15 !<window object corresponding to i15
   save
contains
!
!> @brief Sets up a scale factor array over the n atoms at 1, unless it is
!> kept from a previous call.
!>
!> The non-bonded kernels scale the interactions of each atom with its
!> connected atoms through arrays over all the atoms: each atom sets the
!> factors of its neighbours and restores them after its interactions,
!> so the arrays are back to their initial value at the end of a call.
!> They are set up once and kept, instead of being allocated and filled
!> at every call (a pass over the whole system on every process).
!> @param[in,out] s scale factor array, (re)allocated to size n and set to
!>                  1 if it does not have that size yet
!> @param[in] n number of atoms
!> @ingroup nonbonded
   subroutine scale_setup(s,n)
   real*8, allocatable, intent(inout) :: s(:)
   integer, intent(in) :: n
   if (allocated(s)) then
      if (size(s).eq.n) return
      deallocate (s)
   end if
   allocate (s(n))
   s = 1.0d0
   end subroutine
!
!> @brief Sets up an integer marker array over the n atoms at 0, unless it
!> is kept from a previous call.
!>
!> Same scheme as scale_setup: the kernels restore the markers they set.
!> @param[in,out] m marker array, (re)allocated to size n and set to 0 if
!>                  it does not have that size yet
!> @param[in] n number of atoms
!> @ingroup nonbonded
   subroutine mark_setup(m,n)
   integer, allocatable, intent(inout) :: m(:)
   integer, intent(in) :: n
   if (allocated(m)) then
      if (size(m).eq.n) return
      deallocate (m)
   end if
   allocate (m(n))
   m = 0
   end subroutine
end
