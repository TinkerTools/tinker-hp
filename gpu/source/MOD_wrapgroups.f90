!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module wrapgroups  --  molecules wrapped together by bounds ##
!     ##                                                              ##
!     ##################################################################
!
!> @file MOD_wrapgroups.f90
!> @brief Blocks of molecules that bounds wraps back into the box as one unit.
!
!> @brief Partition of the molecules into wrapping blocks.
!>
!> bounds and boundspi wrap each molecule on its own, except the molecules
!> joined into a block, which they translate together so that an atom group
!> spanning several molecules is never split by the wrapping. Molecules are
!> joined by the WRAP-TOGETHER keyword and by the Colvars proxy, for the atom
!> groups that need whole coordinates (fitted or rotation-based CVs).
!>
!> The blocks form a union-find forest (wrap_root, the root being the lowest
!> molecule of the block) and each block is also a circular list of its
!> molecules (wrap_next). Both arrays stay unallocated until a first join:
!> every molecule is then a block of its own.
!> @ingroup dynamics
module wrapgroups
   implicit none
   integer, allocatable :: wrap_root(:) !<parent of each molecule in the union-find forest, itself for the root of a block
   integer, allocatable :: wrap_next(:) !<next molecule of the same block (circular list)
   save
contains
!
!> @brief Joins the molecules of a list of atoms into one wrapping block.
!>
!> Merges the blocks of every molecule holding an atom of the list. A list
!> within one molecule changes nothing, so that the blocks stay unallocated
!> until two molecules are joined. Must be called after molecule (nmol,
!> molcule).
!> @param[in] nlist number of atoms
!> @param[in] list  global indices of the atoms
   subroutine wrap_join(nlist,list)
      use molcul, only: nmol,molcule
      implicit none
      integer, intent(in) :: nlist,list(nlist)
      integer i,ra,rb,tmp
      if (nlist.lt.2) return
      if (all(molcule(list(2:nlist)).eq.molcule(list(1)))) return
      if (.not.allocated(wrap_root)) then
         allocate (wrap_root(nmol),wrap_next(nmol))
         do i = 1, nmol
            wrap_root(i) = i
            wrap_next(i) = i
         end do
      end if
      ra = wrap_find(molcule(list(1)))
      do i = 2, nlist
         rb = wrap_find(molcule(list(i)))
         if (rb.eq.ra) cycle
!
!     swapping the successors of the two roots merges the two circular lists
!
         tmp = wrap_next(ra)
         wrap_next(ra) = wrap_next(rb)
         wrap_next(rb) = tmp
         if (rb.lt.ra) then
            wrap_root(ra) = rb
            ra = rb
         else
            wrap_root(rb) = ra
         end if
      end do
   end subroutine wrap_join
!
!> @brief Root of the block of a molecule, with path halving.
!> @param[in] mol molecule index
!> @return lowest molecule of the block
   integer function wrap_find(mol)
      implicit none
      integer, intent(in) :: mol
      integer m
      m = mol
      do while (wrap_root(m).ne.m)
         wrap_root(m) = wrap_root(wrap_root(m))
         m = wrap_root(m)
      end do
      wrap_find = m
   end function wrap_find
!
!> @brief Atoms of the wrapping block led by a molecule.
!>
!> Returns all the atoms of the block when mol is its root (its lowest
!> molecule, or any molecule when no block was formed), none otherwise,
!> so that a loop over the molecules visits every block once.
!> @param[in]  mol   molecule index
!> @param[out] nlist number of atoms returned, 0 when mol is not a root
!> @param[out] list  global indices of the atoms (size n)
   subroutine wrap_block_atoms(mol,nlist,list)
      use molcul, only: imol,kmol
      implicit none
      integer, intent(in) :: mol
      integer, intent(out) :: nlist,list(*)
      integer j,m
      nlist = 0
      if (allocated(wrap_root)) then
         if (wrap_root(mol).ne.mol) return
      end if
      m = mol
      do
         do j = imol(1,m), imol(2,m)
            nlist = nlist + 1
            list(nlist) = kmol(j)
         end do
         if (.not.allocated(wrap_next)) exit
         m = wrap_next(m)
         if (m.eq.mol) exit
      end do
   end subroutine wrap_block_atoms
!
!> @brief Joins into one block the molecules of the atoms of a
!> WRAP-TOGETHER keyword.
!>
!> The atoms follow the Tinker list convention: positive numbers are
!> atoms, a negative number followed by a positive one is a range. Up to
!> 40 numbers per line; use several lines sharing an atom (or a molecule)
!> to build larger blocks. An empty list, a value that is not an integer
!> or a range out of 1..n stops the run.
!> @param[in] string text of the keyword line after the keyword
   subroutine wrap_join_keyword(string)
      use atoms, only: n
      use domdec, only: ranktot
      use iounit, only: iout
      implicit none
      character*(*), intent(in) :: string
      integer, parameter :: MaxList = 40
      integer k,j,nlist,nrange,ios
      integer vals(MaxList),first(MaxList),last(MaxList)
      logical is_valid
      integer, allocatable :: list(:)
      vals = 0
!
!     a short line ends the read early (end of record, ios < 0): the rest
!     stays 0; ios > 0 is a value that is not an integer
!
      read (string,*,iostat=ios) (vals(k),k=1,MaxList)
      is_valid = ios.le.0
      nrange = 0
      nlist = 0
      k = 1
      do while (k.le.MaxList .and. is_valid)
         if (vals(k).eq.0) exit
         nrange = nrange + 1
         if (vals(k).gt.0) then
            first(nrange) = vals(k)
            last(nrange) = vals(k)
            k = k + 1
         else if (k.lt.MaxList) then
            first(nrange) = -vals(k)
            last(nrange) = vals(k+1)
            k = k + 2
         else
            is_valid = .false.
            exit
         end if
         is_valid = first(nrange).ge.1 .and. last(nrange).le.n .and.&
            &last(nrange).ge.first(nrange)
         nlist = nlist + last(nrange) - first(nrange) + 1
      end do
      if (nrange.eq.0) is_valid = .false.
      if (.not.is_valid) then
         if (ranktot.eq.0) write (iout,'(/," WRAP-TOGETHER  --  Invalid",&
            &" atom list: ",a)') trim(string)
         call fatal
      end if
      allocate (list(nlist))
      nlist = 0
      do k = 1, nrange
         do j = first(k), last(k)
            nlist = nlist + 1
            list(nlist) = j
         end do
      end do
      call wrap_join(nlist,list)
      deallocate (list)
   end subroutine wrap_join_keyword
!
!> @brief Copies the wrapping blocks of rank 0 of a communicator to its
!> other ranks.
!>
!> Collective over comm. Needed where ranks other than the one that set
!> up Colvars call boundspi.
!> @param[in] comm MPI communicator
   subroutine wrap_bcast(comm)
      use molcul, only: nmol
      use mpi
      implicit none
      integer, intent(in) :: comm
      logical has_blocks
      integer ierr
      has_blocks = allocated(wrap_root)
      call MPI_BCAST(has_blocks,1,MPI_LOGICAL,0,comm,ierr)
      if (.not.has_blocks) return
      if (.not.allocated(wrap_root)) allocate (wrap_root(nmol),wrap_next(nmol))
      call MPI_BCAST(wrap_root,nmol,MPI_INT,0,comm,ierr)
      call MPI_BCAST(wrap_next,nmol,MPI_INT,0,comm,ierr)
   end subroutine wrap_bcast
end module wrapgroups
