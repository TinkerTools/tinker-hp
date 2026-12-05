!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine boundspi  --  periodic boundaries for PIMD      ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file boundspi.f90
!> @brief Wrapping of the ring polymer molecules back into the periodic box.
!
!> @brief Finds the center of mass of the centroid of each molecule and
!> translates any stray molecule, with all its beads, back into the
!> periodic box.
!>
!> Path integral counterpart of bounds: the molecules joined into a
!> wrapping block (module wrapgroups) are translated together.
!> @param[in,out] polymer   ring polymer (centroid eigpos and bead positions pos)
!> @param[in]     ibead_beg first bead whose positions are translated
!> @param[in]     ibead_end last bead whose positions are translated
!> @ingroup nqe
subroutine boundspi(polymer,ibead_beg,ibead_end)
   use sizes
   use atmtyp
   use atoms
   use boxes
   use inform
   use iounit
   use molcul
   use beads
   use wrapgroups
   implicit none
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer, intent(in) :: ibead_beg,ibead_end
   integer i
   integer nlist
   integer, allocatable :: list(:)
!
   if (deb_Path) write(iout,*), 'boundspi '
!

!
   if (allocated(list)) deallocate(list)
   allocate (list(n))
!
   do i = 1, nmol
      call wrap_block_atoms(i,nlist,list)
      if (nlist.gt.0) call boundslistpi(polymer,ibead_beg,ibead_end,nlist,list)
   end do
   deallocate (list)

   return
end
!
!> @brief Finds the center of mass of the centroid of a list of atoms and
!> translates them, with their beads, back into the periodic box.
!>
!> The translation computed from the centroid (polymer eigpos(:,:,1),
!> see compute_wrap_shifts) is applied to the centroid and to the bead
!> positions ibead_beg to ibead_end; the box shifts are counted in
!> pbcwrapindex.
!> @param[in,out] polymer   ring polymer (centroid eigpos and bead positions pos)
!> @param[in]     ibead_beg first bead whose positions are translated
!> @param[in]     ibead_end last bead whose positions are translated
!> @param[in]     nlist     number of atoms in the list
!> @param[in]     list      global indices of the atoms
!> @ingroup nqe
subroutine boundslistpi(polymer,ibead_beg,ibead_end,nlist,list)
   use sizes
   use atmtyp
   use atoms
   use boxes
   use beads
   use inform
   use iounit
   implicit none
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer, intent(in) :: ibead_beg,ibead_end
   integer, intent(in) :: nlist,list(nlist)
   integer j,k,ibead
   real*8 weigh,weight
   real*8 xmid,ymid,zmid
   real*8 dx,dy,dz
   integer :: xshift,yshift,zshift
!
   if (deb_Path) write(iout,*), 'boundslistpi '
!
!
!
   xmid = 0.0d0
   ymid = 0.0d0
   zmid = 0.0d0
   weight = 0.0d0
   do j = 1, nlist
      k = list(j)
      weigh = mass(k)
      weight = weight + weigh
      xmid = xmid + polymer%eigpos(1,k,1)*weigh
      ymid = ymid + polymer%eigpos(2,k,1)*weigh
      zmid = zmid + polymer%eigpos(3,k,1)*weigh
   end do
   xmid = xmid / weight
   ymid = ymid / weight
   zmid = zmid / weight

   call compute_wrap_shifts(xmid,ymid,zmid,dx,dy,dz&
   &,xshift,yshift,zshift)
!
!     translate coordinates via offset from center of mass
!
   do j = 1, nlist
      k = list(j)
      polymer%eigpos(1,k,1) = polymer%eigpos(1,k,1) + dx
      polymer%eigpos(2,k,1) = polymer%eigpos(2,k,1) + dy
      polymer%eigpos(3,k,1) = polymer%eigpos(3,k,1) + dz
      pbcwrapindex(1,k) = pbcwrapindex(1,k) + xshift
      pbcwrapindex(2,k) = pbcwrapindex(2,k) + yshift
      pbcwrapindex(3,k) = pbcwrapindex(3,k) + zshift
   end do
   do ibead = ibead_beg,ibead_end
      do j=1,nlist
         k=list(j)
         polymer%pos(1,k,ibead) = polymer%pos(1,k,ibead) + dx
         polymer%pos(2,k,ibead) = polymer%pos(2,k,ibead) + dy
         polymer%pos(3,k,ibead) = polymer%pos(3,k,ibead) + dz
      enddo
   enddo
   return
end
