!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################
!     ##  COPYRIGHT (C)  1993  by  Jay William Ponder  ##
!     ##              All Rights Reserved              ##
!     ###################################################
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine shakeup  --  setup of holonomic constraints  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file shakeup.f90
!> @brief Setup and domain distribution of the RATTLE holonomic constraints.
!
!> @brief Initializes any holonomic constraints for use with the RATTLE
!> algorithm during molecular dynamics.
!>
!> Reads the RATTLE-EPS tolerance (default 1e-6), the RATTLE keywords
!> (BONDS, ANGLES, DIATOMIC, TRIATOMIC, WATER, otherwise bonds to hydrogen)
!> and the RATTLE-DISTANCE keywords, fills irat, krat and nrat, removes the
!> duplicate constraints, flags the constraints that need the minimum
!> image (ratimage) and turns use_rattle off when there is no constraint.
!> @ingroup dynamics
subroutine shakeup
   use angle
   use atmlst
   use atmtyp
   use atoms
   use bond
   use bound
   use couple
   use domdec
   use freeze
   use inform
   use iounit
   use keys
   use math
   use molcul
   use potent
   use strbnd
   use usage
   implicit none
   integer i,j,k,m,nh
   integer ia,ib,ic
   integer ja,jb,jc
   integer ilist,next
   real*8 rab,rbc,rac
   real*8 cosine
   logical done
   character*9 rattyp
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'shakeup '
!
!
!     set defaults for constraints and convergence tolerance
!
   nrat = 0
   rateps = 0.000001d0
   use_rattle = .true.
!
!     perform dynamic allocation of some global arrays
!
!
!     to move to shared memory segments
!
   allocate (iratx(n))
   allocate (kratx(n))
   allocate (irat(2,n))
   allocate (krat(n))
!
!     process keywords containing holonomic constraint options
!
   do k = 1, nkey
      next = 1
      record = keyline(k)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:11) .eq. 'RATTLE-EPS ') then
         read (string,*,err=10,end=10)  rateps
      end if
10    continue
   end do
!
!     process keywords containing various constraint types
!
   do k = 1, nkey
      next = 1
      record = keyline(k)
      call upcase (record)
      call gettext (record,keyword,next)
      if (keyword(1:7) .eq. 'RATTLE ') then
         call getword (record,rattyp,next)
!
!     constrain all bond lengths at their ideal values
!
         if (rattyp(1:5) .eq. 'BONDS') then
            do i = 1, nbond
               ia = ibnd(1,i)
               ib = ibnd(2,i)
               if (use(ia) .or. use(ib)) then
                  call addrat (ia,ib,bl(i))
               end if
            end do
!
!     constrain bonds and independent angles at ideal values
!
         else if (rattyp(1:6) .eq. 'ANGLES') then
            do i = 1, nbond
               ia = ibnd(1,i)
               ib = ibnd(2,i)
               if (use(ia) .or. use(ib)) then
                  call addrat (ia,ib,bl(i))
               end if
            end do
            do i = 1, n
               if (n12(i) .gt. 1) then
                  do j = 1, 2*n12(i)-3
                     ilist = anglist(j,i)
                     ia = iang(1,ilist)
                     ib = iang(2,ilist)
                     ic = iang(3,ilist)
                     if (use(ia) .or. use(ib) .or. use(ic)) then
                        do m = 1, n12(ib)
                           if (i12(m,ib) .eq. ia) then
                              rab = bl(bndlist(m,ib))
                           else if (i12(m,ib) .eq. ic) then
                              rbc = bl(bndlist(m,ib))
                           end if
                        end do
                        cosine = cos(anat(ilist)/radian)
                        rac = sqrt(rab*rab+rbc*rbc&
                        &-2.0d0*rab*rbc*cosine)
                        call addrat (ia,ic,rac)
                        call chkangle (ia,ib,ic)
                     end if
                  end do
               end if
            end do
!
!     fix bond length in diatomics to give a rigid molecule
!
         else if (rattyp(1:8) .eq. 'DIATOMIC') then
            do i = 1, nbond
               ia = ibnd(1,i)
               ib = ibnd(2,i)
               if (n12(ia).eq.1 .and. n12(ib).eq.1) then
                  if (use(ia) .or. use(ib)) then
                     call addrat (ia,ib,bl(i))
                  end if
               end if
            end do
!
!     fix bonds and angle in triatomics to give a rigid molecule
!
         else if (rattyp(1:9) .eq. 'TRIATOMIC') then
            do i = 1, nangle
               ia = iang(1,i)
               ib = iang(2,i)
               ic = iang(3,i)
               if (n12(ia)+n12(ib)+n12(ic) .eq. 4) then
                  rab = bl(bndlist(1,ia))
                  rbc = bl(bndlist(1,ic))
                  cosine = cos(anat(i)/radian)
                  rac = sqrt(rab**2+rbc**2-2.0d0*rab*rbc*cosine)
                  if (use(ia) .or. use(ib)) then
                     call addrat (ia,ib,rab)
                  end if
                  if (use(ib) .or. use(ic)) then
                     call addrat (ib,ic,rbc)
                  end if
                  if (use(ia) .or. use(ib) .or. use(ic)) then
                     call addrat (ia,ic,rac)
                  end if
               end if
            end do
!
!     fix bonds and angles of each water to give a rigid molecule
!
         else if (rattyp(1:5) .eq. 'WATER') then
            do i = 1, n
               nh = 0
               if (atomic(i) .eq. 8) then
                  do j = 1, n12(i)
                     if (atomic(i12(j,i)) .eq. 1)  nh = nh + 1
                  end do
               end if
               if (nh .ge. 2) then
                  do j = 1, n12(i)
                     ilist = bndlist(j,i)
                     ia = ibnd(1,ilist)
                     ib = ibnd(2,ilist)
                     ja = atomic(ia)
                     jb = atomic(ib)
                     if (use(ia) .or. use(ib)) then
                        if (ja.eq.1 .or. jb.eq.1) then
                           call addrat (ia,ib,bl(ilist))
                        end if
                     end if
                  end do
                  do j = 1, 2*n12(i)-3
                     ilist = anglist(j,i)
                     ia = iang(1,ilist)
                     ib = iang(2,ilist)
                     ic = iang(3,ilist)
                     ja = atomic(ia)
                     jc = atomic(ic)
                     if (use(ia) .or. use(ib) .or. use(ic)) then
                        if (ja.eq.1 .and. jc.eq.1) then
                           do m = 1, n12(ib)
                              if (i12(m,ib) .eq. ia) then
                                 rab = bl(bndlist(m,ib))
                              else if (i12(m,ib) .eq. ic) then
                                 rbc = bl(bndlist(m,ib))
                              end if
                           end do
                           cosine = cos(anat(ilist)/radian)
                           rac = sqrt(rab*rab+rbc*rbc&
                           &-2.0d0*rab*rbc*cosine)
                           call addrat (ia,ic,rac)
                           call chkangle (ia,ib,ic)
                        end if
                     end if
                  end do
               end if
            end do
!
!     fix all bonds to hydrogen atoms at their ideal length
!
         else
            do i = 1, nbond
               ia = ibnd(1,i)
               ib = ibnd(2,i)
               if (atomic(ia).eq.1 .or. atomic(ib).eq.1) then
                  if (use(ia) .or. use(ib)) then
                     call addrat (ia,ib,bl(i))
                  end if
               end if
            end do
         end if
      end if
   end do
!
!     process keywords containing specific distance constraints
!
   do k = 1, nkey
      next = 1
      record = keyline(k)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:16) .eq. 'RATTLE-DISTANCE ') then
         call getnumb (record,ia,next)
         call getnumb (record,ib,next)
         rab = 0.0d0
         string = record(next:240)
         read (string,*,err=20,end=20)  rab
20       continue
         if (rab .eq. 0.0d0) then
            do i = 1, n12(ia)
               if (i12(i,ia) .eq. ib) then
                  rab = bl(bndlist(i,ia))
               end if
            end do
         end if
         if (rab .eq. 0.0d0) then
            rab = sqrt((x(ia)-x(ib))**2 + (y(ia)-y(ib))**2&
            &+ (z(ia)-z(ib))**2)
         end if
         done = .false.
         do j = 1, nrat
            ja = irat(1,j)
            jb = irat(2,j)
            if ((ia.eq.ja .and. ib.eq.jb) .or.&
            &(ia.eq.jb .and. ib.eq.ja)) then
               done = .true.
               krat(j) = rab
            end if
         end do
         if (.not. done) then
            call addrat (ia,ib,rab)
         end if
      end if
   end do
!
!     find and remove any duplicate distance constraints
!
   do i = 1, nrat-1
      ia = irat(1,i)
      ib = irat(2,i)
      do j = i+1, nrat
         ja = irat(1,j)
         jb = irat(2,j)
         if ((ia.eq.ja .and. ib.eq.jb) .or.&
         &(ia.eq.jb .and. ib.eq.ja))  krat(j) = -1.0d0
      end do
   end do
   k = nrat
   do i = k, 1, -1
      if (krat(i) .lt. 0.0d0) then
         do j = i, k-1
            irat(1,j) = irat(1,j+1)
            irat(2,j) = irat(2,j+1)
            krat(j) = krat(j+1)
         end do
         nrat = nrat - 1
      end if
   end do
!
!     set flag to apply minimum image to intermolecular constraints
!
   allocate (ratimage(max(nrat,1)))
   do i = 1, nrat
      ia = irat(1,i)
      ib = irat(2,i)
      if (use_bounds .and. (molcule(ia).ne.molcule(ib))) then
         ratimage(i) = .true.
      else if (use_polymer) then
         ratimage(i) = .true.
      else
         ratimage(i) = .false.
      end if
   end do
!
!     if no holonomic constraints are present, turn off their use
!
   if (nrat.eq.0 )  use_rattle = .false.
!
   return
contains
!
!> @brief Appends the distance constraint between atoms ka and kb to irat
!> and krat, doubling the size of the arrays when they are full (there can
!> be more constraints than atoms, e.g. with RATTLE ANGLES).
!> @param[in] ka first atom of the constraint
!> @param[in] kb second atom of the constraint
!> @param[in] dist constrained distance (Angstrom)
!> @ingroup dynamics
subroutine addrat (ka,kb,dist)
   integer, intent(in) :: ka,kb
   real*8, intent(in) :: dist
   integer, pointer :: itmp(:,:)
   real*8, pointer :: ktmp(:)
   if (nrat .ge. size(krat)) then
      allocate (itmp(2,2*size(krat)))
      allocate (ktmp(2*size(krat)))
      itmp(:,1:nrat) = irat(:,1:nrat)
      ktmp(1:nrat) = krat(1:nrat)
      deallocate (irat)
      deallocate (krat)
      irat => itmp
      krat => ktmp
   end if
   nrat = nrat + 1
   irat(1,nrat) = ka
   irat(2,nrat) = kb
   krat(nrat) = dist
end subroutine addrat
end
!
!> @brief Updates the list of the constraints handled by the current process
!> (ratglob, nratloc).
!>
!> The constraints that share atoms (directly or through other constraints)
!> form a cluster, which one process solves as a whole: the process that owns
!> (repart) the hub of the cluster, its atom with the most constraints (the
!> lowest global index among ties). Every atom has exactly one owner, so every
!> constraint is solved once, and the other atoms of the cluster are usually
!> one constraint away from the hub. rattle and rattle2 stop with an error if
!> an atom of a local constraint is not in the halo of a neighboring process
!> (initmpirattle). Stops with an error if a constraint involves atoms of two
!> different molecules.
!> @ingroup dynamics
subroutine shakeup_update
   use atmlst
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use molcul
   implicit none
   integer i,k
   integer ia,ib,ra,rb
   integer, allocatable :: ratroot(:),ratdeg(:),rathub(:)
!
   if (deb_Path) write(iout,*), 'shakeup_update '
!
!
!     get local constraints
!
   if (allocated(ratglob)) deallocate(ratglob)
   allocate (ratglob(nrat))
   nratloc = 0
!
   do i = 1, nrat
      ia = irat(1,i)
      ib = irat(2,i)
      if (molcule(ia).ne.molcule(ib)) then
         write(*,*) 'RATTLE only compatible with constrains involving&
         &    atoms inside the same molecule'
         call fatal
      end if
   end do
   if (nrat.eq.0) return
!
!     clusters of constraints (union-find on the constrained atoms, whose
!     root is the lowest global index) and number of constraints per atom
!
   allocate (ratroot(n),ratdeg(n),rathub(n))
   do i = 1, nrat
      ia = irat(1,i)
      ib = irat(2,i)
      ratroot(ia) = ia
      ratroot(ib) = ib
      ratdeg(ia) = 0
      ratdeg(ib) = 0
   end do
   do i = 1, nrat
      ia = irat(1,i)
      ib = irat(2,i)
      ratdeg(ia) = ratdeg(ia) + 1
      ratdeg(ib) = ratdeg(ib) + 1
      ra = ratfind(ia)
      rb = ratfind(ib)
      if (ra.ne.rb) ratroot(max(ra,rb)) = min(ra,rb)
   end do
!
!     hub of each cluster: the atom with the most constraints, the lowest
!     global index among ties (the same on every process)
!
   do i = 1, nrat
      rathub(ratfind(irat(1,i))) = n + 1
   end do
   do i = 1, nrat
      do k = 1, 2
         ia = irat(k,i)
         ra = ratfind(ia)
         ib = rathub(ra)
         if (ib.gt.n) then
            rathub(ra) = ia
         else if (ratdeg(ia).gt.ratdeg(ib) .or.&
         &(ratdeg(ia).eq.ratdeg(ib) .and. ia.lt.ib)) then
            rathub(ra) = ia
         end if
      end do
   end do
!
!     constraint treated by the owner of the hub of its cluster
!
   do i = 1, nrat
      if (repart(rathub(ratfind(irat(1,i)))).eq.rank) then
         nratloc = nratloc + 1
         ratglob(nratloc) = i
      end if
   end do
   deallocate (ratroot,ratdeg,rathub)
!
   return
contains
!
!> @brief Root of the cluster of a constrained atom (with path halving).
!> @param[in] k global index of the atom
!> @return global index of the root of its cluster
!> @ingroup dynamics
   integer function ratfind(k)
      integer, intent(in) :: k
      integer j
      j = k
      do while (ratroot(j).ne.j)
         ratroot(j) = ratroot(ratroot(j))
         j = ratroot(j)
      end do
      ratfind = j
   end function ratfind
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine chkangle  --  eliminate redundant constraints  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Tests angles to be constrained for their presence in small rings
!> and removes constraints that are redundant.
!>
!> All internal angles of 3-membered rings, two of 4-membered rings and
!> one of 5-membered rings are redundant; a redundant constraint, the last
!> one added, is dropped by decrementing nrat.
!>
!> Note this version correctly handles isolated small rings, but should
!> remove one additional redundant constraint for each ring fusion.
!> @param[in] ia first atom of the angle
!> @param[in] ib central atom of the angle
!> @param[in] ic third atom of the angle
!> @ingroup dynamics
subroutine chkangle (ia,ib,ic)
   use couple
   use freeze
   use ring
   implicit none
   integer i,j,k
   integer ia,ib,ic
   integer id,ie,imin
   logical remove
!
!
!     all internal angles of 3-membered rings are redundant
!
   remove = .false.
   if (nring3 .ne. 0) then
      do i = 1, n12(ia)
         j = i12(i,ia)
         if (j .eq. ic)  remove = .true.
      end do
   end if
!
!     for 4-membered rings, two internal angles are redundant
!
   if (nring4 .ne. 0) then
      do i = 1, n12(ia)
         id = i12(i,ia)
         if (id .ne. ib) then
            do j = 1, n12(id)
               k = i12(j,id)
               if (k .eq. ic) then
                  imin = min(ia,ib,ic,id)
                  if (ib .eq. imin)  remove = .true.
                  if (id .eq. imin)  remove = .true.
               end if
            end do
         end if
      end do
   end if
!
!     for 5-membered rings, one internal angle is redundant
!
   if (nring5 .ne. 0) then
      do i = 1, n12(ia)
         id = i12(i,ia)
         if (id.ne.ib .and. id.ne.ic) then
            do j = 1, n12(ic)
               ie = i12(j,ic)
               if (ie.ne.ib .and. ie.ne.ia) then
                  do k = 1, n12(id)
                     if (i12(k,id) .eq. ie) then
                        imin = min(ia,ib,ic,id,ie)
                        if (ib .eq. imin)  remove = .true.
                     end if
                  end do
               end if
            end do
         end if
      end do
   end if
!
!     remove the constraint from the list if it is redundant
!
   if (remove)  nrat = nrat - 1
   return
end
!
!> @brief Deallocates the shared memory windows of the RATTLE parameter
!> arrays (iratx, kratx, irat, krat, ratimage).
!> @ingroup dynamics
subroutine dealloc_shared_shake
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use freeze
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(iratx)) then
      CALL MPI_Win_shared_query(winiratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winiratx,ierr)
   end if
   if (associated(kratx)) then
      CALL MPI_Win_shared_query(winkratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkratx,ierr)
   end if
   if (associated(irat)) then
      CALL MPI_Win_shared_query(winirat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winirat,ierr)
   end if
   if (associated(krat)) then
      CALL MPI_Win_shared_query(winkrat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkrat,ierr)
   end if
   if (associated(ratimage)) then
      CALL MPI_Win_shared_query(winratimage, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winratimage,ierr)
   end if
   return
end
!
!> @brief Allocates the RATTLE parameter arrays (iratx, kratx, irat, krat,
!> ratimage) in MPI shared memory windows of the node.
!>
!> Any previous windows are freed first; the memory is owned by the host
!> rank 0 and the other ranks of the node query it.
!> @ingroup dynamics
subroutine alloc_shared_shake
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atoms
   use domdec
   use freeze
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1),arrayshape2(2)
!
   if (associated(iratx)) then
      CALL MPI_Win_shared_query(winiratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winiratx,ierr)
   end if
   if (associated(kratx)) then
      CALL MPI_Win_shared_query(winkratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkratx,ierr)
   end if
   if (associated(irat)) then
      CALL MPI_Win_shared_query(winirat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winirat,ierr)
   end if
   if (associated(krat)) then
      CALL MPI_Win_shared_query(winkrat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkrat,ierr)
   end if
   if (associated(ratimage)) then
      CALL MPI_Win_shared_query(winratimage, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winratimage,ierr)
   end if
!
!     iratx
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winiratx, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winiratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,iratx,arrayshape)
!
!     kratx
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winkratx, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winkratx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,kratx,arrayshape)
!
!     irat
!
   arrayshape2=(/2,n/)
   if (hostrank == 0) then
      windowsize = int(2*n,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winirat, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winirat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,irat,arrayshape2)
!
!    krat
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winkrat, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winkrat, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,krat,arrayshape)
!
!     ratimage
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winratimage, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winratimage, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ratimage,arrayshape)
   return
end
