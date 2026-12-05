!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine kopbend  --  out-of-plane bending parameters  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file kopbend.f90
!> @brief Out-of-plane bending parameter assignment (Tinker and MMFF).
!
!> @brief Assigns the force constants for out-of-plane bends at trigonal
!> centers via Wilson-Decius-Cross or Allinger angles; also processes any
!> new or changed parameter values.
!>
!> Reads the OPBEND keywords into kopb and opbn, marks in jopb the atom
!> classes using out-of-plane bending, and allocates the node shared
!> arrays (alloc_shared_opbend). With the MMFF94 force field kopbendm is
!> used instead. Otherwise, for each angle whose central atom has three
!> neighbors and a class in jopb, looks up the parameter by atom classes
!> (exact, then with wildcards) and fills nopbend, iopb, opbk and the
!> per-angle offsets nbopbend; for the other angles iang(4,.) is set to
!> the central atom. Sets abort when parameters are missing for an
!> active bend; turns off use_opbend if there are no out-of-plane bends.
!> @ingroup params
subroutine kopbend
   use angle
   use angpot
   use atmlst
   use atmtyp
   use couple
   use domdec
   use fields
   use inform
   use iounit
   use keys
   use kopbnd
   use opbend
   use potent
   use usage
   implicit none
   integer i,j,it
   integer ia,ib,ic,id
   integer ita,itb,itc,itd
   integer nopb,size
   integer next,number
   real*8 fopb
   logical header,done
   character*4 pa,pb,pc,pd
   character*4 zero4
   character*8 zero8
   character*16 blank,pt
   character*16 pt0,pt1
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kopbend '
   if (allocated(opbcnt)) deallocate (opbcnt)
!
!
   blank = '                '
   zero4 = '0000'
   zero8 = '00000000'
!
!
!     process keywords containing out-of-plane bend parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:7) .eq. 'OPBEND ') then
         ia = 0
         ib = 0
         ic = 0
         id = 0
         fopb = 0.0d0
         string = record(next:240)
         read (string,*,err=10,end=10)  ia,ib,ic,id,fopb
10       continue
         size = 4
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         call numeral (ic,pc,size)
         call numeral (id,pd,size)
         if (ic .le. id) then
            pt = pa//pb//pc//pd
         else
            pt = pa//pb//pd//pc
         end if
         if (.not. silent) then
            if (header) then
               header = .false.
               if (rank.eq.0) write (iout,20)
20             format (/,' Additional Out-of-Plane Bend',&
               &' Parameters :',&
               &//,5x,'Atom Classes',19x,'K(OPB)',/)
            end if
            if (rank.eq.0) write (iout,30)  ia,ib,ic,id,fopb
30          format (4x,4i4,10x,f12.3)
         end if
         size = 4
         do j = 1, maxnopb
            if (kopb(j).eq.blank .or. kopb(j).eq.pt) then
               kopb(j) = pt
               opbn(j) = fopb
               goto 50
            end if
         end do
         if (rank.eq.0) write (iout,40)
40       format (/,' KOPBEND --  Too many Out-of-Plane',&
         &' Angle Bending Parameters')
         abort = .true.
50       continue
      end if
   end do
!
!     determine the total number of forcefield parameters
!
   nopb = maxnopb
   do i = maxnopb, 1, -1
      if (kopb(i) .eq. blank)  nopb = i - 1
   end do
!
!     perform dynamic allocation of some local arrays
!
   if (allocated(jopb)) deallocate(jopb)
   allocate (jopb(maxclass))
!
!     make list of atom classes using out-of-plane bending
!
   do i = 1, maxclass
      jopb(i) = .false.
   end do
   do i = 1, maxnopb
      if (kopb(i) .eq. blank)  goto 60
      it = number(kopb(i)(5:8))
      jopb(it) = .true.
   end do
60 continue
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_opbend
!
!     allocate global pointers
!
   call alloc_shared_opbend
!
!     use special out-of-plane bend parameter assignment for MMFF
!
   if (forcefield .eq. 'MMFF94') then
      call kopbendm
      return
   end if
!
!     assign out-of-plane bending parameters for each angle
!
   nopbend = 0
   if (nopb .ne. 0) then
      header = .true.
      do i = 1, nangle
         ib = iang(2,i)
         nbopbend(i) = nopbend
         itb = class(ib)
         if (jopb(itb) .and. n12(ib).eq.3) then
            ia = iang(1,i)
            ita = class(ia)
            ic = iang(3,i)
            itc = class(ic)
            id = iang(4,i)
            itd = class(id)
            size = 4
            call numeral (ita,pa,size)
            call numeral (itb,pb,size)
            call numeral (itc,pc,size)
            call numeral (itd,pd,size)
            if (ita .le. itc) then
               pt = pd//pb//pa//pc
            else
               pt = pd//pb//pc//pa
            end if
            pt1 = pd//pb//zero8
            pt0 = zero4//pb//zero8
            done = .false.
            do j = 1, nopb
               if (kopb(j) .eq. pt) then
                  nopbend = nopbend + 1
                  iopb(nopbend) = i
                  opbk(nopbend) = opbn(j)
                  done = .true.
                  goto 70
               end if
            end do
            do j = 1, nopb
               if (kopb(j) .eq. pt1) then
                  nopbend = nopbend + 1
                  iopb(nopbend) = i
                  opbk(nopbend) = opbn(j)
                  done = .true.
                  goto 70
               end if
            end do
            do j = 1, nopb
               if (kopb(j) .eq. pt0) then
                  nopbend = nopbend + 1
                  iopb(nopbend) = i
                  opbk(nopbend) = opbn(j)
                  done = .true.
                  goto 70
               end if
            end do
70          continue
            if (use_opbend .and. .not.done) then
               if (use(ia) .or. use(ib) .or. use(ic) .or. use(id))&
               &abort = .true.
               if (header) then
                  header = .false.
                  if (rank.eq.0) write (iout,80)
80                format (/,' Undefined Out-of-Plane Bend',&
                  &' Parameters :',&
                  &//,' Type',24x,'Atom Names',24x,&
                  &'Atom Classes',/)
               end if
               if (rank.eq.0) write (iout,90)  id,name(id),ib,&
               &name(ib),ia,name(ia),&
               &ic,name(ic),itd,itb,ita,itc
90             format (' Angle-OP',3x,4(i6,'-',a3),5x,4i5)
            end if
         else
            iang(4,i) = ib
         end if
      end do
   end if
!
!     turn off the out-of-plane bending term if it is not used
!
   if (nopbend .eq. 0)  use_opbend = .false.
   return
end
!
!> @brief Builds the list of the out-of-plane bends of this process after
!> a domain decomposition update.
!>
!> Fills opbendglob and nopbendloc with the global indices of the
!> out-of-plane bends of the local angles (angleglob), repeating the
!> parameter lookup of kopbend the first time and caching the number of
!> bends per angle in opbcnt. With the MMFF94 force field
!> kopbendm_update is used instead.
!> @ingroup params
subroutine kopbend_update
   use angle
   use angpot
   use atmlst
   use atmtyp
   use couple
   use domdec
   use fields
   use inform
   use iounit
   use keys
   use kopbnd
   use opbend
   use potent
   use usage
   use angle, only: nangle
   implicit none
   integer q
   integer i,j,iangle
   integer ia,ib,ic,id
   integer ita,itb,itc,itd
   integer nopbendloc1,opbendcount
   integer nopb,size
   logical done
   character*4 pa,pb,pc,pd
   character*4 zero4
   character*8 zero8
   character*16 blank,pt
   character*16 pt0,pt1
!
   if (deb_Path) write(iout,*), 'kopbend_update '
!
!
   if (forcefield .eq. 'MMFF94') then
      call kopbendm_update
      return
   end if

   blank = '                '
   zero4 = '0000'
   zero8 = '00000000'

!
   nopb = maxnopb
   do i = maxnopb, 1, -1
      if (kopb(i) .eq. blank)  nopb = i - 1
   end do
!
   if (allocated(opbendglob)) deallocate (opbendglob)
   if (allocated(opbcnt)) then
      if (ubound(opbcnt,1).ne.nangle) deallocate (opbcnt)
   end if
   if (.not.allocated(opbcnt)) then
      allocate (opbcnt(nangle))
      opbcnt = -1
   end if
   allocate (opbendglob(nangleloc))
   nopbendloc = 0
   do i = 1, nangleloc
      iangle = angleglob(i)
      opbendcount = nbopbend(iangle)
      ib = iang(2,iangle)
      itb = class(ib)
      if (jopb(itb) .and. n12(ib).eq.3) then
         if (opbcnt(iangle).ge.0) then
            do q = 1, opbcnt(iangle)
               nopbendloc = nopbendloc + 1
               opbendglob(nopbendloc) = nbopbend(iangle) + q
            end do
            cycle
         end if
         ia = iang(1,iangle)
         ita = class(ia)
         ic = iang(3,iangle)
         itc = class(ic)
         id = iang(4,iangle)
         itd = class(id)
         size = 4
         call numeral (ita,pa,size)
         call numeral (itb,pb,size)
         call numeral (itc,pc,size)
         call numeral (itd,pd,size)
         if (ita .le. itc) then
            pt = pd//pb//pa//pc
         else
            pt = pd//pb//pc//pa
         end if
         pt1 = pd//pb//zero8
         pt0 = zero4//pb//zero8
         done = .false.
         nopbendloc1 = 0
         do j = 1, nopb
            if (kopb(j) .eq. pt) then
               nopbendloc = nopbendloc + 1
               nopbendloc1 = nopbendloc1 + 1
               opbendglob(nopbendloc) = opbendcount + nopbendloc1
               goto 100
            end if
         end do
         do j = 1, nopb
            if (kopb(j) .eq. pt1) then
               nopbendloc = nopbendloc + 1
               nopbendloc1 = nopbendloc1 + 1
               opbendglob(nopbendloc) = opbendcount + nopbendloc1
               goto 100
            end if
         end do
         do j = 1, nopb
            if (kopb(j) .eq. pt0) then
               nopbendloc = nopbendloc + 1
               nopbendloc1 = nopbendloc1 + 1
               opbendglob(nopbendloc) = opbendcount + nopbendloc1
               goto 100
            end if
         end do
100      continue
         opbcnt(iangle) = nopbendloc1
      else
         iang(4,iangle) = ib
      end if
   end do
   return
end
!
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine kopbendm  --  MMFF out-of-plane bend parameters  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @brief Assigns the force constants for out-of-plane bends according to
!> the Merck Molecular Force Field (MMFF).
!>
!> For each angle with four atoms, looks up the parameter through the
!> MMFF equivalence classes (eqclass, five levels), with a zero force
!> constant for some central atom classes or when nothing is found, and
!> fills nopbend, iopb, opbk and nbopbend. Turns off use_opbend if there
!> are no out-of-plane bends.
!> @ingroup params
subroutine kopbendm
   use angle
   use atmtyp
   use atmlst
   use atoms
   use kopbnd
   use merck
   use opbend
   use potent
   implicit none
   integer i,j,m
   integer nopb,size
   integer ia,ib,ic,id
   integer ita,itb,itc,itd
   integer itta,ittb
   integer ittc,ittd
   character*4 pa,pb,pc,pd
   character*16 blank,pt
!
!
!     determine the total number of forcefield parameters
!
   blank = '                '
   nopb = maxnopb
   do i = maxnopb, 1, -1
      if (kopb(i) .eq. blank)  nopb = i - 1
   end do
!
!     assign MMFF out-of-plane bending parameter values
!
   nopbend = 0
   if (nopb .ne. 0) then
      do i = 1, nangle
         ia = iang(1,i)
         ib = iang(2,i)
         ic = iang(3,i)
         id = iang(4,i)
         nbopbend(i) = nopbend
         if (min(ia,ib,ic,id) .gt. 0) then
            itta = type(ia)
            ittb = type(ib)
            ittc = type(ic)
            ittd = type(id)
            m = 0
10          continue
            m = m + 1
            if (m .eq. 1) then
               ita = eqclass(itta,1)
               itb = eqclass(ittb,1)
               itc = eqclass(ittc,1)
               itd = eqclass(ittd,1)
            else if (m .eq. 2) then
               ita = eqclass(itta,2)
               itb = eqclass(ittb,2)
               itc = eqclass(ittc,2)
               itd = eqclass(ittd,2)
            else if (m .eq. 3) then
               ita = eqclass(itta,3)
               itb = eqclass(ittb,2)
               itc = eqclass(ittc,3)
               itd = eqclass(ittd,3)
            else if (m .eq. 4) then
               ita = eqclass(itta,4)
               itb = eqclass(ittb,2)
               itc = eqclass(ittc,4)
               itd = eqclass(ittd,4)
            else if (m .eq. 5) then
               ita = eqclass(itta,5)
               itb = eqclass(ittb,2)
               itc = eqclass(ittc,5)
               itd = eqclass(ittd,5)
            end if
            if (m .gt. 5) then
               nopbend = nopbend + 1
               iopb(nopbend) = i
               opbk(nopbend) = 0.0d0
            else
               size = 4
               call numeral (ita,pa,size)
               call numeral (itb,pb,size)
               call numeral (itc,pc,size)
               call numeral (itd,pd,size)
               if (itd.le.ita .and. itd.le.itc) then
                  if (ita .le. itc) then
                     pt = pd//pb//pa//pc
                  else
                     pt = pd//pb//pc//pa
                  end if
               else if (ita.le.itc .and. ita.le.itd) then
                  if (itd .le. itc) then
                     pt = pa//pb//pd//pc
                  else
                     pt = pa//pb//pc//pd
                  end if
               else if (itc.le.ita .and. itc.le.itd) then
                  if (ita .le. itd) then
                     pt = pc//pb//pa//pd
                  else
                     pt = pc//pb//pd//pa
                  end if
               end if
               do j = 1, nopb
                  if (kopb(j) .eq. pt) then
                     nopbend = nopbend + 1
                     iopb(nopbend) = i
                     opbk(nopbend) = opbn(j)
                     goto 20
                  end if
               end do
               if (class(ib).eq.8 .or. class(ib).eq.17 .or.&
               &class(ib).eq.26 .or. class(ib).eq.43 .or.&
               &class(ib).eq.49 .or. class(ib).eq.73 .or.&
               &class(ib).eq.82) then
                  nopbend = nopbend + 1
                  iopb(nopbend) = i
                  opbk(nopbend) = 0.0d0
                  goto 20
               end if
               goto 10
20             continue
            end if
         end if
      end do
   end if
!
!     turn off the out-of-plane bending term if it is not used
!
   if (nopbend .eq. 0)  use_opbend = .false.
   return
end
!
!> @brief Builds the list of the MMFF out-of-plane bends of this process
!> after a domain decomposition update.
!>
!> Repeats the lookup of kopbendm for the local angles (angleglob) and
!> fills opbendglob and nopbendloc with the global indices of their
!> out-of-plane bends.
!> @ingroup params
subroutine kopbendm_update
   use angle
   use atmtyp
   use atmlst
   use atoms
   use kopbnd
   use merck
   use opbend
   use potent
   implicit none
   integer i,j,m
   integer nopb,size
   integer ia,ib,ic,id
   integer ita,itb,itc,itd
   integer iangle,nopbendloc1,opbendcount
   integer itta,ittb
   integer ittc,ittd
   character*4 pa,pb,pc,pd
   character*16 blank,pt
!
!     determine the total number of forcefield parameters
!
   blank = '                '
   nopb = maxnopb
   do i = maxnopb, 1, -1
      if (kopb(i) .eq. blank)  nopb = i - 1
   end do
!
   if (allocated(opbendglob)) deallocate (opbendglob)
   allocate (opbendglob(nangleloc))
   nopbendloc = 0
   do i = 1, nangleloc
      iangle = angleglob(i)
      opbendcount = nbopbend(iangle)
      ia = iang(1,iangle)
      ib = iang(2,iangle)
      ic = iang(3,iangle)
      id = iang(4,iangle)
      if (min(ia,ib,ic,id) .gt. 0) then
         itta = type(ia)
         ittb = type(ib)
         ittc = type(ic)
         ittd = type(id)
         m = 0
30       continue
         m = m + 1
         if (m .eq. 1) then
            ita = eqclass(itta,1)
            itb = eqclass(ittb,1)
            itc = eqclass(ittc,1)
            itd = eqclass(ittd,1)
         else if (m .eq. 2) then
            ita = eqclass(itta,2)
            itb = eqclass(ittb,2)
            itc = eqclass(ittc,2)
            itd = eqclass(ittd,2)
         else if (m .eq. 3) then
            ita = eqclass(itta,3)
            itb = eqclass(ittb,2)
            itc = eqclass(ittc,3)
            itd = eqclass(ittd,3)
         else if (m .eq. 4) then
            ita = eqclass(itta,4)
            itb = eqclass(ittb,2)
            itc = eqclass(ittc,4)
            itd = eqclass(ittd,4)
         else if (m .eq. 5) then
            ita = eqclass(itta,5)
            itb = eqclass(ittb,2)
            itc = eqclass(ittc,5)
            itd = eqclass(ittd,5)
         end if
         if (m .gt. 5) then
!
!     kopbendm gave this angle a term with a zero force constant
!
            nopbendloc = nopbendloc + 1
            opbendglob(nopbendloc) = opbendcount + 1
         else
            size = 4
            call numeral (ita,pa,size)
            call numeral (itb,pb,size)
            call numeral (itc,pc,size)
            call numeral (itd,pd,size)
            if (itd.le.ita .and. itd.le.itc) then
               if (ita .le. itc) then
                  pt = pd//pb//pa//pc
               else
                  pt = pd//pb//pc//pa
               end if
            else if (ita.le.itc .and. ita.le.itd) then
               if (itd .le. itc) then
                  pt = pa//pb//pd//pc
               else
                  pt = pa//pb//pc//pd
               end if
            else if (itc.le.ita .and. itc.le.itd) then
               if (ita .le. itd) then
                  pt = pc//pb//pa//pd
               else
                  pt = pc//pb//pd//pa
               end if
            end if
            nopbendloc1 = 0
            do j = 1, nopb
               if (kopb(j) .eq. pt) then
                  nopbendloc = nopbendloc + 1
                  nopbendloc1 = nopbendloc1 + 1
                  opbendglob(nopbendloc) = opbendcount + nopbendloc1
                  goto 40
               end if
            end do
            if (class(ib).eq.8 .or. class(ib).eq.17 .or.&
            &class(ib).eq.26 .or. class(ib).eq.43 .or.&
            &class(ib).eq.49 .or. class(ib).eq.73 .or.&
            &class(ib).eq.82) then
               nopbendloc = nopbendloc + 1
               nopbendloc1 = nopbendloc1 + 1
               opbendglob(nopbendloc) = opbendcount + nopbendloc1
               goto 40
            end if
            goto 30
40          continue
         end if
      end if
   end do
   return
end
!
!> @brief Frees the MPI shared memory windows of the out-of-plane bending
!> arrays opbk and iopb.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_opbend
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use opbend
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(opbk)) then
      CALL MPI_Win_shared_query(winopbk, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winopbk,ierr)
   end if
   if (associated(iopb)) then
      CALL MPI_Win_shared_query(winiopb, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winiopb,ierr)
   end if
   return
end
!
!> @brief Allocates the out-of-plane bending arrays opbk and iopb (size
!> nangle) as MPI shared memory windows of the node.
!>
!> The memory belongs to the node master (hostrank 0) and the other
!> processes of hostcomm point to it; collective over hostcomm.
!> @ingroup params
subroutine alloc_shared_opbend
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use angle
   use domdec
   use opbend
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
!     opbk
!
   arrayshape=(/nangle/)
   if (hostrank == 0) then
      windowsize = int(nangle,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winopbk, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winopbk, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,opbk,arrayshape)
!
!     iopb
!
   arrayshape=(/nangle/)
   if (hostrank == 0) then
      windowsize = int(nangle,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winiopb, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winiopb, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,iopb,arrayshape)
   return
end
