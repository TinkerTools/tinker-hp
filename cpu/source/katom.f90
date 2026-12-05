!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ############################################################
!     ##                                                        ##
!     ##  subroutine katom  --  atom type parameter assignment  ##
!     ##                                                        ##
!     ############################################################
!
!
!> @file katom.f90
!> @brief Atom type parameter assignment and shared memory of the per-atom arrays.
!
!> @brief Assigns the atom type definitions to each atom of the structure and
!> processes any new or changed ATOM keyword values.
!>
!> Fills class, atomic, mass (amu), valence and story (allocated in node
!> shared memory) and name from the atom types; ATOM keywords with a
!> negative index override a single atom. With the HEAVY-HYDROGEN keyword,
!> the masses are repartitioned so that hydrogens weigh up to 4 amu, the
!> heavy atoms donating the difference (done by the node master between
!> two barriers on hostcomm). Aborts on undefined atom types or classes
!> and reports atoms whose number of neighbors differs from the valence.
!>
!> Reference: K. A. Feenstra, B. Hess and H. J. C. Berendsen, "Improving
!> Efficiency of Large Time-Scale Molecular Dynamics Simulations of
!> Hydrogen-Rich Systems", J. Comput. Chem. 20, 786-798 (1999)
!> [heavy hydrogen reweighting].
!> @ingroup params
subroutine katom
   use atmtyp
   use atoms
   use couple
   use domdec
   use keys
   use inform
   use iounit
   use katoms
   use mpi
   implicit none
   integer i,j,k,ierr
   integer next,nh
   integer cls,atn,lig
   real*8 wght,sum
   real*8 hmax,hmass
   real*8 dmin,dmass
   logical header,heavy
   character*3 symb
   character*20 keyword
   character*24 notice
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'katom '
!
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_katom
!
!     allocate global pointers
!
   call alloc_shared_katom
!
!     process keywords containing atom type parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:5) .eq. 'ATOM ') then
         k = 0
         cls = 0
         symb = ' '
         notice = ' '
         atn = 0
         wght = 0.0d0
         lig = 0
         call getnumb (record,k,next)
         call getnumb (record,cls,next)
         if (cls .eq. 0)  cls = k
         if (k.ge.1 .and. k.le.maxtyp)  atmcls(k) = cls
         call gettext (record,symb,next)
         call getstring (record,notice,next)
         string = record(next:240)
         read (string,*,err=40,end=40)  atn,wght,lig
         if (k.ge.1 .and. k.le.maxtyp) then
            if (header .and. .not.silent) then
               header = .false.
               if (rank.eq.0) write (iout,10)
10             format (/,' Additional Atom Type Parameters :',&
               &//,5x,'Type  Class  Symbol  Description',&
               &15x,'Atomic',4x,'Mass',3x,'Valence',/)
            end if
            symbol(k) = symb
            describe(k) = notice
            atmnum(k) = atn
            weight(k) = wght
            ligand(k) = lig
            if (.not. silent) then
               if (rank.eq.0) then
                  write (iout,20)  k,cls,symb,notice,atn,wght,lig
               end if
20             format (2x,i6,1x,i6,5x,a3,3x,a24,i6,f11.3,i6)
            end if
         else if (k .ge. maxtyp) then
            if (rank.eq.0) write (iout,30)
30          format (/,' KATOM   --  Too many Atom Types;',&
            &' Increase MAXTYP')
            abort = .true.
         end if
40       continue
      end if
   end do
!
!     transfer atom type values to individual atoms
!
   do i = 1, n
      k = type(i)
      if (k .eq. 0) then
         class(i) = 0
         atomic(i) = 0
         mass(i) = 0.0d0
         valence(i) = 0
         story(i) = 'Undefined Atom Type     '
      else
         if (symbol(k) .ne. '   ')  name(i) = symbol(k)
         class(i) = atmcls(k)
         atomic(i) = atmnum(k)
         mass(i) = weight(k)
         valence(i) = ligand(k)
         story(i) = describe(k)
      end if
   end do
!
!     repartition hydrogen masses to use "heavy" hydrogens
!
   heavy = .false.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:15) .eq. 'HEAVY-HYDROGEN ') then
         heavy = .true.
      end if
   end do
   if (heavy) then
!
!     the masses above are written by every process of the node into
!     the shared array: all must be written before they are changed
!
      call MPI_BARRIER(hostcomm,ierr)
      if (hostrank.ne.0) goto 11
      hmax = 4.0d0
      do i = 1, n
         nh = 0
         sum = mass(i)
         do j = 1, n12(i)
            k = i12(j,i)
            if (atomic(k) .eq. 1) then
               nh = nh + 1
               sum = sum + mass(k)
            end if
         end do
         hmass = min(hmax,sum/dble(nh+1))
         do j = 1, n12(i)
            k = i12(j,i)
            if (atomic(k) .eq. 1) then
               dmass = hmass - mass(k)
               mass(k) = hmass
               mass(i) = mass(i) - dmass
            end if
         end do
      end do
      do i = 1, n
         if (mass(i) .lt. hmax) then
            dmass = hmax - mass(i)
            dmin = hmax + dmass
            do j = 1, n12(i)
               k = i12(j,i)
               if (mass(k) .gt. dmin) then
                  mass(k) = mass(k) - dmass
                  mass(i) = hmax
                  goto 50
               end if
            end do
            do j = 1, n13(i)
               k = i13(j,i)
               if (mass(k) .gt. dmin) then
                  mass(k) = mass(k) - dmass
                  mass(i) = hmax
                  goto 50
               end if
            end do
50          continue
         end if
      end do
11    call MPI_BARRIER(hostcomm,ierr)
   end if
!
!     process keywords containing atom types for specific atoms
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:5) .eq. 'ATOM ') then
         k = 0
         symb = ' '
         notice = ' '
         atn = 0
         wght = 0.0d0
         lig = 0
         call getnumb (record,k,next)
         call getnumb (record,cls,next)
         call gettext (record,symb,next)
         call getstring (record,notice,next)
         string = record(next:240)
         read (string,*,err=80,end=80)  atn,wght,lig
         if (k.lt.0 .and. k.ge.-n) then
            if (header .and. .not.silent) then
               header = .false.
               if (rank.eq.0) write (iout,60)
60             format (/,' Additional Atom Types for',&
               &' Specific Atoms :',&
               &//,5x,'Atom  Class  Symbol  Description',&
               &15x,'Atomic',4x,'Mass',3x,'Valence',/)
            end if
            k = -k
            if (cls .eq. 0)  cls = k
            class(k) = cls
            name(k) = symb
            story(k) = notice
            atomic(k) = atn
            mass(k) = wght
            valence(k) = lig
            if ((.not. silent).and.(rank.eq.0)) then
               write (iout,70)  k,cls,symb,notice,atn,wght,lig
70             format (2x,i6,1x,i6,5x,a3,3x,a24,i6,f11.3,i6)
            end if
         end if
80       continue
      end if
   end do
!
!     check for presence of undefined atom types or classes
!
   header = .true.
   do i = 1, n
      k = type(i)
      cls = class(i)
      if (k.lt.1 .or. k.gt.maxtyp&
      &.or. cls.lt.1 .or. cls.gt.maxclass) then
         abort = .true.
         if (header) then
            header = .false.
            if (rank.eq.0) write (iout,90)
90          format (/,' Undefined Atom Types or Classes :',&
            &//,' Type',10x,'Atom Number',5x,'Atom Type',&
            &5x,'Atom Class',/)
         end if
         if (rank.eq.0) write (iout,100)  i,k,cls
100      format (' Atom',12x,i5,10x,i5,10x,i5)
      end if
   end do
!
!     check the number of atoms attached to each atom
!
   header = .true.
   do i = 1, n
      if (n12(i) .ne. valence(i)) then
         if (header) then
            header = .false.
            if (rank.eq.0) write (iout,110)
110         format (/,' Atoms with an Unusual Number of Attached',&
            &' Atoms :',&
            &//,' Type',11x,'Atom Name',6x,'Atom Type',7x,&
            &'Expected',4x,'Found',/)
         end if
         if (rank.eq.0) then
            write (iout,120)  i,name(i),type(i),valence(i),&
            &n12(i)
         end if
120      format (' Valence',7x,i5,'-',a3,8x,i5,10x,i5,5x,i5)
      end if
   end do
   return
end
!
!> @brief Frees the MPI shared memory windows of the katom arrays class,
!> atomic, valence, mass and story.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_katom
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atmtyp
   use atoms
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(class)) then
      CALL MPI_Win_shared_query(winclass, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winclass,ierr)
   end if
   if (associated(atomic)) then
      CALL MPI_Win_shared_query(winatomic, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winatomic,ierr)
   end if
   if (associated(valence)) then
      CALL MPI_Win_shared_query(winvalence, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winvalence,ierr)
   end if
   if (associated(mass)) then
      CALL MPI_Win_shared_query(winmass, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winmass,ierr)
   end if
   if (associated(story)) then
      CALL MPI_Win_shared_query(winstory, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winstory,ierr)
   end if
   return
end
!
!> @brief Allocates the katom arrays class, atomic, valence, mass and story
!> (size n) in MPI shared memory of the node.
!>
!> The node master (hostrank 0) owns each window and the other processes
!> of hostcomm point to it; collective over hostcomm.
!> @ingroup params
subroutine alloc_shared_katom
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use atmtyp
   use atoms
   use domdec
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
!     class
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
   &hostcomm, baseptr, winclass, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winclass, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,class,arrayshape)
!
!     atomic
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
   &hostcomm, baseptr, winatomic, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winatomic, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,atomic,arrayshape)
!
!     valence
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
   &hostcomm, baseptr, winvalence, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winvalence, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,valence,arrayshape)
!
!     mass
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
   &hostcomm, baseptr, winmass, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winmass, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,mass,arrayshape)
!
!     story
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*192_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winstory, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winstory, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,story,arrayshape)
   return
end
