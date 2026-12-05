!
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine kdisp  --  dispersion parameter assignment  ##
!     ##                                                         ##
!     #############################################################
!
!
!> @file kdisp.f90
!> @brief Damped dispersion parameter assignment and local dispersion lists.
!
!> @brief Assigns the C6 coefficients and damping parameters of the dispersion
!> interactions and processes new or changed DISPERSION keyword values.
!>
!> Fills csix and adisp (node shared memory, by atom) from the atom
!> classes, DISPERSION keywords with a negative index setting a single
!> atom, then builds the list of nonzero C6 sites: ndisp, idisp,
!> displist (site index of each atom, 0 without C6) and nbdisp (number of
!> sites before each atom). The node master fills the shared arrays.
!> With dispersion PME (use_dewald), csixpr receives the sum of the
!> products of all pairs of C6 coefficients, the square of their sum.
!> Switches use_disp and use_dlist off without sites and allocates the
!> local index arrays.
!> @ingroup params
subroutine kdisp
   use atoms
   use atmlst
   use atmtyp
   use cutoff
   use disp
   use domdec
   use dsppot
   use inform
   use iounit
   use kdsp
   use keys
   use neigh
   use pme
   use potent
   use sizes
   use mpi
   implicit none
   integer i,k,ierr
   integer ia,ic,next
   real*8 cs,adsp
   real*8 csixi
   logical header
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kdisp '
!
!
!
!     process keywords containing damped dispersion parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:11) .eq. 'DISPERSION ') then
         k = 0
         cs = 0.0d0
         adsp = 0.0d0
         call getnumb (record,k,next)
         string = record(next:240)
         read (string,*,err=10,end=10)  cs,adsp
10       continue
         if (k .gt. 0) then
            if (header .and. .not.silent) then
               header = .false.
               write (iout,20)
20             format (/,' Additional Damped Dispersion',&
               &' Parameters :',&
               &//,5x,'Atom Class',16x,'C6',12x,'Damp',/)
            end if
            if (k .le. maxclass) then
               dspsix(k) = cs
               dspdmp(k) = adsp
               if (.not. silent) then
                  write (iout,30)  k,cs,adsp
30                format (6x,i6,7x,f15.4,f15.4)
               end if
            else
               write (iout,40)
40             format (/,' KDISP  --  Too many Damped',&
               &' Dispersion Parameters')
               abort = .true.
            end if
         end if
      end if
   end do
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_disp
!
!     allocate global pointers
!
   call alloc_shared_disp
!
!     the node master fills the shared arrays
!
   if (hostrank.ne.0) goto 80
!
!     assign the dispersion C6 values and alpha parameters
!
   do i = 1, n
      ic = class(i)
      csix(i) = dspsix(ic)
      adisp(i) = dspdmp(ic)
   end do
!
!     process keywords containing atom specific dispersion parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:11) .eq. 'DISPERSION ') then
         ia = 0
         cs = 0.0d0
         adsp = 0.0d0
         string = record(next:240)
         read (string,*,err=70,end=70)  ia,cs,adsp
         if (ia.lt.0 .and. ia.ge.-n) then
            ia = -ia
            if (header .and. .not.silent) then
               header = .false.
               write (iout,50)
50             format (/,' Additional Dispersion Values for',&
               &' Specific Atoms :',&
               &//,8x,'Atom',19x,'C6',12x,'Damp',/)
            end if
            if (.not. silent) then
               write (iout,60)  ia,cs,adsp
60             format (6x,i6,7x,f15.4,f15.4)
            end if
            csix(ia) = cs
            adisp(ia) = adsp
         end if
70       continue
      end if
   end do
!
!     remove zero and undefined dispersion sites from the list; csix
!     and adisp stay indexed by atom
!
   ndisp = 0
   do i = 1, n
      nbdisp(i) = ndisp
      displist(i) = 0
      if (csix(i) .ne. 0.0d0) then
         ndisp = ndisp + 1
         idisp(ndisp) = i
         displist(i) = ndisp
      end if
   end do
80 call MPI_BARRIER(hostcomm,ierr)
   call MPI_BCAST(ndisp,1,MPI_INTEGER,0,hostcomm,ierr)
!
!     compute pairwise sum of C6 coefficients needed for PME
!
   csixpr = 0.0d0
   if (use_dewald) then
      csixi = 0.0d0
      do i = 1, ndisp
         csixi = csixi + csix(idisp(i))
      end do
      csixpr = csixi * csixi
   end if
!
!     turn off the dispersion potential if not used
!
   if (ndisp .eq. 0)  then
      use_disp = .false.
      use_dlist = .false.
   end if

   if (allocated(displocnl)) deallocate(displocnl)
   allocate (displocnl(ndisp))
   if (use_dewald) then
      if (allocated(disprecglob)) deallocate(disprecglob)
      allocate (disprecglob(n))
      if (allocated(disprecloc)) deallocate(disprecloc)
      allocate (disprecloc(n))
   end if
   if (allocated(dispglob)) deallocate(dispglob)
   allocate (dispglob(n))

   return
end
!
!> @brief Builds the lists of the dispersion sites of this process after a
!> domain decomposition update.
!>
!> Fills dispglob for the local atoms (ndisploc) followed by those of the
!> neighboring domains (ndispbloc), disprecglob and disprecloc for the
!> reciprocal space with dispersion PME (ndisprecloc) and, when the
!> neighbor lists are rebuilt at this step, dispglobnl and displocnl
!> (ndisplocnl).
!> @param[in] istep index of the time step; the neighbor list part is done
!>                  only when istep is a multiple of ineigup, never for -1
!> @ingroup params
subroutine kdisp_update(istep)
   use atoms
   use atmlst
   use atmtyp
   use cutoff
   use disp
   use domdec
   use dsppot
   use inform
   use iounit
   use kdsp
   use keys
   use neigh
   use pme
   use potent
   use sizes
   implicit none
   integer i,istep,iglob,iproc,idisploc
   integer dispcount
   integer modnl
!
   if (deb_Path) write(iout,*), 'kdisp_update '
!
!
!
!     remove zero and undefined dispersion sites from the list
!
   ndisploc = 0
   do i = 1, nloc
      iglob = glob(i)
      dispcount = nbdisp(iglob)
      if (csix(iglob) .ne. 0.0d0) then
         ndisploc = ndisploc + 1
         dispglob(ndisploc) = dispcount + 1
      end if
   end do

   ndispbloc = ndisploc
   do iproc = 1, n_recep2
      do i = 1, hlen(p_recep2(iproc)+1)
         iglob = glob(bufbeg(p_recep2(iproc)+1)+i-1)
         dispcount = nbdisp(iglob)
         if (csix(iglob) .ne. 0.0d0) then
            ndispbloc = ndispbloc + 1
            dispglob(ndispbloc) = dispcount + 1
         end if
      end do
   end do

   if (use_dewald) then
      ndisprecloc = 0
      do i = 1, nlocrec
         iglob = globrec(i)
         idisploc = displist(iglob)
         if (idisploc.eq.0) cycle
         ndisprecloc = ndisprecloc + 1
         disprecglob(ndisprecloc) = idisploc
         disprecloc(idisploc) = ndisprecloc
      end do
   end if
!
   modnl = mod(istep,ineigup)
   if (istep.eq.-1) return
   if (modnl.ne.0) return
   if (allocated(dispglobnl)) deallocate(dispglobnl)
   allocate (dispglobnl(nlocnl))

   ndisplocnl = 0
   do i = 1, nlocnl
      iglob = ineignl(i)
      dispcount = nbdisp(iglob)
      if (csix(iglob) .ne. 0.0d0) then
            ndisplocnl = ndisplocnl + 1
            dispglobnl(ndisplocnl) = dispcount + 1
            displocnl(dispcount+1) = ndisplocnl
      end if
   end do

   return
end
!
!> @brief Frees the MPI shared memory windows of the dispersion arrays idisp,
!> csix, adisp, displist and nbdisp.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_disp
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use disp
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(idisp)) then
      CALL MPI_Win_shared_query(winidisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winidisp,ierr)
   end if
   if (associated(csix)) then
      CALL MPI_Win_shared_query(wincsix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wincsix,ierr)
   end if
   if (associated(adisp)) then
      CALL MPI_Win_shared_query(winadisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winadisp,ierr)
   end if
   if (associated(displist)) then
      CALL MPI_Win_shared_query(windisplist, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(windisplist,ierr)
   end if
   if (associated(nbdisp)) then
      CALL MPI_Win_shared_query(winnbdisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winnbdisp,ierr)
   end if
   return
end
!
!> @brief Allocates the dispersion arrays idisp, csix, adisp, displist and
!> nbdisp (size n) in MPI shared memory of the node.
!>
!> The node master (hostrank 0) owns each window and the other processes
!> of hostcomm point to it; collective over hostcomm.
!> @ingroup params
subroutine alloc_shared_disp
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use atoms
   use domdec
   use disp
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
!     idisp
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
   &hostcomm, baseptr, winidisp, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winidisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,idisp,arrayshape)
!
!     csix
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
   &hostcomm, baseptr, wincsix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wincsix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,csix,arrayshape)
!
!     adisp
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
   &hostcomm, baseptr, winadisp, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winadisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,adisp,arrayshape)
!
!     displist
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
   &hostcomm, baseptr, windisplist, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(windisplist, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,displist,arrayshape)
!
!     nbdisp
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
   &hostcomm, baseptr, winnbdisp, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winnbdisp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,nbdisp,arrayshape)
   return
end
