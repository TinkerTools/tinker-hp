!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine kchgflx  --  charge flux parameter assignment  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file kchgflx.f90
!> @brief Bond stretch and angle bend charge flux parameter assignment.
!
!> @brief Assigns the bond stretch and angle bend charge flux correction values
!> and processes new or changed BNDCFLUX and ANGCFLUX keyword values.
!>
!> The node master fills, in node shared memory, bflx for each bond (sign
!> following the order of the atom classes) and aflx and abflx for each
!> angle (slot 1 for iang(1,i): the two slots of the parameter, stored
!> for the end of the smaller class first, are swapped when
!> class(iang(1,i)) > class(iang(3,i))); nbflx and naflx, the numbers of
!> bonds and angles with a parameter, are broadcast over hostcomm
!> (collective). Switches use_chgflx off when no parameter is found or
!> without charges, multipoles and polarization; stops with an error when
!> combined with separate PME cores.
!> @ingroup params
subroutine kchgflx
   use sizes
   use angle
   use atmlst
   use atoms
   use atmtyp
   use bond
   use cflux
   use couple
   use domdec
   use inform
   use iounit
   use kangs
   use kbonds
   use kcflux
   use keys
   use potent
   use usage
   use mpi
   use mutant, only: bflx_orig,aflx_orig,abflx_orig
   implicit none
   integer i,j
   integer ia,ib,ic
   integer ita,itb,itc
   integer na,nb
   integer size,next
   integer ierr
   integer c1,c2,k,nvb,nva,ios1,ios2,ios3
   integer, allocatable :: kcb(:,:),kca(:,:)
   real*8 cfb
   real*8 cfa1,cfa2
   real*8 cfb1,cfb2
   logical headerb
   logical headera
   character*4 pa,pb,pc
   character*8 blank8
   character*8 pt2
   character*12 blank12,pt3
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kchgflx '
!
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_chgflx
!
!     allocate global pointers
!
   call alloc_shared_chgflx
!
!     process keywords containing charge flux parameters
!
   blank8 = '        '
   blank12 = '            '
   size = 4
   headerb = .true.
   headera = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:9) .eq. 'BNDCFLUX ') then
         ia = 0
         ib = 0
         cfb = 0.0d0
         string = record(next:240)
         read (string,*,err=10,end=10) ia,ib,cfb
10       continue
         if (headerb .and. .not.silent) then
            headerb = .false.
            write (iout,20)
20          format (/,' Additional Bond Charge Flux Parameters :',&
            &//,5x,'Atom Classes',19x,'K(CFB)',/)
         end if
         if (.not. silent) then
            write (iout,30)  ia,ib,cfb
30          format (6x,2i4,13x,f15.6)
         end if
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         if (ia .le. ib) then
            pt2 = pa//pb
         else
            pt2 = pb//pa
         end if
         do j = 1, maxncfb
            if (kcfb(j).eq.blank8 .or. kcfb(j).eq.pt2) then
               kcfb(j) = pt2
               if (ia .lt. ib) then
                  cflb(j) = cfb
               else if (ib .lt. ia) then
                  cflb(j) = -cfb
               else
                  cflb(j) = 0.0d0
                  write (iout,40)
40                format (/,' KCHGFLX  --  Bond Charge Flux for',&
                  &' Identical Classes Set to Zero')
               end if
               goto 50
            end if
         end do
50       continue
      else if (keyword(1:9) .eq. 'ANGCFLUX ') then
         ia = 0
         ib = 0
         ic = 0
         cfa1 = 0.0d0
         cfa2 = 0.0d0
         cfb1 = 0.0d0
         cfb2 = 0.0d0
         string = record(next:240)
         read (string,*,err=60,end=60) ia,ib,ic,cfa1,cfa2,cfb1,cfb2
60       continue
         if (headera .and. .not.silent) then
            headera = .false.
            write (iout,70)
70          format (/,' Additional Angle Charge Flux Parameters :',&
            &//,5x,'Atom Classes',10x,'K(CFA1)',&
            &7x,'K(CFA2)',7x,'K(CFB1)',7x,'K(CFB2)',/)
         end if
         if (.not. silent) then
            write (iout,80)  ia,ib,ic,cfa1,cfa2,cfb1,cfb2
80          format (4x,3i4,4x,4f14.6)
         end if
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         call numeral (ic,pc,size)
         if (ia .le. ic) then
            pt3 = pa//pb//pc
         else
            pt3 = pc//pb//pa
         end if
         do j = 1, maxncfa
            if (kcfa(j).eq.blank12 .or. kcfa(j).eq.pt3) then
               kcfa(j) = pt3
               if (ia .le. ic) then
                  cfla(1,j) = cfa1
                  cfla(2,j) = cfa2
                  cflab(1,j) = cfb1
                  cflab(2,j) = cfb2
               else
                  cfla(1,j) = cfa2
                  cfla(2,j) = cfa1
                  cflab(1,j) = cfb2
                  cflab(2,j) = cfb1
               end if
               goto 90
            end if
         end do
90       continue
      end if
   end do
!
!     determine the total number of forcefield parameters
!
   nb = maxncfb
   do i = maxncfb, 1, -1
      if (kcfb(i) .eq. blank8)  nb = i - 1
   end do
   na = maxncfa
   do i = maxncfa, 1, -1
      if (kcfa(i) .eq. blank12)  na = i - 1
   end do
!
!     assign bond charge flux parameters for each bond; the classes of
!     each parameter, written by numeral on four characters with the
!     smaller first, are compared as numbers instead of building the
!     text of every bond and angle (kcb and kca keep the parameters
!     whose text is all digits, as numeral writes it, and their index;
!     other entries never matched the text of a bond or an angle)
!
   if (hostrank.ne.0) goto 100
   allocate (kcb(3,max(1,nb)),kca(4,max(1,na)))
   nvb = 0
   do j = 1, nb
      if (verify(kcfb(j),'0123456789').ne.0) cycle
      read (kcfb(j)(1:4),*,iostat=ios1) c1
      read (kcfb(j)(5:8),*,iostat=ios2) c2
      if (ios1.eq.0 .and. ios2.eq.0) then
         nvb = nvb + 1
         kcb(1,nvb) = c1
         kcb(2,nvb) = c2
         kcb(3,nvb) = j
      end if
   end do
   nva = 0
   do j = 1, na
      if (verify(kcfa(j),'0123456789').ne.0) cycle
      read (kcfa(j)(1:4),*,iostat=ios1) c1
      read (kcfa(j)(5:8),*,iostat=ios2) k
      read (kcfa(j)(9:12),*,iostat=ios3) c2
      if (ios1.eq.0 .and. ios2.eq.0 .and. ios3.eq.0) then
         nva = nva + 1
         kca(1,nva) = c1
         kca(2,nva) = k
         kca(3,nva) = c2
         kca(4,nva) = j
      end if
   end do
   nbflx = 0
   do i = 1, nbond
      ia = ibnd(1,i)
      ib = ibnd(2,i)
      ita = class(ia)
      itb = class(ib)
      c1 = min(ita,itb)
      c2 = max(ita,itb)
      bflx(i) = 0.0d0
      do k = 1, nvb
         j = kcb(3,k)
         if (kcb(1,k).eq.c1 .and. kcb(2,k).eq.c2) then
            nbflx = nbflx + 1
            if (ita .le. itb) then
               bflx(i) = cflb(j)
            else
               bflx(i) = -cflb(j)
            end if
         end if
      end do
   end do
!
!    assign angle charge flux parameters for each angle
!
   naflx = 0
   do i = 1, nangle
      ia = iang(1,i)
      ib = iang(2,i)
      ic = iang(3,i)
      ita = class(ia)
      itb = class(ib)
      itc = class(ic)
      c1 = min(ita,itc)
      c2 = max(ita,itc)
      aflx(1,i) = 0.0d0
      aflx(2,i) = 0.0d0
      abflx(1,i) = 0.0d0
      abflx(2,i) = 0.0d0
      do k = 1, nva
         j = kca(4,k)
         if (kca(1,k).eq.c1 .and. kca(2,k).eq.itb .and.&
         &kca(3,k).eq.c2) then
            naflx = naflx + 1
!
!     slot 1 of the parameter is for the end of the smaller class,
!     slot 1 of the angle for iang(1,i)
!
            if (ita .le. itc) then
               aflx(1,i) = cfla(1,j)
               aflx(2,i) = cfla(2,j)
               abflx(1,i) = cflab(1,j)
               abflx(2,i) = cflab(2,j)
            else
               aflx(1,i) = cfla(2,j)
               aflx(2,i) = cfla(1,j)
               abflx(1,i) = cflab(2,j)
               abflx(2,i) = cflab(1,j)
            end if
         end if
      end do
   end do
   deallocate (kcb,kca)
100 call MPI_BARRIER(hostcomm,ierr)
   call MPI_BCAST(nbflx,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(naflx,1,MPI_INT,0,hostcomm,ierr)
!
!     turn off bond and angle charge flux term if not used
!
   if (nbflx.eq.0 .and. naflx.eq.0)  use_chgflx = .false.
   if (.not.use_charge .and. .not.use_mpole&
   &.and. .not.use_polar)  use_chgflx = .false.
   if (use_chgflx.and.use_pmecore) then
     if (rank.eq.0) then
       write(iout,*) 'Charge Flux not compatible with PMECORES'
       call fatal
     end if
   end if
   if (allocated(bflx_orig)) deallocate (bflx_orig,aflx_orig,abflx_orig)
   return
end
!
!> @brief Frees the MPI shared memory windows of the charge flux arrays aflx,
!> bflx and abflx.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_chgflx
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use cflux
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(aflx)) then
      CALL MPI_Win_shared_query(winaflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winaflx,ierr)
   end if
   if (associated(bflx)) then
      CALL MPI_Win_shared_query(winbflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winbflx,ierr)
   end if
   if (associated(abflx)) then
      CALL MPI_Win_shared_query(winabflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winabflx,ierr)
   end if
   return
end
!
!> @brief Allocates the charge flux arrays aflx and abflx (2 by nangle) and bflx
!> (nbond) in MPI shared memory of the node.
!>
!> The node master (hostrank 0) owns each window and the other processes
!> of hostcomm point to it; collective over hostcomm.
!> @ingroup params
subroutine alloc_shared_chgflx
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use angle
   use atoms
   use bond
   use cflux
   use domdec
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1),arrayshape2(2)
!
!     aflx
!
   arrayshape2=(/2,nangle/)
   if (hostrank == 0) then
      windowsize = int(2*nangle,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winaflx, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winaflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,aflx,arrayshape2)
!
!     abflx
!
   arrayshape2=(/2,nangle/)
   if (hostrank == 0) then
      windowsize = int(2*nangle,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winabflx, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winabflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,abflx,arrayshape2)
!
!     bflx
!
   arrayshape=(/nbond/)
   if (hostrank == 0) then
      windowsize = int(nbond,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winbflx, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winbflx, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,bflx,arrayshape)
   return
end
