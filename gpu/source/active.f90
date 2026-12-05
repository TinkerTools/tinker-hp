!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###########################################################
!     ##                                                       ##
!     ##  subroutine active  --  set the list of active atoms  ##
!     ##                                                       ##
!     ###########################################################
!
!
!     "active" sets the list of atoms that are used during
!     each potential energy function calculation
!
!
#include "tinker_precision.h"
subroutine active
   use parallel, only: get_host_comm
   use atoms
   use domdec
   use config, only: count_key, fetch_key
   use inform
   use iounit
   use status, only: failed, status_t
   use usage
   use mpi
   implicit none
   integer i,j,occurrence_index,ierr
   integer nmobile,nfixed
   integer center,nsphere
   integer, allocatable :: mobile(:)
   integer, allocatable :: fixed(:)
   real(t_p) xcenter,ycenter,zcenter
   real(t_p) radius,radius2,dist2
   character*240 string
   type(status_t) :: key_status
!
!
!     perform dynamic allocation of some pointer arrays
!
   call alloc_shared_active
!
   if (deb_Path) print*, 'active init'
   if (hostrank.ne.0) goto 90
!
!     perform dynamic allocation of some local arrays
!
   allocate (mobile(n))
   allocate (fixed(n))
!
!     set defaults for the numbers and lists of active atoms
!
   nuse = n
   use(0) = .false.
   do i = 1, n
      use(i) = .true.
   end do
   nmobile = 0
   nfixed = 0
   do i = 1, n
      mobile(i) = 0
      fixed(i) = 0
   end do
   nsphere = 0
!
!     get any keywords containing active atom parameters
!
!     (the ACTIVE, INACTIVE and SPHERE records do not depend on each other)
!
!     get any lists of atoms whose coordinates are active
!
   do occurrence_index = 1, count_key('ACTIVE')
      call fetch_key ('ACTIVE',string,key_status,occurrence=occurrence_index)
      if (failed(key_status)) then
         if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
         abort = .true.
         cycle
      end if
      read (string,*,err=10,end=10)  (mobile(i),i=nmobile+1,n)
10    continue
      do while (mobile(nmobile+1) .ne. 0)
         nmobile = nmobile + 1
         mobile(nmobile) = max(-n,min(n,mobile(nmobile)))
      end do
   end do
!
!     get any lists of atoms whose coordinates are inactive
!
   do occurrence_index = 1, count_key('INACTIVE')
      call fetch_key ('INACTIVE',string,key_status,occurrence=occurrence_index)
      if (failed(key_status)) then
         if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
         abort = .true.
         cycle
      end if
      read (string,*,err=20,end=20)  (fixed(i),i=nfixed+1,n)
20    continue
      do while (fixed(nfixed+1) .ne. 0)
         nfixed = nfixed + 1
         fixed(nfixed) = max(-n,min(n,fixed(nfixed)))
      end do
   end do
!
!     get the center and radius of the sphere of active atoms
!
   do occurrence_index = 1, count_key('SPHERE')
      call fetch_key ('SPHERE',string,key_status,occurrence=occurrence_index)
      if (failed(key_status)) then
         if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
         abort = .true.
         cycle
      end if
      center  = 0
      xcenter = 0.0
      ycenter = 0.0
      zcenter = 0.0
      radius  = 0.0
      read (string,*,err=30,end=30)  xcenter,ycenter,&
         &zcenter,radius
30    continue
      if (radius .eq. 0.0) then
         read (string,*,err=60,end=60)  center,radius
         xcenter = x(center)
         ycenter = y(center)
         zcenter = z(center)
      end if
      nsphere = nsphere + 1
      if (nsphere .eq. 1) then
         nuse = 0
         do i = 1, n
            use(i) = .false.
         end do
         if (verbose) then
            write (iout,40)
40          format (/,' Active Site Spheres used to',&
               &' Select Active Atoms :',&
               &//,3x,'Atom Center',11x,'Coordinates',&
               &12x,'Radius',6x,'# Active Atoms')
         end if
      end if
      radius2 = radius * radius
      do i = 1, n
         if (.not. use(i)) then
            dist2 = (x(i)-xcenter)**2 + (y(i)-ycenter)**2&
               &+ (z(i)-zcenter)**2
            if (dist2 .le. radius2) then
               nuse = nuse + 1
               use(i) = .true.
            end if
         end if
      end do
      if (verbose.and.(rank.eq.0)) then
         write (iout,50)  center,xcenter,ycenter,&
            &zcenter,radius,nuse
50       format (2x,i8,6x,3f9.2,2x,f9.2,7x,i8)
      end if
60    continue
   end do
!
!     set active atoms to those marked as not inactive
!
   i = 1
   do while (fixed(i) .ne. 0)
      if (fixed(i) .gt. 0) then
         j = fixed(i)
         if (use(j)) then
            use(fixed(i)) = .false.
            nuse = nuse - 1
         end if
         i = i + 1
      else
         do j = abs(fixed(i)), abs(fixed(i+1))
            if (use(j)) then
               use(j) = .false.
               nuse = nuse - 1
            end if
         end do
         i = i + 2
      end if
   end do
!
!     set active atoms to only those marked as active
!
   i = 1
   do while (mobile(i) .ne. 0)
      if (i .eq. 1) then
         nuse = 0
         do j = 1, n
            use(j) = .false.
         end do
      end if
      if (mobile(i) .gt. 0) then
         j = mobile(i)
         if (.not. use(j)) then
            use(j) = .true.
            nuse = nuse + 1
         end if
         i = i + 1
      else
         do j = abs(mobile(i)), abs(mobile(i+1))
            if (.not. use(j)) then
               use(j) = .true.
               nuse = nuse + 1
            end if
         end do
         i = i + 2
      end if
   end do
!
!     use logical array to set the list of active atoms
!
   j = 0
   do i = 1, n
      if (use(i)) then
         j = j + 1
         iuse(j) = i
      end if
   end do
   useAll = merge(.true.,.false.,j.eq.n)
!
!     output the final list of the active atoms
!
   if ((debug .and. nuse.gt.0 .and. nuse.lt.n).and.(rank.eq.0)) then
      write (iout,70)
70    format (/,' List of Active Atoms for Energy',&
         &' Calculations :',/)
      write (iout,80)  (iuse(i),i=1,nuse)
80    format (3x,10i7)
   end if

   ! Map iuse on use
   do i = 1,n
      iuse(i) = merge(1,0,use(i))
   end do
!
!     perform deallocation of some local arrays
!
   deallocate (mobile)
   deallocate (fixed)
90 continue
   call MPI_BCAST(nuse,1,MPI_INT,0,get_host_comm(),ierr)
   call MPI_BARRIER(get_host_comm(),ierr)
!$acc update device(use(0:n),iuse)
end
!
!     subroutine alloc_shared_active : allocate shared memory pointers for active
!     parameter arrays
!
subroutine alloc_shared_active
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atoms
   use domdec
   use mpi
   use tinMemory
   use usage
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
   if (associated(iuse).and.n.eq.size(iuse)) return !Exit condition

   !TODO Make use an logical1 if possible
   call shmem_request( use,  winuse, [n+1], config=mhostacc, start=0)
   call shmem_request(iuse, winiuse,   [n], config=mhostacc)
end

!     subroutine dealloc_shared_active : release active-atom shared windows
!
subroutine dealloc_shared_active
   use tinMemory, only: mhostacc, shmem_request
   use usage, only: use, iuse, winuse, winiuse
   implicit none

   call shmem_request(use, winuse, [0], config=mhostacc, start=0)
   call shmem_request(iuse, winiuse, [0], config=mhostacc)
end
