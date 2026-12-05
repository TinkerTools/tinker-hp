!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine kopdist  --  out-of-plane distance parameters  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "kopdist" assigns the force constants for out-of-plane
!     distance at trigonal centers via the central atom height;
!     also processes any new or changed parameter values
!
!
#include "tinker_macro.h"
subroutine kopdist(init)
   use angpot
   use atmlst
   use atmtyp
   use atoms
   use couple
   use domdec
   use inform
   use iounit
   use config, only: count_key, fetch_key
   use status, only: failed, status_t
   use kopdst
   use opdist
   use potent
   use tinheader ,only:ti_p,re_p
   use tinMemory
   implicit none
   integer i,j,k,nopd
   integer ia,ib,ic,id,iglob
   integer ita,itb,itc,itd
   integer imin,itmin
   integer size
   integer opdistcount,nopdistloc1
   integer occurrence_index,value_count
   integer ivals(4)
   real(t_p) fopd
   real(t_p) rvals(1)
   logical header
   character*4 pa,pb,pc,pd
   character*12 zeros
   character*16 blank
   character*16 pt,pt0
   type(status_t) key_status
   logical init
!
   blank = '                '
   zeros = '000000000000'
   if (init) then
!
!     allocate some arrays
!
      if(deb_Path) print*,'kopdist init'
      call alloc_shared_opdist
!
!       process keywords containing out-of-plane distance parameters
!
      header = .true.
      do occurrence_index = 1, count_key('OPDIST')
            ivals = 0
            rvals = 0.0_ti_p
            call fetch_key('OPDIST', ivals, rvals, key_status, count=value_count, occurrence=occurrence_index)
            if (failed(key_status)) then
               if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
               abort = .true.
               cycle
            end if
            ia = ivals(1)
            ib = ivals(2)
            ic = ivals(3)
            id = ivals(4)
            fopd = rvals(1)
            size = 4
            call numeral (ia,pa,size)
            call numeral (ib,pb,size)
            call numeral (ic,pc,size)
            call numeral (id,pd,size)
            imin = min(ib,ic,id)
            if (ib .eq. imin) then
               if (ic .le. id) then
                  pt = pa//pb//pc//pd
               else
                  pt = pa//pb//pd//pc
               end if
            else if (ic .eq. imin) then
               if (ib .le. id) then
                  pt = pa//pc//pb//pd
               else
                  pt = pa//pc//pd//pb
               end if
            else if (id .eq. imin) then
               if (ib .le. ic) then
                  pt = pa//pd//pb//pc
               else
                  pt = pa//pd//pc//pb
               end if
            end if
            if (.not. silent) then
               if (header) then
                  header = .false.
                  if (rank.eq.0) write (iout,20)
20                format (/,' Additional Out-of-Plane Distance',&
                     &' Parameters :',&
                     &//,5x,'Atom Classes',19x,'K(OPD)',/)
               end if
               if (rank.eq.0) write (iout,30)  ia,ib,ic,id,fopd
30             format (4x,4i4,10x,2f12.3)
            end if
            do j = 1, maxnopd
               if (kopd(j).eq.blank .or. kopd(j).eq.pt) then
                  kopd(j) = pt
                  opds(j) = fopd
                  goto 50
               end if
            end do
            if (rank.eq.0) write (iout,40)
40          format (/,' KOPDIST  --  Too many Out-of-Plane Distance',&
               &' Parameters')
            abort = .true.
50          continue
      end do
!
!       determine the total number of forcefield parameters
!
      nopd = maxnopd
      do i = maxnopd, 1, -1
         if (kopd(i) .eq. blank)  nopd = i - 1
      end do
!
!       assign out-of-plane distance parameters for trigonal sites
!
      nopdist = 0
      if (nopd .ne. 0) then
         do i = 1, n
            nbopdist(i) = nopdist
            if (n12(i) .eq. 3) then
               ia = i
               ib = i12(1,i)
               ic = i12(2,i)
               id = i12(3,i)
               ita = class(i)
               itb = class(ib)
               itc = class(ic)
               itd = class(id)
               size = 4
               call numeral (ita,pa,size)
               call numeral (itb,pb,size)
               call numeral (itc,pc,size)
               call numeral (itd,pd,size)
               itmin = min(itb,itc,itd)
               if (itb .eq. itmin) then
                  if (itc .le. itd) then
                     pt = pa//pb//pc//pd
                  else
                     pt = pa//pb//pd//pc
                  end if
               else if (itc .eq. itmin) then
                  if (itb .le. itd) then
                     pt = pa//pc//pb//pd
                  else
                     pt = pa//pc//pd//pb
                  end if
               else if (itd .eq. itmin) then
                  if (itb .le. itc) then
                     pt = pa//pd//pb//pc
                  else
                     pt = pa//pd//pc//pb
                  end if
               end if
               pt0 = pa//zeros
               do j = 1, nopd
                  if (kopd(j) .eq. pt) then
                     nopdist = nopdist + 1
                     iopd(1,nopdist) = ia
                     iopd(2,nopdist) = ib
                     iopd(3,nopdist) = ic
                     iopd(4,nopdist) = id
                     opdk(nopdist) = opds(j)
                     goto 60
                  end if
               end do
               do j = 1, nopd
                  if (kopd(j) .eq. pt0) then
                     nopdist = nopdist + 1
                     iopd(1,nopdist) = ia
                     iopd(2,nopdist) = ib
                     iopd(3,nopdist) = ic
                     iopd(4,nopdist) = id
                     opdk(nopdist) = opds(j)
                     goto 60
                  end if
               end do
60             continue
            end if
         end do
      end if
!
!       turn off out-of-plane distance potential if it is not used
!
      if (nopdist .eq. 0)  use_opdist = .false.

      if (use_opdist) call upload_device_kopdist

   end if
   call prmem_request(opdistglob,nloc,config=mhostonly)
!
   nopd = maxnopd
   do i = maxnopd, 1, -1
      if (kopd(i) .eq. blank)  nopd = i - 1
   end do
!
   nopdistloc = 0
   if (nopd .ne. 0) then
      do i = 1, nloc
         iglob = glob(i)
         opdistcount = nbopdist(iglob)
         if (n12(iglob) .eq. 3) then
            ia = i
            ib = i12(1,iglob)
            ic = i12(2,iglob)
            id = i12(3,iglob)
            ita = class(iglob)
            itb = class(ib)
            itc = class(ic)
            itd = class(id)
            size = 4
            call numeral (ita,pa,size)
            call numeral (itb,pb,size)
            call numeral (itc,pc,size)
            call numeral (itd,pd,size)
            itmin = min(itb,itc,itd)
            if (itb .eq. itmin) then
               if (itc .le. itd) then
                  pt = pa//pb//pc//pd
               else
                  pt = pa//pb//pd//pc
               end if
            else if (itc .eq. itmin) then
               if (itb .le. itd) then
                  pt = pa//pc//pb//pd
               else
                  pt = pa//pc//pd//pb
               end if
            else if (itd .eq. itmin) then
               if (itb .le. itc) then
                  pt = pa//pd//pb//pc
               else
                  pt = pa//pd//pc//pb
               end if
            end if
            pt0 = pa//zeros
            nopdistloc1 = 0
            do j = 1, nopd
               if (kopd(j) .eq. pt) then
                  nopdistloc = nopdistloc + 1
                  nopdistloc1 = nopdistloc1 + 1
                  opdistglob(nopdistloc) = opdistcount + nopdistloc1
                  goto 70
               end if
            end do
            do j = 1, nopd
               if (kopd(j) .eq. pt0) then
                  nopdistloc = nopdistloc + 1
                  nopdistloc1 = nopdistloc1 + 1
                  opdistglob(nopdistloc) = opdistcount + nopdistloc1
                  goto 70
               end if
            end do
70          continue
         end if
      end do
   end if
!
   return
end

subroutine upload_device_kopdist
   use angpot
   use domdec,only:rank
   use inform,only:deb_Path
   implicit none
#ifdef _OPENACC
12 format(2x,'upload_device_kopdist')
   if(deb_Path) print 12
#endif
!$acc update device(angtypI)
end subroutine

subroutine delete_data_kopdist
   use angpot
   use domdec,only:rank
   use inform,only:deb_Path
   use opdist
   use tinMemory
   implicit none
12 format(2x,'delete_data_kopdist')
   if(deb_Path) print 12

   call shmem_request(opdk,winopdk,[0])
   call shmem_request(iopd,winiopd,[0,0])
   call shmem_request(nbopdist,winnbopdist,[0])
end subroutine
!
!     subroutine alloc_shared_opdist : allocate shared memory pointers for opdist
!     parameter arrays
!
subroutine alloc_shared_opdist
   use sizes
   use atoms
   use domdec
   use opdist
   use mpi
   use tinMemory
   implicit none
!
   if (associated(opdk).and.n.eq.size(opdk)) return

   call shmem_request(opdk,winopdk,[n])
   call shmem_request(iopd,winiopd,[4,n])
end
