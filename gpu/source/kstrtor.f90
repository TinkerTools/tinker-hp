!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine kstrtor  --  find stretch-torsion parameters  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "kstrtor" assigns stretch-torsion parameters to torsions
!     needing them, and processes any new or changed values
!
!
#include "tinker_macro.h"
module kstrtor_inl
   interface fron_conv_base_inl
      module procedure front_convert_base3
      module procedure front_convert_base5
   end interface
contains
   include "fb_conv_base.inc.f90"
end module

subroutine kstrtor(init)
   use atmlst
   use atmtyp
   use couple
   use domdec
   use inform
   use iounit
   use config, only: count_key, fetch_key
   use ksttor
   use kstrtor_inl
   use potent
   use status, only: failed, status_t
   use tinheader
   use tinMemory,only:prmem_request
#ifdef _OPENACC
   use thrust
#endif
   use utils    ,only:is_find8
   use sizes    ,only:tinkerdebug
   use strtor
   use tors
   implicit none
   integer i,j,k,nbt,nbt_sys
   integer ia,ib,ic,id
   integer ita,itb,itc,itd
   integer iitors,strtorcount,nstrtorloc1
   integer nstrtorloc_cap
   integer zero
   integer occurrence_index,value_count
   integer ivals(4)
   !integer size
#ifdef USE_NVSHMEM_CUDA
   integer ipe,ind
#endif
   integer :: isys=0
   integer*8 pt,pt0
   real(t_p) bt1,bt2,bt3
   real(t_p) bt4,bt5,bt6
   real(t_p) bt7,bt8,bt9
   real(t_p) rvals(9)
   logical header,swap
   character*4 pa,pb,pc,pd
   character*4 zeros
   character*16 blank
   type(status_t) :: key_status
   parameter(zero=0)
   logical,intent(in):: init
!
   blank = '                '
   zeros = '0000'
   if (init) then
!
!     process keywords containing stretch-torsion parameters
!
      if (deb_Path) print*,'kstrtor init'
      header = .true.
      do occurrence_index = 1, count_key('STRTORS')
         ivals = 0
         rvals = 0.0_ti_p
         call fetch_key ('STRTORS',ivals,rvals,key_status,count=value_count,&
            &occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         ia = ivals(1)
         ib = ivals(2)
         ic = ivals(3)
         id = ivals(4)
         bt1 = rvals(1)
         bt2 = rvals(2)
         bt3 = rvals(3)
         bt4 = rvals(4)
         bt5 = rvals(5)
         bt6 = rvals(6)
         bt7 = rvals(7)
         bt8 = rvals(8)
         bt9 = rvals(9)
         if (.not. silent) then
            if (header) then
               header = .false.
               if (rank.eq.0) write (iout,20)
20             format (/,' Additional Stretch-Torsion Parameters :',&
                  &//,5x,'Atom Classes',10x,'Stretch',&
                  &9x,'1-Fold',6x,'2-Fold',6x,'3-Fold',/)
            end if
            if (rank.eq.0) write (iout,30) ia,ib,ic,id,bt1,bt2,bt3,&
               &bt4,bt5,bt6,bt7,bt8,bt9
30          format (2x,4i4,8x,'1st Bond',3x,3f12.3,&
               &/,26x,'2nd Bond',3x,3f12.3,&
               &/,26x,'3rd Bond',3x,3f12.3)
         end if
!             size = 4
!             call numeral (ita,pa,size)
!             call numeral (itb,pb,size)
!             call numeral (itc,pc,size)
!             call numeral (itd,pd,size)
         if (itb .lt. itc) then
!                pt = pa//pb//pc//pd
            call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
         else if (itc .lt. itb) then
!                pt = pd//pc//pb//pa
            call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
         else if (ita .le. itd) then
!                pt = pa//pb//pc//pd
            call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
         else if (itd .lt. ita) then
!                pt = pd//pc//pb//pa
            call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
         end if
         do j = 1, maxnbt
            if (kbt(j).eq.-1 .or. kbt(j).eq.pt) then
               kbt(j) = pt
               btcon(4,j) = bt4
               btcon(5,j) = bt5
               btcon(6,j) = bt6
               if (swap) then
                  btcon(1,j) = bt7
                  btcon(2,j) = bt8
                  btcon(3,j) = bt9
                  btcon(7,j) = bt1
                  btcon(8,j) = bt2
                  btcon(9,j) = bt3
               else
                  btcon(1,j) = bt1
                  btcon(2,j) = bt2
                  btcon(3,j) = bt3
                  btcon(7,j) = bt7
                  btcon(8,j) = bt8
                  btcon(9,j) = bt9
               end if
               goto 50
            end if
         end do
         if (rank.eq.0) write (iout,40)
40       format (/,' KSTRTOR  --  Too many Stretch-Torsion',&
            &' Parameters')
         abort = .true.
50       continue
      end do
!
!       determine the total number of forcefield parameters
!
      nbt = maxnbt
      do i = maxnbt, 1, -1
         if (kbt(i) .eq. -1)  nbt = i - 1
      end do
!
!       assign the stretch-torsion parameters for each torsion
!
      nstrtor = 0
      if (nbt .ne. 0) then
         do i = 1, ntors
            ia = itors(1,i)
            ib = itors(2,i)
            ic = itors(3,i)
            id = itors(4,i)
            nbstrtor(i) = nstrtor
            ita = class(ia)
            itb = class(ib)
            itc = class(ic)
            itd = class(id)
!             size = 4
!             call numeral (ita,pa,size)
!             call numeral (itb,pb,size)
!             call numeral (itc,pc,size)
!             call numeral (itd,pd,size)
            if (itb .lt. itc) then
!                pt = pa//pb//pc//pd
               call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
               call fron_conv_base_inl(zero,zero,itb,itc,zero,pt0)
               swap = .false.
            else if (itc .lt. itb) then
!                pt = pd//pc//pb//pa
               call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
               call fron_conv_base_inl(zero,zero,itc,itb,zero,pt0)
               swap = .true.
            else if (ita .le. itd) then
!                pt = pa//pb//pc//pd
               call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
               call fron_conv_base_inl(zero,zero,itb,itc,zero,pt0)
               swap = .false.
            else if (itd .lt. ita) then
!                pt = pd//pc//pb//pa
               call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
               call fron_conv_base_inl(zero,zero,itc,itb,zero,pt0)
               swap = .true.
            end if
            do j = 1, nbt
               if (kbt(j) .eq. pt) then
                  nstrtor = nstrtor + 1
                  kst(4,nstrtor) = btcon(4,j)
                  kst(5,nstrtor) = btcon(5,j)
                  kst(6,nstrtor) = btcon(6,j)
                  if (swap) then
                     kst(1,nstrtor) = btcon(7,j)
                     kst(2,nstrtor) = btcon(8,j)
                     kst(3,nstrtor) = btcon(9,j)
                     kst(7,nstrtor) = btcon(1,j)
                     kst(8,nstrtor) = btcon(2,j)
                     kst(9,nstrtor) = btcon(3,j)
                  else
                     kst(1,nstrtor) = btcon(1,j)
                     kst(2,nstrtor) = btcon(2,j)
                     kst(3,nstrtor) = btcon(3,j)
                     kst(7,nstrtor) = btcon(7,j)
                     kst(8,nstrtor) = btcon(8,j)
                     kst(9,nstrtor) = btcon(9,j)
                  end if
                  ! construct the system class parameter
                  if (.not.is_find8(kbt_sys(1),isys,kbt(j))) then
                     isys = isys +1
                     kbt_sys(isys) = kbt(j)
                  end if
                  ist(1,nstrtor) = i
                  do k = 1, n12(ia)
                     if (i12(k,ia) .eq. ib) then
                        ist(2,nstrtor) = bndlist(k,ia)
                        goto 60
                     endif
                  end do
60                continue
                  do k = 1, n12(ib)
                     if (i12(k,ib) .eq. ic) then
                        ist(3,nstrtor) = bndlist(k,ib)
                        goto 70
                     end if
                  end do
70                continue
                  do k = 1, n12(ic)
                     if (i12(k,ic) .eq. id) then
                        ist(4,nstrtor) = bndlist(k,ic)
                        goto 100
                     end if
                  end do
               end if
            end do
            do j = 1, nbt
               if (kbt(j) .eq. pt0) then
                  nstrtor = nstrtor + 1
                  kst(4,nstrtor) = btcon(4,j)
                  kst(5,nstrtor) = btcon(5,j)
                  kst(6,nstrtor) = btcon(6,j)
                  if (swap) then
                     kst(1,nstrtor) = btcon(7,j)
                     kst(2,nstrtor) = btcon(8,j)
                     kst(3,nstrtor) = btcon(9,j)
                     kst(7,nstrtor) = btcon(1,j)
                     kst(8,nstrtor) = btcon(2,j)
                     kst(9,nstrtor) = btcon(3,j)
                  else
                     kst(1,nstrtor) = btcon(1,j)
                     kst(2,nstrtor) = btcon(2,j)
                     kst(3,nstrtor) = btcon(3,j)
                     kst(7,nstrtor) = btcon(7,j)
                     kst(8,nstrtor) = btcon(8,j)
                     kst(9,nstrtor) = btcon(9,j)
                  end if
                  ! construct the system class parameter
                  if (.not.is_find8(kbt_sys(1),isys,kbt(j))) then
                     isys = isys +1
                     kbt_sys(isys) = kbt(j)
                  end if
                  ist(1,nstrtor) = i
                  do k = 1, n12(ia)
                     if (i12(k,ia) .eq. ib) then
                        ist(2,nstrtor) = bndlist(k,ia)
                        goto 80
                     endif
                  end do
80                continue
                  do k = 1, n12(ib)
                     if (i12(k,ib) .eq. ic) then
                        ist(3,nstrtor) = bndlist(k,ib)
                        goto 90
                     end if
                  end do
90                continue
                  do k = 1, n12(ic)
                     if (i12(k,ic) .eq. id) then
                        ist(4,nstrtor) = bndlist(k,ic)
                        goto 100
                     end if
                  end do
               end if
            end do
100         continue
         end do
         kbt_sys(0) = isys
      end if
!
!       turn off the stretch-torsion potential if it is not used
!
      if (nstrtor .eq. 0)  use_strtor = .false.
!
!     Upload data Stretch Bend data on Device
!
      if (deb_Path) print*, 'nbt',nbt,int(kbt_sys(0),4)
      if (use_strtor) then
         !print*,nstrtor,isys
         call upload_device_kstrtor
      else
         call delete_data_kstrtor
         return
      end if
   end if
!     nbt = maxnbt
!     do i = maxnbt, 1, -1
!        if (kbt(i) .eq. -1)  nbt = i - 1
!     end do
   nbt = size_i8_to_i(kbt_sys(0))

   call prmem_request(strtorglob,ntorsloc,async=.true.)

!$acc serial present(nstrtorloc) async
   nstrtorloc = 0
!$acc end serial

   if (nbt .ne. 0) then
!$acc parallel loop &
#ifdef USE_NVSHMEM_CUDA
!$acc         present(nstrtorloc,nstrtor,strtorglob, &
#else
!$acc         present(nstrtorloc,nstrtor,strtorglob,itors, &
#endif
!$acc   torsglob,nbstrtor) async
      do i = 1, ntorsloc
         iitors = torsglob(i)
#ifdef USE_NVSHMEM_CUDA
         ipe = (iitors-1)/ntors_pe
         ind = mod((iitors-1),ntors_pe) +1
         ia = d_itors(ipe)%pel(1,ind)
         ib = d_itors(ipe)%pel(2,ind)
         ic = d_itors(ipe)%pel(3,ind)
         id = d_itors(ipe)%pel(4,ind)
#else
         ia = itors(1,iitors)
         ib = itors(2,iitors)
         ic = itors(3,iitors)
         id = itors(4,iitors)
#endif
         strtorcount = nbstrtor(iitors)
         nstrtorloc1 = 0
         ita = class(ia)
         itb = class(ib)
         itc = class(ic)
         itd = class(id)
!           size = 4
!           call numeral (ita,pa,size)
!           call numeral (itb,pb,size)
!           call numeral (itc,pc,size)
!           call numeral (itd,pd,size)
         if (itb .lt. itc) then
!              pt = pa//pb//pc//pd
            call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
            call fron_conv_base_inl(zero,zero,itb,itc,zero,pt0)
         else if (itc .lt. itb) then
!              pt = pd//pc//pb//pa
            call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
            call fron_conv_base_inl(zero,zero,itc,itb,zero,pt0)
         else if (ita .le. itd) then
!              pt = pa//pb//pc//pd
            call fron_conv_base_inl(zero,ita,itb,itc,itd,pt)
            call fron_conv_base_inl(zero,zero,itb,itc,zero,pt0)
         else if (itd .lt. ita) then
!              pt = pd//pc//pb//pa
            call fron_conv_base_inl(zero,itd,itc,itb,ita,pt)
            call fron_conv_base_inl(zero,zero,itc,itb,zero,pt0)
         end if
         do j = 1, nbt
            if (kbt_sys(j) .eq. pt .or. kbt_sys(j).eq. pt0) then
!$acc atomic capture
               nstrtorloc = nstrtorloc + 1
               nstrtorloc_cap = nstrtorloc
!$acc end atomic
               nstrtorloc1 = nstrtorloc1 + 1
               strtorglob(nstrtorloc_cap) = strtorcount + nstrtorloc1
               exit
            end if
         end do
      end do
!$acc update host(nstrtorloc) async
   end if

end

subroutine upload_device_kstrtor
   use parallel, only: get_host_comm
   use domdec,only: rank
   use inform,only: deb_Path
   use ksttor
   use mpi   ,only: MPI_BARRIER
   use sizes ,only: tinkerdebug
   use strtor
   implicit none
   integer ierr

#ifdef _OPENACC
12 format(2x,'upload_device_kstrtor')
   if(deb_Path) print 12
   call MPI_BARRIER(get_host_comm(),ierr)
#endif

!$acc enter data copyin(nstrtorloc,nstrtor)
!$acc update device(ist,kst,nbstrtor)
!$acc update device(kbt,kbt_sys)
end subroutine

subroutine delete_data_kstrtor
   use domdec,only: rank
   use inform,only: deb_Path
   use ksttor
   use sizes ,only: tinkerdebug
   use strtor
   use tinMemory
   implicit none

12 format(2x,'delete_data_kstrtor')
   if(deb_Path) print 12

!$acc exit data delete(nstrtorloc,nstrtor)
   call shmem_request(ist,     winist,    [0,0],config=mhostacc)
   call shmem_request(kst,     winkst,    [0,0],config=mhostacc)
   call shmem_request(nbstrtor,winnbstrtor, [0],config=mhostacc)
end subroutine
