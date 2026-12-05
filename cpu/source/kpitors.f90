!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine kpitors  --  find pi-orbital torsion parameters  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file kpitors.f90
!> @brief Pi-orbital torsion parameter assignment.
!
!> @brief Assigns pi-orbital torsion parameters to torsions needing them,
!> and processes any new or changed values.
!>
!> Reads the PITORS keywords into kpt and ptcon, then for each bond whose
!> two atoms have three neighbors each, looks up the parameter by the
!> atom classes of the bond and fills npitors, kpit, the six atoms ipit
!> (two neighbors of each bonded atom and the bonded atoms) and the
!> per-bond offsets nbpitors. Turns off use_pitors if there are no
!> pi-orbital torsions.
!> @ingroup params
subroutine kpitors
   use atmlst
   use atmtyp
   use bond
   use couple
   use domdec
   use inform
   use iounit
   use keys
   use kpitor
   use pitors
   use potent
   use tors
   implicit none
   integer i,j,npt
   integer ia,ib
   integer ita,itb
   integer size,next
   real*8 tp
   logical header
   character*4 pa,pb
   character*8 blank,pt
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kpitors '
   if (allocated(ptcnt)) deallocate (ptcnt)
!
!
   blank = '        '
!
!     process keywords containing pi-orbital torsion parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:7) .eq. 'PITORS ') then
         ia = 0
         ib = 0
         tp = 0.0d0
         string = record(next:240)
         read (string,*,err=10,end=10)  ia,ib,tp
10       continue
         if (.not. silent) then
            if (header) then
               header = .false.
               if (rank.eq.0) write (iout,20)
20             format (/,' Additional Pi-Orbital Torsion',&
               &' Parameters :',&
               &//,5x,'Atom Classes',7x,'2-Fold',/)
            end if
            if (rank.eq.0) write (iout,30)  ia,ib,tp
30          format (6x,2i4,4x,f12.3)
         end if
         size = 4
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         if (ia .le. ib) then
            pt = pa//pb
         else
            pt = pb//pa
         end if
         do j = 1, maxnpt
            if (kpt(j).eq.blank .or. kpt(j).eq.pt) then
               kpt(j) = pt
               ptcon(j) = tp
               goto 50
            end if
         end do
         if (rank.eq.0) write (iout,40)
40       format (/,' KPITORS  --  Too many Pi-Orbital Torsion',&
         &' Parameters')
         abort = .true.
50       continue
      end if
   end do
!
!     determine the total number of forcefield parameters
!
   npt = maxnpt
   do i = maxnpt, 1, -1
      if (kpt(i) .eq. blank)  npt = i - 1
   end do
!
!     assign pi-orbital torsion parameters as required
!
   npitors = 0
   if (npt .ne. 0) then
      do i = 1, nbond
         ia = ibnd(1,i)
         ib = ibnd(2,i)
         nbpitors(i) = npitors
         if (n12(ia).eq.3 .and. n12(ib).eq.3) then
            ita = class(ia)
            itb = class(ib)
            size = 4
            call numeral (ita,pa,size)
            call numeral (itb,pb,size)
            if (ita .le. itb) then
               pt = pa//pb
            else
               pt = pb//pa
            end if
            do j = 1, npt
               if (kpt(j) .eq. pt) then
                  npitors = npitors + 1
                  kpit(npitors) = ptcon(j)
                  ipit(1,npitors) = i12(1,ia)
                  ipit(2,npitors) = i12(2,ia)
                  ipit(3,npitors) = ia
                  ipit(4,npitors) = ib
                  ipit(5,npitors) = i12(1,ib)
                  ipit(6,npitors) = i12(2,ib)
                  if (i12(1,ia) .eq. ib)&
                  &ipit(1,npitors) = i12(3,ia)
                  if (i12(2,ia) .eq. ib)&
                  &ipit(2,npitors) = i12(3,ia)
                  if (i12(1,ib) .eq. ia)&
                  &ipit(5,npitors) = i12(3,ib)
                  if (i12(2,ib) .eq. ia)&
                  &ipit(6,npitors) = i12(3,ib)
                  goto 60
               end if
            end do
         end if
60       continue
      end do
   end if
!
!     turn off the pi-orbital torsion potential if it is not used
!
   if (npitors .eq. 0)  use_pitors = .false.
   return
end
!
!> @brief Builds the list of the pi-orbital torsions of this process after
!> a domain decomposition update.
!>
!> Fills pitorsglob and npitorsloc with the global indices of the
!> pi-orbital torsions of the local bonds (bndglob), repeating the
!> lookup of kpitors the first time and caching the number of terms per
!> bond in ptcnt.
!> @ingroup params
subroutine kpitors_update
   use atmlst
   use atmtyp
   use bond
   use couple
   use domdec
   use inform
   use iounit
   use keys
   use kpitor
   use pitors
   use potent
   use tors
   use bond, only: nbond
   implicit none
   integer q
   integer i,j,npt
   integer ia,ib
   integer ibond,pitorscount,npitorsloc1
   integer ita,itb
   integer size
   character*4 pa,pb
   character*8 blank,pt
!
   if (deb_Path) write(iout,*), 'kpitors_update '
!
!
   blank = '        '
   npt = maxnpt
   do i = maxnpt, 1, -1
      if (kpt(i) .eq. blank)  npt = i - 1
   end do
   if (allocated(pitorsglob)) deallocate(pitorsglob)
   if (allocated(ptcnt)) then
      if (ubound(ptcnt,1).ne.nbond) deallocate (ptcnt)
   end if
   if (.not.allocated(ptcnt)) then
      allocate (ptcnt(nbond))
      ptcnt = -1
   end if
   allocate (pitorsglob(ntorsloc))
   npitorsloc = 0
   if (npt .ne. 0) then
      do i = 1, nbondloc
         ibond = bndglob(i)
         ia = ibnd(1,ibond)
         ib = ibnd(2,ibond)
         pitorscount = nbpitors(ibond)
         npitorsloc1 = 0
         if (ptcnt(ibond).ge.0) then
            do q = 1, ptcnt(ibond)
               npitorsloc = npitorsloc + 1
               pitorsglob(npitorsloc) = nbpitors(ibond) + q
            end do
            cycle
         end if
         if (n12(ia).eq.3 .and. n12(ib).eq.3) then
            ita = class(ia)
            itb = class(ib)
            size = 4
            call numeral (ita,pa,size)
            call numeral (itb,pb,size)
            if (ita .le. itb) then
               pt = pa//pb
            else
               pt = pb//pa
            end if
            do j = 1, npt
               if (kpt(j) .eq. pt) then
                  npitorsloc = npitorsloc + 1
                  npitorsloc1 = npitorsloc1 + 1
                  pitorsglob(npitorsloc) = pitorscount + npitorsloc1
                  goto 70
               end if
            end do
         end if
70       continue
         ptcnt(ibond) = npitorsloc1
      end do
   end if
   return
end
