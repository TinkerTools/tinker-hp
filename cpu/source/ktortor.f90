!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine ktortor  --  tors-tors parameter assignment  ##
!     ##                                                          ##
!     ##############################################################
!
!> @file ktortor.f90
!> @brief Torsion-torsion parameter assignment and update of the local list.
!
!> @brief Assigns torsion-torsion parameters to adjacent torsion pairs and
!> processes any new or changed values.
!>
!> Reads the TORTORS keywords (atom classes, grid sizes and grid values),
!> checks the periodicity of each grid, spline fits the derivatives about
!> each torsion and the cross derivatives (tbx, tby, tbxy), then matches
!> every bitorsion to a grid (itt, nbtortor, ntortor). Turns off
!> use_tortor when no torsion-torsion term is found.
!> @ingroup params
subroutine ktortor
   use atmlst
   use atmtyp
   use bitor
   use domdec
   use inform
   use iounit
   use keys
   use ktrtor
   use potent
   use tortor
   implicit none
   integer i,j,k,m
   integer ia,ib,ic,id,ie
   integer ita,itb,itc,itd,ite
   integer size,next,ntt
   integer nx,ny,nxy
   real*8 eps
   real*8 tx(maxtgrd2)
   real*8 ty(maxtgrd2)
   real*8 tf(maxtgrd2)
   real*8 tind(maxtgrd2)
   integer tkey(maxtgrd2)
   real*8 bs(0:maxtgrd)
   real*8 cs(0:maxtgrd)
   real*8 ds(0:maxtgrd)
   real*8 tmp1(0:maxtgrd)
   real*8 tmp2(0:maxtgrd)
   real*8 tmp3(0:maxtgrd)
   real*8 tmp4(0:maxtgrd)
   real*8 tmp5(0:maxtgrd)
   real*8 tmp6(0:maxtgrd)
   real*8 tmp7(0:maxtgrd)
   logical header,cyclic
   character*4 pa,pb,pc,pd,pe
   character*20 blank,pt
   character*20 pt1,pt2
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'ktortor '
   if (allocated(ttcnt)) deallocate (ttcnt)
!
!
   blank = '                    '
!
!     process keywords containing torsion-torsion parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:8) .eq. 'TORTORS ') then
         ia = 0
         ib = 0
         ic = 0
         id = 0
         ie = 0
         nx = 0
         ny = 0
         nxy = 0
         do j = 1, maxtgrd2
            tx(j) = 0.0d0
            ty(j) = 0.0d0
            tf(j) = 0.0d0
         end do
         string = record(next:240)
         read (string,*,err=10,end=10)  ia,ib,ic,id,ie,nx,ny
         nxy = nx * ny
!
!     grid points come one, two or three per line
!
         m = i
         j = 0
         do while (j .lt. nxy)
            m = m + 1
            record = keyline(m)
            read (record,*,err=11,end=11)  tx(j+1),ty(j+1),tf(j+1),&
            &tx(j+2),ty(j+2),tf(j+2),tx(j+3),ty(j+3),tf(j+3)
            j = j + 3
            cycle
11          continue
            read (record,*,err=12,end=12)  tx(j+1),ty(j+1),tf(j+1),&
            &tx(j+2),ty(j+2),tf(j+2)
            j = j + 2
            cycle
12          continue
            read (record,*,err=10,end=10)  tx(j+1),ty(j+1),tf(j+1)
            j = j + 1
         end do
10       continue
         if (.not. silent) then
            if (header) then
               header = .false.
               if (rank.eq.0) write (iout,20)
20             format (/,'Additional Torsion-Torsion Parameters :',&
               &//,5x,'Atom Classes',12x,'GridSize1',&
               &5x,'GridSize2',/)
            end if
            if (rank.eq.0) write (iout,30)  ia,ib,ic,id,ie,nx,ny
30          format (1x,5i4,6x,i8,6x,i8)
         end if
         size = 4
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         call numeral (ic,pc,size)
         call numeral (id,pd,size)
         call numeral (ie,pe,size)
         pt = pa//pb//pc//pd//pe
         do j = 1, maxntt
            if (ktt(j).eq.blank .or. ktt(j).eq.pt) then
               ktt(j) = pt
!
!     store the grid values with the first angle changing most
!     rapidly, whatever the order of the keyfile
!
               do k = 1, nxy
                  tind(k) = 360.0d0*ty(k) + tx(k)
                  tkey(k) = k
               end do
               call sort2 (nxy,tind,tkey)
               do k = 1, nxy
                  tind(k) = tf(tkey(k))
               end do
               nx = nxy
               call sort9 (nx,tx)
               ny = nxy
               call sort9 (ny,ty)
               tnx(j) = nx
               tny(j) = ny
               do k = 1, nx
                  ttx(k,j) = tx(k)
               end do
               do k = 1, ny
                  tty(k,j) = ty(k)
               end do
               do k = 1, nxy
                  tbf(k,j) = tind(k)
               end do
               goto 50
            end if
         end do
         if (rank.eq.0) write (iout,40)
40       format (/,' KTORTOR  --  Too many Torsion-Torsion',&
         &' Parameters')
         abort = .true.
50       continue
      end if
   end do
!
!     determine the total number of forcefield parameters
!
   ntt = maxntt
   do i = maxntt, 1, -1
      if (ktt(i) .eq. blank)  ntt = i - 1
   end do
!
!     check whether each torsion-torsion parameter is periodic;
!     assumes the "tbf" array is sorted with both indices in
!     increasing order and the first index changing most rapidly
!
   do i = 1, ntt
      cyclic = .true.
      eps = 0.000001d0
      nx = tnx(i) - 1
      ny = tny(i) - 1
      if (abs(abs(ttx(1,i)-ttx(tnx(i),i))-360.0d0) .gt. eps)&
      &cyclic = .false.
      if (abs(abs(tty(1,i)-tty(tny(i),i))-360.0d0) .gt. eps)&
      &cyclic = .false.
      if (cyclic) then
         do j = 1, tny(i)
            k = (j-1)*tnx(i) + 1
            if (abs(tbf(k,i)-tbf(k+nx,i)) .gt. eps) then
               if (rank.eq.0) write (iout,60)  tbf(k,i),tbf(k+nx,i)
60             format (/,' KTORTOR  --  Warning, Unequal Tor-Tor',&
               &' Values',3x,2f12.5)
            end if
         end do
         k = ny * tnx(i)
         do j = 1, tnx(i)
            if (abs(tbf(j,i)-tbf(j+k,i)) .gt. eps) then
               if (rank.eq.0) write (iout,70)  tbf(j,i),tbf(j+k,i)
70             format (/,' KTORTOR  --  Warning, Unequal Tor-Tor',&
               &' Values',3x,2f12.5)
            end if
         end do
      end if
!
!     spline fit the derivatives about the first torsion
!
      do j = 1, tnx(i)
         tmp1(j-1) = ttx(j,i)
      end do
      m = 0
      do j = 1, tny(i)
         do k = 1, tnx(i)
            tmp2(k-1) = tbf(m+k,i)
         end do
         if (cyclic) then
            call cspline (nx,tmp1,tmp2,bs,cs,ds,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (nx,tmp1,tmp2,bs,cs,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, tnx(i)
            tbx(m+k,i) = bs(k-1)
         end do
         m = m + tnx(i)
      end do
!
!     spline fit the derivatives about the second torsion
!
      do j = 1, tny(i)
         tmp1(j-1) = tty(j,i)
      end do
      m = 1
      do j = 1, tnx(i)
         do k = 1, tny(i)
            tmp2(k-1) = tbf(m+(k-1)*tnx(i),i)
         end do
         if (cyclic) then
            call cspline (ny,tmp1,tmp2,bs,cs,ds,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (ny,tmp1,tmp2,bs,cs,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, tny(i)
            tby(m+(k-1)*tnx(i),i) = bs(k-1)
         end do
         m = m + 1
      end do
!
!     spline fit the cross derivatives about both torsions
!
      m = 1
      do j = 1, tnx(i)
         do k = 1, tny(i)
            tmp2(k-1) = tbx(m+(k-1)*tnx(i),i)
         end do
         if (cyclic) then
            call cspline (ny,tmp1,tmp2,bs,cs,ds,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         else
            call nspline (ny,tmp1,tmp2,bs,cs,tmp3,&
            &tmp4,tmp5,tmp6,tmp7)
         end if
         do k = 1, tny(i)
            tbxy(m+(k-1)*tnx(i),i) = bs(k-1)
         end do
         m = m + 1
      end do
   end do
!
!     assign torsion-torsion parameters for each bitorsion
!
   ntortor = 0
   do i = 1, nbitor
      ia = ibitor(1,i)
      ib = ibitor(2,i)
      ic = ibitor(3,i)
      id = ibitor(4,i)
      ie = ibitor(5,i)
      nbtortor(i) = ntortor
      ita = class(ia)
      itb = class(ib)
      itc = class(ic)
      itd = class(id)
      ite = class(ie)
      size = 4
      call numeral (ita,pa,size)
      call numeral (itb,pb,size)
      call numeral (itc,pc,size)
      call numeral (itd,pd,size)
      call numeral (ite,pe,size)
      pt1 = pa//pb//pc//pd//pe
      pt2 = pe//pd//pc//pb//pa
!
!     find parameters for this torsion-torsion interaction
!
      do j = 1, ntt
         if (ktt(j) .eq. pt1) then
            ntortor = ntortor + 1
            itt(1,ntortor) = i
            itt(2,ntortor) = j
            itt(3,ntortor) = 1
            goto 80
         else if (ktt(j) .eq. pt2) then
            ntortor = ntortor + 1
            itt(1,ntortor) = i
            itt(2,ntortor) = j
            itt(3,ntortor) = -1
            goto 80
         end if
      end do
80    continue
   end do
!
!     turn off the torsion-torsion potential if it is not used
!
   if (ntortor .eq. 0)  use_tortor = .false.
   return
end
!
!> @brief Builds the list of the torsion-torsion terms of the local
!> bitorsions (tortorglob, ntortorloc).
!>
!> The number of terms found for each bitorsion is cached in ttcnt, so
!> that the parameter search is done only once per bitorsion.
!> @ingroup params
subroutine ktortor_update
   use atmlst
   use atmtyp
   use bitor
   use domdec
   use inform
   use iounit
   use keys
   use ktrtor
   use potent
   use tortor
   use bitor, only: nbitor
   implicit none
   integer q
   integer i,j
   integer ia,ib,ic,id,ie
   integer ita,itb,itc,itd,ite
   integer size,ntt
   integer iibitor,tortorcount,ntortorloc1
   character*4 pa,pb,pc,pd,pe
   character*20 blank
   character*20 pt1,pt2
!
   if (deb_Path) write(iout,*), 'ktortor_update '
!
!
   blank = '                    '
   ntt = maxntt
   do i = maxntt, 1, -1
      if (ktt(i) .eq. blank)  ntt = i - 1
   end do
   if (allocated(tortorglob)) deallocate(tortorglob)
   if (allocated(ttcnt)) then
      if (ubound(ttcnt,1).ne.nbitor) deallocate (ttcnt)
   end if
   if (.not.allocated(ttcnt)) then
      allocate (ttcnt(nbitor))
      ttcnt = -1
   end if
   allocate (tortorglob(nbitorloc))
   ntortorloc = 0
   do i = 1, nbitorloc
      iibitor = bitorsglob(i)
      if (ttcnt(iibitor).ge.0) then
         do q = 1, ttcnt(iibitor)
            ntortorloc = ntortorloc + 1
            tortorglob(ntortorloc) = nbtortor(iibitor) + q
         end do
         cycle
      end if
      ia = ibitor(1,iibitor)
      ib = ibitor(2,iibitor)
      ic = ibitor(3,iibitor)
      id = ibitor(4,iibitor)
      ie = ibitor(5,iibitor)
      ita = class(ia)
      itb = class(ib)
      itc = class(ic)
      itd = class(id)
      ite = class(ie)
      size = 4
      call numeral (ita,pa,size)
      call numeral (itb,pb,size)
      call numeral (itc,pc,size)
      call numeral (itd,pd,size)
      call numeral (ite,pe,size)
      pt1 = pa//pb//pc//pd//pe
      pt2 = pe//pd//pc//pb//pa
      tortorcount = nbtortor(iibitor)
      ntortorloc1 = 0
!
!     find parameters for this torsion-torsion interaction
!
      do j = 1, ntt
         if (ktt(j) .eq. pt1) then
            ntortorloc = ntortorloc + 1
            ntortorloc1 = ntortorloc1 + 1
            tortorglob(ntortorloc) = tortorcount + ntortorloc1
            goto 90
         else if (ktt(j) .eq. pt2) then
            ntortorloc = ntortorloc + 1
            ntortorloc1 = ntortorloc1 + 1
            tortorglob(ntortorloc) = tortorcount + ntortorloc1
            goto 90
         end if
      end do
90    continue
      ttcnt(iibitor) = ntortorloc1
   end do
   return
end
