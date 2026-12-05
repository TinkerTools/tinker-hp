
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine kgeom  --  restraint term parameter assignment  ##
!     ##                                                             ##
!     #################################################################
!
!
!     "kgeom" asisgns parameters for geometric restraint terms
!     to be included in the potential energy calculation
!
!
#include "tinker_macro.h"
subroutine kgeom(init)
   use parallel, only: get_host_comm
   use atmlst
   use argue  ,only: arg
   use atmtyp
   use atoms
   use bound
   use couple
   use domdec
   use files  ,only: filename,leng
   use group
   use iounit
   use inform ,only: abort,app_id,deb_Path,dynamic_a
   use config, only: fetch_key, has_key
   use kgeoms
   use molcul
   use status, only: failed, status_t
   use USampling ,only: init_USampling,US_enable
   use potent
   use tinMemory, only: prmem_request
   use tinheader ,only: ti_p,re_p
   implicit none
   integer i,j,k,l,ncap
   integer ip,next
   integer iword,word_index,ipos,jpos
   integer geom_occurrence(10)
   integer ia,ib,ic,id
   integer sizegroup,nfar
   integer n_capture
   real(t_p) p1,p2,p3,p4,p5
   real(t_p) d1,d2,d3
   real(t_p) a1,a2,a3
   real(t_p) t1,t2,t3
   real(t_p) g1,g2,g3
   real(t_p) xr,yr,zr
   real(t_p) xcm,ycm,zcm
   real(t_p) geometry,weigh
   real(t_p) xad,yad,zad
   real(t_p) xbd,ybd,zbd
   real(t_p) xcd,ycd,zcd
   real(t_p) c1,c2,c3
   real(t_p) vol,ratio
   logical exist,keep,axis_first
   logical intermol
   character*1 letter
   character*20 keyword
   character*240 string
   character(len=20), parameter :: GeomWord(10) = &
      &[character(len=20) :: 'RESTRAIN-POSITION','RESTRAIN-BACKBONE',&
      &'RESTRAIN-PLANE','RESTRAIN-DISTANCE','RESTRAIN-ANGLE',&
      &'RESTRAIN-TORSION','RESTRAIN-GROUPS','ENFORCE-CHIRALITY',&
      &'BASIN','WALL']
   type(status_t) :: key_status
   logical init,docompute
   real(t_p) xa,ya,za,xb,yb,zb
   real(t_p) pos(3,4)
   real(t_p), allocatable :: posgroup(:,:)
!
!$acc update host(x,y,z) async
!$acc wait
   if (init) then
!
!     allocate global arrays
!
      if (deb_Path) print*,'kgeom'
      call alloc_shared_geom
!
!       set the default values for the restraint variables
!
      npfix = 0
      ndfix = 0
      nafix = 0
      ntfix = 0
      ngfix = 0
      nchir = 0
      depth = 0.0_ti_p
      width = 0.0_ti_p
      use_basin = .false.
      use_wall = .false.
!
!       search the keywords for restraint parameters
!
      geom_occurrence = 1
      do
!
!       the restraint terms share counters and locals: take the next
!       record of these keywords in file order
!
         iword = 0
         ipos = 0
         do word_index = 1, 10
            if (has_key(GeomWord(word_index),occurrence=geom_occurrence(word_index),&
               &index=jpos)) then
               if (iword.eq.0 .or. jpos.lt.ipos) then
                  iword = word_index
                  ipos = jpos
               end if
            end if
         end do
         if (iword .eq. 0) exit
         call fetch_key (GeomWord(iword),string,key_status,&
            &occurrence=geom_occurrence(iword))
         geom_occurrence(iword) = geom_occurrence(iword) + 1
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         keyword = GeomWord(iword)
!       the legacy offset of the string after the keyword
         next = len_trim(keyword) + 1
!
!       get atom restrained to a specified position range
!
         if (keyword(1:18) .eq. 'RESTRAIN-POSITION ') then
            ia = 0
            ib = 0
            p1 = 0.0d0
            p2 = 0.0d0
            p3 = 0.0d0
            p4 = 0.0d0
            p5 = 0.0d0
            next = 1
            call getword (string,letter,next)
            if (letter .eq. ' ') then
               call getnumb (string,ia,next)
               if (ia.ge.1 .and. ia.le.n) then
                  p1 = x(ia)
                  p2 = y(ia)
                  p3 = z(ia)
                  string = string(next:240)
                  read (string,*,err=10,end=10)  p1,p2,p3,p4,p5
10                continue
                  if (p4 .eq. 0.0d0)  p4 = 100.0d0
                  npfix = npfix + 1
                  ipfix(npfix) = ia
                  kpfix(1,npfix) = 1
                  kpfix(2,npfix) = 1
                  kpfix(3,npfix) = 1
                  xpfix(npfix) = p1
                  ypfix(npfix) = p2
                  zpfix(npfix) = p3
                  pfix(1,npfix) = p4
                  pfix(2,npfix) = p5
               else if (ia.ge.-n .and. ia.le.-1) then
                  ia = abs(ia)
                  call getnumb (string,ib,next)
                  ib = min(abs(ib),n)
                  string = string(next:240)
                  read (string,*,err=11,end=11)  p1,p2
11                continue
                  if (p1 .eq. 0.0d0)  p1 = 100.0d0
                  do j = ia, ib
                     npfix = npfix + 1
                     ipfix(npfix) = j
                     kpfix(1,npfix) = 1
                     kpfix(2,npfix) = 1
                     kpfix(3,npfix) = 1
                     xpfix(npfix) = x(j)
                     ypfix(npfix) = y(j)
                     zpfix(npfix) = z(j)
                     pfix(1,npfix) = p1
                     pfix(2,npfix) = p2
                  end do
               end if
            else
               call upcase (letter)
               read (string,*,err=12,end=12)  ia
               string = string(next:240)
               read (string,*,err=12,end=12)  p1,p2,p3
12             continue
               if (p2 .eq. 0.0d0)  p2 = 100.0d0
               npfix = npfix + 1
               ipfix(npfix) = ia
               kpfix(1,npfix) = 0
               kpfix(2,npfix) = 0
               kpfix(3,npfix) = 0
               if (letter .eq. 'X') then
                  kpfix(1,npfix) = 1
                  xpfix(npfix) = p1
               else if (letter .eq. 'Y') then
                  kpfix(2,npfix) = 1
                  ypfix(npfix) = p1
               else if (letter .eq. 'Z') then
                  kpfix(3,npfix) = 1
                  zpfix(npfix) = p1
               end if
               pfix(1,npfix) = p2
               pfix(2,npfix) = p3
            end if
!
!       restrain backbone atoms at their initial position (equilibration phase)
!
         else if (keyword(1:18) .eq. 'RESTRAIN-BACKBONE ') then
            p1 = 0.0_ti_p
            read (string,*,err=14,end=14)  p1
14          continue
            if (p1.eq.0.0_ti_p) p1 = 100.0_ti_p
            do j = 1, n
               if (name(j).eq.'CA') then
                  npfix = npfix + 1
                  ipfix(npfix) = j
                  kpfix(1,npfix) = 1
                  kpfix(2,npfix) = 1
                  kpfix(3,npfix) = 1
                  xpfix(npfix) = x(j)
                  ypfix(npfix) = y(j)
                  zpfix(npfix) = z(j)
                  pfix(1,npfix) = p1
                  pfix(2,npfix) = 0.0_ti_p
               end if
            end do
!
!     get atom restrained to a plane (one coordinate fixed): axis
!     letter first, then atom, coordinate, force and flat-bottom range
!
         else if (keyword(1:15) .eq. 'RESTRAIN-PLANE ') then
            ia = 0
            p1 = 0.0d0
            p2 = 0.0d0
            p3 = 0.0d0
            letter = ' '
            next = 1
            call getword (string,letter,next)
            call upcase (letter)
            axis_first = scan(string(1:next-1),'0123456789') .eq. 0
            string = string(next:240)
            read (string,*,err=20,end=20)  ia,p1,p2,p3
20          continue
            if (.not.axis_first .or. ia.lt.1 .or. ia.gt.n .or.&
               &(letter.ne.'X' .and. letter.ne.'Y' .and. letter.ne.'Z')) then
               if (rank.eq.0) write (iout,21)
21             format (/,' KGEOM  --  RESTRAIN-PLANE Expects X, Y or Z,',&
                  &' then an Atom, a Coordinate [Force [Range]]')
               call fatal
            end if
            if (p2 .eq. 0.0d0)  p2 = 100.0d0
            npfix = npfix + 1
            ipfix(npfix) = ia
            kpfix(1,npfix) = 0
            kpfix(2,npfix) = 0
            kpfix(3,npfix) = 0
            if (letter .eq. 'X') then
               kpfix(1,npfix) = 1
               xpfix(npfix) = p1
            else if (letter .eq. 'Y') then
               kpfix(2,npfix) = 1
               ypfix(npfix) = p1
            else if (letter .eq. 'Z') then
               kpfix(3,npfix) = 1
               zpfix(npfix) = p1
            end if
            pfix(1,npfix) = p2
            pfix(2,npfix) = p3
!
!       get atoms restrained to a specified distance range
!
         else if (keyword(1:18) .eq. 'RESTRAIN-DISTANCE ') then
            d1 = 100.0_ti_p
            d2 = 0.0_ti_p
            d3 = 0.0_ti_p
            exist = .false.
            read (string,*,err=40,end=40)  ia,ib,d1,d2
            exist = .true.
40          continue
            read (string,*,err=50,end=50)  ia,ib,d1,d2,d3
50          continue
            if (.not. exist) then
               xr = x(ia) - x(ib)
               yr = y(ia) - y(ib)
               zr = z(ia) - z(ib)
               intermol = (molcule(ia) .ne. molcule(ib))
               if (use_bounds .and. intermol)  call image (xr,yr,zr)
               d2 = sqrt(xr*xr + yr*yr + zr*zr)
            end if
            if (d3 .eq. 0.0_ti_p)  d3 = d2
            ndfix = ndfix + 1
            idfix(1,ndfix) = ia
            idfix(2,ndfix) = ib
            dfix(1,ndfix) = d1
            dfix(2,ndfix) = d2
            dfix(3,ndfix) = d3
!
!       get atoms restrained to a specified angle range
!
         else if (keyword(1:15) .eq. 'RESTRAIN-ANGLE ') then
            a1 = 10.0_ti_p
            a2 = 0.0_ti_p
            a3 = 0.0_ti_p
            exist = .false.
            read (string,*,err=70,end=70)  ia,ib,ic,a1,a2
            exist = .true.
70          continue
            read (string,*,err=80,end=80)  ia,ib,ic,a1,a2,a3
80          continue
            if (.not. exist)  a2 = geometry (ia,ib,ic,0)
            if (a3 .eq. 0.0_ti_p)  a3 = a2
            nafix = nafix + 1
            iafix(1,nafix) = ia
            iafix(2,nafix) = ib
            iafix(3,nafix) = ic
            afix(1,nafix) = a1
            afix(2,nafix) = a2
            afix(3,nafix) = a3
!
!       get atoms restrained to a specified torsion range
!
         else if (keyword(1:17).eq.'RESTRAIN-TORSION ') then
            t1 = 1.0_ti_p
            t2 = 0.0_ti_p
            t3 = 0.0_ti_p
            exist = .false.
            read (string,*,err=100,end=100)  ia,ib,ic,id,t1,t2
            exist = .true.
100         continue
            read (string,*,err=110,end=110)  ia,ib,ic,id,t1,t2,t3
            exist = .true.
110         continue
            if (.not. exist)  t2 = geometry (ia,ib,ic,id)
            if (t3 .eq. 0.0_ti_p)  t3 = t2
            do while (t2 .gt. 180.0_ti_p)
               t2 = t2 - 360.0_ti_p
            end do
            do while (t2 .lt. -180.0_ti_p)
               t2 = t2 + 360.0_ti_p
            end do
            do while (t3 .gt. 180.0_ti_p)
               t3 = t3 - 360.0_ti_p
            end do
            do while (t3 .lt. -180.0_ti_p)
               t3 = t3 + 360.0_ti_p
            end do
            ntfix = ntfix + 1
            itfix(1,ntfix) = ia
            itfix(2,ntfix) = ib
            itfix(3,ntfix) = ic
            itfix(4,ntfix) = id
            tfix(1,ntfix) = t1
            tfix(2,ntfix) = t2
            tfix(3,ntfix) = t3
!
!       get groups restrained to a specified distance range
!
         else if (keyword(1:16) .eq. 'RESTRAIN-GROUPS ') then
            g1 = 100.0_ti_p
            g2 = 0.0_ti_p
            g3 = 0.0_ti_p
            exist = .false.
            read (string,*,err=130,end=130)  ia,ib,g1,g2
            exist = .true.
130         continue
            read (string,*,err=140,end=140)  ia,ib,g1,g2,g3
140         continue
            if (.not. exist) then
               xcm = 0.0_ti_p
               ycm = 0.0_ti_p
               zcm = 0.0_ti_p
               do j = igrp(1,ia), igrp(2,ia)
                  k = kgrp(j)
                  weigh = mass(k)
                  xcm = xcm + x(k)*weigh
                  ycm = ycm + y(k)*weigh
                  zcm = zcm + z(k)*weigh
               end do
               weigh = max(1.0_ti_p,grpmass(ia))
               xr = xcm / weigh
               yr = ycm / weigh
               zr = zcm / weigh
               xcm = 0.0_ti_p
               ycm = 0.0_ti_p
               zcm = 0.0_ti_p
               do j = igrp(1,ib), igrp(2,ib)
                  k = kgrp(j)
                  weigh = mass(k)
                  xcm = xcm + x(k)*weigh
                  ycm = ycm + y(k)*weigh
                  zcm = zcm + z(k)*weigh
               end do
               weigh = max(1.0_ti_p,grpmass(ib))
               xr = xr - xcm/weigh
               yr = yr - ycm/weigh
               zr = zr - zcm/weigh
               intermol = (molcule(kgrp(igrp(1,ia))) .ne.&
                  &molcule(kgrp(igrp(1,ib))))
               if (use_bounds .and. intermol)  call image (xr,yr,zr)
               g2 = sqrt(xr*xr + yr*yr + zr*zr)
            end if
            if (g3 .eq. 0.0_ti_p)  g3 = g2
            ngfix = ngfix + 1
            igfix(1,ngfix) = ia
            igfix(2,ngfix) = ib
            gfix(1,ngfix) = g1
            gfix(2,ngfix) = g2
            gfix(3,ngfix) = g3
!
!       maintain chirality as found in the original input structure
!
         else if (keyword(1:18) .eq. 'ENFORCE-CHIRALITY ') then
            do j = 1, n
               if (n12(j) .eq. 4) then
                  ia = i12(1,j)
                  ib = i12(2,j)
                  ic = i12(3,j)
                  id = i12(4,j)
                  keep = .true.
                  if (n12(ia) .eq. 1) then
                     if (type(ia) .eq. type(ib))  keep = .false.
                     if (type(ia) .eq. type(ic))  keep = .false.
                     if (type(ia) .eq. type(id))  keep = .false.
                  else if (n12(ib) .eq. 1) then
                     if (type(ib) .eq. type(ic))  keep = .false.
                     if (type(ib) .eq. type(id))  keep = .false.
                  else if (n12(ic) .eq. 1) then
                     if (type(ic) .eq. type(id))  keep = .false.
                  end if
                  if (keep) then
                     nchir = nchir + 1
                     ichir(1,nchir) = ia
                     ichir(2,nchir) = ib
                     ichir(3,nchir) = ic
                     ichir(4,nchir) = id
                     xad = x(ia) - x(id)
                     yad = y(ia) - y(id)
                     zad = z(ia) - z(id)
                     xbd = x(ib) - x(id)
                     ybd = y(ib) - y(id)
                     zbd = z(ib) - z(id)
                     xcd = x(ic) - x(id)
                     ycd = y(ic) - y(id)
                     zcd = z(ic) - z(id)
                     c1 = ybd*zcd - zbd*ycd
                     c2 = ycd*zad - zcd*yad
                     c3 = yad*zbd - zad*ybd
                     vol = xad*c1 + xbd*c2 + xcd*c3
                     ratio = abs(vol/(xad*xbd*xcd))
                     chir(1,nchir) = 10.0_ti_p
                     if (ratio .gt. 0.1_ti_p) then
                        chir(2,nchir) = 0.5_ti_p * vol
                        chir(3,nchir) = 2.0_ti_p * vol
                     else
                        chir(2,nchir) = -2.0_ti_p * abs(vol)
                        chir(3,nchir) = 2.0_ti_p * abs(vol)
                     end if
                  end if
               end if
            end do
!
!       setup any shallow Gaussian basin restraint between atoms
!
         else if (keyword(1:6) .eq. 'BASIN ') then
            depth = 0.0_ti_p
            width = 0.0_ti_p
            read (string,*,err=160,end=160)  depth,width
160         continue
            use_basin = .true.
            if (depth .eq. 0.0_ti_p)  use_basin = .false.
            if (width .eq. 0.0_ti_p)  use_basin = .false.
            if (depth .gt. 0.0_ti_p)  depth = -depth
!
!       setup any spherical droplet restraint between atoms
!
         else if (keyword(1:5) .eq. 'WALL ') then
            rwall = 0_ti_p
            read (string,*,err=170,end=170)  rwall
170         continue
            if (rwall .gt. 0.0_ti_p)  use_wall = .true.
         end if
      end do
!
!       turn on the geometric restraint potential if it is used
!
      use_geom = .false.
      if (npfix .ne. 0)  use_geom = .true.
      if (ndfix .ne. 0)  use_geom = .true.
      if (nafix .ne. 0)  use_geom = .true.
      if (ntfix .ne. 0)  use_geom = .true.
      if (ngfix .ne. 0)  use_geom = .true.
      if (nchir .ne. 0)  use_geom = .true.
      if (use_basin)  use_geom = .true.
      if (use_wall)  use_geom = .true.
!
!       deallocate (rpos)
      call MPI_barrier(get_host_comm(),i)

      ! Init US for Fred if required; only dynamic writes its output and
      ! passes the time step and the dump interval as arguments 3 and 4
      if (US_enable .and. app_id.ne.dynamic_a) then
         if (rank.eq.0) write (iout,'(a)')  ' KGEOM  --  U-SAMPLING'//&
            &' Has No Effect Outside dynamic'
         US_enable = .false.
      end if
      if (use_geom.and.US_enable) call init_USampling(nproc,arg)
!
!     Upload Geometric constrain data
!

      if (use_geom) then
         call upload_device_kgeom
      else
         call delete_data_kgeom
         return
      end if
   end if
!

   !TODO 1.2 Move this part to device. Allow mpi comput
   call prmem_request(npfixglob,nloc,async=.true.)
   call prmem_request(ndfixglob,nloc,async=.true.)
   call prmem_request(nafixglob,nloc,async=.true.)
   call prmem_request(ntfixglob,nloc,async=.true.)
   call prmem_request(ngfixglob,nloc,async=.true.)
   call prmem_request(nchirglob,nloc,async=.true.)
!

   npfixloc = 0
   if (npfix.ne.0) then
!$acc parallel loop async &
!$acc         copy(npfixloc) present(ipfix,repart,npfixglob)
      do i = 1, npfix
         ip = ipfix(i)
         if (repart(ip).eq.rank) then
!$acc atomic capture
            npfixloc = npfixloc + 1
            ncap     = npfixloc
!$acc end atomic
            npfixglob(ncap) = i
         end if
      end do
   end if

!
   if (ndfix.ne.0) then
      ndfixloc = 0
      do i = 1, ndfix
         ia = idfix(1,i)
         ib = idfix(2,i)
         xa = x(ia)
         ya = y(ia)
         za = z(ia)
         xb = x(ib)
         yb = y(ib)
         zb = z(ib)
         call midpoint(xa,ya,za,xb,yb,zb,docompute)
         if (docompute) then
            ndfixloc = ndfixloc + 1
            ndfixglob(ndfixloc) = i
         end if
      end do
!$acc update device(ndfixglob) async
   end if

!
   nafixloc = 0
   if (nafix.ne.0) then
      do i = 1, nafix
         ia = iafix(1,i)
         pos(1,1) = x(ia)
         pos(2,1) = y(ia)
         pos(3,1) = z(ia)
         ib = iafix(2,i)
         pos(1,2) = x(ib)
         pos(2,2) = y(ib)
         pos(3,2) = z(ib)
         ic = iafix(3,i)
         pos(1,3) = x(ic)
         pos(2,3) = y(ic)
         pos(3,3) = z(ic)
         call midpointgroup(pos,3,docompute)
         if (docompute) then
            nafixloc = nafixloc + 1
            nafixglob(nafixloc) = i
         end if
      end do
!$acc update device(nafixglob) async
   end if

!
   ntfixloc = 0
   if (ntfix.ne.0) then
      do i = 1, ntfix
         ia = itfix(1,i)
         pos(1,1) = x(ia)
         pos(2,1) = y(ia)
         pos(3,1) = z(ia)
         ib = itfix(2,i)
         pos(1,2) = x(ib)
         pos(2,2) = y(ib)
         pos(3,2) = z(ib)
         ic = itfix(3,i)
         pos(1,3) = x(ic)
         pos(2,3) = y(ic)
         pos(3,3) = z(ic)
         id = itfix(4,i)
         pos(1,4) = x(id)
         pos(2,4) = y(id)
         pos(3,4) = z(id)
         call midpointgroup(pos,4,docompute)
         if (docompute) then
            ntfixloc = ntfixloc + 1
            ntfixglob(ntfixloc) = i
         end if
      end do
!$acc update device(ntfixglob) async
   end if

!
!     the group distance restraints are computed by every process from
!     the centers of mass of the groups summed over the processes
!     (kgeom_centers), whatever their distance: none is assigned
!
   ngfixloc = 0

!
   nchirloc = 0
   if (nchir.ne.0) then
      do i = 1, nchir
         ia = ichir(1,i)
         pos(1,1) = x(ia)
         pos(2,1) = y(ia)
         pos(3,1) = z(ia)
         ib = ichir(2,i)
         pos(1,2) = x(ib)
         pos(2,2) = y(ib)
         pos(3,2) = z(ib)
         ic = ichir(3,i)
         pos(1,3) = x(ic)
         pos(2,3) = y(ic)
         pos(3,3) = z(ic)
         id = ichir(4,i)
         pos(1,4) = x(id)
         pos(2,4) = y(id)
         pos(3,4) = z(id)
         call midpointgroup(pos,4,docompute)
         if (docompute) then
            nchirloc = nchirloc + 1
            nchirglob(nchirloc) = i
         end if
      end do
!$acc update device(nchirglob) async
   end if
!
!     the process of every other restraint holds all its atoms:
!     otherwise their positions are stale here and the forces go
!     nowhere
!
   if (init) return
!$acc wait
   nfar = 0
!$acc parallel loop present(ndfixglob,idfix,loc) reduction(+:nfar)
   do i = 1, ndfixloc
      do l = 1, 2
         k = loc(idfix(l,ndfixglob(i)))
         if (k.lt.1 .or. k.gt.nbloc) nfar = nfar + 1
      end do
   end do
!$acc parallel loop present(nafixglob,iafix,loc) reduction(+:nfar)
   do i = 1, nafixloc
      do l = 1, 3
         k = loc(iafix(l,nafixglob(i)))
         if (k.lt.1 .or. k.gt.nbloc) nfar = nfar + 1
      end do
   end do
!$acc parallel loop present(ntfixglob,itfix,loc) reduction(+:nfar)
   do i = 1, ntfixloc
      do l = 1, 4
         k = loc(itfix(l,ntfixglob(i)))
         if (k.lt.1 .or. k.gt.nbloc) nfar = nfar + 1
      end do
   end do
!$acc parallel loop present(nchirglob,ichir,loc) reduction(+:nfar)
   do i = 1, nchirloc
      do l = 1, 4
         k = loc(ichir(l,nchirglob(i)))
         if (k.lt.1 .or. k.gt.nbloc) nfar = nfar + 1
      end do
   end do
   if (nfar.gt.0) then
      write(iout,'(a,i0,a)') ' Geometric restraints whose atoms are'&
         &//' farther apart than the halo of the domains (process ',rank&
         &,'): set DD-CUTOFF to their extent (Angstroms)'
      call fatal
   end if

end
!
!     subroutine kgeom_centers: centers of mass of the two groups of each
!     group distance restraint, summed over the atoms of the processes
!     (into gfix_cm, on the host and the device)
!
subroutine kgeom_centers
   use atmtyp ,only: mass
   use atoms  ,only: x,y,z
   use domdec ,only: rank,nproc,ndir,repart
   use group  ,only: igrp,kgrp,grpmass
   use kgeoms
   use mpi
   use parallel ,only: get_direct_comm,get_domain_comm
   use potent ,only: use_pmecore
   implicit none
   integer i,j,k,l,ig,ierr
   real(r_p) sx,sy,sz
!
   if (ngfix.eq.0) return
   if (.not.allocated(gfix_cm)) then
      allocate (gfix_cm(3,2,ngfix))
!$acc enter data create(gfix_cm)
   end if
!$acc wait
!$acc parallel loop gang collapse(2) private(sx,sy,sz)&
!$acc&         present(gfix_cm,igfix,igrp,kgrp,mass,x,y,z,repart)
   do i = 1, ngfix
      do l = 1, 2
         ig = igfix(l,i)
         sx = 0
         sy = 0
         sz = 0
!$acc loop vector reduction(+:sx,sy,sz)
         do j = igrp(1,ig), igrp(2,ig)
            k = kgrp(j)
            if (repart(k).eq.rank) then
               sx = sx + x(k)*mass(k)
               sy = sy + y(k)*mass(k)
               sz = sz + z(k)*mass(k)
            end if
         end do
         gfix_cm(1,l,i) = sx
         gfix_cm(2,l,i) = sy
         gfix_cm(3,l,i) = sz
      end do
   end do
!$acc update host(gfix_cm)
!
!     the reciprocal space processes hold no atom and skip the sum
!
   if (nproc.gt.1 .and. .not.(use_pmecore.and.rank.ge.ndir))&
      &call MPI_ALLREDUCE(MPI_IN_PLACE,gfix_cm,6*ngfix,MPI_RPREC,&
      &MPI_SUM,merge(get_direct_comm(),get_domain_comm(),use_pmecore),&
      &ierr)
   do i = 1, ngfix
      do l = 1, 2
         gfix_cm(:,l,i) = gfix_cm(:,l,i)&
            &/max(real(1,r_p),real(grpmass(igfix(l,i)),r_p))
      end do
   end do
!$acc update device(gfix_cm)
end

subroutine upload_device_kgeom
   use parallel, only: get_host_comm
   use domdec,only: rank
   use mpi   ,only: MPI_BARRIER
   use kgeoms
   use inform,only: deb_Path
   use vdw
   use sizes
   use tinMemory
   implicit none
   integer ierr
#ifdef _OPENACC
12 format(2x,'upload_device_kgeom')
   if(deb_Path) print 12
   call MPI_BARRIER(get_host_comm(),ierr)
#endif
!$acc update device(ipfix,xpfix,ypfix,zpfix) async
!$acc update device(kpfix,pfix,dfix,tfix,gfix) async
!$acc update device(afix,iafix,idfix,itfix,igfix) async
!$acc update device(chir,ichir) async
end subroutine

subroutine delete_data_kgeom
   use domdec
   use kgeoms
   use inform ,only: deb_Path
   use sizes
   use tinMemory
   implicit none

12 format(2x,'delete_data_kgeom')
   if(deb_Path) print 12

   call shmem_request(xpfix,winxpfix,  [0], config=mhostacc)
   call shmem_request(ypfix,winypfix,  [0], config=mhostacc)
   call shmem_request(zpfix,winzpfix,  [0], config=mhostacc)
   call shmem_request(pfix, winpfix, [2,0], config=mhostacc)
   call shmem_request(dfix, windfix, [3,0], config=mhostacc)
   call shmem_request(afix, winafix, [3,0], config=mhostacc)
   call shmem_request(tfix, wintfix, [3,0], config=mhostacc)
   call shmem_request(gfix, wingfix, [3,0], config=mhostacc)
   call shmem_request(chir, winchir, [3,0], config=mhostacc)
   call shmem_request(ipfix,winipfix,  [0], config=mhostacc)
   call shmem_request(kpfix,winkpfix,[3,0], config=mhostacc)
   call shmem_request(idfix,winidfix,[2,0], config=mhostacc)
   call shmem_request(iafix,winiafix,[3,0], config=mhostacc)
   call shmem_request(itfix,winitfix,[4,0], config=mhostacc)
   call shmem_request(igfix,winigfix,[2,0], config=mhostacc)
   call shmem_request(ichir,winichir,[4,0], config=mhostacc)

end subroutine
!
!     subroutine alloc_shared_geom : allocate shared memory pointers for geometric restraint
!     parameter arrays
!
subroutine alloc_shared_geom
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atoms
   use domdec
   use kgeoms
   use vdw
   use mpi
   use tinMemory
   implicit none

   if (associated(xpfix).and.n.eq.size(ipfix)) return
!
   call shmem_request(xpfix,winxpfix,  [n], config=mhostacc)
   call shmem_request(ypfix,winypfix,  [n], config=mhostacc)
   call shmem_request(zpfix,winzpfix,  [n], config=mhostacc)
   call shmem_request(pfix, winpfix, [2,n], config=mhostacc)
   call shmem_request(dfix, windfix, [3,n], config=mhostacc)
   call shmem_request(afix, winafix, [3,n], config=mhostacc)
   call shmem_request(tfix, wintfix, [3,n], config=mhostacc)
   call shmem_request(gfix, wingfix, [3,n], config=mhostacc)
   call shmem_request(chir, winchir, [3,n], config=mhostacc)
   call shmem_request(ipfix,winipfix,  [n], config=mhostacc)
   call shmem_request(kpfix,winkpfix,[3,n], config=mhostacc)
   call shmem_request(idfix,winidfix,[2,n], config=mhostacc)
   call shmem_request(iafix,winiafix,[3,n], config=mhostacc)
   call shmem_request(itfix,winitfix,[4,n], config=mhostacc)
   call shmem_request(igfix,winigfix,[2,n], config=mhostacc)
   call shmem_request(ichir,winichir,[4,n], config=mhostacc)

end
