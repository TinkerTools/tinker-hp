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
!> @file kgeom.f90
!> @brief Geometric restraint parameter assignment and local restraint lists.
!
!> @brief Assigns the parameters of the geometric restraint terms to be
!> included in the potential energy, from the RESTRAIN-* keywords.
!>
!> Reads RESTRAIN-POSITION (single atoms, atom ranges or one coordinate),
!> RESTRAIN-BACKBONE (CA atoms at their initial position), RESTRAIN-PLANE,
!> RESTRAIN-DISTANCE, RESTRAIN-ANGLE, RESTRAIN-TORSION, RESTRAIN-GROUPS,
!> ENFORCE-CHIRALITY, BASIN and WALL into the node shared arrays of
!> kgeoms (ipfix, kpfix, xpfix, ..., pfix, idfix, dfix, iafix, afix, itfix,
!> tfix, igfix, gfix, ichir, chir) and their counts; the arrays are sized
!> by a first pass that counts the restraints of each kind. When no target
!> value is given, the current geometry is used. The one coordinate forms
!> (RESTRAIN-POSITION atom X|Y|Z ..., RESTRAIN-PLANE atom X|Y|Z ...) stop
!> with an error when the atom or the axis is invalid. Sets use_basin,
!> use_wall and use_geom when any restraint is present.
!> @ingroup params
subroutine kgeom
   use atmlst
   use atmtyp
   use atoms
   use bound
   use couple
   use domdec
   use group
   use inform
   use iounit
   use katoms
   use keys
   use kgeoms
   use molcul
   use potent
   implicit none
   integer i,j,k
   integer next
   integer ia,ib,ic,id
   integer maxpfix,maxdfix,maxafix
   integer maxtfix,maxgfix,maxchir
   real*8 p1,p2,p3,p4,p5
   real*8 d1,d2,d3
   real*8 a1,a2,a3
   real*8 t1,t2,t3
   real*8 g1,g2,g3
   real*8 xr,yr,zr
   real*8 xcm,ycm,zcm
   real*8 geometry,weigh
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xcd,ycd,zcd
   real*8 c1,c2,c3
   real*8 vol,ratio
   logical exist,keep
   logical intermol
   character*1 letter
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kgeom '
!
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_geom
!
!     count the restraints of each kind given by the keywords, as
!     the loop below adds them, to size the global arrays
!
   maxpfix = 0
   maxdfix = 0
   maxafix = 0
   maxtfix = 0
   maxgfix = 0
   maxchir = 0
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:18) .eq. 'RESTRAIN-POSITION ') then
         ia = 0
         ib = 0
         next = 1
         call getword (string,letter,next)
         if (letter .eq. ' ') then
            call getnumb (string,ia,next)
            if (ia.ge.1 .and. ia.le.n) then
               maxpfix = maxpfix + 1
            else if (ia.ge.-n .and. ia.le.-1) then
               call getnumb (string,ib,next)
               maxpfix = maxpfix + max(0,min(abs(ib),n)-abs(ia)+1)
            end if
         else
            maxpfix = maxpfix + 1
         end if
      else if (keyword(1:18) .eq. 'RESTRAIN-BACKBONE ') then
         do j = 1, n
            if (name(j).eq.'CA')  maxpfix = maxpfix + 1
         end do
      else if (keyword(1:15) .eq. 'RESTRAIN-PLANE ') then
         maxpfix = maxpfix + 1
      else if (keyword(1:18) .eq. 'RESTRAIN-DISTANCE ') then
         maxdfix = maxdfix + 1
      else if (keyword(1:15) .eq. 'RESTRAIN-ANGLE ') then
         maxafix = maxafix + 1
      else if (keyword(1:17).eq.'RESTRAIN-TORSION ') then
         maxtfix = maxtfix + 1
      else if (keyword(1:16) .eq. 'RESTRAIN-GROUPS ') then
         maxgfix = maxgfix + 1
      else if (keyword(1:18) .eq. 'ENFORCE-CHIRALITY ') then
         do j = 1, n
            if (n12(j) .eq. 4)  maxchir = maxchir + 1
         end do
      end if
   end do
!
!     allocate global pointers
!
   call alloc_shared_geom (max(1,maxpfix),max(1,maxdfix),&
   &max(1,maxafix),max(1,maxtfix),max(1,maxgfix),max(1,maxchir))
!
!     set the default values for the restraint variables
!
   npfix = 0
   ndfix = 0
   nafix = 0
   ntfix = 0
   ngfix = 0
   nchir = 0
   depth = 0.0d0
   width = 0.0d0
   use_basin = .false.
   use_wall = .false.
!
!     search the keywords for restraint parameters
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
!
!     get atom restrained to a specified position range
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
10             continue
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
11             continue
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
12          continue
            if (ia.lt.1 .or. ia.gt.n .or. (letter.ne.'X' .and.&
            &letter.ne.'Y' .and. letter.ne.'Z')) then
               if (rank.eq.0) write (iout,13)  trim(record)
13             format (/,' KGEOM  --  Expected Atom, X, Y or Z,',&
               &' Coordinate [Force [Range]] in :',/,1x,a)
               call fatal_all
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
         end if
!
!     restrain backbone atoms at their initial position (equilibration phase)
!
      else if (keyword(1:18) .eq. 'RESTRAIN-BACKBONE ') then
         p1 = 0d0
         read (string,*,err=14,end=14)  p1
14       continue
         if (p1.eq.0d0) p1 = 100d0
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
               pfix(2,npfix) = 0.0d0
            end if
         end do
!
!     get atom restrained to a plane (one coordinate fixed)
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
         string = string(next:240)
         read (string,*,err=20,end=20)  ia,p1,p2,p3
20       continue
         if (ia.lt.1 .or. ia.gt.n .or. (letter.ne.'X' .and.&
         &letter.ne.'Y' .and. letter.ne.'Z')) then
            if (rank.eq.0) write (iout,13)  trim(record)
            call fatal_all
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
         d1 = 100.0d0
         d2 = 0.0d0
         d3 = 0.0d0
         exist = .false.
         read (string,*,err=40,end=40)  ia,ib,d1,d2
         exist = .true.
40       continue
         read (string,*,err=50,end=50)  ia,ib,d1,d2,d3
50       continue
         if (.not. exist) then
            xr = x(ia) - x(ib)
            yr = y(ia) - y(ib)
            zr = z(ia) - z(ib)
            intermol = (molcule(ia) .ne. molcule(ib))
            if (use_bounds .and. intermol)  call image (xr,yr,zr)
            d2 = sqrt(xr*xr + yr*yr + zr*zr)
         end if
         if (d3 .eq. 0.0d0)  d3 = d2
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
         a1 = 10.0d0
         a2 = 0.0d0
         a3 = 0.0d0
         exist = .false.
         read (string,*,err=70,end=70)  ia,ib,ic,a1,a2
         exist = .true.
70       continue
         read (string,*,err=80,end=80)  ia,ib,ic,a1,a2,a3
80       continue
         if (.not. exist)  a2 = geometry (ia,ib,ic,0)
         if (a3 .eq. 0.0d0)  a3 = a2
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
         t1 = 1.0d0
         t2 = 0.0d0
         t3 = 0.0d0
         exist = .false.
         read (string,*,err=100,end=100)  ia,ib,ic,id,t1,t2
         exist = .true.
100      continue
         read (string,*,err=110,end=110)  ia,ib,ic,id,t1,t2,t3
         exist = .true.
110      continue
         if (.not. exist)  t2 = geometry (ia,ib,ic,id)
         if (t3 .eq. 0.0d0)  t3 = t2
         do while (t2 .gt. 180.0d0)
            t2 = t2 - 360.0d0
         end do
         do while (t2 .lt. -180.0d0)
            t2 = t2 + 360.0d0
         end do
         do while (t3 .gt. 180.0d0)
            t3 = t3 - 360.0d0
         end do
         do while (t3 .lt. -180.0d0)
            t3 = t3 + 360.0d0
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
         g1 = 100.0d0
         g2 = 0.0d0
         g3 = 0.0d0
         exist = .false.
         read (string,*,err=130,end=130)  ia,ib,g1,g2
         exist = .true.
130      continue
         read (string,*,err=140,end=140)  ia,ib,g1,g2,g3
140      continue
         if (.not. exist) then
            xcm = 0.0d0
            ycm = 0.0d0
            zcm = 0.0d0
            do j = igrp(1,ia), igrp(2,ia)
               k = kgrp(j)
               weigh = mass(k)
               xcm = xcm + x(k)*weigh
               ycm = ycm + y(k)*weigh
               zcm = zcm + z(k)*weigh
            end do
            weigh = max(1.0d0,grpmass(ia))
            xr = xcm / weigh
            yr = ycm / weigh
            zr = zcm / weigh
            xcm = 0.0d0
            ycm = 0.0d0
            zcm = 0.0d0
            do j = igrp(1,ib), igrp(2,ib)
               k = kgrp(j)
               weigh = mass(k)
               xcm = xcm + x(k)*weigh
               ycm = ycm + y(k)*weigh
               zcm = zcm + z(k)*weigh
            end do
            weigh = max(1.0d0,grpmass(ib))
            xr = xr - xcm/weigh
            yr = yr - ycm/weigh
            zr = zr - zcm/weigh
            intermol = (molcule(kgrp(igrp(1,ia))) .ne.&
            &molcule(kgrp(igrp(1,ib))))
            if (use_bounds .and. intermol)  call image (xr,yr,zr)
            g2 = sqrt(xr*xr + yr*yr + zr*zr)
         end if
         if (g3 .eq. 0.0d0)  g3 = g2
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
                  chir(1,nchir) = 10.0d0
                  if (ratio .gt. 0.1d0) then
                     chir(2,nchir) = 0.5d0 * vol
                     chir(3,nchir) = 2.0d0 * vol
                  else
                     chir(2,nchir) = -2.0d0 * abs(vol)
                     chir(3,nchir) = 2.0d0 * abs(vol)
                  end if
               end if
            end if
         end do
!
!     setup any shallow Gaussian basin restraint between atoms
!
      else if (keyword(1:6) .eq. 'BASIN ') then
         depth = 0.0d0
         width = 0.0d0
         read (string,*,err=160,end=160)  depth,width
160      continue
         use_basin = .true.
         if (depth .eq. 0.0d0)  use_basin = .false.
         if (width .eq. 0.0d0)  use_basin = .false.
         if (depth .gt. 0.0d0)  depth = -depth
!
!     setup any spherical droplet restraint between atoms
!
      else if (keyword(1:5) .eq. 'WALL ') then
         rwall = 0.0d0
         read (string,*,err=170,end=170)  rwall
170      continue
         if (rwall .gt. 0.0d0)  use_wall = .true.
      end if
   end do
!
!     turn on the geometric restraint potential if it is used,
!     unless RESTRAINTERM NONE turned it off
   if (use_geom) then
      use_geom = .false.
      if (npfix .ne. 0)  use_geom = .true.
      if (ndfix .ne. 0)  use_geom = .true.
      if (nafix .ne. 0)  use_geom = .true.
      if (ntfix .ne. 0)  use_geom = .true.
      if (ngfix .ne. 0)  use_geom = .true.
      if (nchir .ne. 0)  use_geom = .true.
      if (use_basin)  use_geom = .true.
      if (use_wall)  use_geom = .true.
   end if
   return
end
!
!
!> @brief Builds the lists of the geometric restraints computed by this process
!> after a domain decomposition update.
!>
!> Position restraints go to the process owning the atom (npfixglob),
!> distance, angle, torsion and chirality restraints to the process of
!> their midpoint (ndfixglob, nafixglob, ntfixglob, nchirglob); group
!> distance restraints are assigned to no process since they use the
!> centers of mass of kgeom_centers. Collective over COMM_TINKER when
!> several processes run: stops if a restraint has atoms outside the
!> local and halo atoms of its process, or is not assigned exactly once.
!> @ingroup params
subroutine kgeom_update
   use atmlst
   use atmtyp
   use atoms
   use bound
   use couple
   use domdec
   use group
   use inform
   use iounit
   use katoms
   use keys
   use kgeoms
   use molcul
   use potent
   use mpi
   implicit none
   integer i,j,k,l
   integer ip
   integer ia,ib,ic,id
   integer nfar,ncount(5),ierr
   logical docompute
   real*8 xa,ya,za,xb,yb,zb
   real*8 pos(3,4)
!
   if (deb_Path) write(iout,*), 'kgeom_update '
!
!
   if (allocated(npfixglob)) deallocate(npfixglob)
   allocate (npfixglob(max(1,npfix)))
   if (allocated(ndfixglob)) deallocate(ndfixglob)
   allocate (ndfixglob(max(1,ndfix)))
   if (allocated(nafixglob)) deallocate(nafixglob)
   allocate (nafixglob(max(1,nafix)))
   if (allocated(ntfixglob)) deallocate(ntfixglob)
   allocate (ntfixglob(max(1,ntfix)))
   if (allocated(ngfixglob)) deallocate(ngfixglob)
   allocate (ngfixglob(max(1,ngfix)))
   if (allocated(nchirglob)) deallocate(nchirglob)
   allocate (nchirglob(max(1,nchir)))
!
   npfixloc = 0
   do i = 1, npfix
      ip = ipfix(i)
      if (repart(ip).eq.rank) then
         npfixloc = npfixloc + 1
         npfixglob(npfixloc) = i
      end if
   end do
!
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
!
   nafixloc = 0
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
!
   ntfixloc = 0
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
!
!
!     the group distance restraints are computed from the centers of mass
!     of the groups summed over the processes (kgeom_centers), whatever
!     their distance: none is assigned to a process
!
   ngfixloc = 0
!
   nchirloc = 0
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
!
!     every other restraint is computed by one process, which holds all
!     its atoms: otherwise their positions are stale here and the forces
!     go nowhere
!
   nfar = 0
   do i = 1, ndfixloc
      if (.not.held(idfix(1:2,ndfixglob(i)),2)) nfar = nfar + 1
   end do
   do i = 1, nafixloc
      if (.not.held(iafix(1:3,nafixglob(i)),3)) nfar = nfar + 1
   end do
   do i = 1, ntfixloc
      if (.not.held(itfix(1:4,ntfixglob(i)),4)) nfar = nfar + 1
   end do
   do i = 1, nchirloc
      if (.not.held(ichir(1:4,nchirglob(i)),4)) nfar = nfar + 1
   end do
   if (nproc.gt.1) then
      ncount = [nfar,ndfixloc,nafixloc,ntfixloc,nchirloc]
      call MPI_ALLREDUCE(MPI_IN_PLACE,ncount,5,MPI_INT,MPI_SUM,&
      &COMM_TINKER,ierr)
      if (ncount(1).gt.0 .or. ncount(2).ne.ndfix .or. ncount(3).ne.nafix&
      &.or. ncount(4).ne.ntfix .or. ncount(5).ne.nchir) then
         if (rank.eq.0) write(iout,'(a)') ' Geometric restraints whose'&
         &//' atoms are farther apart than the halo of the domains: set'&
         &//' DD-CUTOFF to their extent (Angstroms)'
         call fatal_all
      end if
   end if
   return
contains
!> @brief Tells whether all the atoms of a list are local or halo atoms of this
!> process.
!> @param[in] list  global indices of the atoms
!> @param[in] nlist number of atoms
!> @return true when every atom has a local index between 1 and nbloc
!> @ingroup params
   logical function held(list,nlist)
   integer, intent(in) :: nlist, list(nlist)
   integer m
   held = .true.
   do m = 1, nlist
      if (loc(list(m)).lt.1 .or. loc(list(m)).gt.nbloc) held = .false.
   end do
   end function held
end
!
!> @brief Computes the centers of mass of the two groups of each group
!> distance restraint.
!>
!> Each process sums over the atoms it owns, then the sums are reduced
!> over the processes (collective over COMM_TINKER when several run) and
!> divided by the group masses (at least 1).
!> @param[out] cm cm(:,1,i) and cm(:,2,i), centers of mass (Angstrom) of the
!>                two groups of restraint i, for i up to ngfix
!> @ingroup params
subroutine kgeom_centers(cm)
   use atmtyp
   use atoms
   use domdec
   use group
   use kgeoms
   use mpi
   implicit none
   real*8 cm(3,2,*)
   integer i,j,k,l,ig,ierr
!
   do i = 1, ngfix
      do l = 1, 2
         ig = igfix(l,i)
         cm(:,l,i) = 0.0d0
         do j = igrp(1,ig), igrp(2,ig)
            k = kgrp(j)
            if (repart(k).ne.rank) cycle
            cm(1,l,i) = cm(1,l,i) + x(k)*mass(k)
            cm(2,l,i) = cm(2,l,i) + y(k)*mass(k)
            cm(3,l,i) = cm(3,l,i) + z(k)*mass(k)
         end do
      end do
   end do
   if (nproc.gt.1) call MPI_ALLREDUCE(MPI_IN_PLACE,cm,6*ngfix,&
   &MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
   do i = 1, ngfix
      do l = 1, 2
         cm(:,l,i) = cm(:,l,i)/max(1.0d0,grpmass(igfix(l,i)))
      end do
   end do
end
!
!> @brief Frees the MPI shared memory windows of the geometric restraint arrays
!> of kgeoms.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_geom
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use kgeoms
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(xpfix)) then
      CALL MPI_Win_shared_query(winxpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winxpfix,ierr)
   end if
   if (associated(ypfix)) then
      CALL MPI_Win_shared_query(winypfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winypfix,ierr)
   end if
   if (associated(zpfix)) then
      CALL MPI_Win_shared_query(winzpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winzpfix,ierr)
   end if
   if (associated(pfix)) then
      CALL MPI_Win_shared_query(winpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winpfix,ierr)
   end if
   if (associated(dfix)) then
      CALL MPI_Win_shared_query(windfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(windfix,ierr)
   end if
   if (associated(afix)) then
      CALL MPI_Win_shared_query(winafix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winafix,ierr)
   end if
   if (associated(tfix)) then
      CALL MPI_Win_shared_query(wintfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wintfix,ierr)
   end if
   if (associated(gfix)) then
      CALL MPI_Win_shared_query(wingfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wingfix,ierr)
   end if
   if (associated(chir)) then
      CALL MPI_Win_shared_query(winchir, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winchir,ierr)
   end if
   if (associated(ipfix)) then
      CALL MPI_Win_shared_query(winipfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winipfix,ierr)
   end if
   if (associated(kpfix)) then
      CALL MPI_Win_shared_query(winkpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkpfix,ierr)
   end if
   if (associated(idfix)) then
      CALL MPI_Win_shared_query(winidfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winidfix,ierr)
   end if
   if (associated(iafix)) then
      CALL MPI_Win_shared_query(winiafix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winiafix,ierr)
   end if
   if (associated(itfix)) then
      CALL MPI_Win_shared_query(winitfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winitfix,ierr)
   end if
   if (associated(igfix)) then
      CALL MPI_Win_shared_query(winigfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winigfix,ierr)
   end if
   if (associated(ichir)) then
      CALL MPI_Win_shared_query(winichir, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winichir,ierr)
   end if
   return
end
!
!> @brief Allocates the geometric restraint arrays of kgeoms in MPI shared
!> memory of the node.
!>
!> The node master (hostrank 0) owns each window and the other processes
!> of hostcomm point to it; collective over hostcomm.
!> @param[in] mp room for position restraints (ipfix, kpfix, xpfix, ..., pfix)
!> @param[in] md room for distance restraints (idfix, dfix)
!> @param[in] ma room for angle restraints (iafix, afix)
!> @param[in] mt room for torsion restraints (itfix, tfix)
!> @param[in] mg room for group distance restraints (igfix, gfix)
!> @param[in] mc room for chirality restraints (ichir, chir)
!> @ingroup params
subroutine alloc_shared_geom(mp,md,ma,mt,mg,mc)
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atoms
   use domdec
   use kgeoms
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer, intent(in) :: mp,md,ma,mt,mg,mc
   integer :: arrayshape(1),arrayshape2(2)
!
!     xpfix
!
   arrayshape=(/mp/)
   if (hostrank == 0) then
      windowsize = int(mp,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winxpfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winxpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,xpfix,arrayshape)
!
!     ypfix
!
   arrayshape=(/mp/)
   if (hostrank == 0) then
      windowsize = int(mp,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winypfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winypfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ypfix,arrayshape)
!
!     zpfix
!
   arrayshape=(/mp/)
   if (hostrank == 0) then
      windowsize = int(mp,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winzpfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winzpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,zpfix,arrayshape)
!
!     pfix
!
   arrayshape2=(/2,mp/)
   if (hostrank == 0) then
      windowsize = int(2*mp,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winpfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,pfix,arrayshape2)
!
!     dfix
!
   arrayshape2=(/3,md/)
   if (hostrank == 0) then
      windowsize = int(3*md,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, windfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(windfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,dfix,arrayshape2)
!
!     afix
!
   arrayshape2=(/3,ma/)
   if (hostrank == 0) then
      windowsize = int(3*ma,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winafix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winafix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,afix,arrayshape2)
!
!     tfix
!
   arrayshape2=(/3,mt/)
   if (hostrank == 0) then
      windowsize = int(3*mt,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, wintfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wintfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,tfix,arrayshape2)
!
!     gfix
!
   arrayshape2=(/3,mg/)
   if (hostrank == 0) then
      windowsize = int(3*mg,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, wingfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wingfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,gfix,arrayshape2)
!
!     chir
!
   arrayshape2=(/3,mc/)
   if (hostrank == 0) then
      windowsize = int(3*mc,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winchir, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winchir, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,chir,arrayshape2)
!
!     ipfix
!
   arrayshape=(/mp/)
   if (hostrank == 0) then
      windowsize = int(mp,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winipfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winipfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ipfix,arrayshape)
!
!     kpfix
!
   arrayshape2=(/3,mp/)
   if (hostrank == 0) then
      windowsize = int(3*mp,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winkpfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winkpfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,kpfix,arrayshape2)
!
!     idfix
!
   arrayshape2=(/2,md/)
   if (hostrank == 0) then
      windowsize = int(2*md,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winidfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winidfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,idfix,arrayshape2)
!
!     iafix
!
   arrayshape2=(/3,ma/)
   if (hostrank == 0) then
      windowsize = int(3*ma,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winiafix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winiafix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,iafix,arrayshape2)
!
!     itfix
!
   arrayshape2=(/4,mt/)
   if (hostrank == 0) then
      windowsize = int(4*mt,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winitfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winitfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,itfix,arrayshape2)
!
!     igfix
!
   arrayshape2=(/2,mg/)
   if (hostrank == 0) then
      windowsize = int(2*mg,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winigfix, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winigfix, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,igfix,arrayshape2)
!
!     ichir
!
   arrayshape2=(/4,mc/)
   if (hostrank == 0) then
      windowsize = int(4*mc,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winichir, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winichir, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ichir,arrayshape2)
!
   return
end
