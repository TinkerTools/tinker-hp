
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  cluster.f90  --  divide-and-conquer blocks and atom groups   ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file cluster.f90
!> @brief Atom blocks of the divide-and-conquer polarization solver and
!> user-defined atom groups.
!
!> @brief Builds the blocks of local polarizable sites for the
!> divide-and-conquer (DC-JI/DIIS) polarization solver with k-means
!> clustering (clsttype 1).
!>
!> On the first call, km = max(1,n/(natprblk*nproc)) blocks (ndir
!> instead of nproc with use_pmecore) are created and their means
!> initialized on evenly spaced local sites. Then calls kmeans and fills
!> the divcon arrays: grplst (block of each atom), npergrp, klst (local sites of
!> each block), atmofst (rank of each atom in its block), kofst (offset of
!> each block matrix in zmat), maxdim (3 times the largest block), and
!> allocates and clears zmat. Called by induce.f90.
!> @ingroup polarization
subroutine cluster1
   use atmlst
   use atoms
   use bound
   use cell
   use couple
   use cutoff
   use domdec
   use divcon
   use inform
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   implicit none
   integer i,ii,k,iipole,iglob,tk,step
   integer curdim
   integer, allocatable :: tmp(:)
!
   if (deb_Path) write(iout,*), 'cluster1 '
!

   if (.not. allocated(means))then
!
!       at least one block, also when n < natprblk per process
!
      if (use_pmecore) then
         km = max(1,n/(natprblk*ndir))
      else
         km = max(1,n/(natprblk*nproc))
      end if
      step = max(1,npoleloc/(km+1))
      allocate (means(3,km))
      allocate (oldmeans(3,km))
      allocate(npergrp(km))
      tk=1
!
!       initialize the means of our blocks (on the origin if this
!       process has no site yet, on its last site if it has fewer
!       sites than blocks)
!
      do ii = 1, km
         if (npoleloc.gt.0) then
            iipole = poleglob(min(tk,npoleloc))
            iglob = ipole(iipole)
            means(1,ii) = x(iglob)
            means(2,ii) = y(iglob)
            means(3,ii) = z(iglob)
         else
            means(1,ii) = 0.0d0
            means(2,ii) = 0.0d0
            means(3,ii) = 0.0d0
         end if
         npergrp(ii) = 1
         tk = tk + step
      end do
      allocate(grplst(n))
   end if
!
!     build group list for all atoms
!
   do i = 1, n
      grplst(i) = -1
   end do

!      if(rank .eq. 0)print*,km," blocks per proc.",step

   call kmeans

   maxdim = 0
   allocate(tmp(km))

   do k = 1, km
      if(npergrp(k) .gt. maxdim) maxdim = npergrp(k)
      tmp(k) = 0
   end do
   if (.not. allocated(atmofst)) allocate(atmofst(n))
   call iclear(n,atmofst)
   if (allocated(klst)) deallocate(klst)
   allocate (klst(maxdim,km))
!
!     intra kblock list
!
   do ii = 1, npoleloc
      iipole = poleglob(ii)
      iglob = ipole(iipole)
      k = grplst(iglob)
      tmp(k) = tmp(k) + 1
      klst(tmp(k),k) = ii
      atmofst(iglob) = tmp(k)
   end do

!
!     Kofst is where each Zmat begins in the array
!
   maxdim = npergrp(1)
   if (.not. allocated(kofst)) allocate(kofst(km))
   call iclear(km,kofst)
   kofst(1)=0
   do i = 2, km
      if(npergrp(i) .gt. maxdim) maxdim = npergrp(i)
      kofst(i) = kofst(i-1)+npergrp(i-1)*npergrp(i-1)*9
   end do

   maxdim = maxdim*3
   curdim = kofst(km)+npergrp(km)*npergrp(km)*9
   if (.not. allocated(zmat) .or. zdim .lt. curdim) then
      if(allocated(zmat)) deallocate(zmat)
      allocate(zmat(curdim))
      zdim = curdim
   end if
   call aclear(curdim,zmat)
!
!     allocate some memory and clear the arrays:
!
   deallocate(tmp)
   return
end


!> @brief Assigns the local polarizable sites to the km blocks with the
!> k-means algorithm under periodic boundary conditions.
!>
!> Each site is compared only with the means closer than the cutoff of
!> cut2 (or with the closest mean if none is), a candidate list that is
!> rebuilt when the means have moved on average by more than half that
!> distance. Iterates (at most 1000 times) until the means move by less
!> than 1.0e-10 Angstrom in total; an empty block keeps its mean. Fills
!> means, grplst and npergrp of module divcon.
!> @ingroup polarization
subroutine kmeans
   use atmlst
   use atoms
   use bound
   use cell
   use couple
   use cutoff
   use divcon
   use domdec
   use inform
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use shunt
   implicit none
   integer i,ii,k,iipole,iglob,chk,tk
   integer iter,lngth,lngth_inc,loca
   integer, allocatable :: tknblist(:)
   real*8  change,rad,reinit,xr,yr,zr,dist
   real*8  mindist,inc,xi,yi,zi
!
   if (deb_Path) write(iout,*), 'kmeans '
!

   do k = 1, km
      oldmeans(1,k) = means(1,k)
      oldmeans(2,k) = means(2,k)
      oldmeans(3,k) = means(3,k)
   end do

   lngth = 20*npoleloc
   lngth_inc = 20*npoleloc
   allocate(knblist(lngth))
   allocate(point(npoleloc+1))
   rad = cut2
   reinit = sqrt(rad)/2.0d0


   change = 9.0d9
   iter = 0
   do i = 1, 1000
!
!   begin neighbors list
!
      if(iter .eq. 0 .or. inc/km .gt. reinit) then
!          if(iter .ne. 0)print*,"reinit"
         inc = 0.0d0
         loca = 1
         do ii = 1, npoleloc
            iipole = poleglob(ii)
            iglob = ipole(iipole)
            point(ii) = loca
            chk=0
            do k=1,km
               xr = x(iglob) - means(1,k)
               yr = y(iglob) - means(2,k)
               zr = z(iglob) - means(3,k)
               call image(xr,yr,zr)
               dist = xr*xr + yr*yr + zr*zr
               if(dist .lt. rad)then
                  knblist(loca)=k
                  loca = loca + 1
                  chk = chk + 1
                  if(loca .EQ. lngth) then
                     allocate(tknblist(lngth+lngth_inc))
                     tknblist(1:lngth)=knblist
                     lngth = lngth+lngth_inc
                     deallocate(knblist)
                     allocate(knblist(lngth))
                     knblist=tknblist
                     deallocate(tknblist)
                  end if
               end if
            end do
            if( chk .eq. 0) then
!              print*,"unable to find closest"
               mindist = 9.0d10
               do k=1,km
                  xr = x(iglob) - means(1,k)
                  yr = y(iglob) - means(2,k)
                  zr = z(iglob) - means(3,k)
                  call image(xr,yr,zr)
                  dist = xr*xr + yr*yr + zr*zr
                  if(dist .LT. mindist) then
                     mindist = dist
                     tk = k
                  end if
               end do
               knblist(loca) = tk
               loca = loca + 1
               if(loca .eq. lngth) then
                  allocate(tknblist(lngth+lngth_inc))
                  tknblist(1:lngth)=knblist
                  lngth = lngth+lngth_inc
                  deallocate(knblist)
                  allocate(knblist(lngth))
                  knblist=tknblist
                  deallocate(tknblist)
               end if
            end if
         end do
         point(npoleloc+1) = loca - 1
      end if

!
!   end neighbors list begin K-means
!
      do ii = 1, npoleloc
         iipole = poleglob(ii)
         iglob = ipole(iipole)
         mindist = 9.0d20
         do k = point(ii), point(ii+1)
            xr = x(iglob) - means(1,knblist(k))
            yr = y(iglob) - means(2,knblist(k))
            zr = z(iglob) - means(3,knblist(k))
            call image(xr,yr,zr)
            dist = xr*xr + yr*yr + zr*zr
            if(dist .lt. mindist) then
               mindist = dist
               grplst(iglob) = knblist(k)
            end if
         end do
      end do

      do k = 1, km
         npergrp(k) = 0
         xr = 0.0d0
         yr = 0.0d0
         zr = 0.0d0
         do ii = 1, npoleloc
            iipole = poleglob(ii)
            iglob = ipole(iipole)
            if(grplst(iglob) .eq. k) then
               xi = x(iglob) - means(1,k)
               yi = y(iglob) - means(2,k)
               zi = z(iglob) - means(3,k)
               call image(xi,yi,zi)
               xr = xr + xi
               yr = yr + yi
               zr = zr + zi
               npergrp(k) = npergrp(k) + 1
            end if
         end do
!
!     an empty block keeps its mean
!
         if (npergrp(k).eq.0) cycle
         means(1,k) = xr/REAL(npergrp(k)) + means(1,k)
         means(2,k) = yr/REAL(npergrp(k)) + means(2,k)
         means(3,k) = zr/REAL(npergrp(k)) + means(3,k)
         call image(means(1,k),means(2,k),means(3,k))
      end do

      change = 0.0d0
      do k = 1, km
         change = change + abs(means(1,k)-oldmeans(1,k))
         change = change + abs(means(2,k)-oldmeans(2,k))
         change = change + abs(means(3,k)-oldmeans(3,k))
         oldmeans(1,k) = means(1,k)
         oldmeans(2,k) = means(2,k)
         oldmeans(3,k) = means(3,k)
      end do
      inc = inc + change
      iter = iter + 1
      if(change .lt. 1.0d-10) exit
   end do


   deallocate(knblist)
   deallocate(point)
   return
end


!> @brief Builds the blocks of local polarizable sites for the
!> divide-and-conquer polarization solver by cutting the domain of the
!> process into a dcx by dcy by dcz grid (clsttype other than 1).
!>
!> On the first call the grid is chosen by pcluster. Fills the divcon
!> arrays grplst, npergrp, klst, atmofst, kofst (offsets of the packed
!> triangular block matrices in zmat) and maxdim, and allocates and clears
!> zmat. Called by induce.f90.
!> @ingroup polarization
subroutine cluster2
   use atmlst
   use atoms
   use bound
   use cell
   use couple
   use cutoff
   use divcon
   use domdec
   use inform
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   implicit none
   integer i,ii,xp,yp,zp,k
   integer iipole,iglob
   integer curdim,mdim
   real*8  xmin,ymin,zmin,xmax,ymax,zmax
   real*8  xl,yl,zl,xs,ys,zs,pos
   real*8  xi,yi,zi
!
   if (deb_Path) write(iout,*), 'cluster2 '
!

   xmin = abegproc(rank+1)
   ymin = bbegproc(rank+1)
   zmin = cbegproc(rank+1)
   xmax = aendproc(rank+1)
   ymax = bendproc(rank+1)
   zmax = cendproc(rank+1)

   xl = abs(xmax - xmin)
   yl = abs(ymax - ymin)
   zl = abs(zmax - zmin)


   if (.not. allocated(grplst))then
      if (use_pmecore) then
         km = n/(natprblk*ndir)
      else
         km = n/(natprblk*nproc)
      end if
      call pcluster
!        print*,"proc",rank,"K grid",dcx,dcy,dcz
      allocate(grplst(n))
      allocate(npergrp(km))
   end if

   xs = xl/REAL(dcx)
   ys = yl/REAL(dcy)
   zs = zl/REAL(dcz)

   npergrp = 0
   grplst = -1

   do i = 1, npoleloc
      iipole = poleglob(i)
      iglob = ipole(iipole)
      call ctfvec(x(iglob),y(iglob),z(iglob),xi,yi,zi)
      call imagefrac(xi,yi,zi)

      pos = xmax
      grplst(iglob) = 1
      do xp = 1, dcx
         if(xi .gt. pos) then
            grplst(iglob) = grplst(iglob) + (xp-1)
            goto 10
         end if
         pos = pos - xs
      end do
10    continue

      pos = ymax
      do yp = 1, dcy
         if(yi .gt. pos) then
            grplst(iglob) = grplst(iglob) + (yp-1)*dcx
            goto 20
         end if
         pos = pos - ys
      end do
20    continue

      pos = zmax
      do zp = 1, dcz
         if(zi .gt. pos) then
            grplst(iglob) = grplst(iglob) + (zp-1)*dcx*dcy
            goto 30
         end if
         pos = pos - zs
      end do
30    continue

      npergrp(grplst(iglob)) = npergrp(grplst(iglob)) + 1
   end do

   maxdim=0
   do k=1,km
      if(npergrp(k) .gt. maxdim) maxdim = npergrp(k)
   end do

   if (.not. allocated(atmofst)) allocate(atmofst(n))
   call iclear(n,atmofst)
   if(allocated(klst)) deallocate(klst)
   allocate (klst(maxdim,km))
   npergrp = 0

!
!     intra kblock list
!
   do ii = 1, npoleloc
      iipole = poleglob(ii)
      iglob = ipole(iipole)
      k = grplst(iglob)
      npergrp(k) = npergrp(k) + 1
      klst(npergrp(k),k) = ii
      atmofst(iglob) = npergrp(k)
   end do


   if (.not. allocated(kofst)) allocate(kofst(km))
   call iclear(km,kofst)
   kofst(1)=0
   do i = 2, km
      mdim = npergrp(i-1)*3
      kofst(i) = kofst(i-1) + mdim*(mdim+1)/2
   end do

   maxdim = maxdim*3
   mdim = npergrp(km)*3
   curdim = kofst(km) + mdim*(mdim+1)/2
!      print*,"Zmat length",curdim
   if (.not. allocated(zmat) .or. zdim .lt. curdim) then
      if(allocated(zmat)) deallocate(zmat)
      allocate(zmat(curdim))
      zdim = curdim
   end if
   call aclear(curdim,zmat)

   return
end


!> @brief Chooses the grid of blocks of cluster2: numbers of segments
!> dcx, dcy, dcz along the axes of the domain of the process.
!>
!> The number of segments of each axis is kept proportional to its length
!> while their product is brought as close as possible to the requested
!> number of blocks km, which is then reset to that product.
!> @ingroup polarization
subroutine pcluster
   use atmlst
   use atoms
   use bound
   use boxes
   use cell
   use couple
   use cutoff
   use divcon
   use domdec
   use inform
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use shunt
   implicit none
   real*8  xmin,ymin,zmin,xmax,ymax,zmax
   integer key(3),list2(3),list3(3),diff,nwdiff
   real*8 list1(3)
   integer i
!
   if (deb_Path) write(iout,*), 'pcluster '
!

   xmin = abegproc(rank+1)
   ymin = bbegproc(rank+1)
   zmin = cbegproc(rank+1)
   xmax = aendproc(rank+1)
   ymax = bendproc(rank+1)
   zmax = cendproc(rank+1)

!
!    Sort the axis by size
!
   list1(1) = abs(xmax - xmin)
   list1(2) = abs(ymax - ymin)
   list1(3) = abs(zmax - zmin)
   call sort2(3,list1,key)
!
!    normailze the axis and get difference between the longest and the two shorter
!
   list1(1) = list1(1)/list1(3)
   list1(2) = list1(2)/list1(3)
   list1(3) = 1.0d0

!
!     get incriments
!
   list3(1) = 1
   list3(2) = max(floor(list1(2)/list1(1)),1)
   list3(3) = max(floor(list1(3)/list1(1)),1)


!
!     get a starting point
!

   list2(3) = max(floor(km**(1.0/3.0)),1)
   list2(2) = max(floor(list1(2)*km**(1.0/3.0)),1)
   list2(1) = max(floor(list1(1)*km**(1.0/3.0)),1)

   diff = abs(km - list2(3)*list2(2)*list2(1))

!
!    build up and try to get as close as possible to
!    the desired km while keeping the number of
!    segments of each axis proportional to its length
!

   do while(.true.)
      do i = 1, list3(3)
         list2(3) = list2(3) + 1
         nwdiff = abs(km - list2(3)*list2(2)*list2(1))
         if(nwdiff .gt. diff)then
            list2(3) = list2(3) - 1
            goto 10
         end if
         diff = nwdiff
      end do

      do i = 1, list3(2)
         list2(2) = list2(2) + 1
         nwdiff = abs(km - list2(3)*list2(2)*list2(1))
         if(nwdiff .gt. diff)then
            list2(2) = list2(2) - 1
            goto 10
         end if
         diff = nwdiff
      end do

      do i = 1, list3(1)
         list2(1) = list2(1) + 1
         nwdiff = abs(km - list2(3)*list2(2)*list2(1))
         if(nwdiff .gt. diff)then
            list2(1) = list2(1) - 1
            goto 10
         end if
         diff = nwdiff
      end do
   end do

10 continue
   list2(3) = MAX(list2(3),1)
   list2(2) = MAX(list2(2),1)
   list2(1) = MAX(list2(1),1)
!      print*,"Requested block size", npoleloc/km
   km = list2(3)*list2(2)*list2(1)
!      print*,"Used block size", npoleloc/km


   if (key(3).eq.1) then
      if (key(2).eq.2) then
         dcx = list2(3)
         dcy = list2(2)
         dcz = list2(1)
      else
         dcx = list2(3)
         dcy = list2(1)
         dcz = list2(2)
      end if
   else if (key(3).eq.2) then
      if (key(2).eq.1) then
         dcx = list2(2)
         dcy = list2(3)
         dcz = list2(1)
      else
         dcx = list2(1)
         dcy = list2(3)
         dcz = list2(2)
      end if
   else
      if (key(2).eq.1) then
         dcx = list2(2)
         dcy = list2(1)
         dcz = list2(3)
      else
         dcx = list2(1)
         dcy = list2(2)
         dcz = list2(3)
      end if
   end if

   return
end

!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine cluster  --  set user-defined groups of atoms  ##
!     ##                                                            ##
!     ################################################################
!
!> @brief Gets the partitioning of the system into groups and stores the
!> group to which each atom belongs.
!>
!> Reads the GROUP, GROUP-MOLECULE, GROUP-SELECT, GROUP-INTRA and
!> GROUP-INTER keywords and fills module group: grplist (group of each
!> atom), kgrp and igrp (atoms of each group, sorted), ngrp, the weights
!> wgrp of the intra and intergroup interactions (zero for empty groups),
!> grpmass, and the flags use_group, use_intra, use_inter.
!> @ingroup freeenergy
subroutine cluster
   use atoms
   use atmtyp
   use bound
   use domdec
   use group
   use inform
   use iounit
   use keys
   use molcul
   implicit none
   integer i,j,k
   integer next,size
   integer gnum,ga,gb
   integer, allocatable :: list(:)
   real*8 wg
   logical header
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'cluster '
!
!
!
!     perform dynamic allocation of some global arrays
!
   if (.not. allocated(igrp))  allocate (igrp(2,0:maxgrp))
   if (.not. allocated(grpmass))  allocate (grpmass(0:maxgrp))
   if (.not. allocated(wgrp))  allocate (wgrp(0:maxgrp,0:maxgrp))
   if (allocated(kgrp))  deallocate (kgrp)
   if (allocated(grplist))  deallocate (grplist)
   allocate (kgrp(n))
   allocate (grplist(n))
!
!     set defaults for the group atom list and weight options
!
   use_group = .false.
   use_intra = .false.
   use_inter = .false.
   ngrp = 0
   do i = 1, n
      kgrp(i) = 0
      grplist(i) = 0
   end do
   do i = 0, maxgrp
      igrp(1,i) = 1
      igrp(2,i) = 0
   end do
   wgrp = 1.0d0
!
!     perform dynamic allocation of some local arrays
!
   size = max(20,n)
   allocate (list(size))
!
!     get any keywords containing atom group definitions
!
   do j = 1, nkey
      next = 1
      record = keyline(j)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:6) .eq. 'GROUP ') then
         use_group = .true.
         gnum = 0
         do i = 1, 20
            list(i) = 0
         end do
         call getnumb (record,gnum,next)
         if (gnum .gt. maxgrp) then
            write (iout,10)
10          format (/,' CLUSTER  --  Too many Atom Groups;',&
            &' Increase MAXGRP')
            call fatal
         end if
         string = record(next:240)
         read (string,*,err=20,end=20)  (list(i),i=1,20)
20       continue
         i = 1
         do while (list(i) .ne. 0)
            if (list(i) .gt. 0) then
               grplist(list(i)) = gnum
               i = i + 1
            else
               do k = abs(list(i)), abs(list(i+1))
                  grplist(k) = gnum
               end do
               i = i + 2
            end if
         end do
!
!     get any keywords with weights for group interactions
!
      else if (keyword(1:15) .eq. 'GROUP-MOLECULE ') then
         use_group = .true.
         use_inter = .true.
         use_intra = .false.
         if (nmol .gt. maxgrp) then
            write (iout,30)
30          format (/,' CLUSTER  --  Too many Atom Groups;',&
            &' Increase MAXGRP')
            call fatal
         end if
         do i = 1, nmol
            do k = imol(1,i), imol(2,i)
               grplist(kmol(k)) = i
            end do
         end do
!
!     get any keywords with weights for group interactions
!
      else if (keyword(1:13) .eq. 'GROUP-SELECT ') then
         ga = 0
         gb = 0
         wg = -1.0d0
         string = record(next:240)
         read (string,*,err=40,end=40)  ga,gb,wg
40       continue
         if (wg .lt. 0.0d0)  wg = 1.0d0
         wgrp(ga,gb) = wg
         wgrp(gb,ga) = wg
         use_inter = .false.
!
!     get keywords to select common sets of group interactions
!
      else if (keyword(1:12) .eq. 'GROUP-INTRA ') then
         use_intra = .true.
         use_inter = .false.
      else if (keyword(1:12) .eq. 'GROUP-INTER ') then
         use_inter = .true.
         use_intra = .false.
      end if
   end do
!
!     pack atoms of each group into a contiguous indexed list
!
   if (use_group) then
      do i = 1, n
         list(i) = grplist(i)
      end do
      call sort3 (n,list,kgrp)
!
!     find the first and last atom in each of the groups
!
      k = list(1)
      igrp(1,k) = 1
      do i = 1, n
         j = list(i)
         if (j .ne. k) then
            igrp(2,k) = i - 1
            igrp(1,j) = i
            k = j
         end if
         ngrp = max(j,ngrp)
      end do
      igrp(2,j) = n
!
!     sort the list of atoms in each group by atom number
!
      do i = 0, ngrp
         size = igrp(2,i) - igrp(1,i) + 1
         if (igrp(1,i) .ne. 0)&
         &call sort (size,kgrp(igrp(1,i)))
      end do
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (list)
!
!     use only intragroup or intergroup interactions if selected
!
   if (use_intra) then
      do i = 0, ngrp
         do j = 0, ngrp
            wgrp(j,i) = 0.0d0
         end do
         wgrp(i,i) = 1.0d0
      end do
   end if
   if (use_inter) then
      do i = 0, ngrp
         do j = 0, ngrp
            wgrp(j,i) = 1.0d0
         end do
         wgrp(i,i) = 0.0d0
      end do
   end if
!
!     disable consideration of interactions with any empty groups
!
   do i = 0, ngrp
      size = igrp(2,i) - igrp(1,i) + 1
      if (size .eq. 0) then
         do j = 0, ngrp
            wgrp(j,i) = 0.0d0
            wgrp(i,j) = 0.0d0
         end do
      end if
   end do

!c
!c     turn off bounds and replicas for intragroup calculations
!c
!      if (use_intra) then
!         use_bounds = .false.
!         use_replica = .false.
!         call cutoffs
!      end if
!
!     compute the total mass of all atoms in each group
!
   do i = 1, ngrp
      grpmass(i) = 0.0d0
      do j = igrp(1,i), igrp(2,i)
         grpmass(i) = grpmass(i) + mass(kgrp(j))
      end do
   end do
!
!     output the final list of atoms in each group
!
   if (debug .and. use_group .and. rank.eq.0) then
      do i = 1, ngrp
         size = igrp(2,i) - igrp(1,i) + 1
         if (size .ne. 0) then
            write (iout,50)  i
50          format (/,' List of Atoms in Group',i3,' :',/)
            write (iout,60)  (kgrp(j),j=igrp(1,i),igrp(2,i))
60          format (3x,10i7)
         end if
      end do
   end if
!
!     output the weights for intragroup and intergroup interactions
!
   if (debug .and. use_group .and. rank.eq.0) then
      header = .true.
      do i = 0, ngrp
         do j = i, ngrp
            if (wgrp(j,i) .ne. 0.0d0) then
               if (header) then
                  header = .false.
                  write (iout,70)
70                format (/,' Active Sets of Intra- and InterGroup',&
                  &' Interactions :',&
                  &//,11x,'Groups',15x,'Type',14x,'Weight',/)
               end if
               if (i .eq. j) then
                  write (iout,80)  i,j,wgrp(j,i)
80                format (5x,2i6,12x,'IntraGroup',5x,f12.4)
               else
                  write (iout,90)  i,j,wgrp(j,i)
90                format (5x,2i6,12x,'InterGroup',5x,f12.4)
               end if
            end if
         end do
      end do
   end if
   return
end
