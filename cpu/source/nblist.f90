!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine nblist  --  maintain pairwise neighbor lists  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file nblist.f90
!> @brief Pairwise neighbor lists of the nonbonded terms and related communication setup.
!
!> @brief Constructs and maintains the nonbonded pair neighbor lists for
!> the van der Waals and electrostatic interactions.
!>
!> The van der Waals, dispersion, charge and multipole lists (and their
!> short range lists with respa1) are built by one routine, nbbuild, from
!> the linked cells of ddbuild, every ineigup steps; the lists hold the
!> sites of the neighbor list domain (nlocnl): clst/nclst, dlst/ndlst,
!> elst/nelst (also used by the polarization, repulsion and charge
!> transfer), vlst/nvlst (at the reduced positions of the van der Waals
!> sites) and their short* counterparts. With a separate reciprocal space
!> group of processes (use_pmecore), only the direct space processes build
!> lists.
!> @param[in] istep current time step
!> @ingroup neighbors
subroutine nblist(istep)
   use sizes
   use atmlst
   use atoms
   use bound
   use charge
   use cutoff
   use disp
   use domdec
   use inform
   use iounit
   use kvdws
   use mpole
   use neigh
   use potent
   use vdw
   use couple
   use mpi
   implicit none
   integer istep,modnl
   integer i,ii,iglob,iv
   integer ndummy(1)
   integer, allocatable :: dummy(:,:)
   integer, allocatable :: sglob(:)
   integer, allocatable, save :: site(:)
   real*8 rdn,xr,yr,zr
   real*8, allocatable :: pos(:,:)
!
   if (deb_Path) write(iout,*), 'nblist '
!
!
!
!     check number of steps between nl updates
!
   modnl = mod(istep,ineigup)
   nblocloop = merge( nbloc,&
   &(int(nbloc/16)+1)*16,&
   &(mod(nbloc,16).eq.0))
   if (modnl.ne.0) return

   if (use_mlist) then
      if (allocated(nelst)) deallocate (nelst)
      allocate (nelst(nlocnl))
      if (allocated(elst)) deallocate (elst)
      allocate (elst(1,nlocnl))
      nelst = 0
      elst = 0
   end if
   if (use_shortmlist) then
      if (allocated(nshortelst)) deallocate (nshortelst)
      allocate (nshortelst(nlocnl))
      if (allocated(shortelst)) deallocate (shortelst)
      allocate (shortelst(1,nlocnl))
      nshortelst = 0
      shortelst = 0
   end if
   if (use_clist) then
      if (allocated(nclst)) deallocate (nclst)
      allocate (nclst(nlocnl))
      if (allocated(clst)) deallocate (clst)
      allocate (clst(1,nlocnl))
      nclst = 0
      clst = 0
   end if
   if (use_shortclist) then
      if (allocated(nshortclst)) deallocate (nshortclst)
      allocate (nshortclst(nlocnl))
      if (allocated(shortclst)) deallocate (shortclst)
      allocate (shortclst(1,nlocnl))
      nshortclst = 0
      shortclst = 0
   end if
   if (use_vlist) then
      if (allocated(nvlst)) deallocate (nvlst)
      allocate (nvlst(nlocnl))
      if (allocated(vlst)) deallocate (vlst)
      allocate (vlst(1,nlocnl))
      nvlst = 0
      vlst = 0
   end if
   if (use_shortvlist) then
      if (allocated(nshortvlst)) deallocate (nshortvlst)
      allocate (nshortvlst(nlocnl))
      if (allocated(shortvlst)) deallocate (shortvlst)
      allocate (shortvlst(1,nlocnl))
      nshortvlst = 0
      shortvlst = 0
   end if
   if (use_dlist) then
      if (allocated(ndlst)) deallocate (ndlst)
      allocate (ndlst(nlocnl))
      if (allocated(dlst)) deallocate (dlst)
      allocate (dlst(1,nlocnl))
      ndlst = 0
      dlst = 0
   end if
   if (use_shortdlist) then
      if (allocated(nshortdlst)) deallocate (nshortdlst)
      allocate (nshortdlst(nlocnl))
      if (allocated(shortdlst)) deallocate (shortdlst)
      allocate (shortdlst(1,nlocnl))
      nshortdlst = 0
      shortdlst = 0
   end if
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
!
!     positions of the local atoms, and the list site of each atom
!
   allocate (pos(3,nbloc))
   allocate (sglob(max(1,nlocnl)))
   do i = 1, nbloc
      iglob = glob(i)
      pos(1,i) = x(iglob)
      pos(2,i) = y(iglob)
      pos(3,i) = z(iglob)
   end do
!
!     charges
!
   if (use_clist .or. use_shortclist) then
      do i = 1, nionlocnl
         sglob(i) = iion(chgglobnl(i))
      end do
      if (use_shortclist) then
         call nbbuild (nionlocnl,sglob,chglist,pos,cbuf2,clst,&
         &nclst,.true.,cshortbuf2,shortclst,nshortclst,'charge')
      else
         call nbbuild (nionlocnl,sglob,chglist,pos,cbuf2,clst,&
         &nclst,.false.,0d0,dummy,ndummy,'charge')
      end if
   end if
!
!     dispersion
!
   if (use_dlist .or. use_shortdlist) then
      do i = 1, ndisplocnl
         sglob(i) = idisp(dispglobnl(i))
      end do
      if (use_shortdlist) then
         call nbbuild (ndisplocnl,sglob,displist,pos,dbuf2,dlst,&
         &ndlst,.true.,dshortbuf2,shortdlst,nshortdlst,'dispersion')
      else
         call nbbuild (ndisplocnl,sglob,displist,pos,dbuf2,dlst,&
         &ndlst,.false.,0d0,dummy,ndummy,'dispersion')
      end if
   end if
!
!     multipoles (also used by the polarization, repulsion and charge
!     transfer)
!
   if (use_mlist .or. use_shortmlist) then
      do i = 1, npolelocnl
         sglob(i) = ipole(poleglobnl(i))
      end do
      if (use_shortmlist) then
         call nbbuild (npolelocnl,sglob,pollist,pos,mbuf2,elst,&
         &nelst,.true.,mshortbuf2,shortelst,nshortelst,'multipole')
      else
         call nbbuild (npolelocnl,sglob,pollist,pos,mbuf2,elst,&
         &nelst,.false.,0d0,dummy,ndummy,'multipole')
      end if
   end if
!
!     van der Waals, at the reduced positions; the list holds the atoms
!
   if (use_vlist .or. use_shortvlist) then
      do ii = 1, nvdwbloc
         iglob = ivdw(vdwglob(ii))
         i = loc(iglob)
         iv = ired(iglob)
         rdn = kred(iglob)
         xr = x(iglob) - x(iv)
         yr = y(iglob) - y(iv)
         zr = z(iglob) - z(iv)
         if (use_polymer) call image(xr,yr,zr)
         pos(1,i) = rdn*xr + x(iv)
         pos(2,i) = rdn*yr + y(iv)
         pos(3,i) = rdn*zr + z(iv)
      end do
!
!     site(k) is read for the atoms of the domain and its halo only: it
!     is set for them and cleared after the lists, and stays 0 elsewhere
!
      call mark_setup(site,n)
      do i = 1, nbloc
         iglob = glob(i)
         if (rad(jvdw(iglob)).ne.0) site(iglob) = iglob
      end do
      do i = 1, nvdwlocnl
         sglob(i) = ivdw(vdwglobnl(i))
      end do
      if (use_shortvlist) then
         call nbbuild (nvdwlocnl,sglob,site,pos,vbuf2,vlst,&
         &nvlst,.true.,vshortbuf2,shortvlst,nshortvlst,'van der Waals')
      else
         call nbbuild (nvdwlocnl,sglob,site,pos,vbuf2,vlst,&
         &nvlst,.false.,0d0,dummy,ndummy,'van der Waals')
      end if
      do i = 1, nbloc
         site(glob(i)) = 0
      end do
   end if
   deallocate (pos)
   deallocate (sglob)
   return
contains
   !
   !> @brief Builds the neighbor list of one kind of site, and its short range
   !> list if doshort, from the linked cells of ddbuild.
   !>
   !> A pair is kept in the list if the square of its minimum image distance
   !> is below pairbuf2, and in the short range list if it is below
   !> pairshort2. Each pair is found once: from its first atom (in global
   !> order) when both are in the same cell, otherwise from the atom whose
   !> cell comes first in the half stencil of the cells within the buffer
   !> distance; when that stencil would wrap around the periodic box, the
   !> full stencil of ddbuild is scanned with the global order rule. With
   !> several domains, a pair is kept by the domain of its midpoint
   !> (nbfilter). Aborts if the buffer exceeds half the smallest box edge.
   !> @param[in] nsite number of list sites
   !> @param[in] sglob atom of each list site, sglob(i)
   !> @param[in] site value stored in the lists for each atom k, site(k)
   !>                 (0 if atom k is not a site of this kind)
   !> @param[in] pos positions of the local atoms, pos(:,kloc) (Angstrom)
   !> @param[in] pairbuf2 square of the list cutoff, buffer included
   !>                     (Angstrom^2)
   !> @param[out] lst neighbor list, (width,nsite), reallocated
   !> @param[out] nlst number of neighbors of each site
   !> @param[in] doshort also build the short range list
   !> @param[in] pairshort2 square of the short range list cutoff (Angstrom^2)
   !> @param[out] shortlst short range neighbor list, reallocated if doshort
   !> @param[out] nshortlst number of short range neighbors of each site
   !> @param[in] name name of the list, for the error message
   !> @ingroup neighbors
   subroutine nbbuild(nsite,sglob,site,pos,pairbuf2,lst,nlst,doshort,&
   &pairshort2,shortlst,nshortlst,name)
   use boxes
   use cell, only: xcell,ycell,zcell
   implicit none
   integer nsite
   integer sglob(*),site(*)
   integer, allocatable :: lst(:,:),shortlst(:,:)
   integer nlst(*),nshortlst(*)
   real*8 pos(3,*),pairbuf2,pairshort2
   logical doshort
   character*(*) name
   integer i,j,j1,k,icell,kcell,iglob,kglob
   integer nflat,nsflat
   integer, allocatable :: flat(:),sflat(:)
   integer ia,ib,ic,p,q,r,ra,rb,rc,nsten,is,nneigloc,ax3
   integer, allocatable :: sten(:,:),index(:),cmark(:)
   real*8 pairbuf,da,db,dc,boxedge2
   real*8, allocatable :: p2(:,:),r2vec(:)
   logical half,prune
   integer ax,off,lo(3),hi(3)
   real*8 dlo(3),dhi(3),wcel(3),lbox(3),si(3),cmat(3,3),clo,mlo,mhi,tol
   real*8 dsh(3),shift(3)
   logical, allocatable :: okoff(:,:)
1000 format(' Error in ',a,' neighbor list: cutoff + list buffer',&
   &' should be less than half the smallest width of the box')
!
!     check size of the box and cutoff for minimum image convention: the
!     folding of fractional coordinates gives the minimum image below half
!     the smallest width of the cell across a pair of faces, 1/|recip(:,i)|
!
   if (orthogonal .or. octahedron) then
      boxedge2 = min(xbox2,ybox2,zbox2)
   else
      boxedge2 = huge(boxedge2)
      do ax3 = 1, 3
         boxedge2 = min(boxedge2,0.5d0/sqrt(recip(1,ax3)**2&
         &+recip(2,ax3)**2+recip(3,ax3)**2))
      end do
   end if
   if (pairbuf2.gt.boxedge2*boxedge2) then
      if (rank.eq.0)  write(iout,1000) name
      call fatal
   end if
!
!     cells within the buffer distance: their offsets along each axis
!     are below the buffer divided by the cell width across that axis
!
   pairbuf = sqrt(pairbuf2)
   ra = ceiling(pairbuf/cellwa)
   rb = ceiling(pairbuf/cellwb)
   rc = ceiling(pairbuf/cellwc)
   half = (2*ra+1.le.ncella) .and. (2*rb+1.le.ncellb)&
   &.and. (2*rc+1.le.ncellc)
   nsten = 0
   if (half) then
      allocate (sten(3,(2*ra+1)*(2*rb+1)*(2*rc+1)))
      do r = 0, rc
         do q = -rb, rb
            do p = -ra, ra
!
!     half stencil: the offsets after (0,0,0) in (r,q,p) order
!
               if (r.eq.0 .and. q.lt.0) cycle
               if (r.eq.0 .and. q.eq.0 .and. p.le.0) cycle
!
!     in an orthogonal box, leave out the cells beyond the buffer
!
               if (orthogonal) then
                  da = max(abs(p)-1,0) * cellwa
                  db = max(abs(q)-1,0) * cellwb
                  dc = max(abs(r)-1,0) * cellwc
                  if (da*da+db*db+dc*dc .gt. pairbuf2) cycle
               end if
               nsten = nsten + 1
               sten(1,nsten) = p
               sten(2,nsten) = q
               sten(3,nsten) = r
            end do
         end do
      end do
   end if
!
!     with several domains a pair is kept by the domain of its midpoint
!     (nbfilter): the midpoints of site i with the atoms of a cell lie
!     between those of i with the corners of the cell, along each axis of
!     the scaled fractional coordinates of the cells and the domains, so
!     the cells whose midpoint range misses the domain along some axis
!     (by more than tol, with its periodic images) are not scanned; the
!     cells hold the atoms by their positions x, so the cell bounds are
!     widened by the largest shift dsh of pos from x along each axis (the
!     reduced positions of the van der Waals sites)
!
   prune = half .and. nxdd*nydd*nzdd.gt.1 .and. abs(xcell-xbox).lt.1d-9&
   &.and. abs(ycell-ybox).lt.1d-9 .and. abs(zcell-zbox).lt.1d-9
   if (prune) then
      lbox = (/ xbox, ybox, zbox /)
      wcel = (/ xbox/ncella, ybox/ncellb, zbox/ncellc /)
      dlo(1) = -xbox2 + mod(rank,nxdd)*na_box
      dlo(2) = -ybox2 + mod(rank/nxdd,nydd)*nb_box
      dlo(3) = -zbox2 + (rank/(nxdd*nydd))*nc_box
      dhi(1) = dlo(1) + na_box
      dhi(2) = dlo(2) + nb_box
      dhi(3) = dlo(3) + nc_box
      cmat = 0d0
      cmat(1,1) = xbox*ctfmat(1,1)
      cmat(1,2) = xbox*ctfmat(1,2)
      cmat(1,3) = xbox*ctfmat(1,3)
      cmat(2,2) = ybox*ctfmat(2,2)
      cmat(2,3) = ybox*ctfmat(2,3)
      cmat(3,3) = zbox*ctfmat(3,3)
      tol = 1d-6
      dsh = 0d0
      do i = 1, nbloc
         iglob = glob(i)
         shift = matmul(cmat, pos(:,i) - (/ x(iglob), y(iglob), z(iglob) /))
         shift = shift - lbox*anint(shift/lbox)
         dsh = max(dsh, abs(shift))
      end do
      lo = (/ minval(sten(1,1:nsten)), minval(sten(2,1:nsten)),&
      &minval(sten(3,1:nsten)) /)
      hi = (/ maxval(sten(1,1:nsten)), maxval(sten(2,1:nsten)),&
      &maxval(sten(3,1:nsten)) /)
      allocate (okoff(min(lo(1),lo(2),lo(3)):max(hi(1),hi(2),hi(3)),3))
   end if
!
   allocate (index(nbloc))
   allocate (p2(3,nbloc))
   if (.not. half) then
      allocate (cmark(ncella*ncellb*ncellc))
      cmark = 0
   end if
   allocate (r2vec(nbloc))
   allocate (flat(64*max(nsite,1)))
   if (doshort)  allocate (sflat(16*max(nsite,1)))
   nflat = 0
   nsflat = 0
!
!     perform a complete list build
!
   do i = 1, nsite
      iglob = sglob(i)
      icell = repartcell(iglob)
!
!     the candidates: sites of the own cell after iglob, then of the
!     stencil cells
!
      nneigloc = 0
      do k = bufbegcell(icell), bufbegcell(icell)+cell_len(icell)-1
         kglob = indcell(k)
         if (kglob.le.iglob .or. site(kglob).eq.0) cycle
         nneigloc = nneigloc + 1
         index(nneigloc) = kglob
      end do
      if (half) then
         ia = mod(icell-1,ncella)
         ib = mod((icell-1)/ncella,ncellb)
         ic = (icell-1)/(ncella*ncellb)
         if (prune) then
            si = matmul(cmat, pos(:,loc(iglob)))
            do ax = 1, 3
!
!     the image of the site nearest to the centre of its own cell
!
               if (ax.eq.1) clo = (ia+0.5d0)*wcel(1) - xbox2
               if (ax.eq.2) clo = (ib+0.5d0)*wcel(2) - ybox2
               if (ax.eq.3) clo = (ic+0.5d0)*wcel(3) - zbox2
               si(ax) = si(ax) - lbox(ax)*anint((si(ax)-clo)/lbox(ax))
               do off = lo(ax), hi(ax)
                  if (ax.eq.1) clo = (ia+off)*wcel(1) - xbox2
                  if (ax.eq.2) clo = (ib+off)*wcel(2) - ybox2
                  if (ax.eq.3) clo = (ic+off)*wcel(3) - zbox2
                  mlo = 0.5d0*(si(ax)+clo-dsh(ax)) - tol
                  mhi = 0.5d0*(si(ax)+clo+wcel(ax)+dsh(ax)) + tol
                  okoff(off,ax) = (mhi.ge.dlo(ax) .and. mlo.le.dhi(ax))&
                  &.or. (mhi.ge.dlo(ax)-lbox(ax) .and. mlo.le.dhi(ax)-lbox(ax))&
                  &.or. (mhi.ge.dlo(ax)+lbox(ax) .and. mlo.le.dhi(ax)+lbox(ax))
               end do
            end do
         end if
         do is = 1, nsten
            if (prune) then
               if (.not.(okoff(sten(1,is),1) .and. okoff(sten(2,is),2)&
               &.and. okoff(sten(3,is),3))) cycle
            end if
            kcell = modulo(ia+sten(1,is),ncella)&
            &+ modulo(ib+sten(2,is),ncellb)*ncella&
            &+ modulo(ic+sten(3,is),ncellc)*ncella*ncellb + 1
            do k = bufbegcell(kcell), bufbegcell(kcell)+cell_len(kcell)-1
               kglob = indcell(k)
               if (site(kglob).eq.0) cycle
               nneigloc = nneigloc + 1
               index(nneigloc) = kglob
            end do
         end do
      else
!
!     the cells of the 7x7x7 stencil around icell, each once (the
!     stencil wraps around a small grid), in the order of the cell table
!     ddbuild used to build for every cell of the box
!
         ia = mod(icell-1,ncella)
         ib = mod((icell-1)/ncella,ncellb)
         ic = (icell-1)/(ncella*ncellb)
         cmark(icell) = i
         do p = -3, 3
            do q = -3, 3
               do r = -3, 3
                  kcell = modulo(ia+p,ncella) + modulo(ib+q,ncellb)*ncella&
                  &+ modulo(ic+r,ncellc)*ncella*ncellb + 1
                  if (cmark(kcell) .eq. i) cycle
                  cmark(kcell) = i
                  do k = bufbegcell(kcell), bufbegcell(kcell)+cell_len(kcell)-1
                     kglob = indcell(k)
                     if (kglob.le.iglob .or. site(kglob).eq.0) cycle
                     nneigloc = nneigloc + 1
                     index(nneigloc) = kglob
                  end do
               end do
            end do
         end do
      end if
      do k = 1, nneigloc
         p2(1,k) = pos(1,loc(index(k)))
         p2(2,k) = pos(2,loc(index(k)))
         p2(3,k) = pos(3,loc(index(k)))
      end do
      call nbfilter(pos(1,loc(iglob)),pos(2,loc(iglob)),&
      &pos(3,loc(iglob)),nneigloc,index,p2,r2vec,pairbuf2)
!
!     the lists from the remaining pairs, one after the other in flat
!     (and sflat for the short range list)
!
      call growlist (flat,nflat+nneigloc)
      if (doshort)  call growlist (sflat,nsflat+nneigloc)
      j = 0
      j1 = 0
      do k = 1, nneigloc
         kglob = site(index(k))
         if (doshort .and. r2vec(k).le.pairshort2) then
            j1 = j1 + 1
            sflat(nsflat+j1) = kglob
         end if
         j = j + 1
         flat(nflat+j) = kglob
      end do
      nlst(i) = j
      nflat = nflat + j
      if (doshort) then
         nshortlst(i) = j1
         nsflat = nsflat + j1
      end if
   end do
!
!     the lists, as wide as their longest row
!
   call fillist (nsite,nlst,flat,lst)
   if (doshort)  call fillist (nsite,nshortlst,sflat,shortlst)
!
   deallocate (index)
   if (allocated(cmark)) deallocate (cmark)
   deallocate (p2)
   deallocate (r2vec)
   if (allocated(sten))  deallocate (sten)
   if (allocated(okoff))  deallocate (okoff)
   deallocate (flat)
   if (doshort)  deallocate (sflat)
   end subroutine nbbuild
   !
   !> @brief Grows the flat list a to hold at least need entries, keeping its
   !> content (the size is at least doubled).
   !> @param[in,out] a flat list
   !> @param[in] need minimum number of entries
   !> @ingroup neighbors
   subroutine growlist (a,need)
   implicit none
   integer need
   integer, allocatable :: a(:),b(:)
   if (size(a) .ge. need)  return
   allocate (b(max(need,2*size(a))))
   b(1:size(a)) = a
   call move_alloc (b,a)
   end subroutine growlist
   !
   !> @brief Allocates lst as wide as the longest of its nsite rows (of
   !> lengths nlst) and copies them from the flat list.
   !> @param[in] nsite number of rows (sites)
   !> @param[in] nlst length of each row
   !> @param[in] flat rows, stored one after the other
   !> @param[out] lst neighbor list, (width,max(nsite,1))
   !> @ingroup neighbors
   subroutine fillist (nsite,nlst,flat,lst)
   implicit none
   integer nsite,nlst(*),flat(*)
   integer, allocatable :: lst(:,:)
   integer i,p,width
   width = 1
   do i = 1, nsite
      width = max(width,nlst(i))
   end do
   if (allocated(lst))  deallocate (lst)
   allocate (lst(width,max(nsite,1)))
   p = 0
   do i = 1, nsite
      lst(1:nlst(i),i) = flat(p+1:p+nlst(i))
      p = p + nlst(i)
   end do
   end subroutine fillist
end
!
!> @brief Builds the arrays used to communicate the direct and reciprocal
!> space fields during the calculation of the induced dipoles.
!>
!> For each process of the reciprocal-direct exchange (precdir_send1,
!> precdir_recep1), fills the buffer lengths and offsets buflen1, bufbeg1,
!> buflen2, bufbeg2 and the lists of multipole indexes buf1 (received) and
!> buf2 (the reciprocal space multipoles whose atom belongs to another
!> process). Point-to-point communications over COMM_TINKER.
!> @ingroup parallel
subroutine initmpipme
   use atmlst
   use domdec
   use inform
   use iounit
   use mpole
   use pme
   use mpi
   implicit none
   integer ierr,iipole
   integer i,iproc,tag,iglob
   integer count1
   integer status(MPI_STATUS_SIZE)
   integer, allocatable :: req(:),req2(:),count(:)
   allocate (req(nrecdir_send1+nrecdir_recep1))
   allocate (req2(nrecdir_send1+nrecdir_recep1))
   allocate (count(nproc))
!
   if (deb_Path) write(iout,*), 'initmpipme '
!
!
   count = 0
!
!     deal with Direct-Recip communications
!
   if (allocated(buf1)) deallocate (buf1)
   allocate (buf1(nblocrecdir))
   if (allocated(buf2)) deallocate (buf2)
   allocate (buf2(nblocrecdir))
   if (allocated(buflen1)) deallocate (buflen1)
   allocate (buflen1(nproc))
   buflen1 = 0
   if (allocated(buflen2)) deallocate (buflen2)
   allocate (buflen2(nproc))
   buflen2 = 0
   if (allocated(bufbeg1)) deallocate (bufbeg1)
   allocate (bufbeg1(nproc))
   bufbeg1 = 0
   if (allocated(bufbeg2)) deallocate (bufbeg2)
   allocate (bufbeg2(nproc))
   bufbeg2 = 0
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      if (repart(iglob).ne.rank) then
         buflen2(repart(iglob)+1) = buflen2(repart(iglob)+1)+1
      end if
   end do
   count1 = 0
   do iproc = 1, nrecdir_recep1
      if (precdir_recep1(iproc).ne.rank) then
         if (buflen2(precdir_recep1(iproc)+1).ne.0) then
            bufbeg2(precdir_recep1(iproc)+1) = count1 + 1
         else
            bufbeg2(precdir_recep1(iproc)+1) = 1
         end if
         count1 = count1 + buflen2(precdir_recep1(iproc)+1)
      end if
   end do
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      if (repart(iglob).ne.rank) then
         buf2(bufbeg2(repart(iglob)+1)+count(repart(iglob)+1))=&
         &iipole
         count(repart(iglob)+1) = count(repart(iglob)+1) + 1
      end if
   end do
!
!     send and receive sizes of the buffers
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         tag = 1
         call MPI_IRECV(buflen1(precdir_send1(i)+1),1,MPI_INT,&
         &precdir_send1(i),tag,COMM_TINKER,req(i),ierr)
      end if
   end do
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         tag = 1
         call MPI_ISEND(buflen2(precdir_recep1(i)+1),1,MPI_INT,&
         &precdir_recep1(i),tag,COMM_TINKER,req(nrecdir_send1+i),ierr)
      end if
   end do
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         call MPI_WAIT(req(i),status,ierr)
      end if
   end do
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         call MPI_WAIT(req(nrecdir_send1+i),status,ierr)
      end if
   end do
   count1 = 0
   do iproc = 1, nrecdir_send1
      if (precdir_send1(iproc).ne.rank) then
         if (buflen1(precdir_send1(iproc)+1).ne.0) then
            bufbeg1(precdir_send1(iproc)+1) = count1 + 1
         else
            bufbeg1(precdir_send1(iproc)+1) = 1
         end if
         count1 = count1 + buflen1(precdir_send1(iproc)+1)
      end if
   end do
!
!     send and receive list of corresponding indexes
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         tag = 1
         call MPI_IRECV(buf1(bufbeg1(precdir_send1(i)+1)),&
         &buflen1(precdir_send1(i)+1),&
         &MPI_INT,precdir_send1(i),tag,COMM_TINKER,req2(i),ierr)
      end if
   end do
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         tag = 1
         call MPI_ISEND(buf2(bufbeg2(precdir_recep1(i)+1)),&
         &buflen2(precdir_recep1(i)+1),MPI_INT,precdir_recep1(i),tag,&
         &COMM_TINKER,req2(nrecdir_send1+i),ierr)
      end if
   end do
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         call MPI_WAIT(req2(i),status,ierr)
      end if
   end do
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         call MPI_WAIT(req2(nrecdir_send1+i),status,ierr)
      end if
   end do
!
   deallocate (req)
   deallocate (req2)
   deallocate (count)
   return
end
!
!> @brief Gets the atoms whose neighbor lists have to be computed (the
!> neighbor list domain, ineignl) through ddbuild, every ineigup steps.
!>
!> The cell width is the largest of the multipole and van der Waals list
!> cutoffs (plus 2 Angstrom) and ddcut.
!> @param[in] istep current time step
!> @ingroup neighbors
subroutine reinitnl(istep)
   use atoms
   use cutoff
   use domdec
   use inform
   use iounit
   use neigh
   implicit none
   real*8 mbuf,vbuf,bigbuf
   integer modnl
   integer istep
!
   if (deb_Path) write(iout,*), 'reinitnl '
!
!
   mbuf = sqrt(mbuf2)+2.0d0
   vbuf = sqrt(vbuf2) + 2.0d0
   bigbuf = max(mbuf,vbuf,ddcut)
!
   modnl = mod(istep,ineigup)
   if (modnl.ne.0) return
!
   if (.not.allocated(ineignl)) allocate (ineignl(n))
!
   call ddbuild(bigbuf,nbig_recep,pbig_recep,modnl.eq.0)
   return
end
!
!> @brief Keeps, among the candidate neighbors of a site, those that belong
!> to the lists of this domain.
!>
!> Takes the n candidate neighbours index(1:n) of site i with their
!> positions in pos, and keeps in place, in the same order, those that are
!> closer than the list buffer pairbuf2 and, with several domains, whose
!> midpoint lies in this domain so that each pair is kept by exactly one
!> process.
!> @param[in] xi x coordinate of site i (Angstrom)
!> @param[in] yi y coordinate of site i (Angstrom)
!> @param[in] zi z coordinate of site i (Angstrom)
!> @param[in,out] n number of candidates in input, of kept neighbors in output
!> @param[in,out] index candidate neighbors in input, kept ones in output
!> @param[in,out] pos positions of the candidates in input, minimum image
!>                    vectors from k to i of the kept ones in output
!> @param[out] r2 squares of the minimum image distances of the kept ones
!> @param[in] pairbuf2 square of the list cutoff, buffer included
!>                     (Angstrom^2)
!> @ingroup neighbors
subroutine nbfilter(xi,yi,zi,n,index,pos,r2,pairbuf2)
   use boxes
   use cell
   use domdec
   implicit none
   integer n,index(*)
   real*8 xi,yi,zi,pos(3,*),r2(*),pairbuf2
   integer k,j,n_ar,n_br,n_cr,iproc
   real*8 ai,bi,ci,ar,br,cr,xr,yr,zr
   real*8 c11,c12,c13,c22,c23,c33
   real*8 f11,f12,f13,f21,f22,f23,f31,f32,f33
   real*8 xcellinv,ycellinv,zcellinv
   real*8 armid,brmid,crmid
   real*8 eps1,eps2
   logical multi
   parameter (eps1=10d-10, eps2=10d-8)
!
!     fractional coordinates scaled by the box lengths (ctfvec, ftcvec)
!
   c11 = xbox*ctfmat(1,1)
   c12 = xbox*ctfmat(1,2)
   c13 = xbox*ctfmat(1,3)
   c22 = ybox*ctfmat(2,2)
   c23 = ybox*ctfmat(2,3)
   c33 = zbox*ctfmat(3,3)
   f11 = ftcmat(1,1)/xbox
   f12 = ftcmat(1,2)/xbox
   f13 = ftcmat(1,3)/xbox
   f21 = ftcmat(2,1)/ybox
   f22 = ftcmat(2,2)/ybox
   f23 = ftcmat(2,3)/ybox
   f31 = ftcmat(3,1)/zbox
   f32 = ftcmat(3,2)/zbox
   f33 = ftcmat(3,3)/zbox
   xcellinv = 1d0/xcell
   ycellinv = 1d0/ycell
   zcellinv = 1d0/zcell
!
!     minimum image vectors and distances
!
   do k = 1, n
      xr = xi - pos(1,k)
      yr = yi - pos(2,k)
      zr = zi - pos(3,k)
      ar = c11*xr + c12*yr + c13*zr
      br = c22*yr + c23*zr
      cr = c33*zr
      ar = ar - xcell*anint(ar*xcellinv)
      br = br - ycell*anint(br*ycellinv)
      cr = cr - zcell*anint(cr*zcellinv)
      xr = f11*ar + f21*br + f31*cr
      yr = f12*ar + f22*br + f32*cr
      zr = f13*ar + f23*br + f33*cr
      pos(1,k) = xr
      pos(2,k) = yr
      pos(3,k) = zr
      r2(k) = xr*xr + yr*yr + zr*zr
   end do
!
!     keep the pairs within the buffer whose midpoint is in this domain
!
   multi = nxdd*nydd*nzdd.gt.1
   if (multi) then
      ai = c11*xi + c12*yi + c13*zi
      bi = c22*yi + c23*zi
      ci = c33*zi
   end if
   j = 0
   do k = 1, n
      if (r2(k).gt.pairbuf2) cycle
      if (multi) then
         ar = c11*pos(1,k) + c12*pos(2,k) + c13*pos(3,k)
         br = c22*pos(2,k) + c23*pos(3,k)
         cr = c33*pos(3,k)
         armid = ai - ar/2
         brmid = bi - br/2
         crmid = ci - cr/2
         armid = armid - xcell*anint(armid*xcellinv)
         brmid = brmid - ycell*anint(brmid*ycellinv)
         crmid = crmid - zcell*anint(crmid*zcellinv)
         if (abs(armid-xcell2).lt.eps1) armid = armid-eps2
         if (abs(brmid-ycell2).lt.eps1) brmid = brmid-eps2
         if (abs(crmid-zcell2).lt.eps1) crmid = crmid-eps2
         n_ar = int((armid+xbox2)/na_box)
         n_br = int((brmid+ybox2)/nb_box)
         n_cr = int((crmid+zbox2)/nc_box)
         iproc = n_ar + n_br*nxdd + n_cr*nydd*nxdd
         if (iproc.ne.rank) cycle
      end if
      j = j + 1
      index(j) = index(k)
      pos(1,j) = pos(1,k)
      pos(2,j) = pos(2,k)
      pos(3,j) = pos(3,k)
      r2(j) = r2(k)
   end do
   n = j
end
