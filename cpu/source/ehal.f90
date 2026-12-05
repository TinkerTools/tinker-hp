!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  buffered 14-7 van der Waals: energy (ehal), energy and   ##
!     ##  derivatives (ehal1), energy and analysis (ehal3)         ##
!     ##                                                           ##
!     ###############################################################
!
!
!     the three entry points share the pairwise kernel ehalc, and add
!     the long range correction when it is used (whole term or long
!     range part of respa1)
!
!> @file ehal.f90
!> @brief Buffered 14-7 van der Waals interactions: energy, gradient and
!> analysis.
!
!> @brief Buffered 14-7 van der Waals energy, in ev, plus the long range
!> correction when it is used.
!> @ingroup nonbonded
subroutine ehal
   use energi
   use inform
   use iounit
   use potent
   use vdwpot
   implicit none
   real*8 elrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'ehal '
   call ehalc (.false.,.false.)
   if (use_vcorr .and. .not.use_vdwshort) then
      mode = 'VDW'
      call evcorr (mode,elrc)
      ev = ev + elrc
   end if
end
!
!> @brief Buffered 14-7 van der Waals energy, gradient (dev) and virial,
!> plus the long range correction when it is used.
!> @ingroup nonbonded
subroutine ehal1
   use energi
   use inform
   use iounit
   use potent
   use virial
   use vdwpot
   implicit none
   real*8 elrc,vlrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'ehal1 '
   call ehalc (.true.,.false.)
   if (use_vcorr .and. .not.use_vdwshort) then
      mode = 'VDW'
      call evcorr1 (mode,elrc,vlrc)
      ev = ev + elrc
      vir(1,1) = vir(1,1) + vlrc
      vir(2,2) = vir(2,2) + vlrc
      vir(3,3) = vir(3,3) + vlrc
   end if
end
!
!> @brief Buffered 14-7 van der Waals energy, number of interactions
!> (nev) and energy partitioned among the atoms (aev).
!>
!> The long range correction, when used, is spread evenly over the atoms
!> and printed if verbose.
!> @ingroup nonbonded
subroutine ehal3
   use analyz
   use atoms
   use domdec
   use energi
   use inform
   use iounit
   use potent
   use vdwpot
   implicit none
   integer i
   real*8 elrc,aelrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'ehal3 '
   call ehalc (.false.,.true.)
   if (use_vcorr .and. .not.use_vdwshort) then
      mode = 'VDW'
      call evcorr (mode,elrc)
      ev = ev + elrc
      aelrc = elrc / dble(n)
      do i = 1, nbloc
         aev(i) = aev(i) + aelrc
      end do
      if (verbose .and. elrc.ne.0.0d0) then
         write (iout,10)  elrc
10       format (/,' Long Range vdw Correction :',9x,f12.4)
      end if
   end if
end
!
!> @brief Buffered 14-7 van der Waals energy over the neighbor list,
!> with its derivatives and virial or its analysis.
!>
!> Computes the whole term, or the short or long range part of RESPA1
!> (use_vdwshort, use_vdwlong). A pair at distance r, with minimum
!> energy distance rv and well depth eps, contributes
!> \f[ \epsilon \left(\frac{1+\delta}{\rho+\delta}\right)^7
!>     \left(\frac{1+\gamma}{\rho^7+\gamma}-2\right),
!>     \quad \rho = r/r_v, \f]
!> with delta = dhal and gamma = ghal, tapered near the cutoff. The
!> sites are moved toward their reduction atoms (ired, kred) and the
!> gradient is split between the two. Mutated pairs use the soft core
!> form with vlambda, scalpha and scexp, and with lambda dynamics the
!> derivative with respect to vlambda is accumulated in delambdav
!> (delambdavsave for the short range part).
!>
!> Each row of the neighbor list goes through four loops: the pair
!> separations (with the nearest image inline for an orthogonal box),
!> the selection of the pairs within the cutoff, the buffered 14-7
!> energy and derivative of these pairs, which vectorizes, then the
!> soft core pairs, the group and RESPA1 scalings, the analysis and
!> the scatter of the gradient. The common case (gradient only, no
!> mutation, groups, RESPA1 split or analysis) takes a shorter path.
!> @param[in] dograd compute the derivatives (dev) and the virial
!> @param[in] doanal count the interactions (nev), partition the energy
!>                   among the atoms (aev) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine ehalc (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atmtyp
   use atoms
   use bound
   use boxes
   use cell
   use couple
   use cutoff
   use deriv
   use domdec
   use energi
   use group
   use inform
   use inter
   use iounit
   use molcul
   use mutant
   use neigh
   use potent
   use shunt
   use usage
   use vdw
   use vdwpot
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iglob,kglob,kbis,iivdw,nnvlst
   integer ii,iv,it,ivloc
   integer kk,kv,kt,kvloc,nk,maxk
   integer, allocatable, save :: iv14(:)
   integer, allocatable :: klst(:),kpair(:)
   real*8 e,de,eps,rdn,fgrp
   real*8 rv,rv7
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 redi,rediv
   real*8 redk,redkv
   real*8 dedx,dedy,dedz
   real*8 rho,rho6,rho7
   real*8 tau,tau7,scal
   real*8 s1,s2,t1,t2
   real*8 dt1drho,dt2drho
   real*8 dt1dlambda, dt2dlambda
   real*8 ds1dlambda, ds2dlambda
   real*8 dtau,gtau
   real*8 taper,dtaper
   real*8 rik,rik2
   real*8 rik6,rik7
   real*8 u,du
   real*8 xinv,yinv,zinv
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 s,ds,vdwshortcut2,vdwshortcut1,facts,factds
   real*8 delambdavtemp
   real*8, allocatable :: xred(:)
   real*8, allocatable :: yred(:)
   real*8, allocatable :: zred(:)
   real*8, allocatable, save :: vscale(:)
   real*8, allocatable :: xpos(:),ypos(:),zpos(:)
   real*8, allocatable :: rpair(:),epair(:),depair(:)
   real*8, allocatable :: rvpair(:),epspair(:)
   real*8, allocatable :: dedxp(:),dedyp(:),dedzp(:)
   real*8 sx,sy,sz
   logical fast
   logical usei
   logical testcut,shortrange,longrange
   logical muti,mutk,mutik
   logical header,huge
   character*11 mode
!
1000 format(' Warning, system moved too much since last neighbor list'&
   &' update, try lowering nlupdate VDW')
!
   if (deb_Path) write(iout,*), 'ehalc '
!
!     choose the method for summing over pairwise interactions
!
   shortrange = use_vdwshort
   longrange  = use_vdwlong
   mode = 'VDW'
!
!     zero out the van der Waals energy, derivatives and analysis
!
   ev = 0.0d0
   if (dograd) dev = 0d0
   if (doanal) then
      nev = 0
      aev = 0.0d0
      header = .true.
   end if
!
!     perform dynamic allocation of some local arrays
!
   if (shortrange) then
      maxk = max(1,size(shortvlst,1))
   else
      maxk = max(1,size(vlst,1))
   end if
   allocate (xred(0:nbloc))
   allocate (yred(0:nbloc))
   allocate (zred(0:nbloc))
   allocate (klst(maxk),kpair(maxk))
   allocate (xpos(maxk),ypos(maxk),zpos(maxk))
   allocate (rpair(maxk),epair(maxk),depair(maxk))
   allocate (rvpair(maxk),epspair(maxk))
   allocate (dedxp(maxk),dedyp(maxk),dedzp(maxk))
!
!     set arrays needed to scale connected atom interactions
!
   call scale_setup(vscale,n)
   call mark_setup(iv14,n)
!
!     set the coefficients for the switching function
!
   call switch (mode)
   vdwshortcut2 = (vdwshortcut-shortheal)**2
   vdwshortcut1 = vdwshortcut - shortheal
   xinv = 1.0d0 / xcell
   yinv = 1.0d0 / ycell
   zinv = 1.0d0 / zcell
   vxx = 0.0d0
   vyx = 0.0d0
   vzx = 0.0d0
   vyy = 0.0d0
   vzy = 0.0d0
   vzz = 0.0d0
!
!     the common case, without soft core, group, respa1 scaling or
!     analysis, takes a shorter path for the gradient
!
   fast = dograd .and. .not.doanal .and. nmut.eq.0 .and. .not.use_group&
   &.and. .not.(shortrange.or.longrange)
!
!     apply any reduction factor to the atomic coordinates
!
   do ii = 1, nvdwbloc
      iivdw = vdwglob(ii)
      iglob = ivdw(iivdw)
      i = loc(iglob)
      iv = ired(iglob)
      rdn = kred(iglob)
      xr = x(iglob) - x(iv)
      yr = y(iglob) - y(iv)
      zr = z(iglob) - z(iv)
      if (use_polymer) call image(xr,yr,zr)
      xred(i) = rdn*xr + x(iv)
      yred(i) = rdn*yr + y(iv)
      zred(i) = rdn*zr + z(iv)
   end do
!
!     find van der Waals energy and derivatives via neighbor list
!
   do ii = 1, nvdwlocnl
      iivdw = vdwglobnl(ii)
      iglob = ivdw(iivdw)
      i     = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      iv = ired(iglob)
      ivloc = loc(iv)
      redi = kred(iglob)
      rediv = 1.0d0 - redi
      it = jvdw(iglob)
      xi = xred(i)
      yi = yred(i)
      zi = zred(i)
      usei = (use(iglob) .or. use(iv))
      muti = mut(iglob)
!
!     set interaction scaling coefficients for connected atoms
!
      do j = 1, n12(iglob)
         vscale(i12(j,iglob)) = v2scale
      end do
      do j = 1, n13(iglob)
         vscale(i13(j,iglob)) = v3scale
      end do
      do j = 1, n14(iglob)
         vscale(i14(j,iglob)) = v4scale
         iv14(i14(j,iglob)) = iglob
      end do
      do j = 1, n15(iglob)
         vscale(i15(j,iglob)) = v5scale
      end do
!
!     separations to the sites of the list, with the nearest image
!
      if (shortrange) then
         nnvlst = nshortvlst(ii)
         klst(1:nnvlst) = shortvlst(1:nnvlst,ii)
      else
         nnvlst = nvlst(ii)
         klst(1:nnvlst) = vlst(1:nnvlst,ii)
      end if
      do kk = 1, nnvlst
         kbis = loc(klst(kk))
         xpos(kk) = xi - xred(kbis)
         ypos(kk) = yi - yred(kbis)
         zpos(kk) = zi - zred(kbis)
      end do
      if (use_bounds) then
         if (orthogonal) then
            do kk = 1, nnvlst
               xpos(kk) = xpos(kk) - xcell*anint(xpos(kk)*xinv)
               ypos(kk) = ypos(kk) - ycell*anint(ypos(kk)*yinv)
               zpos(kk) = zpos(kk) - zcell*anint(zpos(kk)*zinv)
            end do
         else
            do kk = 1, nnvlst
               call image (xpos(kk),ypos(kk),zpos(kk))
            end do
         end if
      end if
!
!     keep the pairs within the cutoff
!
      nk = 0
      do kk = 1, nnvlst
         rik2 = xpos(kk)**2 + ypos(kk)**2 + zpos(kk)**2
         testcut = merge(rik2 .le. off2.and.rik2.ge.vdwshortcut2,&
         &rik2 .le. off2,&
         &longrange&
         &)
         if (testcut) then
            nk = nk + 1
            kpair(nk) = kk
            rpair(nk) = rik2
         end if
      end do
      j = 0
      do kk = 1, nk
         kglob = klst(kpair(kk))
         kbis = loc(kglob)
         kv = ired(kglob)
         kvloc = loc(kv)
         if ((kvloc.eq.0).or.(kbis.gt.nbloc).or.(kvloc.gt.nbloc))&
         &then
            write(iout,1000)
            cycle
         end if
         if (.not.(usei .or. use(kglob) .or. use(kv))) cycle
         j = j + 1
         kpair(j) = kpair(kk)
         rpair(j) = rpair(kk)
         kt = jvdw(kglob)
         if (iv14(kglob) .eq. iglob) then
            rvpair(j) = radmin4(kt,it)
            epspair(j) = epsilon4(kt,it) * vscale(kglob)
         else
            rvpair(j) = radmin(kt,it)
            epspair(j) = epsilon(kt,it) * vscale(kglob)
         end if
      end do
      nk = j
!
!     buffered 14-7 energy and derivative of the pairs
!
      do kk = 1, nk
         rik2 = rpair(kk)
         rik = sqrt(rik2)
         rv = rvpair(kk)
         eps = epspair(kk)
         rv7 = rv**7
         rik6 = rik2**3
         rik7 = rik6 * rik
         rho = rik7 + ghal*rv7
         tau = (dhal+1.0d0) / (rik + dhal*rv)
         tau7 = tau**7
         dtau = tau / (dhal+1.0d0)
         gtau = eps*tau7*rik6*(ghal+1.0d0)*(rv7/rho)**2
         e = eps*tau7*rv7*((ghal+1.0d0)*rv7/rho-2.0d0)
         de = -7.0d0 * (dtau*e+gtau)
!
!     use energy switching if near the cutoff distance
!
         if (rik2 .gt. cut2) then
            call taper5 (rik,taper,dtaper)
            de = e * dtaper + de * taper
            e  = e * taper
         end if
         epair(kk) = e
         depair(kk) = de
      end do
!
!     common case: energy, virial and gradient
!
      if (fast) then
         sx = 0.0d0
         sy = 0.0d0
         sz = 0.0d0
         do kk = 1, nk
            ev = ev + epair(kk)
            de = depair(kk) / sqrt(rpair(kk))
            xr = xpos(kpair(kk))
            yr = ypos(kpair(kk))
            zr = zpos(kpair(kk))
            dedxp(kk) = de * xr
            dedyp(kk) = de * yr
            dedzp(kk) = de * zr
            vxx = vxx + xr * dedxp(kk)
            vyx = vyx + yr * dedxp(kk)
            vzx = vzx + zr * dedxp(kk)
            vyy = vyy + yr * dedyp(kk)
            vzy = vzy + zr * dedyp(kk)
            vzz = vzz + zr * dedzp(kk)
            sx = sx + dedxp(kk)
            sy = sy + dedyp(kk)
            sz = sz + dedzp(kk)
         end do
!
!     the reduction site of a row atom at the edge of the halo may not
!     be held by the process (ivloc is then stale): add to it only when
!     the row has pairs within the cutoff, as the pair by pair path does
!
         if (iglob .eq. iv) then
            dev(1,i) = dev(1,i) + sx
            dev(2,i) = dev(2,i) + sy
            dev(3,i) = dev(3,i) + sz
         else if (nk .gt. 0) then
            dev(1,i) = dev(1,i) + sx*redi
            dev(2,i) = dev(2,i) + sy*redi
            dev(3,i) = dev(3,i) + sz*redi
            dev(1,ivloc) = dev(1,ivloc) + sx*rediv
            dev(2,ivloc) = dev(2,ivloc) + sy*rediv
            dev(3,ivloc) = dev(3,ivloc) + sz*rediv
         end if
         do kk = 1, nk
            kglob = klst(kpair(kk))
            kbis = loc(kglob)
            kv = ired(kglob)
            if (kglob .eq. kv) then
               dev(1,kbis) = dev(1,kbis) - dedxp(kk)
               dev(2,kbis) = dev(2,kbis) - dedyp(kk)
               dev(3,kbis) = dev(3,kbis) - dedzp(kk)
            else
               redk = kred(kglob)
               redkv = 1.0d0 - redk
               kvloc = loc(kv)
               dev(1,kbis) = dev(1,kbis) - dedxp(kk)*redk
               dev(2,kbis) = dev(2,kbis) - dedyp(kk)*redk
               dev(3,kbis) = dev(3,kbis) - dedzp(kk)*redk
               dev(1,kvloc) = dev(1,kvloc) - dedxp(kk)*redkv
               dev(2,kvloc) = dev(2,kvloc) - dedyp(kk)*redkv
               dev(3,kvloc) = dev(3,kvloc) - dedzp(kk)*redkv
            end if
         end do
         nk = 0
      end if
!
!     the rest pair by pair: soft core, group and respa1 scalings,
!     energy, analysis and gradient
!
      do kk = 1, nk
         kglob = klst(kpair(kk))
         kbis = loc(kglob)
         rik2 = rpair(kk)
         rik = sqrt(rik2)
         e = epair(kk)
         de = depair(kk)
!
!     set use of lambda scaling for decoupling or annihilation, and
!     get the energy and gradient via soft core
!
         delambdavtemp = 0d0
         mutik = .false.
         if (nmut .gt. 0) then
            mutk = mut(kglob)
            if (muti .or. mutk) then
               if (vcouple .eq. 1) then
                  mutik = .true.
               else if (.not.muti .or. .not.mutk) then
                  mutik = .true.
               end if
            end if
         end if
         if (mutik) then
            rv = rvpair(kk)
            eps = epspair(kk)
            rho = rik / rv
            rho6 = rho**6
            rho7 = rho6 * rho
            scal = scalpha * (1.0d0-vlambda)**2
            s1 = 1.0d0 / (scal+(rho+dhal)**7)
            s2 = 1.0d0 / (scal+rho7+ghal)
            t1 = (1.0d0+dhal)**7 * s1
            t2 = (1.0d0+ghal) * s2
            dt1drho = -7.0d0*(rho+dhal)**6 * t1 * s1
            dt2drho = -7.0d0*rho6 * t2 * s2
            e = eps * (vlambda**scexp)* t1 * (t2-2.0d0)
            if (use_lambdadyn) then
               ds1dlambda=2*scalpha*(1.0d0-vlambda)*s1*s1
               ds2dlambda=2*scalpha*(1.0d0-vlambda)*s2*s2
               dt1dlambda=(1.0d0+dhal)**7 *ds1dlambda
               dt2dlambda=(1.0d0+ghal)*ds2dlambda
               delambdavtemp =&
               &eps*scexp*vlambda**(scexp-1)*t1*(t2-2.0d0)+&
               &eps*(vlambda**scexp)*(dt1dlambda*(t2-2.0d0)+&
               &t1*dt2dlambda)
            end if
            de = eps * (vlambda**scexp) *&
            &(dt1drho*(t2-2.0d0)+t1*dt2drho) / rv
            if (rik2 .gt. cut2) then
               call taper5 (rik,taper,dtaper)
               de = e * dtaper + de * taper
               e  = e * taper
               delambdavtemp = delambdavtemp * taper
            end if
         end if
!
!     scale the interaction based on its group membership
!
         if (use_group) then
            call groups (fgrp,iglob,kglob,0,0,0,0)
            e = e * fgrp
            de = de * fgrp
            delambdavtemp = delambdavtemp * fgrp
         end if
!
!     use energy switching if close the cutoff distance (at short range)
!
         if (shortrange .or. longrange) then
            if (rik .le. vdwshortcut1) then
               s = 1.0d0
               ds = 0.0d0
            else if (rik .le. vdwshortcut) then
               u = (rik-vdwshortcut1) / shortheal
               du = 1.0d0 / shortheal
               s = 1 + u**3*(15*u - 6*u**2 - 10)
               ds = 3*du*u**2*(15*u - 6*u**2 - 10) +&
               &u**3*(15*du - 12*du*u)
            else
               s = 0.0d0
               ds = 0.0d0
            end if
            if (shortrange) then
               facts  =  s
               factds =  ds
            else
               facts  = 1.0d0 - s
               factds = -ds
            end if
            de = de * facts + e * factds
            e  = e  * facts
            delambdavtemp = facts*delambdavtemp
         end if

         if (use_lambdadyn .and. dograd .and. mutik) then
            if (shortrange) then
               delambdavsave = delambdavsave + delambdavtemp
            else
               delambdav = delambdav + delambdavtemp
            end if
         end if

         ev = ev + e
!
!     increment the total intermolecular energy
!
         if (molcule(iglob) .ne. molcule(kglob)) then
            einter = einter + e
         end if
!
!     count the interactions, partition the energy among the atoms,
!     and print a message if the energy of the interaction is large
!
         if (doanal) then
            if (e .ne. 0.0d0) then
               nev = nev + 1
               aev(i) = aev(i) + 0.5d0*e
               aev(kbis) = aev(kbis) + 0.5d0*e
            end if
            huge = (e .gt. 10.0d0)
            if ((debug.and.e.ne.0.0d0)&
            &.or. (verbose.and.huge)) then
               if (header) then
                  header = .false.
                  write (iout,10)
10                format (/,' Individual van der Waals',&
                  &' Interactions :',&
                  &//,' Type',14x,'Atom Names',&
                  &20x,'Minimum',4x,'Actual',&
                  &6x,'Energy',/)
               end if
               write (iout,20)  iglob,name(iglob),kglob,&
               &name(kglob),rvpair(kk),rik,e
20             format (' VDW-Hal',3x,2(i7,'-',a3),&
               &13x,2f10.4,f12.4)
            end if
         end if
         if (.not.dograd) cycle
!
!     find the chain rule terms for derivative components
!
         xr = xpos(kpair(kk))
         yr = ypos(kpair(kk))
         zr = zpos(kpair(kk))
         de = de / rik
         dedx = de * xr
         dedy = de * yr
         dedz = de * zr
!
!     increment the total van der Waals energy and derivatives
!
         if (iglob .eq. iv) then
            dev(1,i) = dev(1,i) + dedx
            dev(2,i) = dev(2,i) + dedy
            dev(3,i) = dev(3,i) + dedz
         else
            dev(1,i) = dev(1,i) + dedx*redi
            dev(2,i) = dev(2,i) + dedy*redi
            dev(3,i) = dev(3,i) + dedz*redi
!
            dev(1,ivloc) = dev(1,ivloc) + dedx*rediv
            dev(2,ivloc) = dev(2,ivloc) + dedy*rediv
            dev(3,ivloc) = dev(3,ivloc) + dedz*rediv
         end if
         kv = ired(kglob)
         if (kglob .eq. kv) then
            dev(1,kbis) = dev(1,kbis) - dedx
            dev(2,kbis) = dev(2,kbis) - dedy
            dev(3,kbis) = dev(3,kbis) - dedz
         else
            redk = kred(kglob)
            redkv = 1.0d0 - redk
            kvloc = loc(kv)
            dev(1,kbis) = dev(1,kbis) - dedx*redk
            dev(2,kbis) = dev(2,kbis) - dedy*redk
            dev(3,kbis) = dev(3,kbis) - dedz*redk
!
            dev(1,kvloc) = dev(1,kvloc) - dedx*redkv
            dev(2,kvloc) = dev(2,kvloc) - dedy*redkv
            dev(3,kvloc) = dev(3,kvloc) - dedz*redkv
         end if
!
!     increment the internal virial tensor components
!
         vxx = vxx + xr * dedx
         vyx = vyx + yr * dedx
         vzx = vzx + zr * dedx
         vyy = vyy + yr * dedy
         vzy = vzy + zr * dedy
         vzz = vzz + zr * dedz
      end do
!
!     reset interaction scaling coefficients for connected atoms
!
      do j = 1, n12(iglob)
         vscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         vscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         vscale(i14(j,iglob)) = 1.0d0
         iv14(i14(j,iglob)) = 0
      end do
      do j = 1, n15(iglob)
         vscale(i15(j,iglob)) = 1.0d0
      end do
   end do
   if (dograd) then
      vir(1,1) = vir(1,1) + vxx
      vir(2,1) = vir(2,1) + vyx
      vir(3,1) = vir(3,1) + vzx
      vir(1,2) = vir(1,2) + vyx
      vir(2,2) = vir(2,2) + vyy
      vir(3,2) = vir(3,2) + vzy
      vir(1,3) = vir(1,3) + vzx
      vir(2,3) = vir(2,3) + vzy
      vir(3,3) = vir(3,3) + vzz
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (xred)
   deallocate (yred)
   deallocate (zred)
   deallocate (klst,kpair)
   deallocate (xpos,ypos,zpos)
   deallocate (rpair,epair,depair)
   deallocate (rvpair,epspair)
   deallocate (dedxp,dedyp,dedzp)
   return
end
