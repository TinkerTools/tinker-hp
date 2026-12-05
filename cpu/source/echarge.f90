!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  charge-charge interactions: energy (echarge), energy and    ##
!     ##  derivatives (echarge1), energy and analysis (echarge3)      ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the three entry points share the driver echargec, the reciprocal
!     space routine ecrecip1 and the real space kernel ecrealc
!
!> @file echarge.f90
!> @brief Charge-charge interactions: energy, gradient and analysis.
!
!> @brief Charge-charge interaction energy (particle mesh Ewald), in ec.
!> @ingroup nonbonded
subroutine echarge
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echarge '
   call echargec (.false.,.false.)
end
!
!> @brief Charge-charge interaction energy, gradient (dec) and virial.
!> @ingroup nonbonded
subroutine echarge1
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echarge1 '
   call echargec (.true.,.false.)
end
!
!> @brief Charge-charge interaction energy, number of interactions (nec)
!> and energy partitioned among the atoms (aec).
!> @ingroup nonbonded
subroutine echarge3
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echarge3 '
   call echargec (.false.,.true.)
end
!
!> @brief Driver of the charge-charge interaction: reciprocal space,
!> self energy, cell dipole correction and real space of the particle
!> mesh Ewald summation.
!>
!> With lambda dynamics, the mutated charges are elambda times their
!> original values and the derivative with respect to elambda is
!> accumulated as well.
!> @param[in] dograd compute the gradient (dec) and the virial
!> @param[in] doanal count the interactions (nec) and partition the
!>                   energy among the atoms (aec)
!> @ingroup nonbonded
subroutine echargec (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atoms
   use bound
   use boxes
   use charge
   use chgpot
   use deriv
   use energi
   use ewald
   use domdec
   use inform
   use iounit
   use math
   use mutant
   use pme
   use potent
   use timestat
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer commloc
   integer ii,i,iglob,iichg,ierr
   real*8 e,de,term,qtemp
   real*8 f,fs
   real*8 xd,yd,zd
   real*8 xdtemp,ydtemp,zdtemp
   real*8 dedx,dedy,dedz
   real*8 time0,time1
!
   if (deb_Path) write(iout,*), 'echargec '
!
!
!     zero out the Ewald summation energy, derivatives and analysis
!
   ec = 0.0d0
   if (dograd) dec = 0.0d0
   if (doanal) then
      nec = 0
      aec = 0.0d0
   end if
   if (nion .eq. 0)  return
!
!     set Ewald coefficient
!
   aewald = aeewald
!
!     reset lambda elec forces for lambda dynamics
!
   if (use_lambdadyn .and. dograd) then
      delambdae = 0d0
   end if
!
!     compute the reciprocal space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.gt.ndir-1))&
   &then
      time0 = mpi_wtime()
      if (use_crec) then
         call ecrecip1 (dograd)
      end if
      time1 = mpi_wtime()
      timerec = timerec + time1 - time0
      if (use_pmecore) return
   end if
!
   if (use_cself) then
!
!     compute the Ewald self-energy term over all the atoms
!
      f = electric / dielec
      fs = -f * aewald / sqrtpi
      do ii = 1, nionloc
         iichg = chgglob(ii)
         iglob = iion(iichg)
         e = fs * pchg(iichg)**2
         ec = ec + e
         if (doanal) then
            i = loc(iglob)
            nec = nec + 1
            aec(i) = aec(i) + e
         end if
         if (use_lambdadyn.and.dograd.and.mut(iglob)) then
            qtemp =  pchg_orig(iichg)
            delambdae = delambdae + fs*2d0*elambda*qtemp**2
         end if
      end do
!
!     compute the cell dipole boundary correction term
!
      if (boundary .eq. 'VACUUM') then
         commloc = COMM_TINKER
         if (use_pmecore) commloc = comm_dir
         xd = 0.0d0
         yd = 0.0d0
         zd = 0.0d0
         xdtemp = 0.0d0
         ydtemp = 0.0d0
         zdtemp = 0.0d0
         do ii = 1, nionloc
            iichg = chgglob(ii)
            iglob = iion(iichg)
            xd = xd + pchg(iichg)*x(iglob)
            yd = yd + pchg(iichg)*y(iglob)
            zd = zd + pchg(iichg)*z(iglob)
            if (use_lambdadyn.and.mut(iglob)) then
               xdtemp = xdtemp + pchg_orig(iichg)*x(iglob)
               ydtemp = ydtemp + pchg_orig(iichg)*y(iglob)
               zdtemp = zdtemp + pchg_orig(iichg)*z(iglob)
            end if
         end do
         call MPI_ALLREDUCE(MPI_IN_PLACE,xd,1,MPI_REAL8,MPI_SUM,&
         &commloc,ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,yd,1,MPI_REAL8,MPI_SUM,&
         &commloc,ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,zd,1,MPI_REAL8,MPI_SUM,&
         &commloc,ierr)
         term = (2.0d0/3.0d0) * f * (pi/volbox)
         e = term * (xd*xd+yd*yd+zd*zd)
         if (rank.eq.0) then
            ec = ec + e
            if (doanal) nec = nec + 1
         end if
         if (doanal) then
            do ii = 1, nionloc
               iichg = chgglob(ii)
               i = loc(iion(iichg))
               aec(i) = aec(i) + e/dble(nion)
            end do
         end if
!
!     the mutated charges are elambda times their original value
!
         if (use_lambdadyn .and. dograd) then
            call MPI_ALLREDUCE(MPI_IN_PLACE,xdtemp,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,ydtemp,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zdtemp,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            if (rank.eq.0) delambdae = delambdae&
            &+ 2.0d0*term*(xd*xdtemp+yd*ydtemp+zd*zdtemp)
         end if
         if (dograd) then
            do ii = 1, nionloc
               iichg = chgglob(ii)
               iglob = iion(iichg)
               i = loc(iglob)
               de = 2.0d0 * term * pchg(iichg)
               dedx = de * xd
               dedy = de * yd
               dedz = de * zd
               dec(1,i) = dec(1,i) + dedx
               dec(2,i) = dec(2,i) + dedy
               dec(3,i) = dec(3,i) + dedz
            end do
         end if
      end if
   end if
!
!     compute the real space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.le.ndir-1))&
   &then
      if (use_creal) then
         time0 = mpi_wtime()
         call ecrealc (dograd,doanal)
         time1 = mpi_wtime()
         timereal = timereal + time1 - time0
      end if
   end if
   return
end
!
!
!> @brief Real space part of the Ewald sum of the charge-charge
!> interactions, over the pairwise neighbor list.
!>
!> With the short and long range split of RESPA1 (use_cshortreal,
!> use_clong), only the short or the long range part is computed,
!> through a switching function at the short cutoff. The separations to
!> the sites of the list are gathered first and the erfc/exp damping is
!> computed in a separate loop, so that it vectorizes.
!> @param[in] dograd compute the gradient (dec) and the virial
!> @param[in] doanal count the interactions (nec), partition the energy
!>                   among the atoms (aec) and sum the intermolecular
!>                   energy (einter)
!> @ingroup nonbonded
subroutine ecrealc (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atoms
   use bound
   use boxes
   use cell
   use charge
   use chgpot
   use couple
   use cutoff
   use deriv
   use domdec
   use energi
   use ewald
   use group
   use inform
   use inter
   use iounit
   use math
   use mutant
   use molcul
   use neigh
   use potent
   use shunt
   use timestat
   use usage
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,k,iichg,iglob,kglob,kkchg,nnchg
   integer ii,kkk,kk,nl,nk,maxk
   integer, allocatable :: klst(:),kpair(:)
   real*8 e,de,efull
   real*8 f,fi,fik,fikbis
   real*8 r,r2,rew
   real*8 rb,rb2
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 qitemp,qktemp
   real*8 erfterm
   real*8 scale,scaleterm
   real*8 fgrp
   real*8 dedx,dedy,dedz
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8, allocatable, save :: cscale(:)
   real*8 s,ds,cshortcut2,facts,factds
   real*8 delambdaetemp
   real*8 xinv,yinv,zinv
   real*8, allocatable :: xpos(:),ypos(:),zpos(:),rpair(:)
   real*8, allocatable :: erfp(:),expp(:)
   logical usei,proceed
   logical testcut,shortrange,longrange
   character*11 mode
1000 format(' Warning, system moved too much since last neighbor list'&
   &' update, try lowering nlupdate')
!
   if (deb_Path) write(iout,*), 'ecrealc '
!

!     compute the short, long, or full real space part of the Ewald summation
   shortrange = use_cshortreal
   longrange  = use_clong

   if (shortrange) then
      mode        = 'SHORTEWALD'
   else
      mode        = 'EWALD'
   endif

!
!     perform dynamic allocation of some local arrays
!
   if (shortrange) then
      maxk = max(1,size(shortclst,1))
   else
      maxk = max(1,size(clst,1))
   end if
   allocate (klst(maxk),kpair(maxk))
   allocate (xpos(maxk),ypos(maxk),zpos(maxk),rpair(maxk))
   allocate (erfp(maxk),expp(maxk))
!
!     initialize connected atom scaling
!
   call scale_setup(cscale,n)
!
!     set conversion factor, cutoff and switching coefficients
!
   f = electric / dielec
   call switch (mode)
   cshortcut2 = (chgshortcut-shortheal)**2
   xinv = 1.0d0 / xcell
   yinv = 1.0d0 / ycell
   zinv = 1.0d0 / zcell

!
!     compute the real space Ewald energy and first derivatives
!
   MAINLOOP:&
   &do ii = 1, nionlocnl
      iichg = chgglobnl(ii)
      iglob = iion(iichg)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      fi = f * pchg(iichg)
      usei = use(iglob)
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         cscale(i12(j,iglob)) = c2scale
      end do
      do j = 1, n13(iglob)
         cscale(i13(j,iglob)) = c3scale
      end do
      do j = 1, n14(iglob)
         cscale(i14(j,iglob)) = c4scale
      end do
      do j = 1, n15(iglob)
         cscale(i15(j,iglob)) = c5scale
      end do
!
!     separations to the sites of the list, with the nearest image
!
      if (shortrange) then
         nnchg = nshortclst(ii)
      else
         nnchg = nclst(ii)
      end if
      nl = 0
      do kkk = 1, nnchg
         if (shortrange) then
            kkchg = shortclst(kkk,ii)
         else
            kkchg = clst(kkk,ii)
         end if
         if (kkchg.eq.0) cycle
         nl = nl + 1
         klst(nl) = kkchg
         kglob = iion(kkchg)
         xpos(nl) = xi - x(kglob)
         ypos(nl) = yi - y(kglob)
         zpos(nl) = zi - z(kglob)
      end do
      if (orthogonal) then
         do kkk = 1, nl
            xpos(kkk) = xpos(kkk) - xcell*anint(xpos(kkk)*xinv)
            ypos(kkk) = ypos(kkk) - ycell*anint(ypos(kkk)*yinv)
            zpos(kkk) = zpos(kkk) - zcell*anint(zpos(kkk)*zinv)
         end do
      else
         do kkk = 1, nl
            call image (xpos(kkk),ypos(kkk),zpos(kkk))
         end do
      end if
!
!     keep the sites within the real space cutoff
!
      nk = 0
      do kkk = 1, nl
         r2 = xpos(kkk)**2 + ypos(kkk)**2 + zpos(kkk)**2
         testcut = merge(r2 .le. off2.and.r2.ge.cshortcut2,&
         &r2 .le. off2,&
         &longrange&
         &)
         if (testcut) then
            nk = nk + 1
            kpair(nk) = kkk
            rpair(nk) = r2
         end if
      end do
!
!     real space Ewald error function damping of these pairs, in a
!     separate loop so that erfc and exp vectorize
!
      do kk = 1, nk
         rew = aewald * sqrt(rpair(kk))
         erfp(kk) = erfc(rew)
         expp(kk) = exp(-rew**2)
      end do
!
!     evaluate the sites within the cutoff distance
!
      do kk = 1, nk
         kkk = kpair(kk)
         kkchg = klst(kkk)
         kglob = iion(kkchg)
         if (use_group)  call groups (fgrp,iglob,kglob,0,0,0,0)
         k = loc(kglob)
         proceed = (usei .or. use(kglob))
         if (.not.proceed) cycle
         if (k.eq.0) then
            write(iout,1000)
            cycle
         end if
!
!     compute the energy contribution for this interaction
!
         xr = xpos(kkk)
         yr = ypos(kkk)
         zr = zpos(kkk)
         r2 = rpair(kk)
         r = sqrt(r2)
         rb = r + ebuffer
         rb2 = rb * rb
         fik = fi * pchg(kkchg)
         erfterm = erfp(kk)
         scale = cscale(kglob)
         if (use_group)  scale = scale * fgrp
         scaleterm = scale - 1.0d0
         e = (fik/rb) * (erfterm+scaleterm)
!
!     use energy switching if near the cutoff distance
!     at short or long range
!
         if(shortrange .or. longrange)&
         &call switch_respa(r,chgshortcut,shortheal,s,ds)

         if(shortrange) then
            facts  =         s
            factds =      + ds
         else if(longrange) then
            facts  = 1.0d0 - s
            factds =      - ds
         else
            facts  = 1.0d0
            factds = 0.0d0
         endif
!
!     increment the overall energy, the intermolecular energy and
!     the analysis
!
         efull = (fik/rb) * scale
         if (doanal .and. efull.ne.0.0d0) then
            nec = nec + 1
            aec(i) = aec(i) + 0.5d0*efull
            aec(k) = aec(k) + 0.5d0*efull
            if (molcule(iglob) .ne. molcule(kglob))&
            &einter = einter + efull
         end if
         if (.not.dograd) then
            ec = ec + e * facts
            cycle
         end if
         de = -fik * ((erfterm+scaleterm)/rb2&
         &+ (2.0d0*aewald/sqrtpi)*expp(kk)/rb)
         de = de * facts + e * factds
!
!              when two interacting atoms are mutated
!
         if (use_lambdadyn) then
            delambdaetemp = 0d0
            if (mut(iglob).and.mut(kglob)) then
               qitemp = pchg_orig(iichg)
               qktemp = pchg_orig(kkchg)
               delambdaetemp =&
               &2d0*elambda*(f*qitemp*qktemp/rb)*(erfterm+scaleterm)
            else if ((mut(iglob).and..not.mut(kglob)).or.&
            &(mut(kglob).and..not.mut(iglob))) then
               fikbis = f*pchg_orig(iichg) * pchg_orig(kkchg)
               delambdaetemp = delambdaetemp + (fikbis/rb) *&
               &(erfterm+scaleterm)
            end if
            delambdaetemp = facts*delambdaetemp
            if (shortrange) then
               delambdaesave = delambdaesave + delambdaetemp
            else
               delambdae = delambdae + delambdaetemp
            end if
         end if
         ec = ec + e * facts
!
!     form the chain rule terms for derivative expressions
!
         de = de / r
         dedx = de * xr
         dedy = de * yr
         dedz = de * zr
         dec(1,i) = dec(1,i) + dedx
         dec(2,i) = dec(2,i) + dedy
         dec(3,i) = dec(3,i) + dedz
         dec(1,k) = dec(1,k) - dedx
         dec(2,k) = dec(2,k) - dedy
         dec(3,k) = dec(3,k) - dedz
!
!     increment the internal virial tensor components
!
         vxx = xr * dedx
         vyx = yr * dedx
         vzx = zr * dedx
         vyy = yr * dedy
         vzy = zr * dedy
         vzz = zr * dedz
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vyx
         vir(3,1) = vir(3,1) + vzx
         vir(1,2) = vir(1,2) + vyx
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vzy
         vir(1,3) = vir(1,3) + vzx
         vir(2,3) = vir(2,3) + vzy
         vir(3,3) = vir(3,3) + vzz
      end do
!
!     reset exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         cscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         cscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         cscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         cscale(i15(j,iglob)) = 1.0d0
      end do
   end do MAINLOOP
!
!     perform deallocation of some local arrays
!
   deallocate (klst,kpair)
   deallocate (xpos,ypos,zpos,rpair)
   deallocate (erfp,expp)
   return
end
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine ecrecip1  --  PME recip charge energy & derivs  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Reciprocal space part of the particle mesh Ewald energy of the
!> partial charges, with its gradient and virial.
!>
!> Modifications for nonperiodic systems suggested by Tom Darden
!> during May 2007.
!>
!> Reference: U. Essmann, L. Perera, M. L. Berkowitz, T. Darden, H. Lee
!> and L. G. Pedersen, "A Smooth Particle Mesh Ewald Method", J. Chem.
!> Phys. 103, 8577-8593 (1995).
!> @param[in] dograd compute the gradient (dec) and the virial
!> @ingroup nonbonded
subroutine ecrecip1 (dograd)
   use atmlst
   use atoms
   use bound
   use boxes
   use charge
   use chgpot
   use deriv
   use domdec
   use energi
   use ewald
   use fft
   use inform
   use iounit
   use math
   use mutant
   use pme
   use potent
   use timestat
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd
   integer i,j,ii
   integer iichg,iglob
   integer k1,k2,k3
   integer m1,m2,m3
   integer nf1,nf2,nf3
   integer nff
   integer status(MPI_STATUS_SIZE),tag,ierr
   integer nprocloc,rankloc,commloc,proc
   real*8 e,term,expterm
   real*8 vterm,pterm
   real*8 volterm
   real*8 f,denom
   real*8 hsq,struc2
   real*8 h1,h2,h3,f1,f2,f3
   real*8 r1,r2,r3
   real*8 time0,time1
   time0 = mpi_wtime()
!
   if (deb_Path) write(iout,*), 'ecrecip1 '
!
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc = rank
   end if
!
!     return if the Ewald coefficient is zero
!
   if (aewald .lt. 1.0d-6)  return
!
!     dynamic allocation of local arrays
!
!
   do i = 1, nionrecloc
      iichg = chgrecglob(i)
      iglob = iion(iichg)
      call bspline_fill_site(iglob,i)
   end do
!
   qgridin_2d = 0d0
   do i = 1, nionrecloc
      iichg = chgrecglob(i)
      iglob = iion(iichg)
      call grid_pchg_site(iglob,i,pchg(iichg))
   end do
   time1 = mpi_wtime()
   timegrid = timegrid + time1-time0
!
!     MPI : begin sending
!
   time0 = mpi_wtime()
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
   time1 = mpi_wtime()
   timerecreccomm = timerecreccomm + time1 - time0
!
!     perform the 3-D FFT forward transformation
!
   time0 = mpi_wtime()
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
   time1 = mpi_wtime()
   timefft = timefft + time1-time0
!
!     use scalar sum to get reciprocal space energy and virial
!
   time0 = mpi_wtime()
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      qgridout_2d(1,1,1,1) = 0.0d0
      qgridout_2d(2,1,1,1) = 0.0d0
      qfac_2d(1,1,1) = 0.0d0
   end if
   f = 0.5d0 * electric / dielec
   pterm = (pi/aewald)**2
   volterm = pi * volbox
   nff = nfft1 * nfft2
   nf1 = (nfft1+1) / 2
   nf2 = (nfft2+1) / 2
   nf3 = (nfft3+1) / 2
   do k3 = kstart2(rankloc+1),kend2(rankloc+1)
      do k2 = jstart2(rankloc+1),jend2(rankloc+1)
         do k1 = istart2(rankloc+1),iend2(rankloc+1)
            m1 = k1 - 1
            m2 = k2 - 1
            m3 = k3 - 1
            if (k1 .gt. nf1)  m1 = m1 - nfft1
            if (k2 .gt. nf2)  m2 = m2 - nfft2
            if (k3 .gt. nf3)  m3 = m3 - nfft3
            if ((m1.eq.0).and.(m2.eq.0).and.(m3.eq.0)) goto 10
            r1 = dble(m1)
            r2 = dble(m2)
            r3 = dble(m3)
            h1 = recip(1,1)*r1 + recip(1,2)*r2 + recip(1,3)*r3
            h2 = recip(2,1)*r1 + recip(2,2)*r2 + recip(2,3)*r3
            h3 = recip(3,1)*r1 + recip(3,2)*r2 + recip(3,3)*r3
            hsq = h1*h1 + h2*h2 + h3*h3
            term = -pterm * hsq
            expterm = 0.0d0
            if (term .gt. -50.0d0) then
               denom = volterm*hsq*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
               expterm = exp(term) / denom
               if (.not. use_bounds) then
                  expterm = expterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
               else if (octahedron) then
                  if (mod(m1+m2+m3,2) .ne. 0)  expterm = 0.0d0
               end if
               struc2 = qgridout_2d(1,k1-istart2(rankloc+1)+1,&
               &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)**2 +&
               &qgridout_2d(2,k1-istart2(rankloc+1)+1,k2-jstart2(rankloc+1)+1,&
               &k3-kstart2(rankloc+1)+1)**2
               e = f * expterm * struc2
               ec = ec + e
               if (.not.dograd) goto 10
               vterm = (2.0d0/hsq) * (1.0d0-term) * e
               vir(1,1) = vir(1,1) + h1*h1*vterm - e
               vir(2,1) = vir(2,1) + h1*h2*vterm
               vir(3,1) = vir(3,1) + h1*h3*vterm
               vir(1,2) = vir(1,2) + h2*h1*vterm
               vir(2,2) = vir(2,2) + h2*h2*vterm - e
               vir(3,2) = vir(3,2) + h2*h3*vterm
               vir(1,3) = vir(1,3) + h3*h1*vterm
               vir(2,3) = vir(2,3) + h3*h2*vterm
               vir(3,3) = vir(3,3) + h3*h3*vterm - e
            end if
            qgridout_2d(1,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1) =&
            &expterm * qgridout_2d(1,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)
            qgridout_2d(2,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1) =&
            &expterm * qgridout_2d(2,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)
10          continue
         end do
      end do
   end do
!
!     account for zeroth grid point for nonperiodic system
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      if (.not. use_bounds) then
         expterm = 0.5d0 * pi / xbox
         struc2 = qgridout_2d(1,1,1,1)**2 + qgridout_2d(2,1,1,1)**2
         e = f * expterm * struc2
         ec = ec + e
         qgridout_2d(1,1,1,1) = expterm * qgridout_2d(1,1,1,1)
         qgridout_2d(2,1,1,1) = expterm * qgridout_2d(2,1,1,1)
      end if
   end if
   time1 = mpi_wtime()
   timescalar = timescalar + time1-time0
   if (.not.dograd) then
      return
   end if
!
!     perform the 3-D FFT backward transformation
!
   time0 = mpi_wtime()
   call fft2d_backmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
   time1 = mpi_wtime()
   timefft = timefft + time1-time0
!
!     MPI : Begin reception
!
   time0 = mpi_wtime()
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgridin_2d)
   time1 = mpi_wtime()
   timerecreccomm = timerecreccomm + time1-time0
!
!     perform dynamic allocation of some global arrays
!
   if (allocated(cphirec)) deallocate (cphirec)
   allocate (cphirec(10,max(nionrecloc,1)))
   cphirec = 0d0
   if (allocated(fphirec)) deallocate(fphirec)
   allocate (fphirec(20,max(nionrecloc,1)))
   fphirec = 0d0
!
!     get first derivatives of the reciprocal space energy
!
   time0 = mpi_wtime()
   f = electric / dielec
   do i = 1, nionrecloc
      iichg = chgrecglob(i)
      iglob = iion(iichg)
      call fphi_chg_site(iglob,i)
   end do
   do i = 1, nionrecloc
      do j = 1, 4
         fphirec(j,i) = f * fphirec(j,i)
      end do
      call fphi_to_cphi_site (fphirec(1,i),cphirec(1,i))
   end do
   do i = 1, nionrecloc
      iichg = chgrecglob(i)
      f1 = pchg(iichg)*fphirec(2,i)
      f2 = pchg(iichg)*fphirec(3,i)
      f3 = pchg(iichg)*fphirec(4,i)
      f1 = dble(nfft1) * f1
      f2 = dble(nfft2) * f2
      f3 = dble(nfft3) * f3
      h1 = recip(1,1)*f1 + recip(1,2)*f2 + recip(1,3)*f3
      h2 = recip(2,1)*f1 + recip(2,2)*f2 + recip(2,3)*f3
      h3 = recip(3,1)*f1 + recip(3,2)*f2 + recip(3,3)*f3
      iglob = iion(iichg)
      ii = locrec(iglob)
      decrec(1,ii) = decrec(1,ii) + h1
      decrec(2,ii) = decrec(2,ii) + h2
      decrec(3,ii) = decrec(3,ii) + h3
   end do
   time1 = mpi_wtime()
   timegrid2 = timegrid2 + time1-time0
!
!     compute recip contribution to lambda derivative for lambda dynamics
!
   if (use_lambdadyn) then
      do i = 1, nionrecloc
         iichg = chgrecglob(i)
         iglob = iion(iichg)
         if (mut(iglob).and.elambda.gt.0) then
            delambdae = delambdae&
            &+         (pchg(iichg)*cphirec(1,i))/elambda
         end if
      end do
   end if
   return
end
