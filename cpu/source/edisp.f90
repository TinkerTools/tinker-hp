!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  damped dispersion: energy (edisp), energy and derivatives   ##
!     ##  (edisp1), energy and analysis (edisp3)                      ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the three entry points share the neighbor list kernel edispb,
!     or with particle mesh Ewald the driver edispd, the reciprocal
!     space routine edrecip1 and the real space kernel edrealc, and add
!     the long range correction when it is used
!
!     literature reference:
!
!     J. A. Rackers, C. Liu, P. Ren and J. W. Ponder, "A Physically
!     Grounded Damped Dispersion Model with Particle Mesh Ewald
!     Summation", Journal of Chemical Physics, 149, 084115 (2018)
!
!> @file edisp.f90
!> @brief Damped dispersion interactions: energy, gradient and analysis.
!
!> @brief Damped dispersion energy, in edsp, plus the long range
!> correction when it is used without Ewald summation.
!> @ingroup nonbonded
subroutine edisp
   use dsppot
   use energi
   use ewald
   use inform
   use iounit
   use potent
   implicit none
   real*8 elrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'edisp '
   if (use_dewald) then
      call edispd (.false.,.false.)
   else
      call edispb (.false.,.false.)
   end if
   if (use_dcorr .and. .not.use_dewald .and. .not.use_dispshort) then
      mode = 'DISP'
      call evcorr (mode,elrc)
      edsp = edsp + elrc
   end if
end
!
!> @brief Damped dispersion energy, gradient (dedsp) and virial, plus
!> the long range correction when it is used without Ewald summation.
!> @ingroup nonbonded
subroutine edisp1
   use dsppot
   use energi
   use ewald
   use inform
   use iounit
   use potent
   use virial
   implicit none
   real*8 elrc,vlrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'edisp1 '
   if (use_dewald) then
      call edispd (.true.,.false.)
   else
      call edispb (.true.,.false.)
   end if
   if (use_dcorr .and. .not.use_dewald .and. .not.use_dispshort) then
      mode = 'DISP'
      call evcorr1 (mode,elrc,vlrc)
      edsp = edsp + elrc
      vir(1,1) = vir(1,1) + vlrc
      vir(2,2) = vir(2,2) + vlrc
      vir(3,3) = vir(3,3) + vlrc
   end if
end
!
!> @brief Damped dispersion energy, number of interactions (nedsp) and
!> energy partitioned among the atoms (aedsp).
!>
!> The long range correction, when used without Ewald summation, is
!> spread evenly over the atoms and printed if verbose.
!> @ingroup nonbonded
subroutine edisp3
   use analyz
   use atoms
   use domdec
   use dsppot
   use energi
   use ewald
   use inform
   use iounit
   use potent
   implicit none
   integer i
   real*8 elrc,aelrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'edisp3 '
   if (use_dewald) then
      call edispd (.false.,.true.)
   else
      call edispb (.false.,.true.)
   end if
   if (use_dcorr .and. .not.use_dewald .and. .not.use_dispshort) then
      mode = 'DISP'
      call evcorr (mode,elrc)
      edsp = edsp + elrc
      aelrc = elrc / dble(n)
      do i = 1, nbloc
         aedsp(i) = aedsp(i) + aelrc
      end do
      if (verbose .and. elrc.ne.0.0d0) then
         if (digits .ge. 8) then
            write (iout,10)  elrc
10          format (/,' Long-Range Dispersion :',9x,f16.8)
         else if (digits .ge. 6) then
            write (iout,20)  elrc
20          format (/,' Long-Range Dispersion :',9x,f16.6)
         else
            write (iout,30)  elrc
30          format (/,' Long-Range Dispersion :',9x,f16.4)
         end if
      end if
   end if
end
!
!> @brief Damped dispersion energy over the pairwise neighbor list, with
!> its derivatives and virial or its analysis.
!>
!> Computes the whole term, or the short or long range part of RESPA1
!> (use_dispshort, use_displong). A pair contributes
!> \f$ -c_i c_k f_{damp}^2 / r^6 \f$, with the damping function of
!> Rackers et al. built from the damping coefficients adisp, times the
!> exclusion scale, tapered near the cutoff. Mutated atoms are scaled by
!> vlambda, and with lambda dynamics the derivative with respect to it
!> is accumulated in delambdav (delambdavsave for the short range part).
!> @param[in] dograd compute the derivatives (dedsp) and the virial
!> @param[in] doanal count the interactions (nedsp), partition the energy
!>                   among the atoms (aedsp) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine edispb (dograd,doanal)
   use action
   use analyz
   use atmtyp
   use atoms
   use atmlst
   use bound
   use cell
   use couple
   use cutoff
   use deriv
   use disp
   use domdec
   use dsppot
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
   use virial
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iglob,kglob,kbis,nnvlst
   integer ii,iidisp,kk,kkk
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 e,de,fgrp
   real*8 ci,ck
   real*8 r,r2,r3
   real*8 r6
   real*8 ai,ai2,ai3
   real*8 ak,ak2,ak3
   real*8 di,di2,di3
   real*8 di4,di5
   real*8 dk,dk2,dk3
   real*8 ti,ti2
   real*8 tk,tk2
   real*8 expi,expk
   real*8 damp3,damp5
   real*8 damp,ddamp
   real*8 taper,dtaper
   real*8 dedx,dedy,dedz
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8, allocatable, save :: dspscale(:)
   real*8 s,ds,dispshortcut2,facts,factds
   real*8 delambdavtemp
   logical proceed,usei
   logical muti,mutk
   logical header,huge
   logical testcut,shortrange,longrange
   character*11 mode
!
   if (deb_Path) write(iout,*), 'edispb '
!
!
!     compute the short, long, or full range part of the term
!
   shortrange = use_dispshort
   longrange  = use_displong
   mode = 'DISP'
!
!     zero out the damped dispersion energy, derivatives and analysis
!
   edsp = 0.0d0
   if (dograd) dedsp = 0.0d0
   if (doanal) then
      nedsp = 0
      aedsp = 0.0d0
      header = .true.
   end if
   if (ndisp .eq. 0) return
!
!     perform dynamic allocation of some local arrays
!
!
!     initialize connected atom exclusion coefficients
!
   call scale_setup(dspscale,n)
!
!     set cutoff and switching coefficients
!
   call switch (mode)
   dispshortcut2 = (dispshortcut-shortheal)**2
!
!     find dispersion energy and derivatives via neighbor list
!
   do ii = 1, ndisplocnl
      iidisp = dispglobnl(ii)
      iglob = idisp(iidisp)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      ci = csix(iglob)
      ai = adisp(iglob)
      usei = use(iglob)
      muti = mut(iglob)
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         dspscale(i12(j,iglob)) = dsp2scale
      end do
      do j = 1, n13(iglob)
         dspscale(i13(j,iglob)) = dsp3scale
      end do
      do j = 1, n14(iglob)
         dspscale(i14(j,iglob)) = dsp4scale
      end do
      do j = 1, n15(iglob)
         dspscale(i15(j,iglob)) = dsp5scale
      end do
!
!     decide whether to compute the current interaction
!
      if (shortrange) then
         nnvlst = nshortdlst(ii)
      else
         nnvlst = ndlst(ii)
      end if
      do kkk = 1, nnvlst
         if (shortrange) then
            kk = shortdlst(kkk,ii)
         else
            kk = dlst(kkk,ii)
         end if
         kglob = idisp(kk)
         kbis = loc(kglob)
         if (use_group)  call groups (fgrp,iglob,kglob,0,0,0,0)
         ck = csix(kglob)
         ak = adisp(kglob)
         mutk = mut(kglob)
         proceed = (usei .or. use(kglob))
!
!     compute the energy contribution for this interaction
!
         if (proceed) then
            xr = xi - x(kglob)
            yr = yi - y(kglob)
            zr = zi - z(kglob)
            if (use_bounds) call image (xr,yr,zr)
            r2 = xr*xr + yr*yr + zr*zr
            testcut = merge(r2 .le. off2.and.r2.ge.dispshortcut2,&
            &r2 .le. off2,&
            &longrange&
            &)
            if (testcut) then
               r = sqrt(r2)
               r6 = r2**3
               e = -ci * ck / r6
               de = -6.0d0 * e / r
!
!     find the damping factor for the dispersion interaction
!
               di = ai * r
               di2 = di * di
               di3 = di * di2
               dk = ak * r
               expi = exp(-di)
               expk = exp(-dk)
               if (ai .ne. ak) then
                  ai2 = ai * ai
                  ai3 = ai * ai2
                  ak2 = ak * ak
                  ak3 = ak * ak2
                  dk2 = dk * dk
                  dk3 = dk * dk2
                  ti = ak2 / (ak2-ai2)
                  tk = ai2 / (ai2-ak2)
                  ti2 = ti * ti
                  tk2 = tk * tk
                  damp3 = 1.0d0 - ti2*(1.0d0+di+0.5d0*di2)*expi&
                  &- tk2*(1.0d0+dk+0.5d0*dk2)*expk&
                  &- 2.0d0*ti2*tk*(1.0d0+di)*expi&
                  &- 2.0d0*tk2*ti*(1.0d0+dk)*expk
                  damp5 = 1.0d0 - ti2*(1.0d0+di+0.5d0*di2&
                  &+di3/6.0d0)*expi&
                  &- tk2*(1.0d0+dk+0.5d0*dk2&
                  &+dk3/6.0d0)*expk&
                  &- 2.0d0*ti2*tk*(1.0+di+di2/3.0d0)*expi&
                  &- 2.0d0*tk2*ti*(1.0+dk+dk2/3.0d0)*expk
                  ddamp = 0.25d0 * di2 * ti2 * ai * expi&
                  &* (r*ai+4.0d0*tk-1.0d0)&
                  &+ 0.25d0 * dk2 * tk2 * ak * expk&
                  &* (r*ak+4.0d0*ti-1.0d0)
               else
                  di4 = di2 * di2
                  di5 = di2 * di3
                  damp3 = 1.0d0 - (1.0d0+di+0.5d0*di2&
                  &+7.0d0*di3/48.0d0+di4/48.0d0)*expi
                  damp5 = 1.0d0 - (1.0d0+di+0.5d0*di2&
                  &+di3/6.0d0+di4/24.0d0+di5/144.0d0)*expi
                  ddamp = ai * expi * (di5-3.0d0*di3-3.0d0*di2)&
                  &/ 96.0d0
               end if
               damp = 1.5d0*damp5 - 0.5d0*damp3
!
!     set use of lambda scaling for decoupling or annihilation
!
               delambdavtemp = 0.0d0
               if (muti .or. mutk) then
                  if (vcouple.eq.1 .or. .not.muti .or. .not.mutk) then
                     delambdavtemp = e
                     de = de * vlambda
                     e = e * vlambda
                  end if
               end if
!
!     apply damping and scaling factors for this interaction
!
               de = de*damp**2 + 2.0d0*e*damp*ddamp
               e = e * damp**2
               e = e * dspscale(kglob)
               de = de * dspscale(kglob)
               delambdavtemp = delambdavtemp*damp**2*dspscale(kglob)
!
!     use energy switching if near the cutoff distance
!
               if (r2 .gt. cut2) then
                  call taper5 (r,taper,dtaper)
                  de = e*dtaper + de*taper
                  e = e * taper
                  delambdavtemp = delambdavtemp*taper
               end if
!
!     scale the interaction based on its group membership
!
               if (use_group) then
                  e = e * fgrp
                  de = de * fgrp
                  delambdavtemp = delambdavtemp*fgrp
               end if

               if(shortrange .or. longrange)&
               &call switch_respa(r,dispshortcut,shortheal,s,ds)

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

               de = de * facts + e * factds
               e  =  e * facts
!
!     increment the overall damped dispersion energy component and
!     the total intermolecular energy
!
               edsp = edsp + e
               if (molcule(iglob) .ne. molcule(kglob)) then
                  einter = einter + e
               end if
!
!     count the interactions, partition the energy among the atoms,
!     and print a message if the energy of the interaction is large
!
               if (doanal) then
                  if (e .ne. 0.0d0) then
                     nedsp = nedsp + 1
                     aedsp(i) = aedsp(i) + 0.5d0*e
                     aedsp(kbis) = aedsp(kbis) + 0.5d0*e
                  end if
                  huge = (abs(e) .gt. 4.0d0)
                  if ((debug.and.e.ne.0.0d0)&
                  &.or. (verbose.and.huge)) then
                     if (header) then
                        header = .false.
                        write (iout,10)
10                      format (/,' Individual Dispersion',&
                        &' Interactions :',&
                        &//,' Type',14x,'Atom Names',&
                        &15x,'Distance',8x,'Energy',/)
                     end if
                     write (iout,20)  iglob,name(iglob),kglob,&
                     &name(kglob),r,e
20                   format (' Disper',4x,2(i7,'-',a3),&
                     &9x,f10.4,2x,f12.4)
                  end if
               end if
               if (.not.dograd) cycle

               if (use_lambdadyn) then
                  delambdavtemp = facts*delambdavtemp
                  if (shortrange) then
                     delambdavsave = delambdavsave + delambdavtemp
                  else
                     delambdav = delambdav + delambdavtemp
                  end if
               end if
!
!     increment the damped dispersion derivative components
!
               dedx = de * xr/r
               dedy = de * yr/r
               dedz = de * zr/r
               dedsp(1,i) = dedsp(1,i) + dedx
               dedsp(2,i) = dedsp(2,i) + dedy
               dedsp(3,i) = dedsp(3,i) + dedz
               dedsp(1,kbis) = dedsp(1,kbis) - dedx
               dedsp(2,kbis) = dedsp(2,kbis) - dedy
               dedsp(3,kbis) = dedsp(3,kbis) - dedz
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
            end if
         end if
      end do
!
!     reset exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         dspscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         dspscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         dspscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         dspscale(i15(j,iglob)) = 1.0d0
      end do
   end do
!
!     perform deallocation of some local arrays
!
   return
end
!
!> @brief Damped dispersion energy with particle mesh Ewald summation:
!> reciprocal space, real space and self energy.
!>
!> With use_pmecore, the reciprocal space part is done by the
!> reciprocal processes and the real space and self parts by the
!> direct ones.
!> @param[in] dograd compute the derivatives (dedsp) and the virial
!> @param[in] doanal count the interactions (nedsp) and partition the
!>                   energy among the atoms (aedsp)
!> @ingroup nonbonded
subroutine edispd (dograd,doanal)
   use action
   use analyz
   use atoms
   use atmlst
   use deriv
   use disp
   use domdec
   use energi
   use ewald
   use inform
   use iounit
   use pme
   use potent
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,iidisp
   real*8 e,term
!
   if (deb_Path) write(iout,*), 'edispd '
!
!
!     zero out the damped dispersion energy, derivatives and analysis
!
   edsp = 0.0d0
   if (dograd) dedsp = 0d0
   if (doanal) then
      nedsp = 0
      aedsp = 0.0d0
   end if
   if (ndisp .eq. 0)  return
   aewald = adewald
!
!     compute the reciprocal space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.gt.ndir-1))&
   &then
      if (use_disprec) then
         call edrecip1 (dograd)
      end if
   end if
!
!     compute the real space portion of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.le.ndir-1))&
   &then
      if (use_dispreal) then
         call edrealc (dograd,doanal)
      end if
!
!     compute the self-energy portion of the Ewald summation
!
      if (use_dispself) then
         term = aewald**6 / 12.0d0
         do i = 1, ndisploc
            iidisp = dispglob(i)
            e = term*csix(idisp(iidisp))*csix(idisp(iidisp))
            edsp = edsp + e
            if (doanal) then
               nedsp = nedsp + 1
               aedsp(loc(idisp(iidisp))) = aedsp(loc(idisp(iidisp))) + e
            end if
         end do
      end if
   end if
   return
end
!
!> @brief Real space part of the Ewald sum of the damped dispersion
!> interactions, over the pairwise neighbor list.
!>
!> Computes the whole real space part, or its short or long range part
!> for RESPA1 (use_dispshortreal, use_displong). The analysis partitions
!> the full damped energy of each pair (not its real space part) among
!> the atoms.
!> @param[in] dograd compute the derivatives (dedsp) and the virial
!> @param[in] doanal count the interactions (nedsp), partition the energy
!>                   among the atoms (aedsp) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine edrealc (dograd,doanal)
   use action
   use analyz
   use atmtyp
   use atoms
   use atmlst
   use bound
   use boxes
   use couple
   use cell
   use cutoff
   use deriv
   use disp
   use domdec
   use dsppot
   use energi
   use ewald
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
   use virial
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iglob,kglob,kbis,nnvlst
   integer ii,iidisp,kk,kkk
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 e,de,efull,fgrp
   real*8 ci,ck
   real*8 r,r2,r6,r7
   real*8 ai,ai2
   real*8 ak,ak2
   real*8 di,di2,di3
   real*8 di4,di5
   real*8 dk,dk2,dk3
   real*8 ti,ti2
   real*8 tk,tk2
   real*8 expi,expk
   real*8 damp3,damp5
   real*8 damp,ddamp
   real*8 ralpha2,scale
   real*8 expterm,term
   real*8 expa,rterm
   real*8 dedx,dedy,dedz
   real*8 vxx,vyx,vzx
   real*8 vyy,vzy,vzz
   real*8 s,ds,dispshortcut2,facts,factds
   real*8, allocatable, save :: dspscale(:)
   real*8 delambdavtemp
   logical proceed,usei
   logical muti,mutk
   logical header,huge
   logical testcut,shortrange,longrange
   character*11 mode
!
   if (deb_Path) write(iout,*), 'edrealc '
!
!     compute the short, long, or full real space part of the Ewald summation
!
   shortrange = use_dispshortreal
   longrange  = use_displong
   if (shortrange) then
      mode        = 'SHORTDEWALD'
   else
      mode        = 'DEWALD'
   endif
   if (doanal) header = .true.
!
!     perform dynamic allocation of some local arrays
!
!
!     initialize connected atom exclusion coefficients
!
   call scale_setup(dspscale,n)
!
!     set cutoff and switching coefficients
!
   call switch (mode)
   dispshortcut2 = (dispshortcut-shortheal)**2
!
!     compute the real space portion of the Ewald summation
!
   do ii = 1, ndisplocnl
      iidisp = dispglobnl(ii)
      iglob = idisp(iidisp)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      ci = csix(iglob)
      ai = adisp(iglob)
      usei = use(iglob)
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      muti = mut(iglob)
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         dspscale(i12(j,iglob)) = dsp2scale
      end do
      do j = 1, n13(iglob)
         dspscale(i13(j,iglob)) = dsp3scale
      end do
      do j = 1, n14(iglob)
         dspscale(i14(j,iglob)) = dsp4scale
      end do
      do j = 1, n15(iglob)
         dspscale(i15(j,iglob)) = dsp5scale
      end do
!
!     decide whether to compute the current interaction
!
      if (shortrange) then
         nnvlst = nshortdlst(ii)
      else
         nnvlst = ndlst(ii)
      end if
      do kkk = 1, nnvlst
         if (shortrange) then
            kk = shortdlst(kkk,ii)
         else
            kk = dlst(kkk,ii)
         end if
         kglob = idisp(kk)
         kbis = loc(kglob)
         if (use_group)  call groups (fgrp,iglob,kglob,0,0,0,0)
         ck = csix(kglob)
         ak = adisp(kglob)
         mutk = mut(kglob)
         proceed = (usei .or. use(kglob))
!
!     compute the energy contribution for this interaction
!
         if (proceed) then
            xr = xi - x(kglob)
            yr = yi - y(kglob)
            zr = zi - z(kglob)
            call image (xr,yr,zr)
            r2 = xr*xr + yr*yr + zr*zr
            testcut = merge(r2 .le. off2.and.r2.ge.dispshortcut2,&
            &r2 .le. off2,&
            &longrange&
            &)
            if (testcut) then
               r6 = r2**3
               ralpha2 = r2 * aewald**2
               term = 1.0d0 + ralpha2 + 0.5d0*ralpha2**2
               expterm = exp(-ralpha2)
               expa = expterm * term
!
!     find the damping factor for the dispersion interaction
!
               r = sqrt(r2)
               r7 = r6 * r
               di = ai * r
               di2 = di * di
               di3 = di * di2
               dk = ak * r
               expi = exp(-di)
               expk = exp(-dk)
               if (ai .ne. ak) then
                  ai2 = ai * ai
                  ak2 = ak * ak
                  dk2 = dk * dk
                  dk3 = dk * dk2
                  ti = ak2 / (ak2-ai2)
                  ti2 = ti * ti
                  tk = ai2 / (ai2-ak2)
                  tk2 = tk * tk
                  damp3 = 1.0d0 - ti2*(1.0d0+di+0.5d0*di2)*expi&
                  &- tk2*(1.0d0+dk+0.5d0*dk2)*expk&
                  &- 2.0d0*ti2*tk*(1.0d0+di)*expi&
                  &- 2.0d0*tk2*ti*(1.0d0+dk)*expk
                  damp5 = 1.0d0 - ti2*(1.0d0+di+0.5d0*di2&
                  &+di3/6.0d0)*expi&
                  &- tk2*(1.0d0+dk+0.5d0*dk2&
                  &+dk3/6.0d0)*expk&
                  &- 2.0d0*ti2*tk*(1.0+di+di2/3.0d0)*expi&
                  &- 2.0d0*tk2*ti*(1.0+dk+dk2/3.0d0)*expk
                  ddamp = 0.25d0 * di2 * ti2 * ai * expi&
                  &* (r*ai+4.0d0*tk-1.0d0)&
                  &+ 0.25d0 * dk2 * tk2 * ak * expk&
                  &* (r*ak+4.0d0*ti-1.0d0)
               else
                  di4 = di2 * di2
                  di5 = di2 * di3
                  damp3 = 1.0d0 - (1.0d0+di+0.5d0*di2&
                  &+7.0d0*di3/48.0d0+di4/48.0d0)*expi
                  damp5 = 1.0d0 - (1.0d0+di+0.5d0*di2&
                  &+di3/6.0d0+di4/24.0d0+di5/144.0d0)*expi
                  ddamp = ai * expi * (di5-3.0d0*di3-3.0d0*di2)&
                  &/ 96.0d0
               end if
               damp = 1.5d0*damp5 - 0.5d0*damp3
!
!     apply damping and scaling factors for this interaction
!
               scale = dspscale(kglob) * damp**2
               if (use_group) then
                  scale = scale * fgrp
                  ddamp = ddamp * fgrp
               end if
!
!     set use of lambda scaling for decoupling or annihilation
!
               if (use_lambdadyn) delambdavtemp = 0.0d0
               if (muti .or. mutk) then
                  if (vcouple.eq.1 .or. .not.muti .or. .not.mutk) then
                     if (use_lambdadyn) delambdavtemp = -ci*ck*scale/r6
                     scale = scale * vlambda
                     ddamp = ddamp * vlambda
                  end if
               end if

               scale = scale - 1.0d0
               e = -ci * ck * (expa+scale) / r6
               rterm = -(ralpha2**3) * expterm / r
               de = -6.0d0*e/r - ci*ck*rterm/r6&
               &- 2.0d0*ci*ck*dspscale(kglob)*damp*ddamp/r6

               if(shortrange .or. longrange)&
               &call switch_respa(r,dispshortcut,shortheal,s,ds)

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
!     increment the overall damped dispersion energy component
!
               edsp = edsp + e * facts
!
!     count the interactions, partition their full undamped energy
!     among the atoms, and print a message if it is large
!
               if (doanal) then
                  efull = -ci * ck * (scale+1.0d0) / r6 * facts
                  if (efull .ne. 0.0d0) then
                     nedsp = nedsp + 1
                     aedsp(i) = aedsp(i) + 0.5d0*efull
                     aedsp(kbis) = aedsp(kbis) + 0.5d0*efull
                     if (molcule(iglob) .ne. molcule(kglob)) then
                        einter = einter + efull
                     end if
                  end if
                  huge = (abs(efull) .gt. 4.0d0)
                  if ((debug.and.efull.ne.0.0d0)&
                  &.or. (verbose.and.huge)) then
                     if (header) then
                        header = .false.
                        write (iout,10)
10                      format (/,' Individual Dispersion',&
                        &' Interactions :',&
                        &//,' Type',14x,'Atom Names',&
                        &15x,'Distance',8x,'Energy',/)
                     end if
                     write (iout,20)  iglob,name(iglob),kglob,&
                     &name(kglob),r,efull
20                   format (' Disper',4x,2(i7,'-',a3),9x,&
                     &f10.4,2x,f12.4)
                  end if
               end if
               if (.not.dograd) cycle

               de = de * facts + e * factds

               if (use_lambdadyn) then
                  delambdavtemp = facts*delambdavtemp
                  if (shortrange) then
                     delambdavsave = delambdavsave + delambdavtemp
                  else
                     delambdav = delambdav + delambdavtemp
                  end if
               end if
!
!     increment the damped dispersion derivative components
!
               dedx = de * xr/r
               dedy = de * yr/r
               dedz = de * zr/r
               dedsp(1,i) = dedsp(1,i) + dedx
               dedsp(2,i) = dedsp(2,i) + dedy
               dedsp(3,i) = dedsp(3,i) + dedz
               dedsp(1,kbis) = dedsp(1,kbis) - dedx
               dedsp(2,kbis) = dedsp(2,kbis) - dedy
               dedsp(3,kbis) = dedsp(3,kbis) - dedz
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
            end if
         end if
      end do
!
!     reset exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         dspscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         dspscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         dspscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         dspscale(i15(j,iglob)) = 1.0d0
      end do
   end do
!
!     perform deallocation of some local arrays
!
   return
end
!
!> @brief Reciprocal space part of the particle mesh Ewald energy of the
!> damped dispersion, with its gradient (dedsprec) and virial.
!>
!> Includes the energy and virial correction term in csixpr, added by
!> the process of rank 0 of the reciprocal communicator.
!> @param[in] dograd compute the gradient (dedsprec) and the virial
!> @ingroup nonbonded
subroutine edrecip1 (dograd)
   use atmlst
   use boxes
   use bound
   use disp
   use deriv
   use domdec
   use energi
   use ewald
   use fft
   use iounit
   use inform
   use math
   use mpi
   use pme
   use potent
   use virial
   implicit none
   logical, intent(in) :: dograd
   integer i,j,k,ii,iidisp,iglob
   integer iproc
   integer k1,k2,k3
   integer m1,m2,m3
   integer nf1,nf2,nf3
   integer nff
   integer i0,iatm,igrd0
   integer it1,it2,it3
   integer j0,jgrd0
   integer k0,kgrd0
   integer istart,iend,jstart,jend,kstart,kend
   real*8 e,fi,denom
   real*8 r1,r2,r3
   real*8 h1,h2,h3
   real*8 term,vterm
   real*8 expterm
   real*8 erfcterm
   real*8 hsq,struc2
   real*8 h,hhh,b,bfac
   real*8 term1,denom0
   real*8 fac1,fac2,fac3
   real*8 de1,de2,de3
   real*8 dn1,dn2,dn3
   real*8 dt1,dt2,dt3
   real*8 t1,t2,t3
   integer status(MPI_STATUS_SIZE),tag,ierr,proc
   integer nprocloc,rankloc,commloc
!
   if (deb_Path) write(iout,*), 'edrecip1 '
!
   if (use_pmecore) then
      nprocloc = nrec
      rankloc = rank_bis
      commloc = comm_rec
   else
      nprocloc = nproc
      rankloc = rank
      commloc = COMM_TINKER
   end if
!
!     set Ewald coefficient
!
   aewald = adewald
!
!     return if the Ewald coefficient is zero
!
   if (aewald .lt. 1.0d-6)  return
!
!     dynamic allocation of local arrays
!
!
!
   do i = 1, ndisprecloc
      iidisp = disprecglob(i)
      iglob = idisp(iidisp)
      call bspline_fill_site(iglob,i)
   end do
!
   qgridin_2d = 0d0
!
!     assign PME grid and perform 3-D FFT forward transform
!
   do i = 1, ndisprecloc
      iidisp = disprecglob(i)
      iglob = idisp(iidisp)
      call grid_disp_site(iglob,i)
   enddo
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
!
!     perform the 3-D FFT forward transformation
!
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     use scalar sum to get the reciprocal space energy
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      qgridout_2d(1,1,1,1) = 0.0d0
      qgridout_2d(2,1,1,1) = 0.0d0
   end if
   bfac = pi / aewald
   fac1 = 2.0d0*pi**(3.5d0)
   fac2 = aewald**3
   fac3 = -2.0d0*aewald*pi**2
   denom0 = (6.0d0*volbox)/(pi**1.5d0)
   nf1 = (nfft1+1) / 2
   nf2 = (nfft2+1) / 2
   nf3 = (nfft3+1) / 2
   nff = nfft1 * nfft2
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
            h = sqrt(hsq)
            b = h*bfac
            hhh = h*hsq
            term = -b*b
            expterm = 0.0d0
            denom = denom0*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
            if (term .gt. -50.0d0) then
               expterm = exp(term)
               erfcterm = erfc(b)
               if (.not. use_bounds) then
                  expterm = expterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
                  erfcterm = erfcterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
               else if (octahedron) then
                  if (mod(m1+m2+m3,2) .ne. 0)  expterm = 0.0d0
                  if (mod(m1+m2+m3,2) .ne. 0)  erfcterm = 0.0d0
               end if
               term1 = fac1*erfcterm*hhh + expterm*(fac2 + fac3*hsq)
               struc2 = qgridout_2d(1,k1-istart2(rankloc+1)+1,&
               &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)**2 +&
               &qgridout_2d(2,k1-istart2(rankloc+1)+1,k2-jstart2(rankloc+1)+1,&
               &k3-kstart2(rankloc+1)+1)**2
               e = -(term1 / denom) * struc2
               edsp = edsp + e
               if (.not.dograd) goto 10
               vterm = 3.0d0*(fac1*erfcterm*h +&
               &fac3*expterm)*struc2/denom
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
            &-(term1/denom) * qgridout_2d(1,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)
            qgridout_2d(2,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1) =&
            &-(term1/denom) * qgridout_2d(2,k1-istart2(rankloc+1)+1,&
            &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)
10          continue
         end do
      end do
   end do
!
!     energy only: the total energy correction term
!
   if (.not.dograd) then
      if (rankloc.eq.0) edsp = edsp - csixpr*aewald**3/denom0
      return
   end if
!
!     perform the 3-D FFT backward transformation
!
   call fft2d_backmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgridin_2d)
!
!     get first derivatives of the reciprocal space energy
!
   dn1 = dble(nfft1)
   dn2 = dble(nfft2)
   dn3 = dble(nfft3)
   do ii = 1, ndisprecloc
      iidisp = disprecglob(ii)
      iglob = idisp(iidisp)
      iatm = iglob
      igrd0 = igrid(1,iatm)
      jgrd0 = igrid(2,iatm)
      kgrd0 = igrid(3,iatm)
      fi = csix(iglob)
      de1 = 0.0d0
      de2 = 0.0d0
      de3 = 0.0d0
      k0 = kgrd0
      do it3 = 1, bsorder
         k0 = k0 + 1
         k = k0 + 1 + (nfft3-sign(nfft3,k0))/2
         t3 = thetai3(1,it3,ii)
         dt3 = dn3 * thetai3(2,it3,ii)
         j0 = jgrd0
         do it2 = 1, bsorder
            j0 = j0 + 1
            j = j0 + 1 + (nfft2-sign(nfft2,j0))/2
            t2 = thetai2(1,it2,ii)
            dt2 = dn2 * thetai2(2,it2,ii)
            i0 = igrd0
            do it1 = 1, bsorder
               i0 = i0 + 1
               i = i0 + 1 + (nfft1-sign(nfft1,i0))/2
               t1 = thetai1(1,it1,ii)
               dt1 = dn1 * thetai1(2,it1,ii)
!
               kstart = kstart1(rankloc+1)
               kend = kend1(rankloc+1)
               jstart = jstart1(rankloc+1)
               jend = jend1(rankloc+1)
               istart = istart1(rankloc+1)
               iend = iend1(rankloc+1)

               if (((k.ge.kstart).and.(k.le.kend)).and.&
               &((j.ge.jstart).and.(j.le.jend)).and.&
               &((i.ge.istart).and.(i.le.iend))) then
                  term = qgridin_2d(1,i-istart+1,j-jstart+1,&
                  &k-kstart+1,1)
                  goto 100
               end if
!
               do iproc = 1, nrec_send
                  proc = prec_send(iproc)
                  kstart = kstart1(proc+1)
                  kend = kend1(proc+1)
                  jstart = jstart1(proc+1)
                  jend = jend1(proc+1)
                  istart = istart1(proc+1)
                  iend = iend1(proc+1)
                  if (((k.ge.kstart).and.(k.le.kend)).and.&
                  &((j.ge.jstart).and.(j.le.jend)).and.&
                  &((i.ge.istart).and.(i.le.iend))) then
                     term=qgridin_2d(1,i-istart+1,j-jstart+1,k-kstart+1,&
                     &iproc+1)
                     goto 100
                  end if
               end do
100            continue

               de1 = de1 + 2.0d0*term*dt1*t2*t3
               de2 = de2 + 2.0d0*term*dt2*t1*t3
               de3 = de3 + 2.0d0*term*dt3*t1*t2
            end do
         end do
      end do
      dedsprec(1,locrec(iglob)) = dedsprec(1,locrec(iglob)) + fi*(recip(1,1)*de1&
      &+recip(1,2)*de2+recip(1,3)*de3)
      dedsprec(2,locrec(iglob)) = dedsprec(2,locrec(iglob)) + fi*(recip(2,1)*de1&
      &+recip(2,2)*de2+recip(2,3)*de3)
      dedsprec(3,locrec(iglob)) = dedsprec(3,locrec(iglob)) + fi*(recip(3,1)*de1&
      &+recip(3,2)*de2+recip(3,3)*de3)
   end do
!
!     account for the energy and virial correction terms
!
   term = csixpr * aewald**3 / denom0
   if (rankloc.eq.0) then
      edsp = edsp - term
      vir(1,1) = vir(1,1) + term
      vir(2,2) = vir(2,2) + term
      vir(3,3) = vir(3,3) + term
   end if
   return
end
