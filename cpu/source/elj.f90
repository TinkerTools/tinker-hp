!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  Lennard-Jones van der Waals: energy (elj), energy and     ##
!     ##  derivatives (elj1), energy and analysis (elj3)           ##
!     ##                                                           ##
!     ###############################################################
!
!
!     the three entry points share the pairwise kernel eljc, and add
!     the long range correction when it is used (whole term or long
!     range part of respa1)
!
!> @file elj.f90
!> @brief Lennard-Jones van der Waals interactions: energy, gradient and
!> analysis.
!
!> @brief Lennard-Jones van der Waals energy, in ev, plus the long range
!> correction when it is used.
!> @ingroup nonbonded
subroutine elj
   use energi
   use inform
   use iounit
   use potent
   use vdwpot
   implicit none
   real*8 elrc
   character*11 mode
!
   if (deb_Path) write(iout,*), 'elj '
   call eljc (.false.,.false.)
   if (use_vcorr .and. .not.use_vdwshort) then
      mode = 'VDW'
      call evcorr (mode,elrc)
      ev = ev + elrc
   end if
end
!
!> @brief Lennard-Jones van der Waals energy, gradient (dev) and virial,
!> plus the long range correction when it is used.
!> @ingroup nonbonded
subroutine elj1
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
   if (deb_Path) write(iout,*), 'elj1 '
   call eljc (.true.,.false.)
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
!> @brief Lennard-Jones van der Waals energy, number of interactions
!> (nev) and energy partitioned among the atoms (aev).
!>
!> The long range correction, when used, is spread evenly over the atoms
!> and printed if verbose.
!> @ingroup nonbonded
subroutine elj3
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
   if (deb_Path) write(iout,*), 'elj3 '
   call eljc (.false.,.true.)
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
!> @brief Lennard-Jones van der Waals energy over the neighbor list,
!> with its derivatives and virial or its analysis.
!>
!> Computes the whole term, or the short or long range part of RESPA1
!> (use_vdwshort, use_vdwlong). A pair with minimum energy distance rv
!> and well depth eps contributes
!> \f$ \epsilon \left[(r_v/r)^{12} - 2 (r_v/r)^6\right] \f$, tapered
!> near the cutoff. The sites are moved toward their reduction atoms
!> (ired, kred) and the gradient is split between the two. Mutated pairs
!> use a soft core form (scalpha, sck, scs, sct) scaled by vlambda, and
!> with lambda dynamics the derivative with respect to vlambda is
!> accumulated in delambdav (delambdavsave for the short range part).
!> @param[in] dograd compute the derivatives (dev) and the virial
!> @param[in] doanal count the interactions (nev), partition the energy
!>                   among the atoms (aev) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine eljc (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atmtyp
   use atoms
   use bound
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
   use neigh
   use potent
   use shunt
   use usage
   use vdw
   use vdwpot
   use virial
   use mutant
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iglob,kglob,kbis,iivdw,nnvlst
   integer ii,iv,it,ivloc
   integer kk,kv,kt,kvloc
   integer, allocatable, save :: iv14(:)
   real*8 e,de,eps,rdn,fgrp
   real*8 rv,p6,p12
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 redi,rediv
   real*8 redk,redkv
   real*8 dedx,dedy,dedz
   real*8 taper,dtaper
   real*8 rik,rik2
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 s,ds,vdwshortcut2,facts,factds
   real*8 :: rho,rhok,rvk,lambdavt
   real*8 :: derho,gsc,dgscrho,dgsclambda
   real*8 :: galpha,glamb1,evdw,devdwgsc,delambdavtemp
   real*8, allocatable :: xred(:)
   real*8, allocatable :: yred(:)
   real*8, allocatable :: zred(:)
   real*8, allocatable, save :: vscale(:)
   logical usei,proceed,muti,mutk,mutik
   logical header,huge
   logical testcut,shortrange,longrange,fullrange
   character*11 mode
!
   if (deb_Path) write(iout,*), 'eljc '
!
!
1000 format(' Warning, system moved too much since last neighbor list'&
   &' update, try lowering nlupdate VDW')

!     choose the method for summing over pairwise interactions
   shortrange = use_vdwshort
   longrange  = use_vdwlong
   fullrange  = .not.(shortrange.or.longrange)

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
   allocate (xred(nbloc))
   allocate (yred(nbloc))
   allocate (zred(nbloc))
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
      muti = mut(iglob)
      iv = ired(iglob)
      ivloc = loc(iv)
      redi = kred(iglob)
      rediv = 1.0d0 - redi
      it = jvdw(iglob)
      xi = xred(i)
      yi = yred(i)
      zi = zred(i)
      usei = (use(iglob) .or. use(iv))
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
!     decide whether to compute the current interaction
!

      if (shortrange) then
         nnvlst = nshortvlst(ii)
      else
         nnvlst = nvlst(ii)
      end if
      do kk = 1, nnvlst
         if (shortrange) then
            kglob = shortvlst(kk,ii)
         else
            kglob = vlst(kk,ii)
         end if
         if (use_group)  call groups(fgrp,iglob,kglob,0,0,0,0)
         kbis = loc(kglob)
         kv = ired(kglob)
         kvloc = loc(kv)
         if ((kvloc.eq.0).or.(kbis.gt.nbloc).or.(kvloc.gt.nbloc))&
         &then
            write(iout,1000)
            cycle
         end if
         mutk = mut(kglob)
         redk = kred(kglob)
         redkv = 1.0d0 - redk
         proceed = (usei .or. use(kglob) .or. use(kv))
         if (.not.proceed) cycle
!
!     compute the energy contribution for this interaction
!
         kt = jvdw(kglob)
         xr = xi - xred(kbis)
         yr = yi - yred(kbis)
         zr = zi - zred(kbis)
         if (use_bounds) call image (xr,yr,zr)
         rik2 = xr*xr + yr*yr + zr*zr
!
!     check for an interaction distance less than the cutoff
!
         testcut = merge(rik2 .le. off2.and.rik2.ge.vdwshortcut2,&
         &rik2 .le. off2,&
         &longrange&
         &)
         if (testcut) then
            rv = radmin(kt,it)
            eps = epsilon(kt,it)
            if (iv14(kglob) .eq. iglob) then
               rv = radmin4(kt,it)
               eps = epsilon4(kt,it)
            end if
            eps = eps * vscale(kglob)
!
!     set use of lambda scaling for decoupling or annihilation
!
            if (use_lambdadyn) delambdavtemp = 0d0
            mutik = .false.
            if (muti .or. mutk) then
               if (vcouple .eq. 1) then
                  mutik = .true.
               else if (.not.muti .or. .not.mutk) then
                  mutik = .true.
               end if
            end if

            rik = sqrt(rik2)
            if (mutik) then
               rho = rik/rv
               rhok = rho**sck
               rvk  = rv**sck
               galpha = scalpha/(2d0**(sck/6d0))
               glamb1 = 1.0d0-vlambda
!                Softcore expression
               gsc = rv *(galpha * glamb1**scs + rhok )**(1d0/sck)

!                Softcore derivatives w.r.t rho, r and lambda_v
               dgscrho = rvk * (rho**(sck-1d0))* gsc ** (1d0-sck)

               dgsclambda = -(scs/sck)*rvk*galpha*(glamb1**(scs-1d0))*&
               &gsc**(1d0-sck)

!
               evdw = eps*(rv**12/(gsc**12)-2d0*rv**6/(gsc**6))

               devdwgsc =eps*12d0*(rv**6/(gsc**7)-&
               &rv**12/(gsc**13))
!
               lambdavt =  vlambda ** sct
               e = lambdavt*evdw
               derho = lambdavt*dgscrho*devdwgsc
               de = derho/rv
               if (use_lambdadyn) then
                  delambdavtemp  = sct*(vlambda**(sct-1d0))*&
                  &evdw+lambdavt*dgsclambda*devdwgsc
               end if
            else
               p6 = rv**6 / rik2**3
               p12 = p6 * p6
               e = eps * (p12-2.0d0*p6)
               de = eps * (p12-p6) * (-12.0d0/rik)
            end if
!
!       use energy switching if near the cutoff distance
!       at short or long range
!
            if (rik2 .gt. cut2) then
               call taper5 (rik,taper,dtaper)
               de = e * dtaper + de * taper
               e  = e * taper
               if (use_lambdadyn) delambdavtemp = delambdavtemp * taper
            end if
!
!     scale the interaction based on its group membership
!
            if (use_group) then
               e = e * fgrp
               de = de * fgrp
               if (use_lambdadyn) delambdavtemp = delambdavtemp * fgrp
            end if
!
!     use energy switching if close the cutoff distance (at short range)
!
            if(shortrange .or. longrange)&
            &call switch_respa(rik,vdwshortcut,shortheal,s,ds)

            if(shortrange) then
               facts =          s
               factds =        ds
            else if(longrange) then
               facts  = 1.0d0 - s
               factds =      - ds
            else
               facts  = 1.0d0
               factds = 0.0d0
            endif

            de = de * facts + e * factds
            e  = e  * facts

            if (use_lambdadyn .and. dograd) then
              delambdavtemp = facts*delambdavtemp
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
10                   format (/,' Individual van der Waals',&
                     &' Interactions :',&
                     &//,' Type',14x,'Atom Names',&
                     &20x,'Minimum',4x,'Actual',&
                     &6x,'Energy',/)
                  end if
                  write (iout,20)  iglob,name(iglob),kglob,&
                  &name(kglob),rv,sqrt(rik2),e
20                format (' VDW-LJ',4x,2(i7,'-',a3),&
                  &13x,2f10.4,f12.4)
               end if
            end if
            if (.not.dograd) cycle
!
!     find the chain rule terms for derivative components
!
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

               dev(1,ivloc) = dev(1,ivloc) + dedx*rediv
               dev(2,ivloc) = dev(2,ivloc) + dedy*rediv
               dev(3,ivloc) = dev(3,ivloc) + dedz*rediv
            end if
            if (kglob .eq. kv) then
               dev(1,kbis) = dev(1,kbis) - dedx
               dev(2,kbis) = dev(2,kbis) - dedy
               dev(3,kbis) = dev(3,kbis) - dedz
            else
               dev(1,kbis) = dev(1,kbis) - dedx*redk
               dev(2,kbis) = dev(2,kbis) - dedy*redk
               dev(3,kbis) = dev(3,kbis) - dedz*redk

               dev(1,kvloc) = dev(1,kvloc) - dedx*redkv
               dev(2,kvloc) = dev(2,kvloc) - dedy*redkv
               dev(3,kvloc) = dev(3,kvloc) - dedz*redkv
            end if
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
!
!     perform deallocation of some local arrays
!
   deallocate (xred)
   deallocate (yred)
   deallocate (zred)

   return
end
