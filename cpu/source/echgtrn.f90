!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  charge transfer: energy (echgtrn), energy and derivatives   ##
!     ##  (echgtrn1), energy and analysis (echgtrn3)                  ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the three entry points share the kernel echgtrnc
!
!> @file echgtrn.f90
!> @brief Charge transfer interactions: energy, gradient and analysis.
!
!> @brief Charge transfer energy, in ect.
!> @ingroup nonbonded
subroutine echgtrn
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echgtrn '
   call echgtrnc (.false.,.false.)
end
!
!> @brief Charge transfer energy, gradient (dect) and virial.
!> @ingroup nonbonded
subroutine echgtrn1
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echgtrn1 '
   call echgtrnc (.true.,.false.)
end
!
!> @brief Charge transfer energy, number of interactions (nect) and
!> energy partitioned among the atoms (aect).
!> @ingroup nonbonded
subroutine echgtrn3
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'echgtrn3 '
   call echgtrnc (.false.,.true.)
end
!
!> @brief Charge transfer energy over the pairwise neighbor list, with
!> its derivatives and virial or its analysis.
!>
!> Computes the whole term, or the short or long range part of RESPA1
!> (use_chgtrnshort, use_chgtrnlong). With the 'SEPARATE' combination
!> (ctrntyp) a pair contributes
!> \f$ -q_i e^{-\alpha_k r} - q_k e^{-\alpha_i r} \f$, otherwise
!> \f$ -\sqrt{|q_i q_k|}\, e^{-(\alpha_i+\alpha_k) r/2} \f$, times
!> electric/dielec and the exclusion scale, tapered near the cutoff;
!> a zero damping alpha is replaced by 100. The energy of mutated atoms
!> is scaled by elambda, and with lambda dynamics its derivative is
!> accumulated in delambdae (delambdaesave for the short range part).
!> @param[in] dograd compute the derivatives (dect) and the virial
!> @param[in] doanal count the interactions (nect), partition the energy
!>                   among the atoms (aect) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine echgtrnc (dograd,doanal)
   use action
   use analyz
   use atmtyp
   use atoms
   use atmlst
   use bound
   use chgpot
   use chgtrn
   use cell
   use couple
   use ctrpot
   use cutoff
   use deriv
   use domdec
   use energi
   use group
   use inform
   use inter
   use iounit
   use molcul
   use mplpot
   use mpole
   use mutant
   use neigh
   use potent
   use shunt
   use usage
   use virial
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iipole,iglob,kglob,nnelst
   integer ii,kkk,kbis,kkpole
   real*8 e,de,f,fgrp
   real*8 rr1,r,r2
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 chgi,chgk
   real*8 chgik
   real*8 alphai,alphak
   real*8 alphaik
   real*8 expi,expk
   real*8 expik
   real*8 frcx,frcy,frcz
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 taper,dtaper
   real*8 s,ds,ctrnshortcut2,facts,factds
   real*8, allocatable, save :: mscale(:)
   real*8 delambdaetemp
   logical proceed,usei
   logical muti,mutk
   logical header,huge
   logical testcut,shortrange,longrange
   character*11 mode
!
   if (deb_Path) write(iout,*), 'echgtrnc '
!
   shortrange = use_chgtrnshort
   longrange  = use_chgtrnlong
   mode = 'CHGTRN'
!
!     zero out the charge transfer energy, derivatives and analysis
!
   ect = 0.0d0
   if (dograd) dect = 0d0
   if (doanal) then
      nect = 0
      aect = 0.0d0
      header = .true.
   end if
   if (nct .eq. 0)  return
!
!     perform dynamic allocation of some local arrays
!
!
!     initialize connected atom exclusion coefficients
!
   call scale_setup(mscale,n)
!
!     set the coefficients for the switching function
!
   call switch (mode)
   ctrnshortcut2 = (ctrnshortcut-shortheal)**2
!
!     set conversion factor
!
   f = electric / dielec
!
!     compute the charge transfer energy and derivatives
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      chgi = chgct(iipole)
      alphai = dmpct(iipole)
      if (alphai .eq. 0.0d0)  alphai = 1000.0d0
      usei = use(iglob)
      muti = mut(iglob)
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         mscale(i12(j,iglob)) = m2scale
      end do
      do j = 1, n13(iglob)
         mscale(i13(j,iglob)) = m3scale
      end do
      do j = 1, n14(iglob)
         mscale(i14(j,iglob)) = m4scale
      end do
      do j = 1, n15(iglob)
         mscale(i15(j,iglob)) = m5scale
      end do
!
!     evaluate all sites within the cutoff distance
!
      if (shortrange) then
         nnelst = nshortelst(ii)
      else
         nnelst = nelst(ii)
      end if
      do kkk = 1, nnelst
         if (shortrange) then
            kkpole = shortelst(kkk,ii)
         else
            kkpole = elst(kkk,ii)
         end if
         kglob = ipole(kkpole)
         kbis = loc(kglob)
         mutk = mut(kglob)
         proceed = (usei .or. use(kglob))
         if (use_group)  call groups (fgrp,iglob,kglob,0,0,0,0)
         if (proceed) then
            xr = x(kglob) - xi
            yr = y(kglob) - yi
            zr = z(kglob) - zi
            if (use_bounds)  call image (xr,yr,zr)
            r2 = xr*xr + yr* yr + zr*zr
            testcut = merge(r2 .le. off2.and.r2.ge.ctrnshortcut2,&
            &r2 .le. off2,&
            &longrange&
            &)
            if (testcut) then
               r = sqrt(r2)
               rr1 = 1.0d0 / r
               chgk = chgct(kkpole)
               alphak = dmpct(kkpole)
               if (alphak .eq. 0.0d0)  alphak = 1000.0d0
               if (ctrntyp .eq. 'SEPARATE') then
                  expi = exp(-alphai*r)
                  expk = exp(-alphak*r)
                  e = -chgi*expk - chgk*expi
                  de = chgi*expk*alphak + chgk*expi*alphai
               else
                  chgik = sqrt(abs(chgi*chgk))
                  alphaik = 0.5d0 * (alphai+alphak)
                  expik = exp(-alphaik*r)
                  e = -chgik * expik
                  de = -e * alphaik
               end if
               e = f * e * mscale(kglob)
               de = f * de * mscale(kglob)
!
!     use energy switching if near the cutoff distance
!
               if (r2 .gt. cut2) then
                  call taper5 (r,taper,dtaper)
                  de = e*dtaper + de*taper
                  e = e * taper
               end if
!
!     scale the interaction based on its group membership
!
               if (use_group) then
                  e = e * fgrp
                  de = de * fgrp
               end if
!
!     apply lambda scaling for interaction annihilation
!
               delambdaetemp = 0.0d0
               if (muti .or. mutk) then
                  if (use_lambdadyn) then
                     delambdaetemp = e
                  end if
                  e = e * elambda
                  de = de * elambda
               end if
!
!     use energy switching if close the cutoff distance (at short range)
!
               if(shortrange .or. longrange)&
               &call switch_respa(r,ctrnshortcut,shortheal,s,ds)

               if(shortrange) then
                  facts =          s
                  factds =        ds
               else if(longrange) then
                  facts  = 1.0d0 - s
                  factds =       -ds
               else
                  facts  = 1.0d0
                  factds = 0.0d0
               endif
               de = de * facts + e * factds
               e  = e  * facts
!
!     increment the total charge transfer energy and the total
!     intermolecular energy
!
               ect = ect + e
               if (molcule(iglob) .ne. molcule(kglob)) then
                  einter = einter + e
               end if
!
!     count the interactions, partition the energy among the atoms,
!     and print a message if the energy of the interaction is large
!
               if (doanal) then
                  if (e .ne. 0.0d0) then
                     nect = nect + 1
                     aect(i) = aect(i) + 0.5d0*e
                     aect(kbis) = aect(kbis) + 0.5d0*e
                  end if
                  huge = (e .gt. 10.0d0)
                  if ((debug.and.e.ne.0.0d0)&
                  &.or. (verbose.and.huge)) then
                     if (header) then
                        header = .false.
                        write (iout,10)
10                      format (/,' Individual Charge Transfer',&
                        &' Interactions :',&
                        &//,' Type',14x,'Atom Names',&
                        &15x,'Distance',8x,'Energy',/)
                     end if
                     write (iout,20)  iglob,name(iglob),kglob,&
                     &name(kglob),r,e
20                   format (' ChgTrn',4x,2(i7,'-',a3),&
                     &9x,f10.4,2x,f12.4)
                  end if
               end if
               if (.not.dograd) cycle

               if (use_lambdadyn) then
                  delambdaetemp = facts*delambdaetemp
                  if (shortrange) then
                     delambdaesave = delambdaesave + delambdaetemp
                  else
                     delambdae = delambdae + delambdaetemp
                  end if
               end if
!
!     compute the force components for this interaction
!
               frcx = de * xr * rr1
               frcy = de * yr * rr1
               frcz = de * zr * rr1
!
!     increment the total charge transfer derivatives
!
               dect(1,i) = dect(1,i) - frcx
               dect(2,i) = dect(2,i) - frcy
               dect(3,i) = dect(3,i) - frcz
               dect(1,kbis) = dect(1,kbis) + frcx
               dect(2,kbis) = dect(2,kbis) + frcy
               dect(3,kbis) = dect(3,kbis) + frcz
!
!     increment the internal virial tensor components
!
               vxx = xr * frcx
               vxy = yr * frcx
               vxz = zr * frcx
               vyy = yr * frcy
               vyz = zr * frcy
               vzz = zr * frcz
               vir(1,1) = vir(1,1) + vxx
               vir(2,1) = vir(2,1) + vxy
               vir(3,1) = vir(3,1) + vxz
               vir(1,2) = vir(1,2) + vxy
               vir(2,2) = vir(2,2) + vyy
               vir(3,2) = vir(3,2) + vyz
               vir(1,3) = vir(1,3) + vxz
               vir(2,3) = vir(2,3) + vyz
               vir(3,3) = vir(3,3) + vzz
            end if
         end if
      end do
!
!     reset exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         mscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         mscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         mscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         mscale(i15(j,iglob)) = 1.0d0
      end do
   end do
!
!     perform deallocation of some local arrays
!
   return
end
