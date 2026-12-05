!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  Pauli repulsion: energy (erepel), energy and derivatives    ##
!     ##  (erepel1), energy and analysis (erepel3)                    ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the three entry points share the kernel erepelc
!
!> @file erepel.f90
!> @brief Pauli repulsion: energy, gradient and analysis.
!>
!> Reference: J. A. Rackers and J. W. Ponder, "Classical Pauli Repulsion:
!> An Anisotropic, Atomic Multipole Model", J. Chem. Phys. 150, 084104 (2019).
!
!> @brief Pauli repulsion energy, in er.
!> @ingroup nonbonded
subroutine erepel
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'erepel '
   call erepelc (.false.,.false.)
end
!
!> @brief Pauli repulsion energy, gradient (der) and virial.
!> @ingroup nonbonded
subroutine erepel1
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'erepel1 '
   call erepelc (.true.,.false.)
end
!
!> @brief Pauli repulsion energy, number of interactions (ner) and energy
!> partitioned among the atoms (aer).
!> @ingroup nonbonded
subroutine erepel3
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'erepel3 '
   call erepelc (.false.,.true.)
end
!
!> @brief Pauli repulsion energy between the repulsion multipole sites,
!> over the multipole neighbor list.
!>
!> The interactions use the rotated multipoles, the repulsion sizes and
!> damping of each site and are tapered near the cutoff. Mutated sites get
!> a soft core scaling with vlambda (dE/dvlambda in delambdav with lambda
!> dynamics); with the RESPA1 split (use_repulsshort, use_repulslong) only
!> the short or long range part is computed through a switching function.
!> The torques are resolved into forces with torque.
!> @param[in] dograd compute the gradient (der) and the virial
!> @param[in] doanal count the interactions (ner), partition the energy among
!>                   the atoms (aer) and print the large interactions
!> @ingroup nonbonded
subroutine erepelc (dograd,doanal)
   use action
   use analyz
   use atmtyp
   use atoms
   use atmlst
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
   use mpole
   use mutant
   use neigh
   use potent
   use repel
   use reppot
   use shunt
   use usage
   use virial
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iipole,iglob,kglob,nnelst
   integer ii,kkk,kbis,kkpole
   integer ix,iy,iz
   real*8 e,e0,fgrp
   real*8 eterm,de
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 xix,yix,zix
   real*8 xiy,yiy,ziy
   real*8 xiz,yiz,ziz
   real*8 r,r2
   real*8 rr1,rr3,rr5
   real*8 rr7,rr9,rr11
   real*8 ci,dix,diy,diz
   real*8 qixx,qixy,qixz
   real*8 qiyy,qiyz,qizz
   real*8 ck,dkx,dky,dkz
   real*8 qkxx,qkxy,qkxz
   real*8 qkyy,qkyz,qkzz
   real*8 dir,dkr,dik,qik
   real*8 qix,qiy,qiz,qir
   real*8 qkx,qky,qkz,qkr
   real*8 diqk,dkqi,qiqk
   real*8 dirx,diry,dirz
   real*8 dkrx,dkry,dkrz
   real*8 dikx,diky,dikz
   real*8 qirx,qiry,qirz
   real*8 qkrx,qkry,qkrz
   real*8 qikx,qiky,qikz
   real*8 qixk,qiyk,qizk
   real*8 qkxi,qkyi,qkzi
   real*8 qikrx,qikry,qikrz
   real*8 qkirx,qkiry,qkirz
   real*8 diqkx,diqky,diqkz
   real*8 dkqix,dkqiy,dkqiz
   real*8 diqkrx,diqkry,diqkrz
   real*8 dkqirx,dkqiry,dkqirz
   real*8 dqikx,dqiky,dqikz
   real*8 term1,term2,term3
   real*8 term4,term5,term6
   real*8 sizi,sizk,sizik
   real*8 vali,valk
   real*8 dmpi,dmpk
   real*8 frcx,frcy,frcz
   real*8 term,soft,dsoft
   real*8 taper,dtaper
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 ttri(3),ttrk(3)
   real*8 arot(3,3),rp(13)
   logical unscaled
   real*8 fix(3),fiy(3),fiz(3)
   real*8 dmpik(11)
   real*8 s,ds,repshortcut2,facts,factds
   real*8, allocatable, save :: rscale(:)
   real*8, allocatable :: ter(:,:)
   real*8 delambdavtemp
   logical testcut,shortrange,longrange
   logical proceed,usei
   logical header,huge
   logical muti,mutk,mutik
   integer rorder
   character*11 mode
!
   if (deb_Path) write(iout,*), 'erepelc '
!
   shortrange = use_repulsshort
   longrange  = use_repulslong
   mode = 'REPULS'
   rorder = 9
   if (dograd) rorder = 11
!
!     zero out the Pauli repulsion energy, derivatives and analysis
!
   er = 0.0d0
   if (dograd) der = 0d0
   if (doanal) then
      ner = 0
      aer = 0.0d0
      header = .true.
   end if
   if (npole .eq. 0)  return
!
!     check the sign of multipole components at chiral sites
!
   call chkpole(.false.)
!
!     rotate the multipole components into the global frame
!
   call rotpole
!
!     perform dynamic allocation of some local arrays
!
   if (dograd) then
      allocate (ter(3,nbloc))
      ter = 0.0d0
   end if
!
!     initialize connected atom scaling
!
   call scale_setup(rscale,n)
!
!     set the coefficients for the switching function
!
   call switch (mode)
   repshortcut2 = (repshortcut-shortheal)**2
   unscaled = nmut.gt.0 .and. elambda.ne.1.0d0
!
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      muti = mut(iglob)
      i = loc(iglob)
      if (i.gt.nbloc.or.i.le.0) cycle
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      sizi = sizpr(iglob)
      dmpi = dmppr(iglob)
      vali = elepr(iglob)
!
!     the multipoles of the mutated sites are scaled by elambda for the
!     electrostatics; the repulsion follows vlambda only and uses their
!     unscaled values
!
      if (unscaled .and. mut(iglob)) then
         call rotmat (iipole,iglob,arot)
         call rotmpole (pole_orig(:,iipole),arot,rp)
      else
         rp = rpole(:,iipole)
      end if
      ci = rp(1)
      dix = rp(2)
      diy = rp(3)
      diz = rp(4)
      qixx = rp(5)
      qixy = rp(6)
      qixz = rp(7)
      qiyy = rp(9)
      qiyz = rp(10)
      qizz = rp(13)
      usei = use(iglob)
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         rscale(i12(j,iglob)) = r2scale
      end do
      do j = 1, n13(iglob)
         rscale(i13(j,iglob)) = r3scale
      end do
      do j = 1, n14(iglob)
         rscale(i14(j,iglob)) = r4scale
      end do
      do j = 1, n15(iglob)
         rscale(i15(j,iglob)) = r5scale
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
            testcut = merge(r2 .le. off2.and.r2.ge.repshortcut2,&
            &r2 .le. off2,&
            &longrange&
            &)
            if (testcut) then
               r = sqrt(r2)
               sizk = sizpr(kglob)
               dmpk = dmppr(kglob)
               valk = elepr(kglob)
               if (unscaled .and. mutk) then
                  call rotmat (kkpole,kglob,arot)
                  call rotmpole (pole_orig(:,kkpole),arot,rp)
               else
                  rp = rpole(:,kkpole)
               end if
               ck = rp(1)
               dkx = rp(2)
               dky = rp(3)
               dkz = rp(4)
               qkxx = rp(5)
               qkxy = rp(6)
               qkxz = rp(7)
               qkyy = rp(9)
               qkyz = rp(10)
               qkzz = rp(13)
!
!     intermediates involving moments and separation distance
!
               dir = dix*xr + diy*yr + diz*zr
               qix = qixx*xr + qixy*yr + qixz*zr
               qiy = qixy*xr + qiyy*yr + qiyz*zr
               qiz = qixz*xr + qiyz*yr + qizz*zr
               qir = qix*xr + qiy*yr + qiz*zr
               dkr = dkx*xr + dky*yr + dkz*zr
               qkx = qkxx*xr + qkxy*yr + qkxz*zr
               qky = qkxy*xr + qkyy*yr + qkyz*zr
               qkz = qkxz*xr + qkyz*yr + qkzz*zr
               qkr = qkx*xr + qky*yr + qkz*zr
               dik = dix*dkx + diy*dky + diz*dkz
               qik = qix*qkx + qiy*qky + qiz*qkz
               diqk = dix*qkx + diy*qky + diz*qkz
               dkqi = dkx*qix + dky*qiy + dkz*qiz
               qiqk = 2.0d0*(qixy*qkxy+qixz*qkxz+qiyz*qkyz)&
               &+ qixx*qkxx + qiyy*qkyy + qizz*qkzz
!
!     get reciprocal distance terms for this interaction
!
               rr1 = 1.0d0 / r
               rr3 = rr1 / r2
               rr5 = 3.0d0 * rr3 / r2
               rr7 = 5.0d0 * rr5 / r2
               rr9 = 7.0d0 * rr7 / r2
               rr11 = 9.0d0 * rr9 / r2
!
!     get damping coefficients for the Pauli repulsion energy
!
               call damprep (r,r2,rr1,rr3,rr5,rr7,rr9,rr11,&
               &rorder,dmpi,dmpk,dmpik)
!
!     calculate intermediate terms needed for the energy
!
               term1 = vali*valk
               term2 = valk*dir - vali*dkr + dik
               term3 = vali*qkr + valk*qir - dir*dkr&
               &+ 2.0d0*(dkqi-diqk+qiqk)
               term4 = dir*qkr - dkr*qir - 4.0d0*qik
               term5 = qir*qkr
               eterm = term1*dmpik(1) + term2*dmpik(3)&
               &+ term3*dmpik(5) + term4*dmpik(7)&
               &+ term5*dmpik(9)
!
!     compute the Pauli repulsion energy for this interaction, scaled
!     by its group membership
!
               sizik = sizi * sizk * rscale(kglob)
               e = sizik * eterm * rr1
               if (use_group)  e = fgrp * e
               e0 = e
!
!     set lambda scaling for decoupling or annihilation
!
               mutik = .false.
               if (muti .or. mutk) then
                  if (vcouple .eq. 1) then
                     mutik = .true.
                  else if (.not.muti .or. .not.mutk) then
                     mutik = .true.
                  end if
               end if
!
!     get the energy via soft core lambda scaling
!
               if (mutik) then
                  term = 1.0d0 - vlambda + r2
                  soft = vlambda * r / sqrt(term)
                  e = soft * e
               end if
!
!     use energy switching if near the cutoff distance
!
               if (r2 .gt. cut2) then
                  call taper5 (r,taper,dtaper)
                  dtaper = dtaper * e * rr1
                  e = e * taper
               end if
!
!     use energy switching if close the cutoff distance (at short range)
!
               if(shortrange .or. longrange)&
               &call switch_respa(r,repshortcut,shortheal,s,ds)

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
!
!     increment the overall Pauli repulsion energy component and the
!     total intermolecular energy
!
               er = er + e*facts
               if (molcule(iglob) .ne. molcule(kglob)) then
                  einter = einter + e*facts
               end if
!
!     count the interactions, partition the energy among the atoms,
!     and print a message if the energy of the interaction is large
!
               if (doanal) then
                  if (e*facts .ne. 0.0d0) then
                     ner = ner + 1
                     aer(i) = aer(i) + 0.5d0*e*facts
                     aer(kbis) = aer(kbis) + 0.5d0*e*facts
                  end if
                  huge = (e*facts .gt. 20.0d0)
                  if ((debug.and.e*facts.ne.0.0d0)&
                  &.or. (verbose.and.huge)) then
                     if (header) then
                        header = .false.
                        write (iout,20)
20                      format (/,' Individual Pauli Repulsion',&
                        &' Interactions :',&
                        &//,' Type',14x,'Atom Names',&
                        &15x,'Distance',8x,'Energy',/)
                     end if
                     write (iout,30)  iglob,name(iglob),kglob,&
                     &name(kglob),r,e*facts
30                   format (' Repuls',4x,2(i7,'-',a3),&
                     &9x,f10.4,2x,f12.4)
                  end if
               end if
               if (.not.dograd) cycle
!
!     additional intermediates involving moments and distance
!
               dirx = diy*zr - diz*yr
               diry = diz*xr - dix*zr
               dirz = dix*yr - diy*xr
               dkrx = dky*zr - dkz*yr
               dkry = dkz*xr - dkx*zr
               dkrz = dkx*yr - dky*xr
               dikx = diy*dkz - diz*dky
               diky = diz*dkx - dix*dkz
               dikz = dix*dky - diy*dkx
               qirx = qiz*yr - qiy*zr
               qiry = qix*zr - qiz*xr
               qirz = qiy*xr - qix*yr
               qkrx = qkz*yr - qky*zr
               qkry = qkx*zr - qkz*xr
               qkrz = qky*xr - qkx*yr
               qikx = qky*qiz - qkz*qiy
               qiky = qkz*qix - qkx*qiz
               qikz = qkx*qiy - qky*qix
               qixk = qixx*qkx + qixy*qky + qixz*qkz
               qiyk = qixy*qkx + qiyy*qky + qiyz*qkz
               qizk = qixz*qkx + qiyz*qky + qizz*qkz
               qkxi = qkxx*qix + qkxy*qiy + qkxz*qiz
               qkyi = qkxy*qix + qkyy*qiy + qkyz*qiz
               qkzi = qkxz*qix + qkyz*qiy + qkzz*qiz
               qikrx = qizk*yr - qiyk*zr
               qikry = qixk*zr - qizk*xr
               qikrz = qiyk*xr - qixk*yr
               qkirx = qkzi*yr - qkyi*zr
               qkiry = qkxi*zr - qkzi*xr
               qkirz = qkyi*xr - qkxi*yr
               diqkx = dix*qkxx + diy*qkxy + diz*qkxz
               diqky = dix*qkxy + diy*qkyy + diz*qkyz
               diqkz = dix*qkxz + diy*qkyz + diz*qkzz
               dkqix = dkx*qixx + dky*qixy + dkz*qixz
               dkqiy = dkx*qixy + dky*qiyy + dkz*qiyz
               dkqiz = dkx*qixz + dky*qiyz + dkz*qizz
               diqkrx = diqkz*yr - diqky*zr
               diqkry = diqkx*zr - diqkz*xr
               diqkrz = diqky*xr - diqkx*yr
               dkqirx = dkqiz*yr - dkqiy*zr
               dkqiry = dkqix*zr - dkqiz*xr
               dkqirz = dkqiy*xr - dkqix*yr
               dqikx = diy*qkz - diz*qky + dky*qiz - dkz*qiy&
               &- 2.0d0*(qixy*qkxz+qiyy*qkyz+qiyz*qkzz&
               &-qixz*qkxy-qiyz*qkyy-qizz*qkyz)
               dqiky = diz*qkx - dix*qkz + dkz*qix - dkx*qiz&
               &- 2.0d0*(qixz*qkxx+qiyz*qkxy+qizz*qkxz&
               &-qixx*qkxz-qixy*qkyz-qixz*qkzz)
               dqikz = dix*qky - diy*qkx + dkx*qiy - dky*qix&
               &- 2.0d0*(qixx*qkxy+qixy*qkyy+qixz*qkyz&
               &-qixy*qkxx-qiyy*qkxy-qiyz*qkxz)
!
!     calculate intermediate terms for force and torque
!
               de = term1*dmpik(3) + term2*dmpik(5)&
               &+ term3*dmpik(7) + term4*dmpik(9)&
               &+ term5*dmpik(11)

               term1 = -valk*dmpik(3) + dkr*dmpik(5)&
               &- qkr*dmpik(7)
               term2 = vali*dmpik(3) + dir*dmpik(5)&
               &+ qir*dmpik(7)
               term3 = 2.0d0 * dmpik(5)
               term4 = 2.0d0 * (-valk*dmpik(5) + dkr*dmpik(7)&
               &- qkr*dmpik(9))
               term5 = 2.0d0 * (-vali*dmpik(5) - dir*dmpik(7)&
               &- qir*dmpik(9))
               term6 = 4.0d0 * dmpik(7)
!
!     compute the force components for this interaction
!
               frcx = de*xr + term1*dix + term2*dkx&
               &+ term3*(diqkx-dkqix) + term4*qix&
               &+ term5*qkx + term6*(qixk+qkxi)
               frcy = de*yr + term1*diy + term2*dky&
               &+ term3*(diqky-dkqiy) + term4*qiy&
               &+ term5*qky + term6*(qiyk+qkyi)
               frcz = de*zr + term1*diz + term2*dkz&
               &+ term3*(diqkz-dkqiz) + term4*qiz&
               &+ term5*qkz + term6*(qizk+qkzi)
               frcx = frcx*rr1 + eterm*rr3*xr
               frcy = frcy*rr1 + eterm*rr3*yr
               frcz = frcz*rr1 + eterm*rr3*zr
               frcx = sizik * frcx
               frcy = sizik * frcy
               frcz = sizik * frcz
!
!     compute the torque components for this interaction
!
               ttri(1) = -dmpik(3)*dikx + term1*dirx&
               &+ term3*(dqikx+dkqirx)&
               &- term4*qirx - term6*(qikrx+qikx)
               ttri(2) = -dmpik(3)*diky + term1*diry&
               &+ term3*(dqiky+dkqiry)&
               &- term4*qiry - term6*(qikry+qiky)
               ttri(3) = -dmpik(3)*dikz + term1*dirz&
               &+ term3*(dqikz+dkqirz)&
               &- term4*qirz - term6*(qikrz+qikz)
               ttrk(1) = dmpik(3)*dikx + term2*dkrx&
               &- term3*(dqikx+diqkrx)&
               &- term5*qkrx - term6*(qkirx-qikx)
               ttrk(2) = dmpik(3)*diky + term2*dkry&
               &- term3*(dqiky+diqkry)&
               &- term5*qkry - term6*(qkiry-qiky)
               ttrk(3) = dmpik(3)*dikz + term2*dkrz&
               &- term3*(dqikz+diqkrz)&
               &- term5*qkrz - term6*(qkirz-qikz)
               ttri(1) = sizik * ttri(1) * rr1
               ttri(2) = sizik * ttri(2) * rr1
               ttri(3) = sizik * ttri(3) * rr1
               ttrk(1) = sizik * ttrk(1) * rr1
               ttrk(2) = sizik * ttrk(2) * rr1
               ttrk(3) = sizik * ttrk(3) * rr1
!
!     scale the forces based on the group membership
!
               if (use_group) then
                  frcx = fgrp * frcx
                  frcy = fgrp * frcy
                  frcz = fgrp * frcz
                  do j = 1, 3
                     ttri(j) = fgrp * ttri(j)
                     ttrk(j) = fgrp * ttrk(j)
                  end do
               end if
!
!     get the force via soft core lambda scaling
!
               if (mutik) then
                  dsoft = soft * (rr1-r/term)
                  dsoft = dsoft * rr1 * e0
                  frcx = frcx*soft - dsoft*xr
                  frcy = frcy*soft - dsoft*yr
                  frcz = frcz*soft - dsoft*zr
                  do j = 1, 3
                     ttri(j) = ttri(j) * soft
                     ttrk(j) = ttrk(j) * soft
                  end do
                  if (use_lambdadyn) then
                    delambdavtemp = e0*r/sqrt(term)*(1+vlambda/(2d0*term))
                  end if
               end if
!
!     apply the taper near the cutoff distance
!
               if (r2 .gt. cut2) then
                  frcx = frcx*taper - dtaper*xr
                  frcy = frcy*taper - dtaper*yr
                  frcz = frcz*taper - dtaper*zr
                  do j = 1, 3
                     ttri(j) = ttri(j) * taper
                     ttrk(j) = ttrk(j) * taper
                  end do
                  if (use_lambdadyn .and. mutik)&
                  &delambdavtemp = delambdavtemp*taper
               end if
!
!     apply the short or long range switch
!
               frcx = frcx*facts - factds*e*xr/r
               frcy = frcy*facts - factds*e*yr/r
               frcz = frcz*facts - factds*e*zr/r
               do j = 1, 3
                  ttri(j) = ttri(j) * facts
                  ttrk(j) = ttrk(j) * facts
               end do

               if (use_lambdadyn .and. mutik) then
                  delambdavtemp = facts*delambdavtemp
                  if (shortrange) then
                     delambdavsave = delambdavsave + delambdavtemp
                  else
                     delambdav = delambdav + delambdavtemp
                  end if
               end if
!
!     increment force-based gradient and torque on first site
!
               der(1,i) = der(1,i) + frcx
               der(2,i) = der(2,i) + frcy
               der(3,i) = der(3,i) + frcz
               ter(1,i) = ter(1,i) + ttri(1)
               ter(2,i) = ter(2,i) + ttri(2)
               ter(3,i) = ter(3,i) + ttri(3)
!
!     increment force-based gradient and torque on second site
!
               der(1,kbis) = der(1,kbis) - frcx
               der(2,kbis) = der(2,kbis) - frcy
               der(3,kbis) = der(3,kbis) - frcz
               ter(1,kbis) = ter(1,kbis) + ttrk(1)
               ter(2,kbis) = ter(2,kbis) + ttrk(2)
               ter(3,kbis) = ter(3,kbis) + ttrk(3)
!
!     increment the virial due to pairwise Cartesian forces
!
               vxx = -xr * frcx
               vxy = -0.5d0 * (yr*frcx+xr*frcy)
               vxz = -0.5d0 * (zr*frcx+xr*frcz)
               vyy = -yr * frcy
               vyz = -0.5d0 * (zr*frcy+yr*frcz)
               vzz = -zr * frcz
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
         rscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         rscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         rscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         rscale(i15(j,iglob)) = 1.0d0
      end do
   end do
!
!     resolve the torques into forces and increment the virial
!
   if (dograd) then
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      if (i.gt.nbloc.or.i.le.0) cycle
      call torque (iipole,ter(1,i),fix,fiy,fiz,der)
      iz = zaxis(iipole)
      ix = xaxis(iipole)
      iy = abs(yaxis(iipole))
      if (iz .eq. 0)  iz = iglob
      if (ix .eq. 0)  ix = iglob
      if (iy .eq. 0)  iy = iglob
      xiz = x(iz) - x(iglob)
      yiz = y(iz) - y(iglob)
      ziz = z(iz) - z(iglob)
      xix = x(ix) - x(iglob)
      yix = y(ix) - y(iglob)
      zix = z(ix) - z(iglob)
      xiy = x(iy) - x(iglob)
      yiy = y(iy) - y(iglob)
      ziy = z(iy) - z(iglob)
      vxx = xix*fix(1) + xiy*fiy(1) + xiz*fiz(1)
      vxy = 0.5d0 * (yix*fix(1) + yiy*fiy(1) + yiz*fiz(1)&
      &+ xix*fix(2) + xiy*fiy(2) + xiz*fiz(2))
      vxz = 0.5d0 * (zix*fix(1) + ziy*fiy(1) + ziz*fiz(1)&
      &+ xix*fix(3) + xiy*fiy(3) + xiz*fiz(3))
      vyy = yix*fix(2) + yiy*fiy(2) + yiz*fiz(2)
      vyz = 0.5d0 * (zix*fix(2) + ziy*fiy(2) + ziz*fiz(2)&
      &+ yix*fix(3) + yiy*fiy(3) + yiz*fiz(3))
      vzz = zix*fix(3) + ziy*fiy(3) + ziz*fiz(3)
      vir(1,1) = vir(1,1) + vxx
      vir(2,1) = vir(2,1) + vxy
      vir(3,1) = vir(3,1) + vxz
      vir(1,2) = vir(1,2) + vxy
      vir(2,2) = vir(2,2) + vyy
      vir(3,2) = vir(3,2) + vyz
      vir(1,3) = vir(1,3) + vxz
      vir(2,3) = vir(2,3) + vyz
      vir(3,3) = vir(3,3) + vzz
   end do
   deallocate (ter)
   end if
!
!     perform deallocation of some local arrays
!
   return
end
