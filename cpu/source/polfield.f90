!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  polfield.f90  --  permanent field and reciprocal T products ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the permanent electric field at the polarizable sites (direct and
!     reciprocal space parts) and the reciprocal space part of the T
!     products, for the polarization solvers (induce.f90, TCG)
!
!> @file polfield.f90
!> @brief Permanent electric field at the polarizable sites and reciprocal
!> space part of the induced dipole field, for the polarization solvers.
!
!> @brief Real space (Ewald) part of the permanent electric field at the
!> polarizable sites, as "d" and "p" fields.
!>
!> Loops over the electrostatic neighbor list (shortelst with the short
!> range split use_polarshortreal), with the d and p exclusion scalings,
!> Thole or charge penetration damping. The "p" field is the one used to
!> compute the energy with the AMOEBA force field. With lambda dynamics,
!> the derivative of the field with respect to elambda is accumulated in
!> deflambda. The self field and the reciprocal part are not included.
!> @param[in] nrhs number of right hand sides (2: d and p fields)
!> @param[in,out] ef permanent field, (3,nrhs,npolebloc), incremented:
!>                   column 1 is the d field, column 2 the p field
!> @ingroup polarization
subroutine efld0_direct(nrhs,ef)
   use atmlst
   use atoms
   use bound
   use chgpen
   use couple
   use cutoff
   use domdec
   use ewald
   use inform
   use iounit
   use math
   use mpole
   use mutant
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   use mpi
   implicit none
   integer i,iglob,kglob,nrhs,ipoleloc,nnelst
   real*8  ef(3,nrhs,npolebloc)
   integer ii, j, k, kkk, iipole, kkpole,kbis
   real*8 xr,yr,zr
   real*8 r,r2,rr1,rr2
   real*8 rr3,rr5,rr7
   real*8 rr3i,rr5i,rr7i
   real*8 rr3k,rr5k,rr7k
   real*8 ci,dix,diy,diz
   real*8 qixx,qiyy,qizz
   real*8 qixy,qixz,qiyz
   real*8 ck,dkx,dky,dkz
   real*8 qkxx,qkyy,qkzz
   real*8 qkxy,qkxz,qkyz
   real*8 dir,dkr
   real*8 qix,qiy,qiz,qir
   real*8 qkx,qky,qkz,qkr
   real*8 fid(3), fip(3)
   real*8 fkd(3), fkp(3)
   real*8 fidlambda(3), fiplambda(3)
   real*8 fkdlambda(3), fkplambda(3)
   real*8 cutoff2
   real*8 corei,corek
   real*8 vali,valk
   real*8 alphai,alphak
   real*8 dmp3,dmp5,dmp7
   real*8 dmpi(7),dmpk(7)
   real*8 dmpik(7),dmpe(7)
   real*8 scalek
   real*8, allocatable, save :: dscale(:)
   real*8, allocatable, save :: pscale(:)
   integer m, nk, it
   integer, allocatable :: kpole(:)
   real*8 ralpha, bn0, exp2a, aesq2, afac, pdi, damp, pgamma, expdamp
   real*8, allocatable :: rk(:,:), dmpek(:,:), dmpikk(:,:)
   logical shortrange
   character*11 mode
!
1000 format(' Warning, system moved too much since last neighbor list&
   &  update, try lowering nlupdate')
!
   if (deb_Path) write(iout,*), 'efld0_direct '
!
   shortrange = use_polarshortreal
   if (shortrange) then
      mode = 'SHORTEWALD'
   else
      mode = 'EWALD'
   endif
!
   call switch (mode)
   cutoff2 = cut2
!
   if (shortrange) then
      m = size(shortelst,1)
   else
      m = size(elst,1)
   end if
   allocate (kpole(m), rk(4,m), dmpek(3,m), dmpikk(3,m))
   aesq2 = 2.0d0 * aewald**2
   afac = 0.0d0
   if (aewald .gt. 0.0d0) afac = 1.0d0 / (sqrtpi*aewald)
   call scale_setup(dscale,n)
   call scale_setup(pscale,n)

!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      ipoleloc = poleloc(iipole)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      ci  = rpole(1,iipole)
      dix = rpole(2,iipole)
      diy = rpole(3,iipole)
      diz = rpole(4,iipole)
      qixx = rpole(5,iipole)
      qixy = rpole(6,iipole)
      qixz = rpole(7,iipole)
      qiyy = rpole(9,iipole)
      qiyz = rpole(10,iipole)
      qizz = rpole(13,iipole)
      if (use_chgpen) then
         corei = pcore(iipole)
         vali = pval(iipole)
         alphai = palpha(iipole)
      end if
!
!     set exclusion coefficients for connected atoms
!
      if (dpequal) then
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = p2scale
            do k = 1, np11(iglob)
               if (i12(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i12(j,iglob)) = p2iscale
            end do
            dscale(i12(j,iglob)) = pscale(i12(j,iglob))
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
            dscale(i13(j,iglob)) = pscale(i13(j,iglob))
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
            dscale(i14(j,iglob)) = pscale(i14(j,iglob))
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
            dscale(i15(j,iglob)) = pscale(i15(j,iglob))
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = p2scale
            do k = 1, np11(iglob)
               if (i12(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i12(j,iglob)) = p2iscale
            end do
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
         end do
         do j = 1, np11(iglob)
            dscale(ip11(j,iglob)) = d1scale
         end do
         do j = 1, np12(iglob)
            dscale(ip12(j,iglob)) = d2scale
         end do
         do j = 1, np13(iglob)
            dscale(ip13(j,iglob)) = d3scale
         end do
         do j = 1, np14(iglob)
            dscale(ip14(j,iglob)) = d4scale
         end do
      end if
!
      if (shortrange) then
         nnelst = nshortelst(ii)
      else
         nnelst = nelst(ii)
      end if
!
!     neighbours within the cutoff
!
      nk = 0
      do kkk = 1, nnelst
         if (shortrange) then
            kkpole = shortelst(kkk,ii)
         else
            kkpole = elst(kkk,ii)
         end if
         kbis = poleloc(kkpole)
         kglob = ipole(kkpole)
         if ((kbis.le.0).or.(kbis.gt.npolebloc)) cycle
         xr = x(kglob) - x(iglob)
         yr = y(kglob) - y(iglob)
         zr = z(kglob) - z(iglob)
         if (use_bounds)  call image (xr,yr,zr)
         r2 = xr*xr + yr* yr + zr*zr
         if (r2.le.cutoff2) then
            nk = nk + 1
            kpole(nk) = kkpole
            rk(1,nk) = xr
            rk(2,nk) = yr
            rk(3,nk) = zr
            rk(4,nk) = r2
         end if
      end do
!
!     Ewald (as dampewald) and Thole (as damptholed) damping factors,
!     in a separate loop so that erfc and exp vectorize
!
      if (use_thole) then
         pdi = pdamp(iipole)
         it = jpolar(iglob)
         do m = 1, nk
            kkpole = kpole(m)
            r2 = rk(4,m)
            r = sqrt(r2)
            ralpha = aewald * r
            bn0 = erfc(ralpha) / r
            exp2a = afac * exp(-ralpha**2)
            dmpek(1,m) = (bn0 + aesq2*exp2a) / r2
            dmpek(2,m) = (3.0d0*dmpek(1,m) + aesq2**2*exp2a) / r2
            dmpek(3,m) = (5.0d0*dmpek(2,m) + aesq2**3*exp2a) / r2
            dmpikk(:,m) = 1.0d0
            damp = pdi * pdamp(kkpole)
            if (use_tholed) then
               pgamma = thdval(it,jpolar(ipole(kkpole)))
               if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                  damp = pgamma * (r/damp)**(1.5d0)
                  if (damp .lt. 50.0d0) then
                     expdamp = exp(-damp)
                     dmpikk(1,m) = 1.0d0 - expdamp
                     dmpikk(2,m) = 1.0d0 - expdamp*(1.0d0+0.5d0*damp)
                     dmpikk(3,m) = 1.0d0 - expdamp*(1.0d0+0.65d0*damp&
                     &+0.15d0*damp*damp)
                  end if
               end if
            else
               pgamma = thlval(it,jpolar(ipole(kkpole)))
               if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                  damp = pgamma * (r/damp)**3
                  if (damp .lt. 50.0d0) then
                     expdamp = exp(-damp)
                     dmpikk(1,m) = 1.0d0 - expdamp
                     dmpikk(2,m) = 1.0d0 - expdamp*(1.0d0+damp)
                     dmpikk(3,m) = 1.0d0 - expdamp*(1.0d0+damp&
                     &+0.6d0*damp*damp)
                  end if
               end if
            end if
         end do
      end if
!
      do m = 1, nk
         kkpole = kpole(m)
         kbis = poleloc(kkpole)
         kglob = ipole(kkpole)
         xr = rk(1,m)
         yr = rk(2,m)
         zr = rk(3,m)
         r2 = rk(4,m)
         r = sqrt(r2)
         rr1 = 1.0d0 / r
         rr2 = rr1 * rr1
         rr3 = rr2 * rr1
         rr5 = 3.0d0 * rr2 * rr3
         rr7 = 5.0d0 * rr2 * rr5
         ck   = rpole(1,kkpole)
         dkx  = rpole(2,kkpole)
         dky  = rpole(3,kkpole)
         dkz  = rpole(4,kkpole)
         qkxx = rpole(5,kkpole)
         qkxy = rpole(6,kkpole)
         qkxz = rpole(7,kkpole)
         qkyy = rpole(9,kkpole)
         qkyz = rpole(10,kkpole)
         qkzz = rpole(13,kkpole)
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
!
!     find the field components for Thole polarization damping
!
         if (use_thole) then
            dmpe(3) = dmpek(1,m)
            dmpe(5) = dmpek(2,m)
            dmpe(7) = dmpek(3,m)
            dmpik(3) = dmpikk(1,m)
            dmpik(5) = dmpikk(2,m)
            dmpik(7) = dmpikk(3,m)
            scalek = dscale(kglob)
            dmp3 = dmpe(3) - (1.0d0-scalek*dmpik(3))*rr3
            dmp5 = dmpe(5) - (1.0d0-scalek*dmpik(5))*rr5
            dmp7 = dmpe(7) - (1.0d0-scalek*dmpik(7))*rr7
            fid(1) = -xr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkx + 2.0d0*dmp5*qkx
            fid(2) = -yr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dky + 2.0d0*dmp5*qky
            fid(3) = -zr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkz + 2.0d0*dmp5*qkz
            fkd(1) = xr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*dix - 2.0d0*dmp5*qix
            fkd(2) = yr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diy - 2.0d0*dmp5*qiy
            fkd(3) = zr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diz - 2.0d0*dmp5*qiz
            scalek = pscale(kglob)
            dmp3 = dmpe(3) - (1.0d0-scalek*dmpik(3))*rr3
            dmp5 = dmpe(5) - (1.0d0-scalek*dmpik(5))*rr5
            dmp7 = dmpe(7) - (1.0d0-scalek*dmpik(7))*rr7
            fip(1) = -xr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkx + 2.0d0*dmp5*qkx
            fip(2) = -yr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dky + 2.0d0*dmp5*qky
            fip(3) = -zr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkz + 2.0d0*dmp5*qkz
            fkp(1) = xr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*dix - 2.0d0*dmp5*qix
            fkp(2) = yr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diy - 2.0d0*dmp5*qiy
            fkp(3) = zr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diz - 2.0d0*dmp5*qiz
!
!     find the field components for charge penetration damping
!
         else if (use_chgpen) then
            call dampewald (7,r,r2,1.0d0,dmpe)
            corek = pcore(kkpole)
            valk = pval(kkpole)
            alphak = palpha(kkpole)
            call dampdir (r,alphai,alphak,dmpi,dmpk)
            scalek = dscale(kglob)
            rr3i = dmpe(3) - (1.0d0-scalek*dmpi(3))*rr3
            rr5i = dmpe(5) - (1.0d0-scalek*dmpi(5))*rr5
            rr7i = dmpe(7) - (1.0d0-scalek*dmpi(7))*rr7
            rr3k = dmpe(3) - (1.0d0-scalek*dmpk(3))*rr3
            rr5k = dmpe(5) - (1.0d0-scalek*dmpk(5))*rr5
            rr7k = dmpe(7) - (1.0d0-scalek*dmpk(7))*rr7
            rr3 = dmpe(3) - (1.0d0-scalek)*rr3
            fid(1) = -xr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dkx + 2.0d0*rr5k*qkx
            fid(2) = -yr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dky + 2.0d0*rr5k*qky
            fid(3) = -zr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dkz + 2.0d0*rr5k*qkz
            fkd(1) = xr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*dix - 2.0d0*rr5i*qix
            fkd(2) = yr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*diy - 2.0d0*rr5i*qiy
            fkd(3) = zr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*diz - 2.0d0*rr5i*qiz
            scalek = pscale(kglob)
            rr3 = rr2 * rr1
            rr3i = dmpe(3) - (1.0d0-scalek*dmpi(3))*rr3
            rr5i = dmpe(5) - (1.0d0-scalek*dmpi(5))*rr5
            rr7i = dmpe(7) - (1.0d0-scalek*dmpi(7))*rr7
            rr3k = dmpe(3) - (1.0d0-scalek*dmpk(3))*rr3
            rr5k = dmpe(5) - (1.0d0-scalek*dmpk(5))*rr5
            rr7k = dmpe(7) - (1.0d0-scalek*dmpk(7))*rr7
            rr3 = dmpe(3) - (1.0d0-scalek)*rr3
            fip(1) = -xr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dkx + 2.0d0*rr5k*qkx
            fip(2) = -yr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dky + 2.0d0*rr5k*qky
            fip(3) = -zr*(rr3*corek + rr3k*valk&
            &- rr5k*dkr + rr7k*qkr)&
            &- rr3k*dkz + 2.0d0*rr5k*qkz
            fkp(1) = xr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*dix - 2.0d0*rr5i*qix
            fkp(2) = yr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*diy - 2.0d0*rr5i*qiy
            fkp(3) = zr*(rr3*corei + rr3i*vali&
            &+ rr5i*dir + rr7i*qir)&
            &- rr3i*diz - 2.0d0*rr5i*qiz
         end if
!
!     derivative of the direct field with respect to elambda (lambda
!     dynamics): the field of a mutated site is elambda times its value
!     at elambda = 1, with Thole or charge penetration damping
!
         if ((use_lambdadyn).and.(elambda.gt.0)) then
            fidlambda = 0d0
            fiplambda = 0d0
            fkdlambda = 0d0
            fkplambda = 0d0
!
!     get contribution of derivatives of the multipoles
!
            if (mut(kglob)) then
               fidlambda = fidlambda + fid/elambda
               fiplambda = fiplambda + fip/elambda
            end if
            if (mut(iglob)) then
               fkdlambda = fkdlambda + fkd/elambda
               fkplambda = fkplambda + fkp/elambda
            end if
!
!     increment the derivative of the field at each site due to this interaction
!
            do j = 1, 3
               deflambda(j,1,ipoleloc) = deflambda(j,1,ipoleloc)&
               &+ fidlambda(j)
               deflambda(j,1,kbis) = deflambda(j,1,kbis)&
               &+ fkdlambda(j)
               deflambda(j,2,ipoleloc) = deflambda(j,2,ipoleloc)&
               &+ fiplambda(j)
               deflambda(j,2,kbis) = deflambda(j,2,kbis)&
               &+ fkplambda(j)
            end do
         end if
!
!     increment the field at each site due to this interaction
!
         do j = 1, 3
            ef(j,1,ipoleloc) = ef(j,1,ipoleloc) + fid(j)
            ef(j,1,kbis) = ef(j,1,kbis) + fkd(j)
            ef(j,2,ipoleloc) = ef(j,2,ipoleloc) + fip(j)
            ef(j,2,kbis) = ef(j,2,kbis) + fkp(j)
         end do
      end do
!
!     reset exclusion coefficients for connected atoms
!
      if (dpequal) then
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
            dscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
            dscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
            dscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
            dscale(i15(j,iglob)) = 1.0d0
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
         end do
         do j = 1, np11(iglob)
            dscale(ip11(j,iglob)) = 1.0d0
         end do
         do j = 1, np12(iglob)
            dscale(ip12(j,iglob)) = 1.0d0
         end do
         do j = 1, np13(iglob)
            dscale(ip13(j,iglob)) = 1.0d0
         end do
         do j = 1, np14(iglob)
            dscale(ip14(j,iglob)) = 1.0d0
         end do
      end if
   end do
!
   deallocate (kpole, rk, dmpek, dmpikk)
   return
end
!
!
!> @brief Reciprocal space (PME) potential and its derivatives due to the
!> permanent multipoles, from which the reciprocal field is obtained.
!>
!> Spreads the fractional multipoles on the PME grid, adds the ghost
!> planes of the neighbouring processes, does the forward FFT, the
!> convolution, the backward FFT, and interpolates the potential at the
!> reciprocal sites (fphirec, cphirec). Collective over the processes of
!> the reciprocal space communicator. Returns at once if aewald is zero.
!> @param[out] cphi Cartesian potential and derivatives (10 per site),
!>                  set for the local sites when the reciprocal sites are
!>                  not on separate PME cores
!> @ingroup polarization
subroutine efld0_recip(cphi)
   use atmlst
   use bound
   use boxes
   use domdec
   use ewald
   use fft
   use inform
   use iounit
   use math
   use mpole
   use pme
   use potent
   use timestat
   use mpi
   implicit none
   integer ierr
   integer status(MPI_STATUS_SIZE),tag
   integer i,j,k,iglob,iipole,iloc
   integer k1,k2,k3
   integer m1,m2,m3
   integer nf1,nf2,nf3
   real*8 r1,r2,r3
   real*8 h1,h2,h3
   real*8 volterm,denom
   real*8 hsq,expterm
   real*8 term,pterm
   real*8 cmp(10),fmp(10),cphi(10,*)
   integer nprocloc,commloc,rankloc
!
   if (deb_Path) write(iout,*), 'efld0_recip '
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     return if the Ewald coefficient is zero
!
   if (aewald .lt. 1.0d-6)  return

!
!     zero out the PME charge grid
   qgridin_2d = 0d0
   qfac_2d = 0d0
!
!     fill the pme grid, loop over the multipoles sites
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      cmp(1) = rpole(1,iipole)
      cmp(2) = rpole(2,iipole)
      cmp(3) = rpole(3,iipole)
      cmp(4) = rpole(4,iipole)
      cmp(5) = rpole(5,iipole)
      cmp(6) = rpole(9,iipole)
      cmp(7) = rpole(13,iipole)
      cmp(8) = 2.0d0 * rpole(6,iipole)
      cmp(9) = 2.0d0 * rpole(7,iipole)
      cmp(10) = 2.0d0 * rpole(10,iipole)
!
!     compute B-spline coefficients
!
      call bspline_fill_site(iglob,i)
!
!     convert Cartesian multipoles to fractional coordinates
!
      call cmp_to_fmp_site(cmp,fmp)
!
!     assign PME grid
!
      call grid_mpole_site(iglob,i,fmp)
   end do
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
!
!     Perform 3-D FFT forward transform
!
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     make the scalar summation over reciprocal lattice
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      qfac_2d(1,1,1) = 0.0d0
   end if
   pterm = (pi/aewald)**2
   volterm = pi * volbox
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
            if ((term .gt. -50.0d0)) then
               denom = volterm*hsq*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
               expterm = exp(term) / denom
               if (.not. use_bounds) then
                  expterm = expterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
               else if (octahedron) then
                  if (mod(m1+m2+m3,2) .ne. 0)  expterm = 0.0d0
               end if
               qfac_2d(k1-istart2(rankloc+1)+1,k2-jstart2(rankloc+1)+1,&
               &k3-kstart2(rankloc+1)+1) = expterm
            end if
10          continue
         end do
      end do
   end do
!
!     account for the zeroth grid point for a finite system
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      if (.not. use_bounds) then
         expterm = 0.5d0 * pi / xbox
         qfac_2d(1,1,1) = expterm
      end if
   end if
!
!     complete the transformation of the charge grid
!
   do k = 1, ksize2(rankloc+1)
      do j = 1, jsize2(rankloc+1)
         do i = 1, isize2(rankloc+1)
            term = qfac_2d(i,j,k)
            qgridout_2d(1,i,j,k) = term*qgridout_2d(1,i,j,k)
            qgridout_2d(2,i,j,k) = term*qgridout_2d(2,i,j,k)
         end do
      end do
   end do
!
!     perform 3-D FFT backward transform
!
   call fft2d_backmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgridin_2d)
!
!     get field
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      iloc = poleloc(iipole)
      call fphi_mpole_site(iglob,i)
      call fphi_to_cphi_site(fphirec(1,i),cphirec(1,i))
      if (.not.(use_pmecore).and.(repart(iglob).eq.rankloc)) then
         call amove(10,cphirec(1,i),cphi(1,iloc))
      end if
   end do
!
   return
end
!
!> @brief Reciprocal space (PME) electric field of the current induced
!> dipoles at the reciprocal sites.
!>
!> Spreads both dipole sets on the grid (grid_uind_site), adds the ghost
!> planes, convolutes through forward and backward FFTs and interpolates
!> the field. Collective over the processes of the reciprocal space
!> communicator. Returns at once if aewald is zero.
!> @param[in] mu induced dipoles of the local sites, (3,nrhs,*)
!> @param[in] murec induced dipoles of the reciprocal sites, (3,nrhs,*),
!>                  used for the sites not owned by this process
!> @param[in] nrhs number of right hand sides (two are used)
!> @param[out] dipfield field at the local sites owned by this process,
!>                      (3,nrhs,*)
!> @param[out] dipfieldbis field at the other reciprocal sites,
!>                         (3,nrhs,*), indexed by reciprocal site
!> @param[in] dosave also return the potential and its derivatives
!> @param[out] fphivec fractional potential and derivatives at the
!>                     reciprocal sites, (20,2,*), if dosave
!> @ingroup polarization
subroutine tmatxbrecip_core(mu,murec,nrhs,dipfield,dipfieldbis,dosave,&
&fphivec)
   use atmlst
   use boxes
   use domdec
   use ewald
   use fft
   use inform
   use iounit
   use math
   use mpole
   use pme
   use potent
   use mpi
   implicit none
   integer ierr,iglob
   integer status(MPI_STATUS_SIZE),tag
   integer nrhs,iipole
   integer i,j,k,iloc
   real*8 fuind(3),fuinp(3)
   real*8 term
   real*8 a(3,3)
   real*8 fdip_phi1(20), fdip_phi2(20), fdip_sum_phi(20)
   real*8 dipfield(3,nrhs,*),dipfieldbis(3,nrhs,*)
   real*8 mu(3,nrhs,*),murec(3,nrhs,*)
   logical dosave
   real*8 fphivec(20,2,*)
   integer nprocloc,commloc,rankloc
!
   if (deb_Path) write(iout,*), 'tmatxbrecip '
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     return if the Ewald coefficient is zero
!
   if (aewald .lt. 1.0d-6)  return

!
!     zero out the PME charge grid
   qgrid2in_2d = 0d0
!
!     fill the pme grid, loop over the induced dipoles sites
!
   do j = 1, 3
      a(1,j) = dble(nfft1) * recip(j,1)
      a(2,j) = dble(nfft2) * recip(j,2)
      a(3,j) = dble(nfft3) * recip(j,3)
   end do
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      iloc  = poleloc(iipole)
!
!       Convert cartesian dipoles to fractional coordinates
!
      if (repart(iglob).ne.rank) then
         do k = 1, 3
            fuind(k) = a(k,1)*murec(1,1,i) + a(k,2)*murec(2,1,i)&
            &+ a(k,3)*murec(3,1,i)
            fuinp(k) = a(k,1)*murec(1,2,i) + a(k,2)*murec(2,2,i)&
            &+ a(k,3)*murec(3,2,i)
         end do
      else
         do k = 1, 3
            fuind(k) = a(k,1)*mu(1,1,iloc) + a(k,2)*mu(2,1,iloc)&
            &+ a(k,3)*mu(3,1,iloc)
            fuinp(k) = a(k,1)*mu(1,2,iloc) + a(k,2)*mu(2,2,iloc)&
            &+ a(k,3)*mu(3,2,iloc)
         end do
      end if
!
!     assign PME grid
!
      call grid_uind_site(iglob,i,fuind,fuinp,qgrid2in_2d)
   end do
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgrid2in_2d)
!
!     Perform 3-D FFT forward transform
!
   call fft2d_frontmpi(qgrid2in_2d,qgrid2out_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     complete the transformation of the charge grid
!
   do k = 1, ksize2(rankloc+1)
      do j = 1, jsize2(rankloc+1)
         do i = 1, isize2(rankloc+1)
            term = qfac_2d(i,j,k)
            qgrid2out_2d(1,i,j,k) = term*qgrid2out_2d(1,i,j,k)
            qgrid2out_2d(2,i,j,k) = term*qgrid2out_2d(2,i,j,k)
         end do
      end do
   end do
!
!     perform 3-D FFT backward transform
!
   call fft2d_backmpi(qgrid2in_2d,qgrid2out_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgrid2in_2d)
!
!     get fields
!
   do i = 1, 3
      a(i,1) = dble(nfft1) * recip(i,1)
      a(i,2) = dble(nfft2) * recip(i,2)
      a(i,3) = dble(nfft3) * recip(i,3)
   end do

   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      iloc  = poleloc(iipole)
      if (dosave) then
         call tcg_fphi20(iglob,i,qgrid2in_2d,fphivec(:,:,i))
         fdip_phi1 = fphivec(:,1,i)
         fdip_phi2 = fphivec(:,2,i)
      else
         call fphi_uind_site(iglob,i,fdip_phi1,fdip_phi2,fdip_sum_phi)
      end if
      if (.not.(use_pmecore).and.(repart(iglob).eq.rankloc)) then
!
!     convert the dipole fields from fractional to Cartesian
!
         do k = 1, 3
            dipfield(k,1,iloc) = a(k,1)*fdip_phi1(2)&
            &+ a(k,2)*fdip_phi1(3)&
            &+ a(k,3)*fdip_phi1(4)
            dipfield(k,2,iloc) = a(k,1)*fdip_phi2(2)&
            &+ a(k,2)*fdip_phi2(3)&
            &+ a(k,3)*fdip_phi2(4)
         end do
      else
         do k = 1, 3
            dipfieldbis(k,1,i) = a(k,1)*fdip_phi1(2)&
            &+ a(k,2)*fdip_phi1(3)&
            &+ a(k,3)*fdip_phi1(4)
            dipfieldbis(k,2,i) = a(k,1)*fdip_phi2(2)&
            &+ a(k,2)*fdip_phi2(3)&
            &+ a(k,3)*fdip_phi2(4)
         end do
      end if
   end do
   return
end
