!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine epolar1_group  --  "group" polarization           ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file epolar1_group.f90
!> @brief Polarization energy and gradient of a subset of atoms in gas phase.
!
!> @brief Dipole polarization energy (epgroup), gradient (depgroup) and virial
!> (vir_group) of a subset of atoms in gas phase.
!>
!> Rotates the multipoles of the group atoms, computes their induced dipoles
!> (newinduce_group), the pairwise energy and forces (epreal1_group) and
!> communicates the forces (commforcesgroup). Called from switch_group.
!> @param[out] depcf charge flux part of the gradient, on the local and
!>                   neighbouring atoms (3,nbloc), zero without charge
!>                   flux
!> @ingroup freeenergy
subroutine epolar1_group (depcf)
   use action
   use atmlst
   use atoms
   use boxes
   use chgpot
   use deriv
   use domdec
   use energi
   use ewald
   use group
   use inform
   use iounit
   use math
   use mpole
   use polar
   use polpot
   use potent
   use virial
   use mpi
   implicit none
   real*8 depcf(3,*)
   integer i,iglob,iipole,iglobgroup
   real*8 a(3,3)
!
   if (deb_Path) write(iout,*), 'epolar1_group '
!
!
!     zero out the polarization energy and derivatives
!
   epgroup = 0.0d0
   vir_group = 0d0
   depcf(:,1:nbloc) = 0d0
   if (allocated(depgroup)) deallocate(depgroup)
   allocate (depgroup(3,natgroup))
   depgroup = 0d0
   if (allocated(uindgroup)) deallocate(uindgroup)
   allocate (uindgroup(3,npolegroup))
   if (allocated(uinpgroup)) deallocate(uinpgroup)
   allocate (uinpgroup(3,npolegroup))


!
   if (npolegroup .eq. 0)  return
!
!     rotates all the multipoles of the group
!
   do i = 1, npolegroup
      iglobgroup = ipolegroup(i)
      iglob = globglobgroup(iglobgroup)
      iipole = pollist(iglob)
      call rotmat (iipole,iglob,a)
      call rotsite (iipole,a)
   end do


   call newinduce_group
!
   call epreal1_group (depcf)
!
!     communicate the forces
!
   call commforcesgroup

   return
end

!     #################################################################
!     ##                                                             ##
!     ##  subroutine epreal1_group  --  group polarization derivs    ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Dipole polarization energy (epgroup), gradient (depgroup) and virial
!> (vir_group) of the atoms of the group, summed over the pairs whose first
!> site is local to this process.
!>
!> No cutoff and no periodic images. The pair terms are those of eprealc
!> without Ewald screening: Thole damping (with the AMOEBA+ direct damping
!> when use_tholed) or charge penetration damping (use_chgpen), with the
!> same exclusion scale factors, so that they are the derivatives of the
!> energy of epreal3_group for the dipoles of efld0_group and
!> tmatxb_group. The torques are resolved with torque_group. With charge
!> flux, the potential of the induced dipoles at the group sites is summed
!> over the processes and dcflux gives the charge flux gradient, on all
!> the atoms whose charges depend on the bonds and angles of the
!> process, in depcf.
!> @param[out] depcf charge flux part of the gradient, (3,nbloc),
!>                   incremented
!> @ingroup freeenergy
subroutine epreal1_group (depcf)
   use atmlst
   use atoms
   use bound
   use chgpen
   use chgpot
   use couple
   use cutoff
   use deriv
   use domdec
   use energi
   use group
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
   use virial
   use mpi
   implicit none
   real*8 depcf(3,*)
   integer i,j,k,iglob,kglob,ierr
   integer ii,kk,kkk,iipole,kkpole
   integer iipolegroup,iglobgroup,kglobgroup
   integer ilocgroup,klocgroup
   integer it,kt
   integer ix,iy,iz
   real*8 e,f,pgamma
   real*8 pdi
   real*8 damp,expdamp
   real*8 temp3,temp5,temp7
   real*8 sc3,sc5,sc7
   real*8 psc3,psc5,psc7
   real*8 dsc3,dsc5,dsc7
   real*8 usc3,usc5
   real*8 psr3,psr5,psr7
   real*8 dsr3,dsr5,dsr7
   real*8 usr3,usr5
   real*8 rr3core,rr5core
   real*8 rr3i,rr5i
   real*8 rr7i,rr9i
   real*8 rr3k,rr5k
   real*8 rr7k,rr9k
   real*8 rr5ik,rr7ik
   real*8 prr3,prr3i,prr5i,prr7i
   real*8 prr3k,prr5k,prr7k
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 r,r2,rr1,rr3
   real*8 rr5,rr7,rr9
   real*8 ci,dix,diy,diz
   real*8 qixx,qixy,qixz
   real*8 qiyy,qiyz,qizz
   real*8 uix,uiy,uiz
   real*8 uixp,uiyp,uizp
   real*8 ck,dkx,dky,dkz
   real*8 qkxx,qkxy,qkxz
   real*8 qkyy,qkyz,qkzz
   real*8 ukx,uky,ukz
   real*8 ukxp,ukyp,ukzp
   real*8 dir,uir,uirp
   real*8 dkr,ukr,ukrp
   real*8 qix,qiy,qiz,qir
   real*8 qkx,qky,qkz,qkr
   real*8 corei,corek
   real*8 vali,valk
   real*8 alphai,alphak
   real*8 tuir,tukr
   real*8 tixx,tiyy,tizz
   real*8 tixy,tixz,tiyz
   real*8 tkxx,tkyy,tkzz
   real*8 tkxy,tkxz,tkyz
   real*8 tix3,tiy3,tiz3
   real*8 tix5,tiy5,tiz5
   real*8 tkx3,tky3,tkz3
   real*8 tkx5,tky5,tkz5
   real*8 term1,term2,term3
   real*8 term4,term5
   real*8 term6,term7
   real*8 term1core
   real*8 term1i,term2i,term3i
   real*8 term4i,term5i,term6i
   real*8 term7i,term8i
   real*8 term1k,term2k,term3k
   real*8 term4k,term5k,term6k
   real*8 term7k,term8k
   real*8 depx,depy,depz
   real*8 frcx,frcy,frcz
   real*8 xix,yix,zix
   real*8 xiy,yiy,ziy
   real*8 xiz,yiz,ziz
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 rc3(3),rc5(3),rc7(3)
   real*8 prc3(3),prc5(3),prc7(3)
   real*8 drc3(3),drc5(3),drc7(3)
   real*8 urc3(3),urc5(3),tep(3)
   real*8 fix(3),fiy(3),fiz(3)
   real*8 dmp3,dmp5,dmp7
   real*8 scalek
   real*8 dmpi(9),dmpk(9)
   real*8 dmpik(9),dmpe(9)
   real*8 fip(3),fkp(3)
   real*8 poti,potk
   real*8, allocatable :: pscale(:)
   real*8, allocatable :: dscale(:)
   real*8, allocatable :: uscale(:)
   real*8, allocatable :: wscale(:)
   real*8, allocatable :: ufld(:,:)
   real*8, allocatable :: dufld(:,:)
   real*8, allocatable :: potn(:),pot(:)
   real*8, allocatable :: decfx(:),decfy(:),decfz(:)
!
   if (deb_Path) write(iout,*), 'epreal1_group '
!
!
!     perform dynamic allocation of some local arrays
!
   allocate (pscale(n))
   allocate (dscale(n))
   allocate (uscale(n))
   allocate (wscale(n))
   allocate (ufld(3,npolegroup))
   allocate (dufld(6,npolegroup))
!
!     set exclusion coefficients and arrays to store fields
!
   pscale = 1.0d0
   dscale = 1.0d0
   uscale = 1.0d0
   wscale = 1.0d0
   ufld = 0.0d0
   dufld = 0.0d0
   if (use_chgflx) then
      allocate (potn(n))
      potn = 0d0
   end if
!
!     set conversion factor
!
   f = 0.5d0 * electric / dielec
!
!     compute the dipole polarization gradient components
!
   do ii = 1, npolelocgroup
      iipolegroup = poleglobgroup(ii)
      iglobgroup = ipolegroup(iipolegroup)
      iglob = globglobgroup(iglobgroup)
      iipole = pollist(iglob)
      ilocgroup = locgroup(iglobgroup)
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      ci = rpole(1,iipole)
      dix = rpole(2,iipole)
      diy = rpole(3,iipole)
      diz = rpole(4,iipole)
      qixx = rpole(5,iipole)
      qixy = rpole(6,iipole)
      qixz = rpole(7,iipole)
      qiyy = rpole(9,iipole)
      qiyz = rpole(10,iipole)
      qizz = rpole(13,iipole)
      uix = uindgroup(1,iipolegroup)
      uiy = uindgroup(2,iipolegroup)
      uiz = uindgroup(3,iipolegroup)
      uixp = uinpgroup(1,iipolegroup)
      uiyp = uinpgroup(2,iipolegroup)
      uizp = uinpgroup(3,iipolegroup)
      if (use_thole) then
         pdi = pdamp(iipole)
      else if (use_chgpen) then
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
            wscale(i12(j,iglob)) = w2scale
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
            dscale(i13(j,iglob)) = pscale(i13(j,iglob))
            wscale(i13(j,iglob)) = w3scale
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
            dscale(i14(j,iglob)) = pscale(i14(j,iglob))
            wscale(i14(j,iglob)) = w4scale
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
            dscale(i15(j,iglob)) = pscale(i15(j,iglob))
            wscale(i15(j,iglob)) = w5scale
         end do
         do j = 1, np11(iglob)
            uscale(ip11(j,iglob)) = u1scale
         end do
         do j = 1, np12(iglob)
            uscale(ip12(j,iglob)) = u2scale
         end do
         do j = 1, np13(iglob)
            uscale(ip13(j,iglob)) = u3scale
         end do
         do j = 1, np14(iglob)
            uscale(ip14(j,iglob)) = u4scale
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = p2scale
            do k = 1, np11(iglob)
               if (i12(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i12(j,iglob)) = p2iscale
            end do
            wscale(i12(j,iglob)) = w2scale
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
            wscale(i13(j,iglob)) = w3scale
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
            wscale(i14(j,iglob)) = w4scale
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
            wscale(i15(j,iglob)) = w5scale
         end do
         do j = 1, np11(iglob)
            dscale(ip11(j,iglob)) = d1scale
            uscale(ip11(j,iglob)) = u1scale
         end do
         do j = 1, np12(iglob)
            dscale(ip12(j,iglob)) = d2scale
            uscale(ip12(j,iglob)) = u2scale
         end do
         do j = 1, np13(iglob)
            dscale(ip13(j,iglob)) = d3scale
            uscale(ip13(j,iglob)) = u3scale
         end do
         do j = 1, np14(iglob)
            dscale(ip14(j,iglob)) = d4scale
            uscale(ip14(j,iglob)) = u4scale
         end do
      end if
!
      do kkk = iipolegroup+1, npolegroup
         kglobgroup = ipolegroup(kkk)
         kglob = globglobgroup(kglobgroup)
         kkpole = pollist(kglob)
         kk = polelocgroup(kkk)
         klocgroup = locgroup(kglobgroup)
         xr = x(kglob) - xi
         yr = y(kglob) - yi
         zr = z(kglob) - zi
         r2 = xr*xr + yr*yr + zr*zr
         r = sqrt(r2)
         ck = rpole(1,kkpole)
         dkx = rpole(2,kkpole)
         dky = rpole(3,kkpole)
         dkz = rpole(4,kkpole)
         qkxx = rpole(5,kkpole)
         qkxy = rpole(6,kkpole)
         qkxz = rpole(7,kkpole)
         qkyy = rpole(9,kkpole)
         qkyz = rpole(10,kkpole)
         qkzz = rpole(13,kkpole)
         ukx = uindgroup(1,kkk)
         uky = uindgroup(2,kkk)
         ukz = uindgroup(3,kkk)
         ukxp = uinpgroup(1,kkk)
         ukyp = uinpgroup(2,kkk)
         ukzp = uinpgroup(3,kkk)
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
         uir = uix*xr + uiy*yr + uiz*zr
         uirp = uixp*xr + uiyp*yr + uizp*zr
         ukr = ukx*xr + uky*yr + ukz*zr
         ukrp = ukxp*xr + ukyp*yr + ukzp*zr
!
!     get reciprocal distance terms for this interaction
!
         rr1 = f / r
         rr3 = rr1 / r2
         rr5 = 3.0d0 * rr3 / r2
         rr7 = 5.0d0 * rr5 / r2
         rr9 = 7.0d0 * rr7 / r2
!
!     no Ewald screening: the "Ewald" terms are the bare ones
!
         dmpe(1) = rr1
         dmpe(3) = rr3
         dmpe(5) = rr5
         dmpe(7) = rr7
         dmpe(9) = rr9
!
!     apply Thole polarization damping to scale factors
!
         sc3 = 1.0d0
         sc5 = 1.0d0
         sc7 = 1.0d0
         do j = 1, 3
            rc3(j) = 0.0d0
            rc5(j) = 0.0d0
            rc7(j) = 0.0d0
         end do
!
!     apply Thole polarization damping to scale factors
!
         if (use_thole) then
            damp = pdi * pdamp(kkpole)
            it = jpolar(iglob)
            kt = jpolar(kglob)
            if (use_tholed) then
               pgamma = thdval(it,kt)
               if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                  damp = pgamma * (r/damp)**(1.5d0)
                  if (damp .lt. 50.0d0) then
                     expdamp = exp(-damp)
                     sc3 = 1.0d0 - expdamp
                     sc5 = 1.0d0 - expdamp*(1.0d0+0.5d0*damp)
                     sc7 = 1.0d0 - expdamp*(1.0d0+0.65d0*damp&
                     &+0.15d0*damp**2)
                     temp3 = 1.5d0 * damp * expdamp / r2
                     temp5 = 0.5d0 * (1.0d0+damp)
                     temp7 = 0.7d0 + 0.15d0*damp**2/temp5
                     rc3(1) = xr * temp3
                     rc3(2) = yr * temp3
                     rc3(3) = zr * temp3
                     rc5(1) = rc3(1) * temp5
                     rc5(2) = rc3(2) * temp5
                     rc5(3) = rc3(3) * temp5
                     rc7(1) = rc5(1) * temp7
                     rc7(2) = rc5(2) * temp7
                     rc7(3) = rc5(3) * temp7
                  end if
               end if
            else
               pgamma = thlval(it,kt)
               if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                  damp = pgamma * (r/damp)**3
                  if (damp .lt. 50.0d0) then
                     expdamp = exp(-damp)
                     sc3 = 1.0d0 - expdamp
                     sc5 = 1.0d0 - (1.0d0+damp)*expdamp
                     sc7 = 1.0d0 - (1.0d0+damp+0.6d0*damp**2)&
                     &*expdamp
                     temp3 = 3.0d0 * damp * expdamp / r2
                     temp5 = damp
                     temp7 = -0.2d0 + 0.6d0*damp
                     rc3(1) = xr * temp3
                     rc3(2) = yr * temp3
                     rc3(3) = zr * temp3
                     rc5(1) = rc3(1) * temp5
                     rc5(2) = rc3(2) * temp5
                     rc5(3) = rc3(3) * temp5
                     rc7(1) = rc5(1) * temp7
                     rc7(2) = rc5(2) * temp7
                     rc7(3) = rc5(3) * temp7
                  end if
               end if
            end if
            psc3 = 1.0d0 - sc3*pscale(kglob)
            psc5 = 1.0d0 - sc5*pscale(kglob)
            psc7 = 1.0d0 - sc7*pscale(kglob)
            dsc3 = 1.0d0 - sc3*dscale(kglob)
            dsc5 = 1.0d0 - sc5*dscale(kglob)
            dsc7 = 1.0d0 - sc7*dscale(kglob)
            usc3 = 1.0d0 - sc3*uscale(kglob)
            usc5 = 1.0d0 - sc5*uscale(kglob)
            psr3 = dmpe(3) - psc3*rr3
            psr5 = dmpe(5) - psc5*rr5
            psr7 = dmpe(7) - psc7*rr7
            dsr3 = dmpe(3) - dsc3*rr3
            dsr5 = dmpe(5) - dsc5*rr5
            dsr7 = dmpe(7) - dsc7*rr7
            usr3 = dmpe(3) - usc3*rr3
            usr5 = dmpe(5) - usc5*rr5
            do j = 1, 3
               prc3(j) = rc3(j) * pscale(kglob)
               prc5(j) = rc5(j) * pscale(kglob)
               prc7(j) = rc7(j) * pscale(kglob)
               drc3(j) = rc3(j) * dscale(kglob)
               drc5(j) = rc5(j) * dscale(kglob)
               drc7(j) = rc7(j) * dscale(kglob)
               urc3(j) = rc3(j) * uscale(kglob)
               urc5(j) = rc5(j) * uscale(kglob)
            end do
!
!     apply charge penetration damping to scale factors
!
         else if (use_chgpen) then
            corek = pcore(kkpole)
            valk = pval(kkpole)
            alphak = palpha(kkpole)
            call damppole (r,9,alphai,alphak,dmpi,dmpk,dmpik)
            rr3core = dmpe(3) - (1.0d0-dscale(kglob))*rr3
            rr5core = dmpe(5) - (1.0d0-dscale(kglob))*rr5
            rr3i = dmpe(3) - (1.0d0-dscale(kglob)*dmpi(3))*rr3
            rr5i = dmpe(5) - (1.0d0-dscale(kglob)*dmpi(5))*rr5
            rr7i = dmpe(7) - (1.0d0-dscale(kglob)*dmpi(7))*rr7
            rr9i = dmpe(9) - (1.0d0-dscale(kglob)*dmpi(9))*rr9
            rr3k = dmpe(3) - (1.0d0-dscale(kglob)*dmpk(3))*rr3
            rr5k = dmpe(5) - (1.0d0-dscale(kglob)*dmpk(5))*rr5
            rr7k = dmpe(7) - (1.0d0-dscale(kglob)*dmpk(7))*rr7
            rr9k = dmpe(9) - (1.0d0-dscale(kglob)*dmpk(9))*rr9
            rr5ik = dmpe(5) - (1.0d0-wscale(kglob)*dmpik(5))*rr5
            rr7ik = dmpe(7) - (1.0d0-wscale(kglob)*dmpik(7))*rr7
         end if
!
!     store the potential at each site for use in charge flux
!
         if (use_chgflx) then
            if (use_thole) then
               poti = -ukr*psr3 - ukrp*dsr3
               potk = uir*psr3 + uirp*dsr3
            else if (use_chgpen) then
               poti = -2.0d0 * ukr * rr3i
               potk = 2.0d0 * uir * rr3k
            end if
            potn(iglob) = potn(iglob) + poti
            potn(kglob) = potn(kglob) + potk
         end if
!
!     get the induced dipole field used for dipole torques
!
         if (use_thole) then
            tix3 = psr3*ukx + dsr3*ukxp
            tiy3 = psr3*uky + dsr3*ukyp
            tiz3 = psr3*ukz + dsr3*ukzp
            tkx3 = psr3*uix + dsr3*uixp
            tky3 = psr3*uiy + dsr3*uiyp
            tkz3 = psr3*uiz + dsr3*uizp
            tuir = -psr5*ukr - dsr5*ukrp
            tukr = -psr5*uir - dsr5*uirp
         else if (use_chgpen) then
            tix3 = 2.0d0*rr3i*ukx
            tiy3 = 2.0d0*rr3i*uky
            tiz3 = 2.0d0*rr3i*ukz
            tkx3 = 2.0d0*rr3k*uix
            tky3 = 2.0d0*rr3k*uiy
            tkz3 = 2.0d0*rr3k*uiz
            tuir = -2.0d0*rr5i*ukr
            tukr = -2.0d0*rr5k*uir
         end if
         ufld(1,ii) = ufld(1,ii) + tix3 + xr*tuir
         ufld(2,ii) = ufld(2,ii) + tiy3 + yr*tuir
         ufld(3,ii) = ufld(3,ii) + tiz3 + zr*tuir
         ufld(1,kk) = ufld(1,kk) + tkx3 + xr*tukr
         ufld(2,kk) = ufld(2,kk) + tky3 + yr*tukr
         ufld(3,kk) = ufld(3,kk) + tkz3 + zr*tukr
!
!     get permanent field to get polarization energy
!
         if (use_thole) then
            call damptholed (iipole,kkpole,7,r,dmpik)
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
            corek = pcore(kkpole)
            valk = pval(kkpole)
            alphak = palpha(kkpole)
            call dampdir (r,alphai,alphak,dmpi,dmpk)
!
!     own variables: rr3i..rr7k keep the d scaled values of the gradient
!
            scalek = pscale(kglob)
            prr3i = dmpe(3) - (1.0d0-scalek*dmpi(3))*rr3
            prr5i = dmpe(5) - (1.0d0-scalek*dmpi(5))*rr5
            prr7i = dmpe(7) - (1.0d0-scalek*dmpi(7))*rr7
            prr3k = dmpe(3) - (1.0d0-scalek*dmpk(3))*rr3
            prr5k = dmpe(5) - (1.0d0-scalek*dmpk(5))*rr5
            prr7k = dmpe(7) - (1.0d0-scalek*dmpk(7))*rr7
            prr3 = dmpe(3) - (1.0d0-scalek)*rr3
            fip(1) = -xr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dkx + 2.0d0*prr5k*qkx
            fip(2) = -yr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dky + 2.0d0*prr5k*qky
            fip(3) = -zr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dkz + 2.0d0*prr5k*qkz
            fkp(1) = xr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*dix - 2.0d0*prr5i*qix
            fkp(2) = yr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*diy - 2.0d0*prr5i*qiy
            fkp(3) = zr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*diz - 2.0d0*prr5i*qiz
         end if

!
!     compute the energy contribution for this interaction
!
         e = -uix*fip(1) - uiy*fip(2) - uiz*fip(3)&
         &- ukx*fkp(1) - uky*fkp(2) - ukz*fkp(3)
         epgroup = epgroup + e
!
!     get induced dipole field gradient used for quadrupole torques
!
         if (use_thole) then
            tix5 = 2.0d0 * (psr5*ukx+dsr5*ukxp)
            tiy5 = 2.0d0 * (psr5*uky+dsr5*ukyp)
            tiz5 = 2.0d0 * (psr5*ukz+dsr5*ukzp)
            tkx5 = 2.0d0 * (psr5*uix+dsr5*uixp)
            tky5 = 2.0d0 * (psr5*uiy+dsr5*uiyp)
            tkz5 = 2.0d0 * (psr5*uiz+dsr5*uizp)
            tuir = -psr7*ukr - dsr7*ukrp
            tukr = -psr7*uir - dsr7*uirp
         else if (use_chgpen) then
            tix5 = 4.0d0 * (rr5i*ukx)
            tiy5 = 4.0d0 * (rr5i*uky)
            tiz5 = 4.0d0 * (rr5i*ukz)
            tkx5 = 4.0d0 * (rr5k*uix)
            tky5 = 4.0d0 * (rr5k*uiy)
            tkz5 = 4.0d0 * (rr5k*uiz)
            tuir = -2.0d0*rr7i*ukr
            tukr = -2.0d0*rr7k*uir
         end if
         dufld(1,ii) = dufld(1,ii) + xr*tix5 + xr*xr*tuir
         dufld(2,ii) = dufld(2,ii) + xr*tiy5 + yr*tix5&
         &+ 2.0d0*xr*yr*tuir
         dufld(3,ii) = dufld(3,ii) + yr*tiy5 + yr*yr*tuir
         dufld(4,ii) = dufld(4,ii) + xr*tiz5 + zr*tix5&
         &+ 2.0d0*xr*zr*tuir
         dufld(5,ii) = dufld(5,ii) + yr*tiz5 + zr*tiy5&
         &+ 2.0d0*yr*zr*tuir
         dufld(6,ii) = dufld(6,ii) + zr*tiz5 + zr*zr*tuir
         dufld(1,kk) = dufld(1,kk) - xr*tkx5 - xr*xr*tukr
         dufld(2,kk) = dufld(2,kk) - xr*tky5 - yr*tkx5&
         &- 2.0d0*xr*yr*tukr
         dufld(3,kk) = dufld(3,kk) - yr*tky5 - yr*yr*tukr
         dufld(4,kk) = dufld(4,kk) - xr*tkz5 - zr*tkx5&
         &- 2.0d0*xr*zr*tukr
         dufld(5,kk) = dufld(5,kk) - yr*tkz5 - zr*tky5&
         &- 2.0d0*yr*zr*tukr
         dufld(6,kk) = dufld(6,kk) - zr*tkz5 - zr*zr*tukr
!
!     get the dEd/dR terms used for direct polarization force
!
         if (use_thole) then
            term1 = dmpe(5) - dsc3*rr5
            term2 = dmpe(7) - dsc5*rr7
            term3 = -dsr3 + term1*xr*xr - rr3*xr*drc3(1)
            term4 = rr3*drc3(1) - term1*xr - dsr5*xr
            term5 = term2*xr*xr - dsr5 - rr5*xr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*xr - dmpe(7)&
            &- rr7*xr*drc7(1)
            term7 = rr5*drc5(1) - 2.0d0*dmpe(7)*xr&
            &+ (dsc5+1.5d0*dsc7)*rr7*xr
            tixx = ci*term3 + dix*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixx + (qiy*yr+qiz*zr)*dsc7*rr7&
            &+ 2.0d0*qix*term7 + qir*term6
            tkxx = ck*term3 - dkx*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxx + (qky*yr+qkz*zr)*dsc7*rr7&
            &+ 2.0d0*qkx*term7 + qkr*term6
            term3 = -dsr3 + term1*yr*yr - rr3*yr*drc3(2)
            term4 = rr3*drc3(2) - term1*yr - dsr5*yr
            term5 = term2*yr*yr - dsr5 - rr5*yr*drc5(2)
            term6 = (dmpe(9)-dsc7*rr9)*yr*yr - dmpe(7)&
            &- rr7*yr*drc7(2)
            term7 = rr5*drc5(2) - 2.0d0*dmpe(7)*yr&
            &+ (dsc5+1.5d0*dsc7)*rr7*yr
            tiyy = ci*term3 + diy*term4 + dir*term5&
            &+ 2.0d0*dsr5*qiyy + (qix*xr+qiz*zr)*dsc7*rr7&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkyy = ck*term3 - dky*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkyy + (qkx*xr+qkz*zr)*dsc7*rr7&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = -dsr3 + term1*zr*zr - rr3*zr*drc3(3)
            term4 = rr3*drc3(3) - term1*zr - dsr5*zr
            term5 = term2*zr*zr - dsr5 - rr5*zr*drc5(3)
            term6 = (dmpe(9)-dsc7*rr9)*zr*zr - dmpe(7)&
            &- rr7*zr*drc7(3)
            term7 = rr5*drc5(3) - 2.0d0*dmpe(7)*zr&
            &+ (dsc5+1.5d0*dsc7)*rr7*zr
            tizz = ci*term3 + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qizz + (qix*xr+qiy*yr)*dsc7*rr7&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkzz = ck*term3 - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkzz + (qkx*xr+qky*yr)*dsc7*rr7&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*xr*yr - rr3*yr*drc3(1)
            term4 = rr3*drc3(1) - term1*xr
            term5 = term2*xr*yr - rr5*yr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*yr - rr7*yr*drc7(1)
            term7 = rr5*drc5(1) - term2*xr
            tixy = ci*term3 - dsr5*dix*yr + diy*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixy - 2.0d0*dsr7*yr*qix&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkxy = ck*term3 + dsr5*dkx*yr - dky*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxy - 2.0d0*dsr7*yr*qkx&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = term1*xr*zr - rr3*zr*drc3(1)
            term5 = term2*xr*zr - rr5*zr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*zr - rr7*zr*drc7(1)
            tixz = ci*term3 - dsr5*dix*zr + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixz - 2.0d0*dsr7*zr*qix&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkxz = ck*term3 + dsr5*dkx*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxz - 2.0d0*dsr7*zr*qkx&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*yr*zr - rr3*zr*drc3(2)
            term4 = rr3*drc3(2) - term1*yr
            term5 = term2*yr*zr - rr5*zr*drc5(2)
            term6 = (dmpe(9)-dsc7*rr9)*yr*zr - rr7*zr*drc7(2)
            term7 = rr5*drc5(2) - term2*yr
            tiyz = ci*term3 - dsr5*diy*zr + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qiyz - 2.0d0*dsr7*zr*qiy&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkyz = ck*term3 + dsr5*dky*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkyz - 2.0d0*dsr7*zr*qky&
            &+ 2.0d0*qkz*term7 + qkr*term6
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &- tkxx*uixp - tkxy*uiyp - tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &- tkxy*uixp - tkyy*uiyp - tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &- tkxz*uixp - tkyz*uiyp - tkzz*uizp
            frcx = depx
            frcy = depy
            frcz = depz
!
!     get the dEp/dR terms used for direct polarization force
!
            term1 = dmpe(5) - psc3*rr5
            term2 = dmpe(7) - psc5*rr7
            term3 = -psr3 + term1*xr*xr - rr3*xr*prc3(1)
            term4 = rr3*prc3(1) - term1*xr - psr5*xr
            term5 = term2*xr*xr - psr5 - rr5*xr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*xr - dmpe(7)&
            &- rr7*xr*prc7(1)
            term7 = rr5*prc5(1) - 2.0d0*dmpe(7)*xr&
            &+ (psc5+1.5d0*psc7)*rr7*xr
            tixx = ci*term3 + dix*term4 + dir*term5&
            &+ 2.0d0*psr5*qixx + (qiy*yr+qiz*zr)*psc7*rr7&
            &+ 2.0d0*qix*term7 + qir*term6
            tkxx = ck*term3 - dkx*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxx + (qky*yr+qkz*zr)*psc7*rr7&
            &+ 2.0d0*qkx*term7 + qkr*term6
            term3 = -psr3 + term1*yr*yr - rr3*yr*prc3(2)
            term4 = rr3*prc3(2) - term1*yr - psr5*yr
            term5 = term2*yr*yr - psr5 - rr5*yr*prc5(2)
            term6 = (dmpe(9)-psc7*rr9)*yr*yr - dmpe(7)&
            &- rr7*yr*prc7(2)
            term7 = rr5*prc5(2) - 2.0d0*dmpe(7)*yr&
            &+ (psc5+1.5d0*psc7)*rr7*yr
            tiyy = ci*term3 + diy*term4 + dir*term5&
            &+ 2.0d0*psr5*qiyy + (qix*xr+qiz*zr)*psc7*rr7&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkyy = ck*term3 - dky*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkyy + (qkx*xr+qkz*zr)*psc7*rr7&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = -psr3 + term1*zr*zr - rr3*zr*prc3(3)
            term4 = rr3*prc3(3) - term1*zr - psr5*zr
            term5 = term2*zr*zr - psr5 - rr5*zr*prc5(3)
            term6 = (dmpe(9)-psc7*rr9)*zr*zr - dmpe(7)&
            &- rr7*zr*prc7(3)
            term7 = rr5*prc5(3) - 2.0d0*dmpe(7)*zr&
            &+ (psc5+1.5d0*psc7)*rr7*zr
            tizz = ci*term3 + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qizz + (qix*xr+qiy*yr)*psc7*rr7&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkzz = ck*term3 - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkzz + (qkx*xr+qky*yr)*psc7*rr7&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*xr*yr - rr3*yr*prc3(1)
            term4 = rr3*prc3(1) - term1*xr
            term5 = term2*xr*yr - rr5*yr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*yr - rr7*yr*prc7(1)
            term7 = rr5*prc5(1) - term2*xr
            tixy = ci*term3 - psr5*dix*yr + diy*term4 + dir*term5&
            &+ 2.0d0*psr5*qixy - 2.0d0*psr7*yr*qix&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkxy = ck*term3 + psr5*dkx*yr - dky*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxy - 2.0d0*psr7*yr*qkx&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = term1*xr*zr - rr3*zr*prc3(1)
            term5 = term2*xr*zr - rr5*zr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*zr - rr7*zr*prc7(1)
            tixz = ci*term3 - psr5*dix*zr + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qixz - 2.0d0*psr7*zr*qix&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkxz = ck*term3 + psr5*dkx*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxz - 2.0d0*psr7*zr*qkx&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*yr*zr - rr3*zr*prc3(2)
            term4 = rr3*prc3(2) - term1*yr
            term5 = term2*yr*zr - rr5*zr*prc5(2)
            term6 = (dmpe(9)-psc7*rr9)*yr*zr - rr7*zr*prc7(2)
            term7 = rr5*prc5(2) - term2*yr
            tiyz = ci*term3 - psr5*diy*zr + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qiyz - 2.0d0*psr7*zr*qiy&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkyz = ck*term3 + psr5*dky*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkyz - 2.0d0*psr7*zr*qky&
            &+ 2.0d0*qkz*term7 + qkr*term6
            depx = tixx*ukx + tixy*uky + tixz*ukz&
            &- tkxx*uix - tkxy*uiy - tkxz*uiz
            depy = tixy*ukx + tiyy*uky + tiyz*ukz&
            &- tkxy*uix - tkyy*uiy - tkyz*uiz
            depz = tixz*ukx + tiyz*uky + tizz*ukz&
            &- tkxz*uix - tkyz*uiy - tkzz*uiz
            frcx = frcx + depx
            frcy = frcy + depy
            frcz = frcz + depz
!
!     get the field gradient for direct polarization force
!
         else if (use_chgpen) then
            term1i = rr3i - rr5i*xr*xr
            term1core = rr3core - rr5core*xr*xr
            term2i = 2.0d0*rr5i*xr
            term3i = rr7i*xr*xr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*xr
            term6i = rr9i*xr*xr
            term1k = rr3k - rr5k*xr*xr
            term2k = 2.0d0*rr5k*xr
            term3k = rr7k*xr*xr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*xr
            term6k = rr9k*xr*xr
            tixx = vali*term1i + corei*term1core&
            &+ dix*term2i - dir*term3i&
            &- qixx*term4i + qix*term5i - qir*term6i&
            &+ (qiy*yr+qiz*zr)*rr7i
            tkxx = valk*term1k + corek*term1core&
            &- dkx*term2k + dkr*term3k&
            &- qkxx*term4k + qkx*term5k - qkr*term6k&
            &+ (qky*yr+qkz*zr)*rr7k
            term1i = rr3i - rr5i*yr*yr
            term1core = rr3core - rr5core*yr*yr
            term2i = 2.0d0*rr5i*yr
            term3i = rr7i*yr*yr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*yr
            term6i = rr9i*yr*yr
            term1k = rr3k - rr5k*yr*yr
            term2k = 2.0d0*rr5k*yr
            term3k = rr7k*yr*yr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*yr
            term6k = rr9k*yr*yr
            tiyy = vali*term1i + corei*term1core&
            &+ diy*term2i - dir*term3i&
            &- qiyy*term4i + qiy*term5i - qir*term6i&
            &+ (qix*xr+qiz*zr)*rr7i
            tkyy = valk*term1k + corek*term1core&
            &- dky*term2k + dkr*term3k&
            &- qkyy*term4k + qky*term5k - qkr*term6k&
            &+ (qkx*xr+qkz*zr)*rr7k
            term1i = rr3i - rr5i*zr*zr
            term1core = rr3core - rr5core*zr*zr
            term2i = 2.0d0*rr5i*zr
            term3i = rr7i*zr*zr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*zr
            term6i = rr9i*zr*zr
            term1k = rr3k - rr5k*zr*zr
            term2k = 2.0d0*rr5k*zr
            term3k = rr7k*zr*zr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*zr
            term6k = rr9k*zr*zr
            tizz = vali*term1i + corei*term1core&
            &+ diz*term2i - dir*term3i&
            &- qizz*term4i + qiz*term5i - qir*term6i&
            &+ (qix*xr+qiy*yr)*rr7i
            tkzz = valk*term1k + corek*term1core&
            &- dkz*term2k + dkr*term3k&
            &- qkzz*term4k + qkz*term5k - qkr*term6k&
            &+ (qkx*xr+qky*yr)*rr7k
            term2i = rr5i*xr
            term1i = yr * term2i
            term1core = rr5core*xr*yr
            term3i = rr5i*yr
            term4i = yr * (rr7i*xr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*xr
            term7i = 2.0d0*rr7i*yr
            term8i = yr*rr9i*xr
            term2k = rr5k*xr
            term1k = yr * term2k
            term3k = rr5k*yr
            term4k = yr * (rr7k*xr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*xr
            term7k = 2.0d0*rr7k*yr
            term8k = yr*rr9k*xr
            tixy = -vali*term1i - corei*term1core&
            &+ diy*term2i + dix*term3i&
            &- dir*term4i - qixy*term5i + qiy*term6i&
            &+ qix*term7i - qir*term8i
            tkxy = -valk*term1k - corek*term1core&
            &- dky*term2k - dkx*term3k&
            &+ dkr*term4k - qkxy*term5k + qky*term6k&
            &+ qkx*term7k - qkr*term8k
            term2i = rr5i*xr
            term1i = zr * term2i
            term1core = rr5core*xr*zr
            term3i = rr5i*zr
            term4i = zr * (rr7i*xr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*xr
            term7i = 2.0d0*rr7i*zr
            term8i = zr*rr9i*xr
            term2k = rr5k*xr
            term1k = zr * term2k
            term3k = rr5k*zr
            term4k = zr * (rr7k*xr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*xr
            term7k = 2.0d0*rr7k*zr
            term8k = zr*rr9k*xr
            tixz = -vali*term1i - corei*term1core&
            &+ diz*term2i + dix*term3i&
            &- dir*term4i - qixz*term5i + qiz*term6i&
            &+ qix*term7i - qir*term8i
            tkxz = -valk*term1k - corek*term1core&
            &- dkz*term2k - dkx*term3k&
            &+ dkr*term4k - qkxz*term5k + qkz*term6k&
            &+ qkx*term7k - qkr*term8k
            term2i = rr5i*yr
            term1i = zr * term2i
            term1core = rr5core*yr*zr
            term3i = rr5i*zr
            term4i = zr * (rr7i*yr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*yr
            term7i = 2.0d0*rr7i*zr
            term8i = zr*rr9i*yr
            term2k = rr5k*yr
            term1k = zr * term2k
            term3k = rr5k*zr
            term4k = zr * (rr7k*yr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*yr
            term7k = 2.0d0*rr7k*zr
            term8k = zr*rr9k*yr
            tiyz = -vali*term1i - corei*term1core&
            &+ diz*term2i + diy*term3i&
            &- dir*term4i - qiyz*term5i + qiz*term6i&
            &+ qiy*term7i - qir*term8i
            tkyz = -valk*term1k - corek*term1core&
            &- dkz*term2k - dky*term3k&
            &+ dkr*term4k - qkyz*term5k + qkz*term6k&
            &+ qky*term7k - qkr*term8k
            depx = tixx*ukx + tixy*uky + tixz*ukz&
            &- tkxx*uix - tkxy*uiy - tkxz*uiz
            depy = tixy*ukx + tiyy*uky + tiyz*ukz&
            &- tkxy*uix - tkyy*uiy - tkyz*uiz
            depz = tixz*ukx + tiyz*uky + tizz*ukz&
            &- tkxz*uix - tkyz*uiy - tkzz*uiz
            frcx = -2.0d0 * depx
            frcy = -2.0d0 * depy
            frcz = -2.0d0 * depz
         end if
!
!     reset Thole values when alternate direct damping is used
!
         if (use_tholed) then
            sc3 = 1.0d0
            sc5 = 1.0d0
            sc7 = 1.0d0
            do j = 1, 3
               rc3(j) = 0.0d0
               rc5(j) = 0.0d0
               rc7(j) = 0.0d0
            end do
            damp = pdi * pdamp(kkpole)
            pgamma = thlval(it,kt)
            if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
               damp = pgamma * (r/damp)**3
               if (damp .lt. 50.0d0) then
                  expdamp = exp(-damp)
                  sc3 = 1.0d0 - expdamp
                  sc5 = 1.0d0 - expdamp*(1.0d0+damp)
                  sc7 = 1.0d0 - expdamp*(1.0d0+damp&
                  &+0.6d0*damp**2)
                  temp3 = 3.0d0 * damp * expdamp / r2
                  temp5 = damp
                  temp7 = -0.2d0 + 0.6d0*damp
                  rc3(1) = xr * temp3
                  rc3(2) = yr * temp3
                  rc3(3) = zr * temp3
                  rc5(1) = rc3(1) * temp5
                  rc5(2) = rc3(2) * temp5
                  rc5(3) = rc3(3) * temp5
                  rc7(1) = rc5(1) * temp7
                  rc7(2) = rc5(2) * temp7
                  rc7(3) = rc5(3) * temp7
               end if
            end if
            usc3 = 1.0d0 - sc3*uscale(kglob)
            usc5 = 1.0d0 - sc5*uscale(kglob)
            usr3 = dmpe(3) - usc3*rr3
            usr5 = dmpe(5) - usc5*rr5
            do j = 1, 3
               urc3(j) = rc3(j) * uscale(kglob)
               urc5(j) = rc5(j) * uscale(kglob)
            end do
         end if
!
!     get the dtau/dr terms used for mutual polarization force
!
         if (use_thole) then
            term1 = dmpe(5) - usc3*rr5
            term2 = dmpe(7) - usc5*rr7
            term3 = usr5 + term1
            term4 = rr3 * uscale(kglob)
            term5 = -xr*term3 + rc3(1)*term4
            term6 = -usr5 + xr*xr*term2 - rr5*xr*urc5(1)
            tixx = uix*term5 + uir*term6
            tkxx = ukx*term5 + ukr*term6
            term5 = -yr*term3 + rc3(2)*term4
            term6 = -usr5 + yr*yr*term2 - rr5*yr*urc5(2)
            tiyy = uiy*term5 + uir*term6
            tkyy = uky*term5 + ukr*term6
            term5 = -zr*term3 + rc3(3)*term4
            term6 = -usr5 + zr*zr*term2 - rr5*zr*urc5(3)
            tizz = uiz*term5 + uir*term6
            tkzz = ukz*term5 + ukr*term6
            term4 = -usr5 * yr
            term5 = -xr*term1 + rr3*urc3(1)
            term6 = xr*yr*term2 - rr5*yr*urc5(1)
            tixy = uix*term4 + uiy*term5 + uir*term6
            tkxy = ukx*term4 + uky*term5 + ukr*term6
            term4 = -usr5 * zr
            term6 = xr*zr*term2 - rr5*zr*urc5(1)
            tixz = uix*term4 + uiz*term5 + uir*term6
            tkxz = ukx*term4 + ukz*term5 + ukr*term6
            term5 = -yr*term1 + rr3*urc3(2)
            term6 = yr*zr*term2 - rr5*zr*urc5(2)
            tiyz = uiy*term4 + uiz*term5 + uir*term6
            tkyz = uky*term4 + ukz*term5 + ukr*term6
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &+ tkxx*uixp + tkxy*uiyp + tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &+ tkxy*uixp + tkyy*uiyp + tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &+ tkxz*uixp + tkyz*uiyp + tkzz*uizp
            frcx = frcx + depx
            frcy = frcy + depy
            frcz = frcz + depz
!
!     get the dtau/dr terms used for mutual polarization force
!
         else if (use_chgpen) then
            term1 = 2.0d0 * rr5ik
            term2 = term1*xr
            term3 = rr5ik - rr7ik*xr*xr
            tixx = uix*term2 + uir*term3
            tkxx = ukx*term2 + ukr*term3
            term2 = term1*yr
            term3 = rr5ik - rr7ik*yr*yr
            tiyy = uiy*term2 + uir*term3
            tkyy = uky*term2 + ukr*term3
            term2 = term1*zr
            term3 = rr5ik - rr7ik*zr*zr
            tizz = uiz*term2 + uir*term3
            tkzz = ukz*term2 + ukr*term3
            term1 = rr5ik*yr
            term2 = rr5ik*xr
            term3 = yr * (rr7ik*xr)
            tixy = uix*term1 + uiy*term2 - uir*term3
            tkxy = ukx*term1 + uky*term2 - ukr*term3
            term1 = rr5ik * zr
            term3 = zr * (rr7ik*xr)
            tixz = uix*term1 + uiz*term2 - uir*term3
            tkxz = ukx*term1 + ukz*term2 - ukr*term3
            term2 = rr5ik*yr
            term3 = zr * (rr7ik*yr)
            tiyz = uiy*term1 + uiz*term2 - uir*term3
            tkyz = uky*term1 + ukz*term2 - ukr*term3
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &+ tkxx*uixp + tkxy*uiyp + tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &+ tkxy*uixp + tkyy*uiyp + tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &+ tkxz*uixp + tkyz*uiyp + tkzz*uizp
            frcx = frcx - depx
            frcy = frcy - depy
            frcz = frcz - depz
         end if
!
!     increment force-based gradient on the interaction sites
!
         depgroup(1,ilocgroup) = depgroup(1,ilocgroup) - frcx
         depgroup(2,ilocgroup) = depgroup(2,ilocgroup) - frcy
         depgroup(3,ilocgroup) = depgroup(3,ilocgroup) - frcz
         depgroup(1,klocgroup) = depgroup(1,klocgroup) + frcx
         depgroup(2,klocgroup) = depgroup(2,klocgroup) + frcy
         depgroup(3,klocgroup) = depgroup(3,klocgroup) + frcz
!
!     increment the virial due to pairwise Cartesian forces
!
         vxx = xr * frcx
         vxy = 0.5d0 * (yr*frcx+xr*frcy)
         vxz = 0.5d0 * (zr*frcx+xr*frcz)
         vyy = yr * frcy
         vyz = 0.5d0 * (zr*frcy+yr*frcz)
         vzz = zr * frcz
         vir_group(1,1) = vir_group(1,1) + vxx
         vir_group(2,1) = vir_group(2,1) + vxy
         vir_group(3,1) = vir_group(3,1) + vxz
         vir_group(1,2) = vir_group(1,2) + vxy
         vir_group(2,2) = vir_group(2,2) + vyy
         vir_group(3,2) = vir_group(3,2) + vyz
         vir_group(1,3) = vir_group(1,3) + vxz
         vir_group(2,3) = vir_group(2,3) + vyz
         vir_group(3,3) = vir_group(3,3) + vzz
      end do
!
!     reset exclusion coefficients for connected atoms
!
      if (dpequal) then
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
            dscale(i12(j,iglob)) = 1.0d0
            wscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
            dscale(i13(j,iglob)) = 1.0d0
            wscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
            dscale(i14(j,iglob)) = 1.0d0
            wscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
            dscale(i15(j,iglob)) = 1.0d0
            wscale(i15(j,iglob)) = 1.0d0
         end do
         do j = 1, np11(iglob)
            uscale(ip11(j,iglob)) = 1.0d0
         end do
         do j = 1, np12(iglob)
            uscale(ip12(j,iglob)) = 1.0d0
         end do
         do j = 1, np13(iglob)
            uscale(ip13(j,iglob)) = 1.0d0
         end do
         do j = 1, np14(iglob)
            uscale(ip14(j,iglob)) = 1.0d0
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
            wscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
            wscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
            wscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
            wscale(i15(j,iglob)) = 1.0d0
         end do
         do j = 1, np11(iglob)
            dscale(ip11(j,iglob)) = 1.0d0
            uscale(ip11(j,iglob)) = 1.0d0
         end do
         do j = 1, np12(iglob)
            dscale(ip12(j,iglob)) = 1.0d0
            uscale(ip12(j,iglob)) = 1.0d0
         end do
         do j = 1, np13(iglob)
            dscale(ip13(j,iglob)) = 1.0d0
            uscale(ip13(j,iglob)) = 1.0d0
         end do
         do j = 1, np14(iglob)
            dscale(ip14(j,iglob)) = 1.0d0
            uscale(ip14(j,iglob)) = 1.0d0
         end do
      end if
   end do
!
!     torque is induced field and gradient cross permanent moments
!
   do i = 1, npolegroup
      iglob = globglobgroup(ipolegroup(i))
      iipole = pollist(iglob)
      ii = polelocgroup(i)
      dix = rpole(2,iipole)
      diy = rpole(3,iipole)
      diz = rpole(4,iipole)
      qixx = rpole(5,iipole)
      qixy = rpole(6,iipole)
      qixz = rpole(7,iipole)
      qiyy = rpole(9,iipole)
      qiyz = rpole(10,iipole)
      qizz = rpole(13,iipole)
      tep(1) = diz*ufld(2,ii) - diy*ufld(3,ii)&
      &+ qixz*dufld(2,ii) - qixy*dufld(4,ii)&
      &+ 2.0d0*qiyz*(dufld(3,ii)-dufld(6,ii))&
      &+ (qizz-qiyy)*dufld(5,ii)
      tep(2) = dix*ufld(3,ii) - diz*ufld(1,ii)&
      &- qiyz*dufld(2,ii) + qixy*dufld(5,ii)&
      &+ 2.0d0*qixz*(dufld(6,ii)-dufld(1,ii))&
      &+ (qixx-qizz)*dufld(4,ii)
      tep(3) = diy*ufld(1,ii) - dix*ufld(2,ii)&
      &+ qiyz*dufld(4,ii) - qixz*dufld(5,ii)&
      &+ 2.0d0*qixy*(dufld(1,ii)-dufld(3,ii))&
      &+ (qiyy-qixx)*dufld(2,ii)
      call torque_group(iipole,tep,fix,fiy,fiz,depgroup)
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
      vir_group(1,1) = vir_group(1,1) + vxx
      vir_group(2,1) = vir_group(2,1) + vxy
      vir_group(3,1) = vir_group(3,1) + vxz
      vir_group(1,2) = vir_group(1,2) + vxy
      vir_group(2,2) = vir_group(2,2) + vyy
      vir_group(3,2) = vir_group(3,2) + vyz
      vir_group(1,3) = vir_group(1,3) + vxz
      vir_group(2,3) = vir_group(2,3) + vyz
      vir_group(3,3) = vir_group(3,3) + vzz
   end do
!
!     modify the gradient and virial for charge flux: the potential of
!     all the group sites is needed at the atoms of the local bonds and
!     angles
!
   if (use_chgflx) then
      call MPI_ALLREDUCE(MPI_IN_PLACE,potn,n,MPI_REAL8,MPI_SUM,&
      &COMM_TINKER,ierr)
      allocate (pot(max(1,nbloc)))
      allocate (decfx(max(1,nbloc)),decfy(max(1,nbloc)),&
      &decfz(max(1,nbloc)))
      do i = 1, nbloc
         pot(i) = potn(glob(i))
      end do
      call dcflux (pot,decfx,decfy,decfz)
      do i = 1, nbloc
         iglob = glob(i)
         frcx = decfx(i)
         frcy = decfy(i)
         frcz = decfz(i)
         depcf(1,i) = depcf(1,i) + frcx
         depcf(2,i) = depcf(2,i) + frcy
         depcf(3,i) = depcf(3,i) + frcz
         vxx = x(iglob) * frcx
         vxy = y(iglob) * frcx
         vxz = z(iglob) * frcx
         vyy = y(iglob) * frcy
         vyz = z(iglob) * frcy
         vzz = z(iglob) * frcz
         vir_group(1,1) = vir_group(1,1) + vxx
         vir_group(2,1) = vir_group(2,1) + vxy
         vir_group(3,1) = vir_group(3,1) + vxz
         vir_group(1,2) = vir_group(1,2) + vxy
         vir_group(2,2) = vir_group(2,2) + vyy
         vir_group(3,2) = vir_group(3,2) + vyz
         vir_group(1,3) = vir_group(1,3) + vxz
         vir_group(2,3) = vir_group(2,3) + vyz
         vir_group(3,3) = vir_group(3,3) + vzz
      end do
      deallocate (potn,pot,decfx,decfy,decfz)
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (pscale)
   deallocate (dscale)
   deallocate (uscale)
   deallocate (wscale)
   deallocate (ufld)
   deallocate (dufld)
   return
end

