
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  newinduce_group  --  induced dipoles of the atom groups     ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file newinduce_group.f90
!> @brief Induced dipoles of the atom groups without periodic boundaries,
!> for the group-scaled polarization, with their MPI communications.
!
!> @brief Induced dipole moments of a group of atoms without periodic
!> boundary conditions, stored in uindgroup and uinpgroup.
!>
!> Useful to define the polarization to be retrieved from the total one
!> in "group-scaled" interactions. The permanent field (efld0_group) is
!> solved for with the preconditioned conjugate gradient (polar-alg 1,
!> induce_pcg) or the Jacobi/DIIS solver (polar-alg 2, induce_jacobi) of
!> induce.f90, with group_solve set; other solvers stop with an error.
!> Collective over the MPI processes.
!>
!> Reference: L. Lagardere et al., "Scalable Evaluation of Polarization
!> Energy and Associated Forces in Polarizable Molecular Dynamics: II.
!> Toward Massively Parallel Computations Using Smooth Particle Mesh
!> Ewald", J. Chem. Theory Comput. 11 (6), 2589-2599 (2015).
!> @ingroup polarization
subroutine newinduce_group
   use atmlst
   use domdec
   use group
   use inform
   use iounit
   use math
   use mpole
   use pme
   use polar
   use polpot
   use potent
   use units
   use uprior
   use mpi
   implicit none
!
   integer i, j, k, nrhs
   integer iglob,iglobgroup
   integer iipole
!
   parameter (nrhs=2)

   real*8, allocatable :: ef(:,:,:), mu(:,:,:)
!
   if (.not.use_polar) return
!
1000 format(' group polarization needs polar-alg 1 or 2')
!
   if (deb_Path) write(iout,*), 'newinduce_group '
!
!
!
!     allocate some memory and clear the arrays:
!
   allocate (mu(3,nrhs,max(1,npolegroup)))
   mu = 0d0
!
   allocate (ef(3,nrhs,max(1,npolegroup)))
   ef = 0d0
!

   call orderbuffergroup
!
!     compute the electric fields:
!
   call efld0_group(nrhs,ef)
!
   call commfieldfull(nrhs,ef)
!
!     guess the dipoles:
!
!     predicted values for always stable predictor-corrector method
!
   do i = 1, npolelocgroup
      iglobgroup = ipolegroup(poleglobgroup(i))
      iglob = globglobgroup(iglobgroup)
      iipole = pollist(iglob)
      do k = 1, nrhs
         do j = 1, 3
            mu(j,k,i) = polarity(iipole)*ef(j,k,i)
         end do
      end do
   end do
!
!
!     now, call the proper solver (induce.f90), whose building blocks
!     work on the groups while group_solve is set
!
   if (polalg.ne.1 .and. polalg.ne.2) then
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   group_solve = .true.
   call pol_dirdir(nrhs, mu)
   if (polalg.eq.1) then
      call induce_pcg(nrhs, ef, mu)
   else
      call induce_jacobi(nrhs, ef, mu)
   end if
   group_solve = .false.

!
!     move the computed dipoles in the module.
!
   do i = 1, npolegroup
      iglobgroup = poleglobgroup(i)
      do j = 1, 3
         uindgroup(j,iglobgroup) = mu(j,1,i)
         uinpgroup(j,iglobgroup) = mu(j,2,i)
      end do
   end do

   deallocate (ef)
   deallocate (mu)
   return
end
!
!> @brief Permanent electric field ("d" and "p" fields) at the polarizable
!> sites of the atom group, without periodic boundaries nor cutoff.
!>
!> Loops over all the pairs of the group with a local first site, with
!> the d and p exclusion scalings and Thole or charge penetration
!> damping. The "p" field is the one used to compute the energy with the
!> AMOEBA force field. The contributions to sites of other processes are
!> summed by commfieldfull.
!> @param[in] nrhs number of right hand sides (2: d and p fields)
!> @param[in,out] ef field at the group sites, (3,nrhs,npolegroup),
!>                   incremented
!> @ingroup polarization
subroutine efld0_group(nrhs,ef)
   use atmlst
   use atoms
   use bound
   use chgpen
   use couple
   use cutoff
   use domdec
   use ewald
   use group
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   use mpi
   implicit none
   integer iglob,kglob,nrhs
   integer iglobgroup,kglobgroup
   real*8  ef(3,nrhs,npolegroup)
   integer ii, j, k,kk, kkk, iipole, kkpole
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
   real*8 corei,corek
   real*8 vali,valk
   real*8 alphai,alphak
   real*8 dmp3,dmp5,dmp7
   real*8 dmpi(7),dmpk(7)
   real*8 dmpik(7)
   real*8 scalek
   real*8, allocatable :: dscale(:)
   real*8, allocatable :: pscale(:)
!
   allocate (dscale(n))
   allocate (pscale(n))
   dscale = 1.0d0
   pscale = 1.0d0

!
   do ii = 1, npolelocgroup
      iglobgroup = ipolegroup(poleglobgroup(ii))
      iglob = globglobgroup(iglobgroup)
      iipole = pollist(iglob)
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
      do kkk = poleglobgroup(ii)+1, npolegroup
         kglobgroup = ipolegroup(kkk)
         kglob = globglobgroup(kglobgroup)
         kkpole = pollist(kglob)
         kk = polelocgroup(kkk)
         xr = x(kglob) - x(iglob)
         yr = y(kglob) - y(iglob)
         zr = z(kglob) - z(iglob)
         r2 = xr*xr + yr* yr + zr*zr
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
            call damptholed (iipole,kkpole,7,r,dmpik)
            scalek = dscale(kglob)
            dmp3 = scalek*dmpik(3)*rr3
            dmp5 = scalek*dmpik(5)*rr5
            dmp7 = scalek*dmpik(7)*rr7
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
            dmp3 = scalek*dmpik(3)*rr3
            dmp5 = scalek*dmpik(5)*rr5
            dmp7 = scalek*dmpik(7)*rr7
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
            scalek = dscale(kglob)
            rr3i = scalek*dmpi(3)*rr3
            rr5i = scalek*dmpi(5)*rr5
            rr7i = scalek*dmpi(7)*rr7
            rr3k = scalek*dmpk(3)*rr3
            rr5k = scalek*dmpk(5)*rr5
            rr7k = scalek*dmpk(7)*rr7
            rr3 = scalek*rr3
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
            rr3i = scalek*dmpi(3)*rr3
            rr5i = scalek*dmpi(5)*rr5
            rr7i = scalek*dmpi(7)*rr7
            rr3k = scalek*dmpk(3)*rr3
            rr5k = scalek*dmpk(5)*rr5
            rr7k = scalek*dmpk(7)*rr7
            rr3 = scalek*rr3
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
!     increment the field at each site due to this interaction
!
         do j = 1, 3
            ef(j,1,ii) = ef(j,1,ii) + fid(j)
            ef(j,1,kk) = ef(j,1,kk) + fkd(j)
            ef(j,2,ii) = ef(j,2,ii) + fip(j)
            ef(j,2,kk) = ef(j,2,kk) + fkp(j)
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
   deallocate (dscale)
   deallocate (pscale)
   return
end

!> @brief Electric field of the current induced dipoles of the atom group
!> (product of the T matrix with the dipoles), without periodic boundaries.
!>
!> All the pairs of the group with a local first site, with the u and w
!> scalings and Thole or charge penetration damping.
!> @param[in] nrhs number of right hand sides
!> @param[in] dodiag also add the diagonal part, the dipoles divided by
!>                   the polarizability (tinypol for a zero one)
!> @param[in] mu induced dipoles of the group sites, (3,nrhs,npolegroup)
!> @param[out] efi resulting field, (3,nrhs,npolegroup)
!> @ingroup polarization
subroutine tmatxb_group(nrhs,dodiag,mu,efi)
   use atmlst
   use atoms
   use bound
   use chgpen
   use couple
   use domdec
   use ewald
   use group
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   use mpi
   implicit none
   integer i,nrhs,iglob,kglob,iipole,kkpole
   integer kk,iglobgroup,kglobgroup
   real*8  mu(3,nrhs,npolegroup), efi(3,nrhs,npolegroup)
   real*8 xr,yr,zr
   real*8 r,r2,rr1,rr2
   real*8 rr3,rr5
   real*8 rr3ik,rr5ik
   real*8 scalek
   real*8 dmp3,dmp5
   real*8 fid(3),fkd(3)
   real*8 fip(3),fkp(3)
   real*8 dmpik(7)
   real*8 dlocal(6)
   real*8 duix,duiy,duiz
   real*8 puix,puiy,puiz
   real*8 dukx,duky,dukz
   real*8 pukx,puky,pukz
   real*8 alphai,alphak
   real*8 pol
   real*8, allocatable :: uscale(:)
   real*8, allocatable :: wscale(:)
   logical dodiag
   integer j, ii, kkk, irhs
!
!     initialize the result vector
!
   efi = 0d0
!
!     perform dynamic allocation of some local arrays
!
   allocate (uscale(n))
   allocate (wscale(n))
!
!     set arrays needed to scale connected atom interactions
!
   uscale = 1.0d0
   wscale = 1.0d0
!
   do ii = 1, npolelocgroup
      iglobgroup = ipolegroup(poleglobgroup(ii))
      iglob = globglobgroup(iglobgroup)
      iipole = pollist(iglob)
      duix = mu(1,1,ii)
      duiy = mu(2,1,ii)
      duiz = mu(3,1,ii)
      puix = mu(1,2,ii)
      puiy = mu(2,2,ii)
      puiz = mu(3,2,ii)
      if (use_chgpen) then
         alphai = palpha(iipole)
      end if
!
!
!     set exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         wscale(i12(j,iglob)) = w2scale
      end do
      do j = 1, n13(iglob)
         wscale(i13(j,iglob)) = w3scale
      end do
      do j = 1, n14(iglob)
         wscale(i14(j,iglob)) = w4scale
      end do
      do j = 1, n15(iglob)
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
      do kkk = poleglobgroup(ii)+1, npolegroup
         kglobgroup = ipolegroup(kkk)
         kglob = globglobgroup(kglobgroup)
         kkpole = pollist(kglob)
         kk = polelocgroup(kkk)
         xr = x(kglob) - x(iglob)
         yr = y(kglob) - y(iglob)
         zr = z(kglob) - z(iglob)
         r2 = xr*xr + yr* yr + zr*zr
!
!     compute the distances and the scaling factors according to
!     Thole's model.
!
         r = sqrt(r2)
         rr1 = 1.0d0 / r
         rr2 = rr1 * rr1
         rr3 = rr2 * rr1
         rr5 = 3.0d0 * rr2 * rr3
         dukx = mu(1,1,kk)
         duky = mu(2,1,kk)
         dukz = mu(3,1,kk)
         pukx = mu(1,2,kk)
         puky = mu(2,2,kk)
         pukz = mu(3,2,kk)
         if (use_chgpen) then
            alphak = palpha(kkpole)
         end if
!
!     find the field components for Thole polarization damping
!
         if (use_thole) then
            call dampthole (iipole,kkpole,5,r,dmpik)
            scalek = uscale(kglob)
            dmp3 = -scalek*dmpik(3)*rr3
            dmp5 = -scalek*dmpik(5)*rr5
            dlocal(1) = -dmp3 + dmp5*xr*xr
            dlocal(2) = dmp5*xr*yr
            dlocal(3) = dmp5*xr*zr
            dlocal(4) = -dmp3 + dmp5*yr*yr
            dlocal(5) = dmp5*yr*zr
            dlocal(6) = -dmp3 + dmp5*zr*zr
!
!     find the field components for charge penetration damping
!
         else if (use_chgpen) then
            call dampmut (r,alphai,alphak,dmpik)
            scalek = wscale(kglob)
            rr3ik = -scalek*dmpik(3)*rr3
            rr5ik = -scalek*dmpik(5)*rr5
            dlocal(1) = -rr3ik + rr5ik*xr*xr
            dlocal(2) = rr5ik*xr*yr
            dlocal(3) = rr5ik*xr*zr
            dlocal(4) = -rr3ik + rr5ik*yr*yr
            dlocal(5) = rr5ik*yr*zr
            dlocal(6) = -rr3ik + rr5ik*zr*zr
         end if
         fid(1) = dlocal(1)*dukx+dlocal(2)*duky+dlocal(3)*dukz
         fid(2) = dlocal(2)*dukx+dlocal(4)*duky+dlocal(5)*dukz
         fid(3) = dlocal(3)*dukx+dlocal(5)*duky+dlocal(6)*dukz
         fkd(1) = dlocal(1)*duix+dlocal(2)*duiy+dlocal(3)*duiz
         fkd(2) = dlocal(2)*duix+dlocal(4)*duiy+dlocal(5)*duiz
         fkd(3) = dlocal(3)*duix+dlocal(5)*duiy+dlocal(6)*duiz

         fip(1) = dlocal(1)*pukx+dlocal(2)*puky+dlocal(3)*pukz
         fip(2) = dlocal(2)*pukx+dlocal(4)*puky+dlocal(5)*pukz
         fip(3) = dlocal(3)*pukx+dlocal(5)*puky+dlocal(6)*pukz
         fkp(1) = dlocal(1)*puix+dlocal(2)*puiy+dlocal(3)*puiz
         fkp(2) = dlocal(2)*puix+dlocal(4)*puiy+dlocal(5)*puiz
         fkp(3) = dlocal(3)*puix+dlocal(5)*puiy+dlocal(6)*puiz
         do j = 1, 3
            efi(j,1,ii) = efi(j,1,ii) + fid(j)
            efi(j,1,kk) = efi(j,1,kk) + fkd(j)
            efi(j,2,ii) = efi(j,2,ii) + fip(j)
            efi(j,2,kk) = efi(j,2,kk) + fkp(j)
         end do
      end do
!
!     reset interaction scaling coefficients for connected atoms
!
      do j = 1, n12(iglob)
         wscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         wscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         wscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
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
   end do
   if(dodiag) then
!
!     if dodiag is true, also compute the "self-induced" field,
!     i.e., the diagonal portion of the matrix/vector product.
!
      do i = 1, npolelocgroup
         iglobgroup = ipolegroup(poleglobgroup(i))
         iglob = globglobgroup(iglobgroup)
         iipole = pollist(iglob)
!
!     if no polarisability, take a negligeable value to allow convergence
!
         if (polarity(iipole).eq.0.0d0) then
            pol = tinypol ** -1
         else
            pol  = polarity(iipole) ** -1
         endif
         do irhs = 1, nrhs
            do j = 1, 3
               efi(j,irhs,i) = efi(j,irhs,i) +&
               &mu(j,irhs,i)*pol
            end do
         end do
      end do
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (uscale)
   deallocate (wscale)
   return
end

!
!> @brief Exchanges the sizes and indexes of the atoms and multipoles of
!> the group of every process.
!>
!> Fills domlengroup, bufbeggroup, globgroup, domlenpolegroup,
!> bufbegpolegroup and poleglobgroup. Collective over the MPI processes.
!> @ingroup parallel
subroutine orderbuffergroup
   use atoms
   use domdec
   use group
   use mpole
   use potent
   use mpi
   implicit none
   integer i,iproc,tag,status(MPI_STATUS_SIZE)
   integer ierr,commloc
   integer count
   integer, allocatable :: reqrec(:), reqsend(:)
!
   if (use_pmecore) then
      commloc = comm_dir
   else
      commloc = COMM_TINKER
   end if
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
!
!     deal with atoms first
!
   domlengroup(rank+1) = nlocatgroup

   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(domlengroup(iproc+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(domlengroup(rank+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
   bufbeggroup(rank+1) = 1
   count = domlengroup(rank+1)
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         if (domlengroup(iproc+1).eq.0) then
            bufbeggroup(iproc+1) = 1
         else
            bufbeggroup(iproc+1) = count + 1
         end if
         count = count + domlengroup(iproc+1)
      end if
   end do
!
!     get the indexes of the atoms in the group frame
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(globgroup(bufbeggroup(iproc+1)),&
         &domlengroup(iproc+1),MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(globgroup,domlengroup(rank+1),MPI_INT,&
         &iproc,tag,COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
      end if
   end do

   do iproc = 1, nproc
      if (iproc.ne.(rank+1)) then
         do i = 1, domlengroup(iproc)
            locgroup(globgroup(bufbeggroup(iproc)+i-1)) =&
            &bufbeggroup(iproc)+i-1
         end do
      end if
   end do
!
!     then deal with multipoles
!
   domlenpolegroup(rank+1) = npolelocgroup
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(domlenpolegroup(iproc+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(domlenpolegroup(rank+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
   bufbegpolegroup(rank+1) = 1
   count = domlenpolegroup(rank+1)
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         if (domlenpolegroup(iproc+1).eq.0) then
            bufbegpolegroup(iproc+1) = 1
         else
            bufbegpolegroup(iproc+1) = count + 1
         end if
         count = count + domlenpolegroup(iproc+1)
      end if
   end do
!
!     get the indexes of the mulipoles in the group frame
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(poleglobgroup(bufbegpolegroup(iproc+1)),&
         &domlenpolegroup(iproc+1),MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(poleglobgroup,domlenpolegroup(rank+1),MPI_INT,&
         &iproc,tag,COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
      end if
   end do

   do iproc = 1, nproc
      if (iproc.ne.(rank+1)) then
         do i = 1, domlenpolegroup(iproc)
            polelocgroup(poleglobgroup(bufbegpolegroup(iproc)+i-1)) =&
            &bufbegpolegroup(iproc)+i-1
         end do
      end if
   end do
!
   deallocate (reqrec)
   deallocate (reqsend)
   return
end
!
!> @brief Sums the contributions to the group fields computed by the other
!> processes (third law of Newton) onto the local group sites.
!>
!> Collective over the MPI processes.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] ef field at the group sites, (3,nrhs,*): the blocks of
!>                   the other processes are sent, the received ones added
!>                   to the local sites
!> @ingroup parallel
subroutine commfieldfull(nrhs,ef)
   use atoms
   use domdec
   use group
   use mpole
   use potent
   use mpi
   implicit none
   integer nrhs,i,j,k,tag,status(MPI_STATUS_SIZE)
   integer ierr,commloc
   integer, allocatable :: reqrec(:), reqsend(:)
   real*8 ef(3,nrhs,*)
   real*8, allocatable :: buffer(:,:,:,:)
!
!     the peers are all the processes (global ranks), as in
!     commdirdirfull: with pme-procs, comm_dir would not hold them all
!     and is null on the reciprocal space processes
!
   commloc = COMM_TINKER
!
   allocate (buffer(3,nrhs,max(npolelocgroup,1),nproc))
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_IRECV(buffer(1,1,1,i),3*nrhs*npolelocgroup,MPI_REAL8,&
         &i-1,tag,commloc,reqrec(i),ierr)
      end if
   end do
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_ISEND(ef(1,1,bufbegpolegroup(i)),&
         &3*nrhs*domlenpolegroup(i),MPI_REAL8,i-1,&
         &tag,commloc,reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         do j = 1, npolelocgroup
            do k = 1, nrhs
               ef(1,k,j) = ef(1,k,j) + buffer(1,k,j,i)
               ef(2,k,j) = ef(2,k,j) + buffer(2,k,j,i)
               ef(3,k,j) = ef(3,k,j) + buffer(3,k,j,i)
            end do
         end do
      end if
   end do
!
   deallocate (buffer)
   deallocate (reqrec)
   deallocate (reqsend)
   return
end
!
!> @brief Exchanges the group induced dipoles between all the processes, in
!> three steps chosen by rule.
!>
!> Rule 0 starts the receptions of the dipoles of the other processes,
!> rule 1 starts the sending of the local dipoles, rule 2 waits for the
!> communications to be done; any other value is a fatal error.
!> @param[in] nrhs number of right hand sides
!> @param[in] rule step: 0 receive, 1 send, 2 wait
!> @param[in,out] mu group dipoles, (3,nrhs,npolegroup): local block sent,
!>                   blocks of the other processes received
!> @param[in,out] reqrec MPI requests of the receptions
!> @param[in,out] reqsend MPI requests of the sendings
!> @ingroup parallel
subroutine commdirdirfull(nrhs,rule,mu,reqrec,reqsend)
   use domdec
   use group
   use iounit
   use mpole
   use mpi
   implicit none
   integer nrhs,rule,ierr,status(MPI_STATUS_SIZE),tag,i
   integer :: reqrec(nproc),reqsend(nproc)
   real*8 mu(3,nrhs,npolegroup)
1000 format(' illegal rule in commdirdirfull.')

   if (rule.eq.0) then
!
!     MPI : begin reception
!
      do i = 1, nproc
         if (i.ne.(rank+1)) then
            tag = 1
            call MPI_IRECV(mu(1,1,bufbegpolegroup(i)),&
            &3*nrhs*domlenpolegroup(i),MPI_REAL8,i-1,tag,&
            &COMM_TINKER,reqrec(i),ierr)
         end if
      end do

   else if (rule.eq.1) then
!
      do i = 1, nproc
         if (i.ne.(rank+1)) then
            tag = 1
            call MPI_ISEND(mu,3*nrhs*npolelocgroup,&
            &MPI_REAL8,i-1,tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
   else if (rule.eq.2) then
      do i = 1, nproc
         if (i.ne.(rank+1)) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nproc
         if (i.ne.(rank+1)) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if

   return
end
!
!> @brief Sums the group polarization gradient (depgroup) computed by the
!> other processes onto the local group atoms.
!>
!> Collective over the MPI processes.
!> @ingroup parallel
subroutine commforcesgroup
   use sizes
   use atoms
   use deriv
   use domdec
   use group
   use potent
   use mpi
   implicit none
   integer i,tag,ierr
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:)
   integer status(MPI_STATUS_SIZE)
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(3,max(1,nlocatgroup),nproc))
!      buffer = 0d0
!      buffers = 0d0
!
!     MPI : begin reception in buffer
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_IRECV(buffer(1,1,i),3*nlocatgroup,&
         &MPI_REAL8,i-1,tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
!     MPI : begin sending
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         tag = 1
         call MPI_ISEND(depgroup(1,bufbeggroup(i)),&
         &3*domlengroup(i),&
         &MPI_REAL8,i-1,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nproc
      if (i.ne.(rank+1)) then
         depgroup(:,1:nlocatgroup) = depgroup(:,1:nlocatgroup) +&
         &buffer(:,1:nlocatgroup,i)
      end if
   end do
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (buffer)
   return
end
