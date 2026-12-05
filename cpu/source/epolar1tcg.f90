!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine epolar1tcg  --  induced dipole energy & gradient  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file epolar1tcg.f90
!> @brief Polarization energy and gradient with the truncated conjugate
!> gradient (TCG) method.
!
!> @brief Induced dipole polarization energy (ep) and gradient (dep) with the
!> TCG method.
!>
!> Refits the peek step omega (TCG-PEEK, omegafit) when omegafitstep,
!> resets the direct space T matrix and calls epolar1tcg1 or epolar1tcg2
!> according to the order: tcgordershort for the short range real space
!> part of RESPA1 (use_polarshortreal), tcgorder otherwise (the integrators
!> set the other tcg* parameters to their short range values). Charge
!> penetration and other orders are fatal errors.
!> No polarization virial is computed (direct or reciprocal space): mdinit
!> enforces the Monte Carlo barostat with polar-alg 3, but the pressure
!> printed by the dynamics and the virial of thp_get_virial miss the
!> polarization part.
!> @ingroup polarization
subroutine epolar1tcg
   use domdec
   use inform
   use iounit
   use polpot
   use potent
   implicit none
   integer order
1000 format(' illegal tcg order')
1010 format(' charge penetration not compatible with tcg')
!
   if (deb_Path) write(iout,*), 'epolar1tcg '
!

   if (use_chgpen) then
      if (rank.eq.0) write(iout,1010)
      call fatal
   end if
!
!     recompute the optimal value for omega (TCG-PEEK) if needed
!
   if (omegafitstep) call omegafit
!
!     the direct space T matrix is computed again for this evaluation
!
   call tmat_reset
!
!     choose the method for summing over polarization interactions
!     (the short range real space part of respa1 has its own order; the
!     integrators set the other tcg* parameters to their short range values)
!
   if (use_polarshortreal) then
      order = tcgordershort
   else
      order = tcgorder
   end if
   if (order.eq.1) then
      call epolar1tcg1
   else if (order.eq.2) then
      call epolar1tcg2
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!     ########################################################################
!     ##                                                                    ##
!     ##  subroutine epolar1tcg1  --  Ewald polarization energy             ##
!     ##                               and grad with tcg1                   ##
!     ##                                                                    ##
!     ########################################################################
!
!
!> @brief Induced dipole polarization energy (ep) and gradient (dep) with the
!> TCG1 method.
!>
!> \f$ E_p = -\frac{1}{2} f \mu_d \cdot E_p \f$ with \f$f\f$ = electric/dielec;
!> the analytical gradient goes through the derivatives of the energy with
!> respect to the fields, contracted with the field derivatives, plus the
!> torques (steps 1 to 7 in the code). Optional guess, preconditioner and
!> peek step (tcgguess, tcgprec, tcgpeek). The dot products are reduced
!> over COMM_TINKER (collective). With separate cores for PME, the direct
!> and reciprocal space ranks each do their part ("if (dodir)" and
!> "if (dorec)" blocks) with the building blocks of tcgstuff.f90
!> (tcg_Tprod, pol_dir2rec...). Stores the dipoles of the local sites in
!> uind and uinp.
!> @ingroup polarization
subroutine epolar1tcg1
   use atmlst
   use chgpot
   use deriv
   use domdec
   use energi
   use inform
   use iounit
   use mpole
   use pme
   use polar
   use polpot
   use mpi
   implicit none
   integer, parameter :: nrhs = 2
   logical :: dodir, dorec, pol_dodir, pol_dorec
   integer :: kk, irhs, ierr, kkpole, kglob, kloc, betac
   real*8 :: f, sprod, sp0, sp1, omega, spp1, ap1a0, ap11a,&
   &ap11, ap12, ap2a0, ap21, e
   real*8, dimension(nrhs) :: n0, t4, t1, a10, a11, a12, a21
   real*8 :: dots(2*nrhs+3), fphidum(1)

   real*8, allocatable, dimension(:,:,:,:) :: adte
   real*8, allocatable, dimension(:,:,:) :: dEnedt,efi,r0,r0bis,mu0,Tr0,&
   &mu_tcg1,adme,ade,adtebis,aefi,ar0,atr0,tefi,tmpbigbis,mupeek,taefi,&
   &tmpbig,oldr0,oldTr0,oldefi,oldaefi,tmpbig2,Tmu0,efibis,aefibis,&
   &mu0bis,oldefibis,fphie,fphiae,fphir0,fphitr0,fphitae,fphite,fphiar0,&
   &fphiatr0,fphimu0,ar0bis,Tr0bis,denedtbis,Tmu0bis,aTr0bis,Taefibis,&
   &mupeekbis,Tefibis,oldaefibis

   real*8, allocatable, dimension(:,:) :: torq_mu,torq_t,dEnedmu,dEnedr,&
   &arr_dEp,arr_depbis,arr_dEd,arr_dedbis,adtb,adtbbis,adebis,&
   &admebis,denedrbis,denedmubis,torq_mubis,torq_tbis,arrA,arrTA,arraTA,&
   &fphiarrded,fphiarrdep,fphiarrA,fphiaTA,fphiarrdTr0,arr_dtr0,&
   &arr_dtr0bis,arrAbis,arrTAbis,arraTAbis
!
   if (deb_Path) write(iout,*), 'epolar1tcg1 '
!
   dodir = pol_dodir()
   dorec = pol_dorec()

   allocate(adte(3,3,nrhs,max(1,npolebloc)),denedt(3,3,max(1,npolebloc)),&
   &adtebis(3,3,max(1,nlocrec2)))
   allocate(efi(3,nrhs,max(1,npolebloc)),r0(3,nrhs,max(1,npolebloc)),&
   &mu0(3,nrhs,max(1,npolebloc)),Tr0(3,nrhs,max(1,npolebloc)),&
   &mu_tcg1(3,nrhs,max(1,npolebloc)),ade(3,nrhs,max(1,npolebloc)),&
   &adme(3,nrhs,max(1,npolebloc)),aefi(3,nrhs,max(1,npolebloc)),&
   &ar0(3,nrhs,max(1,npolebloc)),atr0(3,nrhs,max(1,npolebloc)),&
   &tefi(3,nrhs,max(1,npolebloc)),mupeek(3,nrhs,max(1,npolebloc)),&
   &taefi(3,nrhs,max(1,npolebloc)),tmpbig(3,nrhs,max(1,npolebloc)),&
   &oldr0(3,nrhs,max(1,npolebloc)),oldTr0(3,nrhs,max(1,npolebloc)),&
   &oldefi(3,nrhs,max(1,npolebloc)),Tmu0(3,nrhs,max(1,npolebloc)),&
   &oldaefi(3,nrhs,max(1,npolebloc)),tmpbig2(3,nrhs,max(1,npolebloc)))
   allocate(efibis(3,nrhs,max(1,npolerecloc)),&
   &r0bis(3,nrhs,max(1,npolerecloc)),aefibis(3,nrhs,max(1,npolerecloc)),&
   &oldaefibis(3,nrhs,max(1,npolerecloc)),&
   &mu0bis(3,nrhs,max(1,npolerecloc)),ar0bis(3,nrhs,max(1,npolerecloc)),&
   &Tr0bis(3,nrhs,max(1,npolerecloc)),aTr0bis(3,nrhs,max(1,npolerecloc)),&
   &Tmu0bis(3,nrhs,max(1,npolerecloc)),&
   &Taefibis(3,nrhs,max(1,npolerecloc)),&
   &Tefibis(3,nrhs,max(1,npolerecloc)),&
   &tmpbigbis(3,nrhs,max(1,npolerecloc)),&
   &mupeekbis(3,nrhs,max(1,npolerecloc)),&
   &oldefibis(3,nrhs,max(1,npolerecloc)))
   allocate(fphiE(20,2,max(1,npolerecloc)),fphiae(20,2,max(1,npolerecloc)),&
   &fphir0(20,2,max(1,npolerecloc)),fphiTr0(20,2,max(1,npolerecloc)),&
   &fphiar0(20,2,max(1,npolerecloc)),fphitae(20,2,max(1,npolerecloc)),&
   &fphiatr0(20,2,max(1,npolerecloc)),fphite(20,2,max(1,npolerecloc)),&
   &fphimu0(20,2,max(1,npolerecloc)),fphiarrded(20,max(1,npolerecloc)),&
   &fphiarrdep(20,max(1,npolerecloc)),fphiarrdtr0(20,max(1,npolerecloc)),&
   &fphiarrA(20,max(1,npolerecloc)),fphiaTA(20,max(1,npolerecloc)))
   allocate(torq_mu(3,max(1,nbloc)),torq_t(3,max(1,nbloc)),&
   &denedr(3,max(1,npolebloc)),denedmu(3,max(1,npolebloc)),&
   &arr_ded(3,max(1,npolebloc)),arr_dep(3,max(1,npolebloc)),&
   &arr_dTr0(3,max(1,npolebloc)),adtb(3,max(1,npolebloc)),&
   &arrA(3,max(1,npolebloc)),arrTA(3,max(1,npolebloc)),&
   &arraTA(3,max(1,npolebloc)))
   allocate(arr_dedbis(3,max(1,npolerecloc)),&
   &arr_depbis(3,max(1,npolerecloc)),arr_dTr0bis(3,max(1,npolerecloc)),&
   &arrAbis(3,max(1,npolerecloc)),arrTAbis(3,max(1,npolerecloc)),&
   &arraTAbis(3,max(1,npolerecloc)))
   allocate(adtbbis(3,max(1,nlocrec)),adebis(3,max(1,nlocrec)),&
   &admebis(3,max(1,nlocrec)),denedrbis(3,max(1,nlocrec)),&
   &denedmubis(3,max(1,nlocrec)),denedtbis(3,3,max(1,nlocrec)),&
   &torq_mubis(3,max(1,nlocrec2)),torq_tbis(3,max(1,nlocrec2)))

   f = electric/dielec
   omega = tcgomega

   efi = 0d0
   mu0 = 0d0
   mupeek = 0d0
!
!  1. permanent field E (efi) on the direct and reciprocal space sites,
!     kept unpreconditioned in oldefi
!
   call pol_efld0(nrhs, efi)
   call pol_dir2rec(nrhs, efi, efibis)
   oldefi = efi
   oldefibis = efibis
!
!  2. initial residue r0 (with the guess mu0 = aE, r0 = E - T.mu0) and
!     T.r0 (preconditioned: r0 = a.r0 and T.r0 = a.T.r0, the unscaled
!     ones in oldr0 and oldTr0), and the potentials at the reciprocal
!     space sites (fphi*) used by the gradients
!
   if (.not.tcgguess) then
      if (tcgprec) then
         if (dodir) then
            oldr0 = oldefi
            call diagvec(nrhs, efi, efi)
         end if
         if (dorec) call diagvecrec(nrhs, efibis, efibis)
      else
         oldr0 = efi
      end if
      r0 = efi
      r0bis = efibis
      if (tcgpeek .and. .not.tcgprec) then
!
!        also T.aE, with the direct space parts of both products at once
!
         if (dodir) then
            call diagvec(nrhs, efi, aefi)
            oldaefi = aefi
            call dbletmatxb(nrhs, r0, aefi, Tr0, Taefi)
            call pol_commfield(nrhs,Tr0)
            call pol_commfield(nrhs,Taefi)
         end if
         if (dorec) call diagvecrec(nrhs, r0bis, aefibis)
         call tcg_Tprod(nrhs, r0, r0bis, .true., .true., Tr0, Tr0bis,&
         &fphir0)
         call tcg_Tprod(nrhs, aefi, aefibis, .true., .true., Taefi,&
         &Taefibis, fphiae)
      else
         call tcg_Tprod(nrhs, r0, r0bis, .true., .false., Tr0, Tr0bis,&
         &fphir0)
      end if
      oldTr0 = Tr0
      fphie = fphir0
      if (tcgprec) then
         if (dodir) call diagvec(nrhs, Tr0, Tr0)
         if (dorec) call diagvecrec(nrhs, Tr0bis, Tr0bis)
      end if
      if (dorec) call fftthatplz2(Tr0, Tr0bis, fphitr0)
      if (tcgpeek .and. tcgprec) then
         Tefi = Tr0
         Tefibis = Tr0bis
         fphiTe = fphiTr0
      end if
   else if (.not.tcgprec) then
!
!     guess mu0 = aE
!
      if (dodir) then
         call diagvec(nrhs, efi, aefi)
         mu0 = aefi
         oldaefi = aefi
      end if
      if (dorec) then
         call diagvecrec(nrhs, efibis, aefibis)
         mu0bis = aefibis
         oldaefibis = aefibis
      end if
      call tcg_Tprod(nrhs, aefi, aefibis, .true., .false., Taefi,&
      &Taefibis, fphiae)
      fphimu0 = fphiae
      r0 = efi - Taefi
      r0bis = efibis - Taefibis
      oldr0 = r0
      call tcg_Tprod(nrhs, r0, r0bis, .true., .false., Tr0, Tr0bis,&
      &fphir0)
      oldTr0 = Tr0
      if (dorec) then
         call fftthatplz2(Tr0, Tr0bis, fphitr0)
         call fftthatplz2(efi, efibis, fphiE)
      end if
   else
!
!     preconditioned, guess mu0 = aE (efi = aE too)
!
      if (dodir) call diagvec(nrhs, efi, efi)
      if (dorec) call diagvecrec(nrhs, efibis, efibis)
      mu0 = efi
      aefi = mu0
      oldaefi = mu0
      mu0bis = efibis
      aefibis = mu0bis
      oldaefibis = aefibis
      call tcg_Tprod(nrhs, mu0, mu0bis, .true., .false., Tmu0, Tmu0bis,&
      &fphimu0)
      fphiE = fphimu0
      oldr0 = oldefi - Tmu0
      r0bis = oldefibis - Tmu0bis
      if (dodir) call diagvec(nrhs, oldr0, r0)
      if (dorec) call diagvecrec(nrhs, r0bis, r0bis)
      if (tcgpeek) then
         if (dodir) call diagvec(nrhs, Tmu0, Tefi)
         if (dorec) then
            call diagvecrec(nrhs, Tmu0bis, Tefibis)
            call fftthatplz2(Tefi, Tefibis, fphiTe)
         end if
      end if
      call tcg_Tprod(nrhs, r0, r0bis, .true., .false., Tr0, Tr0bis,&
      &fphir0)
      oldTr0 = Tr0
      if (dodir) call diagvec(nrhs, Tr0, Tr0)
      if (dorec) then
         call diagvecrec(nrhs, Tr0bis, Tr0bis)
         call fftthatplz2(Tr0, Tr0bis, fphitr0)
      end if
   end if
!
!  peek step without preconditioner: aT.aE, a.r0 and a.T.r0
!
   if (tcgpeek .and. .not.tcgprec) then
      if (dodir) then
         call diagvec(nrhs, r0, ar0)
         call diagvec(nrhs, Tr0, aTr0)
      end if
      if (dorec) then
         call fftthatplz2(Taefi, Taefibis, fphitae)
         call diagvecrec(nrhs, r0bis, ar0bis)
         call diagvecrec(nrhs, Tr0bis, aTr0bis)
         call fftthatplz2(ar0, ar0bis, fphiar0)
         call fftthatplz2(aTr0, aTr0bis, fphiatr0)
      end if
   end if
!
!  3. the scalars of the method
!
   dots = 0d0
   if (dodir) then
      do irhs = 1,nrhs
         dots(irhs) = sprod(3*npoleloc, oldr0(:,irhs,:), r0(:,irhs,:))
         dots(nrhs+irhs) = sprod(3*npoleloc,r0(:,irhs,:),oldTr0(:,irhs,:))
      end do
      dots(2*nrhs+1) = sprod(3*npoleloc, r0(:,1,:), oldefi(:,2,:))
      dots(2*nrhs+2) = sprod(3*npoleloc, Tr0(:,1,:), oldefi(:,2,:))
      if (tcgpeek .and. .not.tcgprec) then
         dots(2*nrhs+3) = sprod(3*npoleloc, oldaefi(:,2,:), Tr0(:,1,:))
      else if (tcgpeek) then
         dots(2*nrhs+3) = sprod(3*npoleloc, oldefi(:,2,:), Tr0(:,1,:))
      end if
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,2*nrhs+3,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   n0 = dots(1:nrhs)
   t1 = dots(nrhs+1:2*nrhs)
   sp0 = dots(2*nrhs+1)
   sp1 = dots(2*nrhs+2)
   spp1 = dots(2*nrhs+3)
   t4 = n0/t1
!
!  4. the induced dipoles and the energy
!
   if (dodir) then
      do irhs = 1, nrhs
         mu_tcg1(:,irhs,:) =  mu0(:,irhs,:) + t4(irhs) * r0(:,irhs,:)
      end do
      if (tcgpeek .and. tcgprec) then
         mupeek(:,:,1:npolebloc) = omega*r0(:,:,1:npolebloc)&
         &- omega*t4(1)*Tr0(:,:,1:npolebloc)
         mu_tcg1 = mu_tcg1 + mupeek
      else if (tcgpeek) then
         mupeek(:,:,1:npolebloc) = omega*ar0(:,:,1:npolebloc)&
         &- omega*t4(1)*aTr0(:,:,1:npolebloc)
         mu_tcg1(:,:,1:npolebloc) = mu_tcg1(:,:,1:npolebloc)&
         &+ mupeek(:,:,1:npolebloc)
      end if
      e = sprod(3*npoleloc, oldefi(:,2,:), mu_tcg1(:,1,:))
      ep = -0.5d0*e*f
!
!     store the dipoles of the local sites in the module, for the
!     dipole output (as epolar3tcg)
!
      do kk = 1, npoleloc
         kkpole = poleglob(kk)
         uind(:,kkpole) = mu_tcg1(:,1,kk)
         uinp(:,kkpole) = mu_tcg1(:,2,kk)
      end do
   end if
   if (dorec) then
      if (tcgpeek .and. tcgprec) then
         mupeekbis(:,:,1:npolerecloc) =&
         &omega*r0bis(:,:,1:npolerecloc)&
         &- omega*t4(1)*Tr0bis(:,:,1:npolerecloc)
      else if (tcgpeek) then
         mupeekbis(:,:,1:npolerecloc) = omega*ar0bis(:,:,1:npolerecloc)&
         &- omega*t4(1)*aTr0bis(:,:,1:npolerecloc)
      end if
   end if
!
!  5. the derivatives of the energy with respect to the fields
!
   a10(1) = t4(1)
   a10(2) = 0d0
   a11(1) = 2d0*sp0/t1(1)
   a11(2) = t4(1)
   a12(1) = -2d0*sp0*n0(1)/(t1(1)*t1(1))
   a12(2) = 0d0
   a21 = - sp0*n0/(t1*t1)

   if (dodir) then
      arr_dEd = a10(1)*efi(:,2,:)&
      &+ a11(1)*r0(:,1,:)&
      &+ a12(1)*Tr0(:,1,:)
      arr_dEp = a11(2)*r0(:,1,:)
      arr_dTr0 = a21(1)*r0(:,1,:)
   end if
   if (dorec) then
      arr_dEdbis = a10(1)*efibis(:,2,:)&
      &+ a11(1)*r0bis(:,1,:)&
      &+ a12(1)*Tr0bis(:,1,:)
      arr_dEpbis = a11(2)*r0bis(:,1,:)
      arr_dTr0bis = a21(1)*r0bis(:,1,:)
      fphiarrded = a10(1)*fphie(:,2,:)&
      &+ a11(1)*fphir0(:,1,:)&
      &+ a12(1)*fphitr0(:,1,:)
      fphiarrdep = a11(2)*fphir0(:,1,:)
      fphiarrdtr0 = a21(1)*fphir0(:,1,:)
   end if

   if (tcgpeek) then
      ap1a0 = omega
      ap11a = -t4(1)*omega
      ap11 = -2d0*spp1*omega/t1(1)
      ap12 = 2d0*n0(1)*spp1*omega/(t1(1)*t1(1))
      ap2a0 = -t4(1)*omega
      ap21 = n0(1)*spp1*omega/(t1(1)*t1(1))
   end if
   if (tcgpeek .and. .not.tcgprec) then
      if (dodir) then
         arr_dEp = arr_dEp + mupeek(:,1,:)
         arr_dEd = arr_dEd + ap1a0*aefi(:,2,:)&
         &+ ap11a*Taefi(:,2,:)&
         &+ ap11*r0(:,1,:)&
         &+ ap12*Tr0(:,1,:)
         arr_dTr0 = arr_dTr0 + ap21*r0(:,1,:)&
         &+ ap2a0*aefi(:,2,:)
      end if
      if (dorec) then
         arr_dEpbis = arr_dEpbis + mupeekbis(:,1,:)
         arr_dEdbis = arr_dEdbis + ap1a0*aefibis(:,2,:)&
         &+ ap11a*Taefibis(:,2,:)&
         &+ ap11*r0bis(:,1,:)&
         &+ ap12*Tr0bis(:,1,:)
         arr_dTr0bis = arr_dTr0bis + ap21*r0bis(:,1,:)&
         &+ ap2a0*aefibis(:,2,:)
         fphiarrdep = fphiarrdep&
         &+ omega*fphiar0(:,1,:)&
         &- omega*t4(1)*fphiatr0(:,1,:)
         fphiarrded = fphiarrded&
         &+ ap1a0*fphiae(:,2,:)&
         &+ ap11a*fphiTae(:,2,:)&
         &+ ap11* fphir0(:,1,:)&
         &+ ap12* fphiTr0(:,1,:)
         fphiarrdTr0 = fphiarrdTr0&
         &+ ap21 *fphir0(:,1,:)&
         &+ ap2a0*fphiae(:,2,:)
      end if
   else if (tcgpeek) then
      if (dodir) then
         arr_dEp = arr_dEp + mupeek(:,1,:)
         arr_dEd = arr_dEd + ap1a0*efi(:,2,:)&
         &+ ap11a*Tefi(:,2,:)&
         &+ ap11*r0(:,1,:)&
         &+ ap12*Tr0(:,1,:)
         arr_dTr0 = arr_dTr0&
         &+ ap21*r0(:,1,:)&
         &+ ap2a0*efi(:,2,:)
      end if
      if (dorec) then
         arr_dEpbis = arr_dEpbis + mupeekbis(:,1,:)
         arr_dEdbis = arr_dEdbis + ap1a0*efibis(:,2,:)&
         &+ ap11a*Tefibis(:,2,:)&
         &+ ap11*r0bis(:,1,:)&
         &+ ap12*Tr0bis(:,1,:)
         arr_dTr0bis = arr_dTr0bis + ap21*r0bis(:,1,:)+&
         &ap2a0*efibis(:,2,:)
         fphiarrdEp = fphiarrdEp&
         &+ omega*fphir0(:,1,:)&
         &- omega*t4(1)*fphitr0(:,1,:)
         fphiarrdEd = fphiarrdEd&
         &+ ap1a0*fphie(:,2,:)&
         &+ ap11a*fphiTe(:,2,:)&
         &+ ap11 *fphir0(:,1,:)&
         &+ ap12 *fphiTr0(:,1,:)
         fphiarrdTr0 = fphiarrdTr0&
         &+ ap21 *fphir0(:,1,:)&
         &+ ap2a0*fphie(:,2,:)
      end if
   end if
!
!  6. contraction with the derivatives of the fields (with the guess, it
!     also needs A = dE/dEd and T.A)
!
   denedr = 0d0
   denedmu = 0d0
   denedt = 0d0
   if (tcgguess) then
      arrA = arr_ded
      tmpbig(:,1,:) = arrA
      tmpbig(:,2,:) = arrA
      call pol_dirdir(nrhs, tmpbig)
      arrAbis = arr_dedbis
      tmpbigbis(:,1,:) = arrAbis
      tmpbigbis(:,2,:) = arrAbis
      fphiarrA = fphiarrded
      call pol_apply_T(nrhs, tmpbig, tmpbigbis, tmpbig2, .false., fphidum,&
      &.true., .false.)
      arrTA(:,1:npoleloc) = tmpbig2(:,1,1:npoleloc)
      call pol_dirdir(1, arrTA)
      call pol_dir2rec(1, arrTA, arrTAbis)
      if (dodir) then
         call diagvec(1, arrTA, arraTA)
         arr_ded = mu0(:,2,:) + arrA - arraTA
         arr_dep = arr_dep + mu0(:,1,:)
         call scalderfieldzmat3( arr_ded, arr_dep,&
         &arr_dtr0, r0(:,1,:),&
         &-arrA, oldaefi(:,1,:),&
         &ade, adme, adte, adtb)
         denedr =  ade(:,1,:)    + ade(:,2,:)    + adtb
         denedmu=  adme(:,1,:)   + adme(:,2,:)
         denedt =  adte(:,:,1,:) + adte(:,:,2,:)
      end if
      if (dorec) then
         call diagvecrec(1, arrTAbis, arraTAbis)
         call fftthatplz(arraTa, arraTAbis, fphiaTA)
         arr_dedbis = mu0bis(:,2,:) + arrAbis - arraTAbis
         fphiarrded= fphimu0(:,2,:) + fphiarrded- fphiaTA
         arr_depbis = arr_depbis + mu0bis(:,1,:)
         fphiarrdep= fphiarrdep+ fphimu0(:,1,:)
         call scalderfieldzmatrec3(&
         &arr_ded,arr_dedbis, fphiarrded,&
         &arr_dep,arr_depbis,fphiarrdep,&
         &arr_dtr0,arr_dtr0bis,fphiarrdtr0,&
         &r0(:,1,:),r0bis(:,1,:),fphir0(:,1,:),&
         &- arrA, - arrAbis, - fphiarrA,&
         &oldaefi(:,1,:),oldaefibis(:,1,:),&
         &fphimu0(:,1,:),adebis, admebis,&
         &adtebis, adtbbis&
         &)
         denedrbis = adebis + adtbbis
         denedmubis = admebis
         denedtbis = adtebis
      end if
   else
      if (dodir) then
         call scalderfieldzmat1(&
         &arr_ded, arr_dep, arr_dtr0,r0(:,1,:),&
         &ade,adme,adte,adtb&
         &)
         denedr =   ade(:,1,:)  + ade(:,2,:)  + adtb
         denedmu=  adme(:,1,:)   + adme(:,2,:)
         denedt =  adte(:,:,1,:) + adte(:,:,2,:)
      end if
      if (dorec) then
         call scalderfieldzmatrec1(&
         &arr_ded,arr_dedbis, fphiarrded,&
         &arr_dep,arr_depbis,fphiarrdep,&
         &arr_dtr0,arr_dtr0bis,fphiarrdtr0,&
         &r0(:,1,:),r0bis(:,1,:),fphir0(:,1,:),&
         &adebis, admebis, adtebis, adtbbis&
         &)
         denedrbis =  adebis + adtbbis
         denedmubis=  admebis
         denedtbis =  adtebis
      end if
   end if
!
!  7. the gradients, with the torques: dEne/dmuP * dmuP/dr
!
   if (dodir) then
      call torquetcg_dir(torq_mu,torq_t,denedmu,denedt)
      dep = 0d0
      do kk = 1, npolebloc
         kkpole = poleglob(kk)
         kglob = ipole(kkpole)
         kloc = loc(kglob)
         do betac = 1, 3
            dep(betac,kloc) =  -.5d0*denedr(betac,kk)*f
         end do
      end do
      dep(:,:) = dep(:,:)-0.5d0*f*(torq_mu(:,:)+torq_t(:,:))
   end if
   if (dorec) then
      call torquetcg_rec(torq_mubis,torq_tbis,denedmubis,denedtbis)
      deprec = 0d0
      do kk = 1, npolerecloc
         kglob = ipole(polerecglob(kk))
         kloc = locrec(kglob)
         do betac = 1, 3
            deprec(betac,kloc) =  -.5d0*f*denedrbis(betac,kk)
         end do
      end do
      deprec(:,:) = deprec(:,:)-0.5d0*f*(torq_mubis(:,:)+torq_tbis(:,:))
   end if
!
   return
end
