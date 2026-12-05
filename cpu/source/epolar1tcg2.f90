!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################################
!     ##                                                                                ##
!     ##  subroutine epolar1tcg2  --  Ewald polarization energy and grad with tcg2      ##
!     ##                                                                                ##
!     ####################################################################################
!
!
!> @file epolar1tcg2.f90
!> @brief Polarization energy and gradient with the TCG2 method.
!
!> @brief Induced dipole polarization energy (ep) and gradient (dep) with the
!> TCG2 method.
!>
!> Computes TCG2 dipoles with no refinement (except the preconditioner if
!> tcgprec), with a minimal number of FFTs and matrix-vector products:
!> 4 matvecs (efi, Tr0, T2r0, T3r0) and 5 FFTs (efi, r0, Tr0, T2r0, T3r0).
!> Optional guess and peek step (tcgguess, tcgpeek). The dot products are
!> reduced over COMM_TINKER (collective). With separate cores for PME, the
!> direct and reciprocal space ranks each do their part (see epolar1tcg1).
!> Stores the dipoles of the local sites in uind and uinp.
!> Called by epolar1tcg.
!> @ingroup polarization
subroutine epolar1tcg2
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
   integer :: betac, kk, k, ierr, kglob, kkpole, kloc
   real*8 :: f, sprod, sp1, sp0, b1, b2, a10, a1m1, a11, a12,&
   &a13, a14, a20, a21, a22, a23, a31, a41, a32, ap10a,&
   &ap11a, ap12a, ap11, ap12, ap13, ap14, ap2a0, ap21a,&
   &ap21, ap22, ap23, ap3a0, ap31, ap32, ap41, spp1, spp2,&
   &omega, k1, k2, k3
   real*8, dimension(nrhs) :: n0, t1, t4, np1, t2, t9, t8, t3, t10, g1
   real*8 :: dots(2*nrhs+4), fphidum(1)
   real*8, allocatable, dimension(:,:,:,:) ::adte
   real*8, allocatable, dimension(:,:,:) :: denedt,denedtbis,&
   &mu_tcg2,efi,efibis,oldefibis,Tr0,Tr0bis,T2r0,T2r0bis,r0,r0bis,&
   &T3r0,T3r0bis,Tefi,Tefibis,oldr0,oldTr0,oldefi,ade,adme,&
   &fphiTr0,fphit2r0,fphit3r0,fphiTE,fphir0,fphiE,adtebis,&
   &aefi,aefibis,oldaefi,Taefi,Taefibis,T2aefi,T2aefibis,aTr0,aTr0bis,&
   &aT2r0,aT2r0bis,mupeek,fphiae,fphiTae,fphiT2ae,fphiaTr0,fphiaT2r0,&
   &mu0,mu0bis,Tmu0,Tmu0bis,fphimu0,tmpbig,tmpbigbis,tmpbig2,ar0,ar0bis,&
   &fphiar0,T2efi,T2efibis,fphiT2e
   real*8, allocatable, dimension(:,:) :: torq_t,torq_mu,torq_tbis,&
   &torq_mubis,denedmu,denedmubis,denedr,denedrbis,arr_ded,&
   &arr_dedbis,arr_dep,arr_depbis,adtb,adtbbis,arr_dtr0,arr_dtr0bis,&
   &arr_dTTr0,arr_dttr0bis,arr_dTT2r0,arr_dtt2r0bis,fphiarrdep,&
   &fphiarrded,fphiarrdtr0,fphiarrdttr0,fphiarrdtt2r0,adebis,admebis,&
   &arrA,arrAbis,arrTA,arrTAbis,arraTA,arraTAbis,fphiarrA,fphiaTA
!
   if (deb_Path) write(iout,*), 'epolar1tcg2 '
!
   dodir = pol_dodir()
   dorec = pol_dorec()

   allocate(adte(3,3,nrhs,max(1,npolebloc)),adtebis(3,3,max(1,nlocrec)))
   allocate(denedt(3,3,max(1,npolebloc)),denedtbis(3,3,max(1,npolerecloc)))
   allocate(mu_tcg2(3,nrhs,max(1,npolebloc)),efi(3,nrhs,max(1,npolebloc)),&
   &Tr0(3,nrhs,max(1,npolebloc)),T2r0(3,nrhs,max(1,npolebloc)),&
   &r0(3,nrhs,max(1,npolebloc)),T3r0(3,nrhs,max(1,npolebloc)),&
   &Tefi(3,nrhs,max(1,npolebloc)),ade(3,nrhs,max(1,npolebloc)),&
   &adme(3,nrhs,max(1,npolebloc)),oldr0(3,nrhs,max(1,npolebloc)),&
   &oldTr0(3,nrhs,max(1,npolebloc)),oldefi(3,nrhs,max(1,npolebloc)))
   allocate(efibis(3,nrhs,max(1,npolerecloc)),&
   &r0bis(3,nrhs,max(1,npolerecloc)),Tr0bis(3,nrhs,max(1,npolerecloc)),&
   &T2r0bis(3,nrhs,max(1,npolerecloc)),T3r0bis(3,nrhs,max(1,npolerecloc)),&
   &Tefibis(3,nrhs,max(1,npolerecloc)),&
   &oldefibis(3,nrhs,max(1,npolerecloc)),&
   &adebis(3,max(1,nlocrec)),admebis(3,max(1,nlocrec)))
   allocate(fphitr0(20,2,max(1,npolerecloc)),&
   &fphit2r0(20,2,max(1,npolerecloc)),fphit3r0(20,2,max(1,npolerecloc)),&
   &fphitE(20,2,max(1,npolerecloc)),fphir0(20,2,max(1,npolerecloc)),&
   &fphiE(20,2,max(1,npolerecloc)))
   allocate(aefi(3,nrhs,max(1,npolebloc)),oldaefi(3,nrhs,max(1,npolebloc)),&
   &Taefi(3,nrhs,max(1,npolebloc)),T2aefi(3,nrhs,max(1,npolebloc)),&
   &aTr0(3,nrhs,max(1,npolebloc)),aT2r0(3,nrhs,max(1,npolebloc)),&
   &mupeek(3,nrhs,max(1,npolebloc)))
   allocate(aefibis(3,nrhs,max(1,npolerecloc)),&
   &Taefibis(3,nrhs,max(1,npolerecloc)),&
   &T2aefibis(3,nrhs,max(1,npolerecloc)),&
   &aTr0bis(3,nrhs,max(1,npolerecloc)),&
   &aT2r0bis(3,nrhs,max(1,npolerecloc)))
   allocate(ar0(3,nrhs,max(1,npolebloc)),T2efi(3,nrhs,max(1,npolebloc)),&
   &ar0bis(3,nrhs,max(1,npolerecloc)),T2efibis(3,nrhs,max(1,npolerecloc)),&
   &fphiar0(20,2,max(1,npolerecloc)),fphiT2e(20,2,max(1,npolerecloc)))
   allocate(mu0(3,nrhs,max(1,npolebloc)),Tmu0(3,nrhs,max(1,npolebloc)),&
   &tmpbig(3,nrhs,max(1,npolebloc)),tmpbig2(3,nrhs,max(1,npolebloc)),&
   &mu0bis(3,nrhs,max(1,npolerecloc)),Tmu0bis(3,nrhs,max(1,npolerecloc)),&
   &tmpbigbis(3,nrhs,max(1,npolerecloc)),fphimu0(20,2,max(1,npolerecloc)))
   allocate(arrA(3,max(1,npolebloc)),arrTA(3,max(1,npolebloc)),&
   &arraTA(3,max(1,npolebloc)),arrAbis(3,max(1,npolerecloc)),&
   &arrTAbis(3,max(1,npolerecloc)),arraTAbis(3,max(1,npolerecloc)),&
   &fphiarrA(20,max(1,npolerecloc)),fphiaTA(20,max(1,npolerecloc)))
   allocate(fphiae(20,2,max(1,npolerecloc)),fphiTae(20,2,max(1,npolerecloc)),&
   &fphiT2ae(20,2,max(1,npolerecloc)),fphiaTr0(20,2,max(1,npolerecloc)),&
   &fphiaT2r0(20,2,max(1,npolerecloc)))
   allocate(fphiarrded(20,max(1,npolerecloc)),&
   &fphiarrdep(20,max(1,npolerecloc)),fphiarrdtr0(20,max(1,npolerecloc)),&
   &fphiarrdttr0(20,max(1,npolerecloc)),&
   &fphiarrdtt2r0(20,max(1,npolerecloc)))
   allocate(torq_mu(3,max(1,nbloc)),torq_t(3,max(1,nbloc)),&
   &torq_mubis(3,max(1,nlocrec2)),torq_tbis(3,max(1,nlocrec2)),&
   &denedmu(3,max(1,npolebloc)),denedr(3,max(1,npolebloc)),&
   &arr_ded(3,max(1,npolebloc)),denedrbis(3,max(1,nlocrec)),&
   &denedmubis(3,max(1,nlocrec)),arr_dedbis(3,max(1,npolerecloc)),&
   &arr_depbis(3,max(1,npolerecloc)),arr_dep(3,max(1,npolebloc)),&
   &adtb(3,max(1,npolebloc)),adtbbis(3,max(1,nlocrec)),&
   &arr_dtr0(3,max(1,npolebloc)),arr_dtr0bis(3,max(1,npolerecloc)),&
   &arr_dTTr0(3,max(1,npolebloc)),arr_dTTr0bis(3,max(1,npolerecloc)),&
   &arr_dTT2r0(3,max(1,npolebloc)),arr_dTT2r0bis(3,max(1,npolerecloc)))

   f = electric/dielec
   omega = tcgomega
!
!  1. permanent field E (efi), kept unpreconditioned in oldefi, and
!     r0 = E (preconditioned: r0 = aE)
!
   efi = 0d0
   call pol_efld0(nrhs, efi)
   call pol_dir2rec(nrhs, efi, efibis)
   oldefi = efi
   oldefibis = efibis
!
!  peek step: aE (with the guess, it is mu0)
!
   if (tcgpeek .and. .not.tcgguess) then
      if (dodir) then
         call diagvec(nrhs, efi, aefi)
         oldaefi = aefi
      end if
      if (dorec) call diagvecrec(nrhs, efibis, aefibis)
   end if
   if (tcgprec) then
      if (dodir) call diagvec(nrhs, efi, efi)
      if (dorec) call diagvecrec(nrhs, efibis, efibis)
   end if
   if (tcgguess) then
!
!     guess mu0 = aE: r0 = E - T.mu0, and also T.E (Tefi) with its
!     potential for the derivatives (preconditioned, mu0 is efi)
!
      if (dodir) call diagvec(nrhs, oldefi, mu0)
      if (dorec) call diagvecrec(nrhs, oldefibis, mu0bis)
      if (tcgprec) then
         call tcg_Tprod(nrhs, efi, efibis, .true., .false., Tefi,&
         &Tefibis, fphiE)
         Tmu0 = Tefi
         Tmu0bis = Tefibis
         fphimu0 = fphiE
      else
         if (dodir) then
            call dbletmatxb(nrhs, efi, mu0, Tefi, Tmu0)
            call pol_commfield(nrhs,Tefi)
            call pol_commfield(nrhs,Tmu0)
         end if
         call tcg_Tprod(nrhs, mu0, mu0bis, .true., .true., Tmu0,&
         &Tmu0bis, fphimu0)
         call tcg_Tprod(nrhs, efi, efibis, .true., .true., Tefi,&
         &Tefibis, fphiE)
      end if
      oldaefi = mu0
      if (tcgpeek .and. .not.tcgprec) then
         aefi = mu0
         aefibis = mu0bis
         Taefi = Tmu0
         Taefibis = Tmu0bis
         fphiae = fphimu0
      end if
      r0 = oldefi - Tmu0
      r0bis = oldefibis - Tmu0bis
      oldr0 = r0
      if (tcgprec) then
         if (dodir) then
            call diagvec(nrhs, Tefi, Tefi)
            call diagvec(nrhs, r0, r0)
         end if
         if (dorec) then
            call diagvecrec(nrhs, r0bis, r0bis)
            call diagvecrec(nrhs, Tefibis, Tefibis)
         end if
      end if
      if (dorec .and. .not.(tcgpeek .and. tcgprec))&
      &call fftthatplz2(Tefi,Tefibis, fphiTE)
   else
      oldr0 = oldefi
      r0 = efi
      r0bis = efibis
   end if
!
!  2. T.r0, T2.r0 and T3.r0 (preconditioned: a.T.r0...), with their
!     potentials at the reciprocal space sites
!
   if (tcgpeek .and. .not.tcgprec .and. tcgguess) then
!
!     also T.(T.aE), with the direct space parts of both products at once
!
      if (dodir) then
         call dbletmatxb(nrhs, r0, Taefi, Tr0, T2aefi)
         call pol_commfield(nrhs,Tr0)
         call pol_commfield(nrhs,T2aefi)
      end if
      call tcg_Tprod(nrhs, r0, r0bis, .true., .true., Tr0, Tr0bis, fphir0)
      call tcg_Tprod(nrhs, Taefi, Taefibis, .true., .true., T2aefi,&
      &T2aefibis, fphiTae)
      if (dorec) call fftthatplz2(T2aefi, T2aefibis, fphiT2ae)
   else if (tcgpeek .and. .not.tcgprec) then
!
!     also T.aE, with the direct space parts of both products at once
!
      if (dodir) then
         call dbletmatxb(nrhs, r0, aefi, Tr0, Taefi)
         call pol_commfield(nrhs,Tr0)
         call pol_commfield(nrhs,Taefi)
      end if
      call tcg_Tprod(nrhs, r0, r0bis, .true., .true., Tr0, Tr0bis, fphir0)
      call tcg_Tprod(nrhs, aefi, aefibis, .true., .true., Taefi,&
      &Taefibis, fphiae)
   else
      call tcg_Tprod(nrhs, r0, r0bis, .true., .false., Tr0, Tr0bis,&
      &fphir0)
   end if
   oldTr0 = Tr0
   if (tcgprec) then
      if (dodir) call diagvec(nrhs, Tr0, Tr0)
      if (dorec) call diagvecrec(nrhs, Tr0bis, Tr0bis)
   end if
   if (.not.tcgguess) then
      fphiE = fphir0
      Tefi = Tr0
      Tefibis = Tr0bis
   end if

   if (tcgpeek .and. .not.tcgprec .and. .not.tcgguess) then
!
!     also T.T.aE, with the direct space parts of both products at once
!
      if (dodir) then
         call dbletmatxb(nrhs, Tr0, Taefi, T2r0, T2aefi)
         call pol_commfield(nrhs,T2r0)
         call pol_commfield(nrhs,T2aefi)
      end if
      call tcg_Tprod(nrhs, Tr0, Tr0bis, .true., .true., T2r0, T2r0bis,&
      &fphiTr0)
      call tcg_Tprod(nrhs, Taefi, Taefibis, .true., .true., T2aefi,&
      &T2aefibis, fphiTae)
      if (dorec) call fftthatplz2(T2aefi, T2aefibis, fphiT2ae)
   else if (tcgpeek .and. tcgprec .and. tcgguess) then
!
!     also T2.E (preconditioned: a.T.Tefi), with the direct space parts of
!     both products at once
!
      if (dodir) then
         call dbletmatxb(nrhs, Tr0, Tefi, T2r0, T2efi)
         call pol_commfield(nrhs,T2r0)
         call pol_commfield(nrhs,T2efi)
      end if
      call tcg_Tprod(nrhs, Tr0, Tr0bis, .true., .true., T2r0, T2r0bis,&
      &fphiTr0)
      call tcg_Tprod(nrhs, Tefi, Tefibis, .true., .true., T2efi,&
      &T2efibis, fphiTe)
      if (dodir) call diagvec(nrhs, T2efi, T2efi)
      if (dorec) then
         call diagvecrec(nrhs, T2efibis, T2efibis)
         call fftthatplz2(T2efi, T2efibis, fphiT2e)
      end if
   else
      call tcg_Tprod(nrhs, Tr0, Tr0bis, .true., .false., T2r0, T2r0bis,&
      &fphiTr0)
   end if
   if (tcgprec) then
      if (dodir) call diagvec(nrhs, T2r0, T2r0)
      if (dorec) call diagvecrec(nrhs, T2r0bis, T2r0bis)
   end if
   if (.not.tcgguess) fphiTE = fphiTr0

   call tcg_Tprod(nrhs, T2r0, T2r0bis, .true., .false., T3r0, T3r0bis,&
   &fphit2r0)
   if (tcgprec) then
      if (dodir) call diagvec(nrhs, T3r0, T3r0)
      if (dorec) call diagvecrec(nrhs, T3r0bis, T3r0bis)
   end if
   if (dorec) call fftthatplz2(T3r0,T3r0bis,fphit3r0)
   if (tcgpeek .and. .not.tcgprec) then
!
!     a.r0, a.T.r0 and a.T2.r0 (without guess, a.r0 is aE)
!
      if (tcgguess) then
         if (dodir) call diagvec(nrhs, r0, ar0)
         if (dorec) then
            call diagvecrec(nrhs, r0bis, ar0bis)
            call fftthatplz2(ar0, ar0bis, fphiar0)
         end if
      else
         ar0 = aefi
         ar0bis = aefibis
         fphiar0 = fphiae
      end if
      if (dodir) then
         call diagvec(nrhs, Tr0, aTr0)
         call diagvec(nrhs, T2r0, aT2r0)
      end if
      if (dorec) then
         call diagvecrec(nrhs, Tr0bis, aTr0bis)
         call diagvecrec(nrhs, T2r0bis, aT2r0bis)
         call fftthatplz2(aTr0,aTr0bis, fphiaTr0)
         call fftthatplz2(aT2r0,aT2r0bis, fphiaT2r0)
      end if
   else if (tcgpeek .and. .not.tcgguess) then
!
!     preconditioned without guess, T.E and T2.E are T.r0 and T2.r0
!
      T2efi = T2r0
      T2efibis = T2r0bis
      fphiT2e = fphiT2r0
   end if
!
!  3. the scalars of the method
!
   dots = 0d0
   if (dodir) then
      do k = 1,nrhs
         dots(k) = sprod(3*npoleloc, oldr0(:,k,:), r0(:,k,:))
         dots(nrhs+k) = sprod(3*npoleloc, oldr0(:,k,:), Tr0(:,k,:))
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,2*nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   n0 = dots(1:nrhs)
   t1 = dots(nrhs+1:2*nrhs)
   t4 = n0/t1
   dots = 0d0
   if (dodir) then
      do k = 1,nrhs
         dots(k) = sprod(3*npoleloc, oldTr0(:,k,:), Tr0(:,k,:))
         dots(nrhs+k) = sprod(3*npoleloc, oldTr0(:,k,:), T2r0(:,k,:))
      end do
      dots(2*nrhs+1) = sprod(3*npoleloc, r0(:,1,:), oldefi(:,2,:))
      dots(2*nrhs+2) = sprod(3*npoleloc, Tr0(:,1,:), oldefi(:,2,:))
      if (tcgpeek .and. .not.tcgprec) then
         dots(2*nrhs+3) = sprod(3*npoleloc, oldaefi(:,2,:), Tr0(:,1,:))
         dots(2*nrhs+4) = sprod(3*npoleloc, oldaefi(:,2,:), T2r0(:,1,:))
      else if (tcgpeek) then
         dots(2*nrhs+3) = sprod(3*npoleloc, oldefi(:,2,:), Tr0(:,1,:))
         dots(2*nrhs+4) = sprod(3*npoleloc, oldefi(:,2,:), T2r0(:,1,:))
      end if
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,2*nrhs+4,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   np1 = dots(1:nrhs)
   t9 = dots(nrhs+1:2*nrhs)
   sp0 = dots(2*nrhs+1)
   sp1 = dots(2*nrhs+2)
   spp1 = dots(2*nrhs+3)
   spp2 = dots(2*nrhs+4)
   do k = 1,nrhs
      t2(k) = n0(k)*np1(k)/(t1(k)*t1(k))
      t8(k) = t2(k)*np1(k) - t4(k)*t9(k)
      t3(k) = t1(k)*t8(k)
      t10(k) = t1(k)*t1(k) - n0(k)*np1(k)
      g1(k)  = t10(k)/t3(k)
   end do
   b1 = sp0 - g1(1)*sp1
   b2 = sp0*t2(1) - t4(1)*sp1
!
!  4. the induced dipoles and the energy
!
   if (dodir) then
      do k = 1,nrhs
         if (tcgguess) then
            mu_tcg2(:,k,:) = mu0(:,k,:) + (g1(k)*t2(k) + t4(k))*r0(:,k,:)&
            &- g1(k)*t4(k)*Tr0(:,k,:)
         else
            mu_tcg2(:,k,:) = (g1(k)*t2(k) + t4(k))*r0(:,k,:)&
            &- g1(k)*t4(k)*Tr0(:,k,:)
         end if
      end do
   end if
   if (tcgpeek .and. .not.tcgprec) then
      if (dodir) then
         mupeek = omega*ar0&
         &- omega*(g1(1)*t2(1) + t4(1))*aTr0&
         &+ omega*g1(1)*t4(1)*aT2r0
         mu_tcg2 = mu_tcg2 + mupeek
      end if
   else if (tcgpeek) then
      if (dodir) then
         mupeek = omega*r0&
         &- omega*(g1(1)*t2(1) + t4(1))*Tr0&
         &+ omega*g1(1)*t4(1)*T2r0
         mu_tcg2 = mu_tcg2 + mupeek
      end if
   end if
   if (dodir) then
      ep = sprod(3*npoleloc, mu_tcg2(:,1,:), oldefi(:,2,:))
      ep = -.5d0*f*ep
!
!     store the dipoles of the local sites in the module, for the
!     dipole output (as epolar3tcg)
!
      do kk = 1, npoleloc
         kkpole = poleglob(kk)
         uind(:,kkpole) = mu_tcg2(:,1,kk)
         uinp(:,kkpole) = mu_tcg2(:,2,kk)
      end do
   end if
!
!  5. the derivatives of the energy with respect to the fields
!
   a10 = t4(1) + g1(1)*t2(1)
   a1m1= -g1(1)*t4(1)
   a11 = 2d0*b1/t1(1) - 2d0*np1(1)*b2/t3(1)&
   &- 2d0*np1(1)*np1(1)*t10(1)*b2/(t3(1)*t3(1)*t1(1))&
   &+ 2d0*t9(1)*t10(1)*b2/(t3(1)*t3(1))&
   &+ 2d0*np1(1)*sp0*g1(1)/(t1(1)*t1(1))
   a12 = -2d0*n0(1)*b1/(t1(1)*t1(1)) + 4d0*t1(1)*b2/t3(1)&
   &- 2d0*n0(1)*t9(1)*t10(1)*b2/(t1(1)*t3(1)*t3(1))&
   &+ 4d0*t2(1)*np1(1)*t10(1)*b2/(t3(1)*t3(1))&
   &- 2d0*t8(1)*t10(1)*b2/(t3(1)*t3(1))&
   &- 4d0*n0(1)*np1(1)*sp0*g1(1)/(t1(1)*t1(1)*t1(1))
   a13 = -4d0*t1(1)*t2(1)*t10(1)*b2/(t3(1)*t3(1))&
   &- 2d0* n0(1)*b2/t3(1)&
   &+ 2d0*n0(1)*sp0*g1(1)/(t1(1)*t1(1))
   a14 = 2d0*t1(1)*t4(1)*t10(1)*b2/(t3(1)*t3(1))
   a20 = -g1(1)*t4(1)
   a21 = -n0(1)*b1/(t1(1)*t1(1)) + 2d0*t1(1)*b2/t3(1)&
   &- n0(1)*t9(1)*t10(1)*b2/(t1(1)*t3(1)*t3(1))&
   &+ 2d0*t2(1)*np1(1)*t10(1)*b2/(t3(1)*t3(1))&
   &- t8(1)*t10(1)*b2/(t3(1)*t3(1))&
   &- 2d0*n0(1)*np1(1)*sp0*g1(1)/(t1(1)*t1(1)*t1(1))
   a22 = -n0(1)*b2/t3(1) - 2d0*t1(1)*t2(1)*t10(1)*b2/(t3(1)*t3(1))&
   &+ n0(1)*sp0*g1(1)/(t1(1)*t1(1))
   a23 = t1(1)*t4(1)*t10(1)*b2/(t3(1)*t3(1))
   a31 = -n0(1)*b2/t3(1) - 2d0*t1(1)*t2(1)*t10(1)*b2/(t3(1)*t3(1))&
   &+ n0(1)*g1(1)*sp0/(t1(1)*t1(1))
   a41 = t1(1)*t4(1)*t10(1)*b2/(t3(1)*t3(1))
   a32 = t1(1)*t4(1)*t10(1)*b2/(t3(1)*t3(1))

   if (dodir) then
      arr_dEp = a10*r0(:,1,:)&
      &+ a20*Tr0(:,1,:)
      arr_dEd = a10*efi(:,2,:)&
      &+ a1m1*Tefi(:,2,:)&
      &+ a11*r0(:,1,:)&
      &+ a12*Tr0(:,1,:)&
      &+ a13*T2r0(:,1,:)&
      &+ a14*T3r0(:,1,:)
      arr_dTr0 = a20*efi(:,2,:)&
      &+ a21*r0(:,1,:)&
      &+ a22*Tr0(:,1,:)&
      &+ a23*T2r0(:,1,:)
      arr_dTTr0 = a31*r0(:,1,:)&
      &+ a32*Tr0(:,1,:)
      arr_dTT2r0 = a41*r0(:,1,:)
   end if
   if (dorec) then
      arr_dEpbis = a10*r0bis(:,1,:)&
      &+ a20*Tr0bis(:,1,:)
      arr_dEdbis = a10*efibis(:,2,:)&
      &+ a1m1*Tefibis(:,2,:)&
      &+ a11*r0bis(:,1,:)&
      &+ a12*Tr0bis(:,1,:)&
      &+ a13*T2r0bis(:,1,:)&
      &+ a14*T3r0bis(:,1,:)
      arr_dTr0bis = a20*efibis(:,2,:)&
      &+ a21*r0bis(:,1,:)&
      &+ a22*Tr0bis(:,1,:)&
      &+ a23*T2r0bis(:,1,:)
      arr_dTTr0bis = a31*r0bis(:,1,:)&
      &+ a32*Tr0bis(:,1,:)
      arr_dTT2r0bis = a41*r0bis(:,1,:)
      fphiarrdep = (t4(1)+g1(1)*t2(1))*fphir0(:,1,:)&
      &- g1(1)*t4(1)*fphiTr0(:,1,:)
      fphiarrded = a10*fphiE(:,2,:)&
      &+ a1m1*fphiTe(:,2,:)&
      &+ a11*fphir0(:,1,:)&
      &+ a12*fphiTr0(:,1,:)&
      &+ a13*fphiT2r0(:,1,:)&
      &+ a14*fphiT3r0(:,1,:)
      fphiarrdTr0 = a20*fphie(:,2,:)&
      &+ a21*fphir0(:,1,:)&
      &+ a22*fphiTr0(:,1,:)&
      &+ a23*fphiT2r0(:,1,:)
      fphiarrdTTr0  = a31*fphir0(:,1,:)&
      &+ a32*fphiTr0(:,1,:)
      fphiarrdTT2r0  = a41*fphir0(:,1,:)
   end if
!
!  peek step terms
!
   if (tcgpeek) then
      k1 = omega*t4(1)*spp2 - omega*t2(1)*spp1
      k2 = omega*g1(1)*spp2 - omega*spp1
      k3 = -omega*g1(1)*spp1
      ap10a = omega
      ap11a = -omega*(t2(1)*g1(1) + t4(1))
      ap12a = omega*t4(1)*g1(1)
      ap2a0 = -omega*(g1(1)*t2(1) + t4(1))
      ap21a = omega*t4(1)*g1(1)
      ap3a0 = omega*g1(1)*t4(1)
      ap11 = k1&
      &*(-2d0*np1(1)/t3(1)&
      &- 2d0*np1(1)*np1(1)*t10(1)/(t1(1)*t3(1)*t3(1))&
      &+ 2d0*t9(1)*t10(1)/(t3(1)*t3(1)))&
      &+k2&
      &*(2d0/t1(1))&
      &+k3&
      &*(2d0*np1(1)/(t1(1)*t1(1)))
      ap12 = k1&
      &*(4d0*t1(1)/t3(1)&
      &- 2d0*n0(1)*t9(1)*t10(1)/(t1(1)*t3(1)*t3(1))&
      &+ 4d0*t2(1)*np1(1)*t10(1)/(t3(1)*t3(1))&
      &- 2d0*t8(1)*t10(1)/(t3(1)*t3(1)))&
      &+k2&
      &*(-2d0*n0(1)/(t1(1)*t1(1)))&
      &+k3&
      &*(-4d0*n0(1)*np1(1)/(t1(1)*t1(1)*t1(1)))
      ap13 = k1&
      &*(-4d0*t1(1)*t2(1)*t10(1)/(t3(1)*t3(1))&
      &- 2d0*n0(1)/t3(1))&
      &+k3&
      &*(2d0*n0(1)/(t1(1)*t1(1)))
      ap14 = k1&
      &*(2d0*t1(1)*t4(1)*t10(1)/(t3(1)*t3(1)))
      ap21 = k1&
      &*(2d0*t1(1)/t3(1)&
      &- n0(1)*t9(1)*t10(1)/(t1(1)*t3(1)*t3(1))&
      &+ 2d0*t2(1)*np1(1)*t10(1)/(t3(1)*t3(1))&
      &- t8(1)*t10(1)/(t3(1)*t3(1)))&
      &+k2&
      &*(-n0(1)/(t1(1)*t1(1)))&
      &+k3&
      &*(-2d0*n0(1)*np1(1)/(t1(1)*t1(1)*t1(1)))
      ap22 = k1&
      &*(-n0(1)/t3(1) - 2d0*t1(1)*t2(1)*t10(1)/(t3(1)*t3(1)))&
      &+k3&
      &*(n0(1)/(t1(1)*t1(1)))
      ap23 = k1&
      &*(t1(1)*t4(1)*t10(1)/(t3(1)*t3(1)))
      ap31 = k1&
      &*(-n0(1)/t3(1) - 2d0*t1(1)*t2(1)*t10(1)/(t3(1)*t3(1)))&
      &+k3&
      &*(n0(1)/(t1(1)*t1(1)))
      ap32 = k1&
      &*(t1(1)*t4(1)*t10(1)/(t3(1)*t3(1)))
      ap41 = k1&
      &*(t1(1)*t4(1)*t10(1)/(t3(1)*t3(1)))
   end if
   if (tcgpeek .and. .not.tcgprec) then
      if (dodir) then
         arr_dep = arr_dep&
         &+ ap10a*ar0(:,1,:)&
         &+ ap11a*aTr0(:,1,:)&
         &+ ap21a*aT2r0(:,1,:)
         arr_ded = arr_ded&
         &+ ap10a*aefi(:,2,:)&
         &+ ap11a*Taefi(:,2,:)&
         &+ ap12a*T2aefi(:,2,:)&
         &+ ap11*r0(:,1,:)&
         &+ ap12*Tr0(:,1,:)&
         &+ ap13*T2r0(:,1,:)&
         &+ ap14*T3r0(:,1,:)
         arr_dTr0 = arr_dTr0&
         &+ ap2a0*aefi(:,2,:)&
         &+ ap21a*Taefi(:,2,:)&
         &+ ap21*r0(:,1,:)&
         &+ ap22*Tr0(:,1,:)&
         &+ ap23*T2r0(:,1,:)
         arr_dTTr0 = arr_dTTr0&
         &+ ap3a0*aefi(:,2,:)&
         &+ ap31*r0(:,1,:)&
         &+ ap32*Tr0(:,1,:)
         arr_dTT2r0 = arr_dTT2r0&
         &+ ap41*r0(:,1,:)
      end if
      if (dorec) then
         arr_depbis = arr_depbis&
         &+ ap10a*ar0bis(:,1,:)&
         &+ ap11a*aTr0bis(:,1,:)&
         &+ ap21a*aT2r0bis(:,1,:)
         arr_dedbis = arr_dedbis&
         &+ ap10a*aefibis(:,2,:)&
         &+ ap11a*Taefibis(:,2,:)&
         &+ ap12a*T2aefibis(:,2,:)&
         &+ ap11*r0bis(:,1,:)&
         &+ ap12*Tr0bis(:,1,:)&
         &+ ap13*T2r0bis(:,1,:)&
         &+ ap14*T3r0bis(:,1,:)
         arr_dTr0bis = arr_dTr0bis&
         &+ ap2a0*aefibis(:,2,:)&
         &+ ap21a*Taefibis(:,2,:)&
         &+ ap21*r0bis(:,1,:)&
         &+ ap22*Tr0bis(:,1,:)&
         &+ ap23*T2r0bis(:,1,:)
         arr_dTTr0bis = arr_dTTr0bis&
         &+ ap3a0*aefibis(:,2,:)&
         &+ ap31*r0bis(:,1,:)&
         &+ ap32*Tr0bis(:,1,:)
         arr_dTT2r0bis = arr_dTT2r0bis&
         &+ ap41*r0bis(:,1,:)
         fphiarrdep = fphiarrdep&
         &+ ap10a*fphiar0(:,1,:)&
         &+ ap11a*fphiaTr0(:,1,:)&
         &+ ap21a*fphiaT2r0(:,1,:)
         fphiarrded = fphiarrded&
         &+ ap10a*fphiae(:,2,:)&
         &+ ap11a*fphiTae(:,2,:)&
         &+ ap12a*fphiT2ae(:,2,:)&
         &+ ap11*fphir0(:,1,:)&
         &+ ap12*fphiTr0(:,1,:)&
         &+ ap13*fphiT2r0(:,1,:)&
         &+ ap14*fphiT3r0(:,1,:)
         fphiarrdTr0 = fphiarrdTr0&
         &+ ap2a0*fphiae(:,2,:)&
         &+ ap21a*fphiTae(:,2,:)&
         &+ ap21 *fphir0(:,1,:)&
         &+ ap22 *fphiTr0(:,1,:)&
         &+ ap23 *fphiT2r0(:,1,:)
         fphiarrdTTr0 = fphiarrdTTr0&
         &+ ap3a0*fphiae(:,2,:)&
         &+ ap31 *fphir0(:,1,:)&
         &+ ap32 *fphiTr0(:,1,:)
         fphiarrdTT2r0 = fphiarrdTT2r0&
         &+ ap41*fphir0(:,1,:)
      end if
   else if (tcgpeek) then
      if (dodir) then
         arr_dep = arr_dep&
         &+ ap10a*r0(:,1,:)&
         &+ ap11a*Tr0(:,1,:)&
         &+ ap21a*T2r0(:,1,:)
         arr_ded = arr_ded&
         &+ ap10a*efi(:,2,:)&
         &+ ap11a*Tefi(:,2,:)&
         &+ ap12a*T2efi(:,2,:)&
         &+ ap11*r0(:,1,:)&
         &+ ap12*Tr0(:,1,:)&
         &+ ap13*T2r0(:,1,:)&
         &+ ap14*T3r0(:,1,:)
         arr_dTr0 = arr_dTr0&
         &+ ap2a0*efi(:,2,:)&
         &+ ap21a*Tefi(:,2,:)&
         &+ ap21*r0(:,1,:)&
         &+ ap22*Tr0(:,1,:)&
         &+ ap23*T2r0(:,1,:)
         arr_dTTr0 = arr_dTTr0&
         &+ ap3a0*efi(:,2,:)&
         &+ ap31*r0(:,1,:)&
         &+ ap32*Tr0(:,1,:)
         arr_dTT2r0 = arr_dTT2r0&
         &+ ap41*r0(:,1,:)
      end if
      if (dorec) then
         arr_depbis = arr_depbis&
         &+ ap10a*r0bis(:,1,:)&
         &+ ap11a*Tr0bis(:,1,:)&
         &+ ap21a*T2r0bis(:,1,:)
         arr_dedbis = arr_dedbis&
         &+ ap10a*efibis(:,2,:)&
         &+ ap11a*Tefibis(:,2,:)&
         &+ ap12a*T2efibis(:,2,:)&
         &+ ap11*r0bis(:,1,:)&
         &+ ap12*Tr0bis(:,1,:)&
         &+ ap13*T2r0bis(:,1,:)&
         &+ ap14*T3r0bis(:,1,:)
         arr_dTr0bis = arr_dTr0bis&
         &+ ap2a0*efibis(:,2,:)&
         &+ ap21a*Tefibis(:,2,:)&
         &+ ap21*r0bis(:,1,:)&
         &+ ap22*Tr0bis(:,1,:)&
         &+ ap23*T2r0bis(:,1,:)
         arr_dTTr0bis = arr_dTTr0bis&
         &+ ap3a0*efibis(:,2,:)&
         &+ ap31*r0bis(:,1,:)&
         &+ ap32*Tr0bis(:,1,:)
         arr_dTT2r0bis = arr_dTT2r0bis&
         &+ ap41*r0bis(:,1,:)
         fphiarrdep = fphiarrdep&
         &+ ap10a*fphir0(:,1,:)&
         &+ ap11a*fphiTr0(:,1,:)&
         &+ ap21a*fphiT2r0(:,1,:)
         fphiarrded = fphiarrded&
         &+ ap10a*fphiE(:,2,:)&
         &+ ap11a*fphiTe(:,2,:)&
         &+ ap12a*fphiT2e(:,2,:)&
         &+ ap11 *fphir0(:,1,:)&
         &+ ap12 *fphiTr0(:,1,:)&
         &+ ap13 *fphiT2r0(:,1,:)&
         &+ ap14 *fphiT3r0(:,1,:)
         fphiarrdTr0 = fphiarrdTr0&
         &+ ap2a0*fphiE(:,2,:)&
         &+ ap21a*fphiTe(:,2,:)&
         &+ ap21 *fphir0(:,1,:)&
         &+ ap22 *fphiTr0(:,1,:)&
         &+ ap23 *fphiT2r0(:,1,:)
         fphiarrdTTr0 = fphiarrdTTr0&
         &+ ap3a0*fphiE(:,2,:)&
         &+ ap31 *fphir0(:,1,:)&
         &+ ap32 *fphiTr0(:,1,:)
         fphiarrdTT2r0 = fphiarrdTT2r0&
         &+ ap41*fphir0(:,1,:)
      end if
   end if
!
!  6. contraction with the derivatives of the fields (with the guess, it
!     also needs A = dE/dEd and T.A), and the gradients with the torques:
!     dEne/dmuP * dmuP/dr
!
   if (tcgguess) then
      arrA = arr_ded
      arrAbis = arr_dedbis
      tmpbig(:,1,:) = arrA
      tmpbig(:,2,:) = arrA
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
      end if
      if (dorec) then
         call diagvecrec(1, arrTAbis, arraTAbis)
         call fftthatplz(arraTA, arraTAbis, fphiaTA)
         arr_dedbis = mu0bis(:,2,:) + arrAbis - arraTAbis
         fphiarrded = fphimu0(:,2,:) + fphiarrded - fphiaTA
         arr_depbis = arr_depbis + mu0bis(:,1,:)
         fphiarrdep = fphiarrdep + fphimu0(:,1,:)
      end if
   end if
   if (dodir) then
      denedr = 0d0
      denedmu = 0d0
      denedt = 0d0
      if (tcgguess) then
         call scalderfieldzmat8(&
         &arr_ded, arr_dep, arr_dtr0, r0(:,1,:),&
         &arr_dTTr0,  Tr0(:,1,:), arr_dTT2r0,&
         &T2r0(:,1,:), - arrA, oldaefi(:,1,:),&
         &ade, adme, adte, adtb&
         &)
      else
         call scalderfieldzmat6( arr_ded,    arr_dep,&
         &arr_dtr0,   r0(:,1,:),&
         &arr_dTTr0,  Tr0(:,1,:),&
         &arr_dTT2r0, T2r0(:,1,:),&
         &ade, adme, adte, adtb)
      end if
      denedr =  ade(:,1,:)    + ade(:,2,:)    + adtb
      denedmu=   adme(:,1,:)   + adme(:,2,:)
      denedt =  adte(:,:,1,:) + adte(:,:,2,:)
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
      if (tcgguess) then
         call scalderfieldzmatrec8(&
         &arr_ded,arr_dedbis,fphiarrded,arr_dep,&
         &arr_depbis,fphiarrdep, arr_dtr0,&
         &arr_dtr0bis,fphiarrdtr0,r0(:,1,:),&
         &r0bis(:,1,:), fphir0(:,1,:),arr_dttr0,&
         &arr_dttr0bis,fphiarrdttr0, tr0(:,1,:),&
         &tr0bis(:,1,:),fphitr0(:,1,:),arr_dtt2r0,&
         &arr_dtt2r0bis,fphiarrdtt2r0,t2r0(:,1,:),&
         &t2r0bis(:,1,:), fphit2r0(:,1,:),-arrA,&
         &- arrAbis, - fphiarrA,mu0(:,1,:),&
         &mu0bis(:,1,:),fphimu0(:,1,:), adebis,&
         &admebis, adtebis,adtbbis&
         &)
      else
         call scalderfieldzmatrec6(&
         &arr_dep,arr_depbis,fphiarrdep,arr_ded,&
         &arr_dedbis,fphiarrded, arr_dtr0,&
         &arr_dtr0bis,fphiarrdtr0,r0(:,1,:),&
         &r0bis(:,1,:), fphir0(:,1,:),arr_dttr0,&
         &arr_dttr0bis,fphiarrdttr0, tr0(:,1,:),&
         &tr0bis(:,1,:),fphitr0(:,1,:),arr_dtt2r0,&
         &arr_dtt2r0bis,fphiarrdtt2r0,t2r0(:,1,:),&
         &t2r0bis(:,1,:),fphit2r0(:,1,:),adebis,&
         &admebis, adtebis, adtbbis)
      end if
      denedrbis = adebis + adtbbis
      denedmubis =  admebis
      denedtbis = adtebis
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
   return
end
