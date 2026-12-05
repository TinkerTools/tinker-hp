!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine epolar3tcg  --  induced dipole energy & analysis  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file epolar3tcg.f90
!> @brief Polarization energy with the truncated conjugate gradient (TCG)
!> method, for the analysis.
!
!> @brief Induced dipole polarization energy (ep) with the TCG method, for the
!> analysis.
!>
!> Resets the direct space T matrix and calls epolar3tcg1 or epolar3tcg2
!> according to tcgorder; charge penetration and other orders are fatal
!> errors. The energy is not partitioned among the atoms: only the count
!> nep is set (to nloc).
!> @ingroup polarization
subroutine epolar3tcg
   use domdec
   use inform
   use iounit
   use polpot
   use potent
   implicit none
1000 format(' illegal tcg order')
1010 format(' charge penetration not compatible with tcg')
!
   if (deb_Path) write(iout,*), 'epolar3tcg '
!
!
!     the direct space T matrix is computed again for this evaluation
!
   call tmat_reset
!
!     choose the method for summing over polarization interactions
!
   if (use_chgpen) then
      if (rank.eq.0) write(iout,1010)
      call fatal
   end if
   if (tcgorder.eq.1) then
      call epolar3tcg1
   else if (tcgorder.eq.2) then
      call epolar3tcg2
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!     #############################################################################
!     ##                                                                         ##
!     ##  subroutine epolar3tcg1  --  Ewald polarization analysis with tcg1      ##
!     ##                                                                         ##
!     #############################################################################
!
!
!> @brief Induced dipole polarization energy (ep) with the TCG1 method.
!>
!> \f$ E_p = -\frac{1}{2} f \mu_d \cdot E_p \f$ with \f$f\f$ = electric/dielec,
!> the TCG1 dipoles (with the optional guess, preconditioner and peek step
!> controlled by tcgguess, tcgprec, tcgpeek) and the permanent field. The
!> dot products are reduced over COMM_TINKER (collective). With separate
!> cores for PME, the reciprocal space ranks only take part in the T
!> products (see pol_apply_T). Stores the dipoles in uind and uinp, and the
!> intermediates of the omega fit when omegafitstep.
!> @ingroup polarization
subroutine epolar3tcg1
   use action
   use atmlst
   use chgpot
   use domdec
   use energi
   use inform
   use iounit
   use mpole
   use polar
   use polpot
   use mpi
   implicit none
!
   integer, parameter :: nrhs = 2
   logical :: dodir, pol_dodir
   integer :: i, iipole, j, ierr
   real*8 :: e, sprod, f
   real*8 :: n0(nrhs), t1(nrhs), t4(nrhs), dots(2*nrhs), fphidum(1)
   real*8, allocatable, dimension(:,:,:) :: ef,res,mu_tcg1,r0,r0bis,Tr0,&
   &aTr0,mupeek,ar0,oldr0,oldTr0,mu0,mu0bis
!
   if (deb_Path) write(iout,*), 'epolar3tcg1 '
!
   dodir = pol_dodir()
   allocate(ef(3,nrhs,max(1,npolebloc)),res(3,nrhs,max(1,npolebloc)),&
   &mu_tcg1(3,nrhs,max(1,npolebloc)),r0(3,nrhs,max(1,npolebloc)),&
   &Tr0(3,nrhs,max(1,npolebloc)),atr0(3,nrhs,max(1,npolebloc)),&
   &mupeek(3,nrhs,max(1,npolebloc)),ar0(3,nrhs,max(1,npolebloc)),&
   &oldr0(3,nrhs,max(1,npolebloc)),oldTr0(3,nrhs,max(1,npolebloc)),&
   &mu0(3,nrhs,max(1,npolebloc)))
   allocate(r0bis(3,nrhs,max(1,npolerecloc)),mu0bis(3,nrhs,max(1,npolerecloc)))
!
!     set the energy unit conversion factor
!
   f = electric / dielec

   mu0 = 0d0
   mupeek = 0d0
   ef = 0d0
   r0 = 0d0
   ar0 = 0d0
   Tr0 = 0d0
   atr0 = 0d0
   mu_tcg1 = 0d0
   res = 0d0
!
   call pol_efld0(nrhs, ef)

   if (tcgguess) then
      if (dodir) call diagvec(nrhs, ef, mu0)
      call pol_apply_T(nrhs, mu0, mu0bis, res, .false., fphidum,&
      &.false., .false.)
   end if

   if (dodir) then
      r0(:,:,1:npoleloc) = ef(:,:,1:npoleloc) - res(:,:,1:npoleloc)
      oldr0 = r0
      if (tcgprec) call diagvec(nrhs, r0, r0)
   end if
   call pol_dirdir(nrhs, r0)

   call pol_apply_T(nrhs, r0, r0bis, Tr0, .false., fphidum,&
   &.false., .false.)

   dots = 0d0
   if (dodir) then
      oldTr0 = Tr0
      if (tcgprec) call diagvec(nrhs, Tr0, Tr0)
      do i = 1, nrhs
         dots(i) = sprod(3*npoleloc, oldr0(:,i,:), r0(:,i,:))
         dots(nrhs+i) = sprod(3*npoleloc, r0(:,i,:), oldTr0(:,i,:))
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,2*nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   n0 = dots(1:nrhs)
   t1 = dots(nrhs+1:2*nrhs)
   t4 = n0/t1
   if (.not.dodir) return

   do i = 1,nrhs
      mu_tcg1(:,i,:) = t4(i) * r0(:,i,:)
   end do

   if (tcgguess) then
      mu_tcg1 = mu_tcg1 + mu0
   end if
!
!     if omegafitstep then store intermediate values
!
   if (omegafitstep) then
      residue = r0(:,1,:) - t4(1)*tr0(:,1,:)
      munp = mu_tcg1(:,1,:)
      efres = ef(:,2,:)
   end if
!
   if (tcgpeek .and. tcgprec) then
      mupeek = tcgomega*r0 - tcgomega*t4(1)*tr0
      mu_tcg1 = mu_tcg1 + mupeek
   else if (tcgpeek .and. .not. tcgprec) then
      call diagvec(nrhs, r0, ar0)
      call diagvec(nrhs, tr0, atr0)
      mupeek = tcgomega*ar0 - tcgomega*t4(1)*atr0
      mu_tcg1 = mu_tcg1 + mupeek
   end if
!
   e = sprod(3*npoleloc, ef(:,2,:), mu_tcg1(:,1,:))
   ep =  -.5d0*e*f
   nep = nloc
!
!     move dipoles in global variables
!
   do i = 1, npolebloc
      iipole = poleglob(i)
      do j = 1,3
         uind(j,iipole) = mu_tcg1(j,1,i)
         uinp(j,iipole) = mu_tcg1(j,2,i)
      end do
   end do
!
   return
end
!
!
!     #############################################################################
!     ##                                                                         ##
!     ##  subroutine epolar3tcg2  --  Ewald polarization analysis with tcg2      ##
!     ##                                                                         ##
!     #############################################################################
!
!
!> @brief Induced dipole polarization energy (ep) with the TCG2 method.
!>
!> Same as epolar3tcg1 at second order. The dot products are reduced over
!> COMM_TINKER (collective). With separate cores for PME, the reciprocal
!> space ranks only take part in the T products (see pol_apply_T). Stores
!> the dipoles in uind and uinp, and the intermediates of the omega fit
!> when omegafitstep.
!> @ingroup polarization
subroutine epolar3tcg2
   use action
   use atmlst
   use chgpot
   use domdec
   use energi
   use inform
   use iounit
   use mpole
   use polar
   use polpot
   use mpi
   implicit none
!
   integer, parameter :: nrhs = 2
   logical :: dodir, pol_dodir
   integer :: i, iipole, j, ierr
   real*8 :: e, sprod, f
   real*8, dimension(nrhs) :: n0, t1, t4, t2, t3, g1, np1
   real*8 :: dots(2*nrhs), fphidum(1)
   real*8, allocatable, dimension(:,:,:) :: ef,res,mu_tcg2,r0,r0bis,Tr0,&
   &Tr0bis,aTr0,mupeek,ar0,T2r0,P2,oldr0,oldTr0,mu0,mu0bis,at2r0
!
   if (deb_Path) write(iout,*), 'epolar3tcg2 '
!
   dodir = pol_dodir()
   allocate(ef(3,nrhs,max(1,npolebloc)),res(3,nrhs,max(1,npolebloc)),&
   &mu_tcg2(3,nrhs,max(1,npolebloc)),r0(3,nrhs,max(1,npolebloc)),&
   &Tr0(3,nrhs,max(1,npolebloc)),T2r0(3,nrhs,max(1,npolebloc)),&
   &at2r0(3,nrhs,max(1,npolebloc)),atr0(3,nrhs,max(1,npolebloc)),&
   &mupeek(3,nrhs,max(1,npolebloc)),ar0(3,nrhs,max(1,npolebloc)),&
   &P2(3,nrhs,max(1,npolebloc)),oldr0(3,nrhs,max(1,npolebloc)),&
   &oldTr0(3,nrhs,max(1,npolebloc)),mu0(3,nrhs,max(1,npolebloc)))
   allocate(r0bis(3,nrhs,max(1,npolerecloc)),&
   &Tr0bis(3,nrhs,max(1,npolerecloc)),mu0bis(3,nrhs,max(1,npolerecloc)))
!
!     set the energy unit conversion factor
!
   f = electric / dielec

   mu0 = 0d0
   mupeek = 0d0
   ef = 0d0
   r0 = 0d0
   ar0 = 0d0
   Tr0 = 0d0
   atr0 = 0d0
   mu_tcg2 = 0d0
   res = 0d0

   call pol_efld0(nrhs, ef)

   if (tcgguess) then
      if (dodir) call diagvec(nrhs, ef, mu0)
      call pol_apply_T(nrhs, mu0, mu0bis, res, .false., fphidum,&
      &.false., .false.)
   end if

   if (dodir) then
      r0(:,:,1:npoleloc) = ef(:,:,1:npoleloc) - res(:,:,1:npoleloc)
      oldr0 = r0
      if (tcgprec) call diagvec(nrhs, r0, r0)
   end if
   call pol_dirdir(nrhs, r0)

   call pol_apply_T(nrhs, r0, r0bis, Tr0, .false., fphidum,&
   &.false., .false.)

   dots = 0d0
   if (dodir) then
      oldTr0 = Tr0
      if (tcgprec) call diagvec(nrhs, Tr0, Tr0)
      do i = 1, nrhs
         dots(i) = sprod(3*npoleloc, oldr0(:,i,:), r0(:,i,:))
         dots(nrhs+i) = sprod(3*npoleloc, r0(:,i,:), oldTr0(:,i,:))
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,2*nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   n0 = dots(1:nrhs)
   t1 = dots(nrhs+1:2*nrhs)
   t4 = n0/t1

   if (dodir) then
      if (tcgpeek .and. tcgprec) then
         mupeek = tcgomega*r0 - tcgomega*t4(1)*tr0
      else if (tcgpeek .and. .not. tcgprec) then
         call diagvec(nrhs, r0, ar0)
         call diagvec(nrhs, tr0, atr0)
         mupeek(:,:,1:npoleloc) = tcgomega*ar0(:,:,1:npoleloc)&
         &- tcgomega*t4(1)*atr0(:,:,1:npoleloc)
      end if
   end if

   call pol_dirdir(nrhs, Tr0)
   call pol_apply_T(nrhs, Tr0, Tr0bis, T2r0, .false., fphidum,&
   &.false., .false.)

   dots = 0d0
   if (dodir) then
      if (tcgprec) call diagvec(nrhs, T2r0, T2r0)
      do i = 1, nrhs
         dots(i) = sprod(3*npoleloc, oldTr0(:,i,:), Tr0(:,i,:))
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   np1 = dots(1:nrhs)
   t2 = n0*np1/(t1*t1)

   dots = 0d0
   if (dodir) then
      do i = 1, nrhs
         P2(:,i,:) = t2(i)*Tr0(:,i,:) - t4(i)*T2r0(:,i,:)
         dots(i) = sprod(3*npoleloc, oldTr0(:,i,:), P2(:,i,:))
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,dots,nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   t3 = t1*dots(1:nrhs)
   g1 = (t1*t1 - n0*np1)/t3
   if (.not.dodir) return

   do i = 1,nrhs
      mu_tcg2(:,i,:) = (g1(i)*t2(i) + t4(i))*r0(:,i,:)&
      &- g1(i)*t4(i)*Tr0(:,i,:)
   end do
!
!     if omegafitstep then store intermediate values
!
   if (tcgguess) mu_tcg2(:,:,1:npoleloc) = mu_tcg2(:,:,1:npoleloc)&
   &+ mu0(:,:,1:npoleloc)
   if (omegafitstep) then
      residue = r0(:,1,:) + tr0(:,1,:)*(-g1(1)*t2(1) - t4(1))&
      &+ T2r0(:,1,:)*(g1(1)*t4(1))
      munp = mu_tcg2(:,1,:)
      efres = ef(:,2,:)
   end if

   if (tcgpeek .and. .not. tcgprec) then
      call diagvec(nrhs, T2r0, at2r0)
      mupeek = mupeek - tcgomega*g1(1)*t2(1)*aTr0&
      &+ tcgomega*g1(1)*t4(1)*aT2r0
   else if (tcgpeek .and. tcgprec) then
      mupeek = mupeek - tcgomega*g1(1)*t2(1)*Tr0&
      &+ tcgomega*g1(1)*t4(1)*T2r0
   end if
!
   if (tcgpeek) then
      mu_tcg2(:,:,1:npoleloc) = mu_tcg2(:,:,1:npoleloc)&
      &+ mupeek(:,:,1:npoleloc)
   end if
!
   e = sprod(3*npoleloc, ef(:,2,:), mu_tcg2(:,1,:))
   ep =  -.5d0*e*f
   nep = nloc
!
!     move dipoles in global variables
!
   do i = 1, npolebloc
      iipole = poleglob(i)
      do j = 1,3
         uind(j,iipole) = mu_tcg2(j,1,i)
         uinp(j,iipole) = mu_tcg2(j,2,i)
      end do
   end do
!
   return
end
