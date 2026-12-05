!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine induce  --  induced dipoles by iterative solvers  ##
!     ##                                                               ##
!     ###################################################################
!
!
!     induced dipoles with the iterative solvers: preconditioned conjugate
!     gradient (polar-alg 1), Jacobi iterations with DIIS extrapolation
!     (polar-alg 2) and divide and conquer Jacobi/DIIS (polar-alg 5), whose
!     preconditioner solves the polarization equations exactly within
!     blocks of atoms
!
!     literature reference:
!     "Scalable Evaluation of Polarization Energy and Associated Forces
!     in Polarizable Molecular Dynamics: II. Toward Massively Parallel
!     Computations Using Smooth Particle Mesh Ewald",L. Lagardere et al.,
!     J. Chem. Theory Comput., 2015, 11 (6), pp 2589-2599
!
!     The same routines serve every layout: serial or domain decomposition,
!     separate PME ranks (pme-procs) and the short range real space part of
!     respa1, through the building blocks of polstuff.f90 (pol_efld0 for the
!     permanent field, pol_apply_T for the T products, which use the cached
!     direct space T matrix, pol_dirdir and pol_dir2rec for the dipoles).
!     Direct space work is done in "if (dodir)" blocks, every rank calls the
!     building blocks and the reductions (over COMM_TINKER, the reciprocal
!     space ranks adding zeros) at the same points.
!
!     The d and p dipoles (nrhs = 2) are solved together, each with its own
!     coefficients.
!
!     The conjugate gradient is preconditioned by the sparse matrix of
!     Tinker 8: uaccel times the polarizabilities on the diagonal,
!     alpha_i T_ik alpha_k for the pairs closer than usolvcut (from the
!     cached direct space T matrix), which approximates the inverse of the
!     polarization matrix to first order in the polarizabilities; with
!     usolve-diagonal, by the polarizabilities alone. The default factor
!     is 1 (2 in Tinker 8): it saves about one iteration in three, and a
!     solve whose preconditioner turns out not to be positive definite
!     starts again with the diagonal one.
!
!> @file induce.f90
!> @brief Induced dipoles: iterative solvers, preconditioners and predictor.
!
!> @brief Computes the induced dipoles uind and uinp with the solver of
!> polar-alg, in the layout in use.
!>
!> Computes the permanent field (and its derivative with respect to
!> elambda with lambda dynamics), the guess, solves the d and p systems
!> (once when they are equal), moves the dipoles to uind and uinp (zero
!> on non polarizable sites) and updates the predictor history.
!> Collective over COMM_TINKER.
!> @ingroup polarization
subroutine induce
   use atmlst
   use divcon
   use domdec
   use ewald
   use inform
   use iounit
   use math
   use mpole
   use mutant
   use polar
   use polpot
   use potent
   use tmatcache
   use uprior
   use mpi
   implicit none
   integer, parameter :: nrhs = 2
   integer i, j, k, iipole, iglob
   real*8 wtime0, wtime1, wtime2, term
   real*8, allocatable :: ef(:,:,:), mu(:,:,:), murec(:,:,:)
   real*8, allocatable :: ef1(:,:,:), mu1(:,:,:)
   logical dodir, dorec, pol_dodir, pol_dorec
1000 format(' illegal polalg in induce.')
1010 format(' time for the ',a,F14.5)
1020 format(' total elapsed time in induce: ',F14.5)
!
   if (deb_Path) write(iout,*), 'induce '
!
   if (.not.use_polar) return
   if (polalg.ne.1 .and. polalg.ne.2 .and. polalg.ne.5) then
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   dodir = pol_dodir()
   dorec = pol_dorec()
!
!     the direct space T matrix is computed again for this evaluation
!
   call tmat_reset
!
   allocate (ef(3,nrhs,max(1,npolebloc)), mu(3,nrhs,max(1,npolebloc)))
   allocate (murec(3,nrhs,max(1,npolerecloc)))
   ef = 0d0
   mu = 0d0
   murec = 0d0
!
!     permanent electric field
!
   wtime0 = mpi_wtime()
   call pol_efld0(nrhs, ef)
!
!     derivative of the permanent field with respect to elambda (lambda
!     dynamics, filled by efld0_direct), with its self term
!
   if (use_lambdadyn .and. allocated(deflambda) .and. dodir .and.&
   &.not.use_polarshortreal) then
      call commfield(nrhs, deflambda)
      term = (4.0d0/3.0d0) * aewald**3 / sqrtpi
      do i = 1, npoleloc
         iipole = poleglob(i)
         iglob = ipole(iipole)
         if (mut(iglob).and.elambda.gt.0) then
            do j = 1, 3
               deflambda(j,1,i) = deflambda(j,1,i) +&
               &term*rpole(j+1,iipole)/elambda
               deflambda(j,2,i) = deflambda(j,2,i) +&
               &term*rpole(j+1,iipole)/elambda
            end do
         end if
      end do
   end if
   wtime1 = mpi_wtime()
!
!     guess, then solve
!
   if (dodir) call induce_guess(nrhs, ef, mu)
   if (polalg.eq.5 .and. dodir) call dc_setup
   if (dpequal) then
!
!     d-equals-p: both fields are the same, solve once
!
      allocate (ef1(3,1,max(1,npolebloc)), mu1(3,1,max(1,npolebloc)))
      ef1(:,1,:) = ef(:,1,:)
      mu1(:,1,:) = mu(:,1,:)
      call pol_dirdir(1, mu1)
      if (polalg.eq.1) then
         call induce_pcg(1, ef1, mu1)
      else
         call induce_jacobi(1, ef1, mu1)
      end if
      mu(:,1,:) = mu1(:,1,:)
      mu(:,2,:) = mu1(:,1,:)
      deallocate (ef1, mu1)
   else
      call pol_dirdir(nrhs, mu)
      if (polalg.eq.1) then
         call induce_pcg(nrhs, ef, mu)
      else
         call induce_jacobi(nrhs, ef, mu)
      end if
   end if
   call pol_dir2rec(nrhs, mu, murec)
   wtime2 = mpi_wtime()
   if (polprt.ge.1.and.rank.eq.0) then
      if (polprt.ge.2) then
         write(iout,1010) 'fields:  ', wtime1-wtime0
         write(iout,1010) 'dipoles: ', wtime2-wtime1
      end if
      write(iout,1020) wtime2 - wtime0
   end if
!
!     move the dipoles to the module, on the reciprocal space sites then
!     on the direct space ones; the neighbours only send the dipoles of
!     the sites within mbuf/2 of the domain (pol_halo_setup), so the
!     other halo sites, which can be reciprocal space sites of this
!     process, keep the reciprocal value
!
   if (dorec) then
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         uind(:,iipole) = murec(:,1,i)
         uinp(:,iipole) = murec(:,2,i)
         if (polarity(iipole).eq.0d0) then
            uind(:,iipole) = 0d0
            uinp(:,iipole) = 0d0
         end if
      end do
   end if
   if (dodir) then
      do i = 1, npolebloc
         if (.not.use_polarshortreal) then
            if (.not.tmc_held(i)) cycle
         end if
         iipole = poleglob(i)
         uind(:,iipole) = mu(:,1,i)
         uinp(:,iipole) = mu(:,2,i)
         if (polarity(iipole).eq.0d0) then
            uind(:,iipole) = 0d0
            uinp(:,iipole) = 0d0
         end if
      end do
   end if
!
!     update the lists of previous induced dipole values
!
   if (use_pred .and. dodir .and. .not.use_lambdadyn) then
      if (use_polarshortreal) then
         call induce_history(nualtshort, ihistshort, udshortalt,&
         &upshortalt, xshortalt)
      else
         call induce_history(nualt, ihist, udalt, upalt, xalt)
      end if
   end if
   deallocate (ef, mu, murec)
   return
end
!
!> @brief Stores the new dipoles uind, uinp in the predictor history.
!>
!> When the positions have not changed since the latest stored set (for
!> instance a gradient right after the one of the initialization), it is
!> replaced instead of being stored twice, which would break the
!> extrapolation. Collective over COMM_TINKER (comm_dir with separate PME
!> ranks).
!> @param[in,out] nhist number of stored sets
!> @param[in,out] ihead slot of the latest set (the sets rotate in place)
!> @param[in,out] ud history of the d dipoles
!> @param[in,out] up history of the p dipoles
!> @param[in,out] xh positions of the latest stored set
!> @ingroup polarization
subroutine induce_history(nhist, ihead, ud, up, xh)
   use atmlst
   use atoms
   use domdec
   use mpole
   use polar
   use potent
   use uprior, only: maxualt
   use mpi
   implicit none
   integer nhist, ihead
   real*8 ud(maxualt,3,*), up(maxualt,3,*), xh(3,*)
   integer i, j, iipole, iglob, comm, ierr
   logical same
!
   same = nhist.gt.0
   do i = 1, npoleloc
      iglob = ipole(poleglob(i))
      if (x(iglob).ne.xh(1,iglob) .or. y(iglob).ne.xh(2,iglob) .or.&
      &z(iglob).ne.xh(3,iglob)) same = .false.
   end do
   comm = COMM_TINKER
   if (use_pmecore .and. .not.use_polarshortreal) comm = comm_dir
   call MPI_ALLREDUCE(MPI_IN_PLACE,same,1,MPI_LOGICAL,MPI_LAND,comm,&
   &ierr)
!
!     a new set goes to the next slot, over the oldest one once the
!     history is full; the same positions overwrite the latest set
!
   if (.not.same) then
      nhist = min(nhist+1,maxualt)
      ihead = modulo(ihead,maxualt) + 1
   end if
   do i = 1, npolebloc
      iipole = poleglob(i)
      iglob = ipole(iipole)
      do j = 1, 3
         ud(ihead,j,iipole) = uind(j,iipole)
         up(ihead,j,iipole) = uinp(j,iipole)
      end do
      xh(1,iglob) = x(iglob)
      xh(2,iglob) = y(iglob)
      xh(3,iglob) = z(iglob)
   end do
   return
end
!
!> @brief Sets the initial dipoles on the local direct space sites.
!>
!> From the predictor (polar-predict) once its history is full, else
!> alpha.E (polar-guess 0) or the previous dipoles uind, uinp.
!> @param[in] nrhs number of right hand sides
!> @param[in] ef permanent electric field
!> @param[out] mu initial dipoles
!> @ingroup polarization
subroutine induce_guess(nrhs, ef, mu)
   use atmlst
   use mpole
   use polar
   use polpot
   use potent
   use uprior
   implicit none
   integer nrhs
   real*8 ef(3,nrhs,*), mu(3,nrhs,*)
   integer i, j, k, iipole
   integer ks(maxualt)
   real*8 udsum, upsum
!
   if (use_pred .and. use_polarshortreal .and. nualtshort.eq.maxualt) then
      call ulspred_short
      do k = 1, maxualt
         ks(k) = hslot(ihistshort,k)
      end do
      do i = 1, npoleloc
         iipole = poleglob(i)
         do j = 1, 3
            udsum = 0.0d0
            upsum = 0.0d0
            do k = 1, nualtshort - 1
               udsum = udsum + bpred(k)*udshortalt(ks(k),j,iipole)
               upsum = upsum + bpredp(k)*upshortalt(ks(k),j,iipole)
            end do
            mu(j,1,i) = udsum
            mu(j,2,i) = upsum
         end do
      end do
   else if (use_pred .and. .not.use_polarshortreal .and.&
   &nualt.eq.maxualt) then
      call ulspred
      do k = 1, maxualt
         ks(k) = hslot(ihist,k)
      end do
      do i = 1, npoleloc
         iipole = poleglob(i)
         do j = 1, 3
            udsum = 0.0d0
            upsum = 0.0d0
            do k = 1, nualt - 1
               udsum = udsum + bpred(k)*udalt(ks(k),j,iipole)
               upsum = upsum + bpredp(k)*upalt(ks(k),j,iipole)
            end do
            mu(j,1,i) = udsum
            mu(j,2,i) = upsum
         end do
      end do
   else if (polgsf.eq.0) then
      do i = 1, npoleloc
         iipole = poleglob(i)
         do k = 1, nrhs
            do j = 1, 3
               mu(j,k,i) = polarity(iipole)*ef(j,k,i)
            end do
         end do
      end do
   else
      do i = 1, npoleloc
         iipole = poleglob(i)
         do j = 1, 3
            mu(j,1,i) = uind(j,iipole)
            mu(j,2,i) = uinp(j,iipole)
         end do
      end do
   end if
   return
end
!
!> @brief Solves T.mu = ef by the preconditioned conjugate gradient.
!>
!> Uses the sparse preconditioner when usolvcut is positive (see
!> induce_precond), else the diagonal one; if the sparse one turns out
!> not to be positive definite or does not converge, the solve starts
!> again from the guess with the diagonal preconditioner, for the rest of
!> the run (usolvcut set to zero). Collective over COMM_TINKER.
!> @param[in] nrhs number of right hand sides
!> @param[in] ef permanent electric field (local direct space sites)
!> @param[in,out] mu initial dipoles in, solution out (both also valid
!>                   on the neighbouring sites)
!> @ingroup polarization
subroutine induce_pcg(nrhs, ef, mu)
   use atmlst
   use domdec
   use inform
   use iounit
   use mpole
   use polar
   use polpot
   use units
   use mpi
   implicit none
   integer nrhs
   real*8 ef(3,nrhs,*), mu(3,nrhs,*)
   integer i, j, k, it, iipole, ierr
   real*8 ggold(2), ggnew(2), gnorm(2), gg(2), alphacg(2), ene(2)
   real*8 red(4), resnrm, fphidum(1)
   real*8, allocatable :: res(:,:,:), zr(:,:,:), h(:,:,:), pp(:,:,:)
   real*8, allocatable :: ppbis(:,:,:), mu0(:,:,:)
   integer nsloc, nsbloc, pol_nloc, pol_nbloc, pol_ntot
   logical dodir, pol_dodir, conv, fail
1000 format(' cgiter converged after ',I3,' iterations.',/,&
   &' final energy        = ',2D14.7,/,&
   &' final residual norm = ',2D14.7)
1010 format(' energy and residual norm at iteration ',I3,':',4D12.2)
1020 format(' INDUCE  --  Switching to the diagonal PCG preconditioner')
!
   if (deb_Path) write(iout,*), 'induce_pcg '
!
   dodir = pol_dodir()
   nsloc = pol_nloc()
   nsbloc = pol_nbloc()
   allocate (res(3,nrhs,max(1,nsbloc)), zr(3,nrhs,max(1,nsloc)))
   allocate (h(3,nrhs,max(1,nsbloc)), pp(3,nrhs,max(1,nsbloc)))
   allocate (ppbis(3,nrhs,max(1,npolerecloc)))
!
!     with the sparse preconditioner, keep the guess to start again with
!     the diagonal one if it fails (it may not be positive definite)
!
   if (usolvcut.gt.0d0 .and. .not.group_solve) then
      allocate (mu0(3,nrhs,max(1,nsbloc)))
      mu0 = mu(:,:,1:max(1,nsbloc))
   end if
 10 continue
   res = 0d0
   zr = 0d0
   h = 0d0
   pp = 0d0
!
!     initial residual and direction
!
   call pol_apply_T(nrhs, mu, ppbis, h, .false., fphidum, .false.,&
   &.false.)
   ggold = 0d0
   if (dodir) then
      do i = 1, nsloc
         do k = 1, nrhs
            do j = 1, 3
               res(j,k,i) = ef(j,k,i)-h(j,k,i)
            end do
         end do
      end do
      call induce_precond(nrhs, .true., res, zr)
      pp(:,:,1:nsloc) = zr(:,:,1:nsloc)
      do i = 1, nsloc
         do k = 1, nrhs
            do j = 1, 3
               ggold(k) = ggold(k) + res(j,k,i)*zr(j,k,i)
            end do
         end do
      end do
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,ggold,nrhs,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call pol_dirdir(nrhs, pp)
   conv = .false.
   fail = any(ggold(1:nrhs).lt.0d0)
!
!     main loop
!
   do it = 1, politer
      if (fail) exit
      call pol_apply_T(nrhs, pp, ppbis, h, .false., fphidum, .false.,&
      &.false.)
      gg = 0d0
      if (dodir) then
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  gg(k) = gg(k)+pp(j,k,i)*h(j,k,i)
               end do
            end do
         end do
      end if
      call MPI_ALLREDUCE(MPI_IN_PLACE,gg,nrhs,MPI_REAL8,MPI_SUM,&
      &COMM_TINKER,ierr)
!
!     a zero step (exactly converged system): stop there
!
      if (any(gg(1:nrhs).eq.0d0)) then
         conv = .true.
         exit
      end if
      alphacg(1:nrhs) = ggold(1:nrhs)/gg(1:nrhs)
      red = 0d0
      if (dodir) then
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  mu(j,k,i) = mu(j,k,i) + alphacg(k)*pp(j,k,i)
                  res(j,k,i) = res(j,k,i) - alphacg(k)*h(j,k,i)
               end do
            end do
         end do
         call induce_precond(nrhs, .true., res, zr)
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  red(k) = red(k) + res(j,k,i)*zr(j,k,i)
                  red(nrhs+k) = red(nrhs+k)&
                  &-0.5d0*(mu(j,k,i)*(res(j,k,i)+ef(j,k,i)))
               end do
            end do
         end do
      end if
      call MPI_ALLREDUCE(MPI_IN_PLACE,red,2*nrhs,MPI_REAL8,MPI_SUM,&
      &COMM_TINKER,ierr)
      ggnew(1:nrhs) = red(1:nrhs)
      ene(1:nrhs) = red(nrhs+1:2*nrhs)
!
!     r.z < 0: the preconditioner is not positive definite
!
      if (any(ggnew(1:nrhs).lt.0d0)) then
         fail = .true.
         exit
      end if
      resnrm = 0d0
      do k = 1, nrhs
         gnorm(k) = sqrt(ggnew(k)/dble(3*pol_ntot()))
         resnrm = max(resnrm,gnorm(k))
      end do
      if (polprt.ge.2.and.rank.eq.0) write(iout,1010)&
      &it, (ene(k)*coulomb, gnorm(k), k = 1, nrhs)
      if (dodir) then
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  pp(j,k,i) = zr(j,k,i)+ggnew(k)/ggold(k)*pp(j,k,i)
               end do
            end do
         end do
      end if
      call pol_dirdir(nrhs, pp)
      ggold = ggnew
      if (resnrm.lt.poleps) then
         if (polprt.ge.1.and.rank.eq.0) write(iout,1000) it,&
         &(ene(k)*coulomb, k = 1, nrhs), (gnorm(k), k = 1, nrhs)
         conv = .true.
         exit
      end if
   end do
!
!     no convergence with the sparse preconditioner: start again from the
!     guess with the diagonal one, for the rest of the run (as Tinker 8)
!
   if (allocated(mu0) .and. .not.conv .and. usolvcut.gt.0d0) then
      fail = .true.
   end if
   if (fail .and. usolvcut.gt.0d0) then
      if (rank.eq.0) write(iout,1020)
      usolvcut = 0d0
      mu(:,:,1:max(1,nsbloc)) = mu0
      goto 10
   end if
   call pol_dirdir(nrhs, mu)
   if (dodir) call induce_print(nrhs, mu)
   deallocate (res, zr, h, pp, ppbis)
   if (allocated(mu0)) deallocate (mu0)
   return
end
!
!> @brief Solves T.mu = ef by Jacobi iterations with DIIS extrapolation.
!>
!> The iteration is \f$\mu \leftarrow D^{-1}(E - (T-D)\mu)\f$, D being the
!> diagonal of T (the inverse polarizabilities) or its blocks in the
!> divide and conquer method (polar-alg 5). (T-D).mu is computed without
!> D: with mu + D^-1.(ef - T.mu) instead, the cancellation of the large
!> D.mu terms limits the convergence to 1e-11. The DIIS matrix is built
!> over all ranks of COMM_TINKER, or rank by rank with no-com-diis.
!> Collective over COMM_TINKER.
!> @param[in] nrhs number of right hand sides
!> @param[in] ef permanent electric field (local direct space sites)
!> @param[in,out] mu initial dipoles in, solution out (both also valid
!>                   on the neighbouring sites)
!> @ingroup polarization
subroutine induce_jacobi(nrhs, ef, mu)
   use atmlst
   use divcon
   use domdec
   use inform
   use iounit
   use mpole
   use polar
   use polpot
   use mpi
   implicit none
   integer nrhs
   real*8 ef(3,nrhs,*), mu(3,nrhs,*)
   integer, parameter :: ndismx = 25
   integer i, j, k, it, ind, nmat, nsite, ierr
   real*8 rnorm(2), rr, fphidum(1)
   real*8, allocatable :: h(:,:,:), res(:,:,:), munew(:,:,:), mubis(:,:,:)
   real*8, allocatable :: xdiis(:,:), ediis(:,:), bmat(:,:)
   integer nsloc, nsbloc, pol_nloc, pol_nbloc, pol_ntot
   logical dodir, pol_dodir
1000 format(' Jacobi/DIIS solver converged after ',I3,' iterations.',/,&
   &' final residual norm = ',3D14.7)
1010 format(' residual norm at iteration ',I3,':',3D12.2)
!
   if (deb_Path) write(iout,*), 'induce_jacobi '
!
   dodir = pol_dodir()
   nsloc = pol_nloc()
   nsbloc = pol_nbloc()
   nsite = 0
   if (dodir) nsite = nsloc
   allocate (h(3,nrhs,max(1,nsbloc)), res(3,nrhs,max(1,nsloc)))
   allocate (munew(3,nrhs,max(1,nsloc)), mubis(3,nrhs,max(1,npolerecloc)))
   allocate (xdiis(3*nrhs*max(nsite,1),ndismx))
   allocate (ediis(3*nrhs*max(nsite,1),ndismx))
   allocate (bmat(ndismx+1,ndismx+1))
   h = 0d0
   res = 0d0
   munew = 0d0
   bmat = 0d0
   nmat = 1
!
!     main loop
!
   do it = 1, politer
!
!     (T-D).mu: direct space part without D, then reciprocal and self parts
!
      if (dodir) then
         call tmatxb_off(nrhs, mu, h, polalg.eq.5)
         call pol_commfield(nrhs, h)
      end if
      call pol_apply_T(nrhs, mu, mubis, h, .false., fphidum, .false.,&
      &.true.)
      rnorm = 0d0
      if (dodir) then
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  res(j,k,i) = ef(j,k,i) - h(j,k,i)
               end do
            end do
         end do
         call induce_precond(nrhs, .false., res, munew)
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  rnorm(k) = rnorm(k) + (munew(j,k,i)-mu(j,k,i))**2
               end do
            end do
         end do
!
!     the new dipoles and the DIIS error vector (the step)
!
         ind = 0
         do i = 1, nsloc
            do k = 1, nrhs
               do j = 1, 3
                  ind = ind + 1
                  xdiis(ind,nmat) = munew(j,k,i)
                  ediis(ind,nmat) = munew(j,k,i) - mu(j,k,i)
               end do
            end do
         end do
      end if
      call MPI_ALLREDUCE(MPI_IN_PLACE,rnorm,nrhs,MPI_REAL8,MPI_SUM,&
      &COMM_TINKER,ierr)
!
!     converged: keep the new dipoles, whose step was measured (near
!     convergence the DIIS matrix is almost singular, and its extrapolation
!     can move away from them)
!
      rr = 0d0
      do k = 1, nrhs
         rnorm(k) = sqrt(rnorm(k)/dble(3*pol_ntot()))
         rr = max(rnorm(k),rr)
      end do
      if (rr.lt.poleps) then
         if (dodir) mu(:,:,1:nsloc) = munew(:,:,1:nsloc)
         call pol_dirdir(nrhs, mu)
         if (polprt.ge.1.and.rank.eq.0)&
         &write(iout,1000) it, (rnorm(k), k = 1, nrhs)
         exit
      end if
      if (polprt.ge.2.and.rank.eq.0)&
      &write(iout,1010) it, (rnorm(k), k = 1, nrhs)
!
!     Pulay's matrix (over all ranks, or rank by rank with no-com-diis)
!     and extrapolation
!
      if (nocomdiis.eq.1) then
         call diis(ndismx,3*nrhs*nsite,xdiis,ediis,bmat,nmat,&
         &MPI_COMM_SELF)
      else
         call diis(ndismx,3*nrhs*nsite,xdiis,ediis,bmat,nmat,COMM_TINKER)
      end if
      if (dodir) then
         call amove(3*nrhs*nsite,xdiis(1,nmat-1),mu)
         call diis_extrap(ndismx,3*nrhs*nsite,nmat,xdiis,bmat,mu)
      end if
      call pol_dirdir(nrhs, mu)
   end do
   if (dodir) call induce_print(nrhs, mu)
   deallocate (h, res, munew, mubis, xdiis, ediis, bmat)
   return
end
!
!> @brief Applies the preconditioner, z = P.r, on the local direct space
!> sites.
!>
!> P is the polarizabilities (tinypol for the non polarizable sites with
!> pcg, which then keeps them in the system; zero otherwise), or the
!> inverse of the divide and conquer blocks (polar-alg 5); for the
!> conjugate gradient with usolvcut, the sparse preconditioner (uaccel
!> times the polarizabilities plus \f$\alpha_i T_{ik} \alpha_k\f$ for the
!> pairs within usolvcut), for which r must hold the neighbouring sites
!> (it is sent to them here).
!> @param[in] nrhs number of right hand sides
!> @param[in] pcg preconditioner of the conjugate gradient
!> @param[in,out] r residual (its neighbouring sites are filled with the
!>                  sparse preconditioner)
!> @param[out] z preconditioned residual
!> @ingroup polarization
subroutine induce_precond(nrhs, pcg, r, z)
   use atmlst
   use divcon
   use mpole
   use polar
   use polpot
   use tmatcache
   implicit none
   integer nrhs
   logical pcg
   real*8 r(3,nrhs,*), z(3,nrhs,*)
   integer i, ii, j, k, l, p, iipole, iglob, mdim, pos, inf
   real*8 pol, m1, m2, m3, m4, m5, m6
   integer pol_nloc, pol_site
   real*8, allocatable :: b(:,:), w(:,:,:)
   logical sparse
!
   sparse = pcg .and. usolvcut.gt.0d0 .and. .not.group_solve
   if (polalg.eq.5) then
      allocate (b(maxdim,nrhs))
      do l = 1, km
         mdim = npergrp(l)*3
         if (mdim.eq.0) cycle
         do i = 1, npergrp(l)
            ii = klst(i,l)
            iglob = ipole(poleglob(ii))
            pos = (atmofst(iglob)-1)*3
            do k = 1, nrhs
               do j = 1, 3
                  b(pos+j,k) = r(j,k,ii)
               end do
            end do
         end do
         call dpptrs("L",mdim,nrhs,zmat(kofst(l)+1),b,maxdim,inf)
         do i = 1, npergrp(l)
            ii = klst(i,l)
            iglob = ipole(poleglob(ii))
            pos = (atmofst(iglob)-1)*3
            do k = 1, nrhs
               do j = 1, 3
                  z(j,k,ii) = b(pos+j,k)
               end do
            end do
         end do
      end do
      deallocate (b)
   else
      do i = 1, pol_nloc()
         iipole = pol_site(i)
         pol = polarity(iipole)
         if (pcg .and. pol.eq.0d0) pol = tinypol
         if (sparse) pol = uaccel*pol
         do k = 1, nrhs
            do j = 1, 3
               z(j,k,i) = pol*r(j,k,i)
            end do
         end do
      end do
!
!     off-diagonal part: the products of each pair go to both sites, then
!     those of the neighbouring sites to their processes
!
      if (sparse) then
         if (.not.tmc_valid) call tmat_build
         call pol_dirdir(nrhs, r)
         allocate (w(3,nrhs,max(1,npolebloc)))
         w = 0d0
         do p = 1, tmc_nprec
            i = tmc_pi(p)
            k = tmc_pk(p)
            m1 = tmc_m(1,p)
            m2 = tmc_m(2,p)
            m3 = tmc_m(3,p)
            m4 = tmc_m(4,p)
            m5 = tmc_m(5,p)
            m6 = tmc_m(6,p)
            do l = 1, nrhs
               w(1,l,i) = w(1,l,i) + m1*r(1,l,k) + m2*r(2,l,k) + m3*r(3,l,k)
               w(2,l,i) = w(2,l,i) + m2*r(1,l,k) + m4*r(2,l,k) + m5*r(3,l,k)
               w(3,l,i) = w(3,l,i) + m3*r(1,l,k) + m5*r(2,l,k) + m6*r(3,l,k)
               w(1,l,k) = w(1,l,k) + m1*r(1,l,i) + m2*r(2,l,i) + m3*r(3,l,i)
               w(2,l,k) = w(2,l,k) + m2*r(1,l,i) + m4*r(2,l,i) + m5*r(3,l,i)
               w(3,l,k) = w(3,l,k) + m3*r(1,l,i) + m5*r(2,l,i) + m6*r(3,l,i)
            end do
         end do
         call pol_commfield(nrhs, w)
         do i = 1, pol_nloc()
            do k = 1, nrhs
               do j = 1, 3
                  z(j,k,i) = z(j,k,i) + w(j,k,i)
               end do
            end do
         end do
         deallocate (w)
      end if
   end if
   return
end
!
!> @brief Divide and conquer setup: builds the blocks of atoms, fills the
!> block matrices zmat and factorizes them.
!>
!> The blocks come from cluster1 or cluster2 (cluster-alg); zmat holds
!> 1/alpha on the diagonal (1/tinypol for non polarizable sites) and the
!> T blocks of the pairs within a block, from the cached direct space T
!> matrix, as lower triangles packed by columns; each block is Cholesky
!> factorized (stops with an error if this fails).
!> @ingroup polarization
subroutine dc_setup
   use atmlst
   use divcon
   use domdec
   use iounit
   use mpole
   use polar
   use tmatcache
   implicit none
   integer i, ii, k, l, a, b, p, iglob, kglob, iipole, mdim, inf
   integer rofst, cofst, row, col
   real*8 t(3,3), invpol
!
   if (clsttype.eq.1) then
      call cluster1
   else
      call cluster2
   end if
   if (.not.tmc_valid) call tmat_build
!
!     the diagonal: inverse polarizabilities
!
   do l = 1, km
      mdim = npergrp(l)*3
      do i = 1, npergrp(l)
         ii = klst(i,l)
         iipole = poleglob(ii)
         iglob = ipole(iipole)
         if (polarity(iipole).ne.0d0) then
            invpol = 1.0d0/polarity(iipole)
         else
            invpol = 1.0d0/tinypol
         end if
         rofst = (atmofst(iglob)-1)*3
         do a = 1, 3
            row = rofst + a
            zmat(kofst(l) + row + (row-1)*(2*mdim-row)/2) = invpol
         end do
      end do
   end do
!
!     the pairs within a block: the lower triangle, packed by columns
!
   do p = 1, tmc_npair
      i = tmc_i(p)
      k = tmc_k(p)
      iglob = ipole(poleglob(i))
      kglob = ipole(poleglob(k))
      l = grplst(iglob)
      if (l.le.0 .or. l.ne.grplst(kglob)) cycle
      mdim = npergrp(l)*3
      t(1,1) = -tmc_t(1,p)
      t(2,1) = -tmc_t(2,p)
      t(3,1) = -tmc_t(3,p)
      t(2,2) = -tmc_t(4,p)
      t(3,2) = -tmc_t(5,p)
      t(3,3) = -tmc_t(6,p)
      t(1,2) = t(2,1)
      t(1,3) = t(3,1)
      t(2,3) = t(3,2)
      rofst = (max(atmofst(iglob),atmofst(kglob))-1)*3
      cofst = (min(atmofst(iglob),atmofst(kglob))-1)*3
      do b = 1, 3
         col = cofst + b
         do a = 1, 3
            row = rofst + a
            zmat(kofst(l) + row + (col-1)*(2*mdim-col)/2) = t(a,b)
         end do
      end do
   end do
!
!     Cholesky factorization of each block
!
   do l = 1, km
      mdim = npergrp(l)*3
      if (mdim.eq.0) cycle
      call dpptrf("L",mdim,zmat(kofst(l)+1),inf)
      if (inf.ne.0) then
         write(iout,10) l, rank, inf
 10      format(' dc_setup: factorization of block',i6,' of rank',i6,&
         &' failed (',i6,')')
         call fatal
      end if
   end do
   return
end
!
!> @brief Prints the induced dipoles of the local sites (polar-prt 3, and
!> 4 for the p ones).
!> @param[in] nrhs number of right hand sides
!> @param[in] mu induced dipoles
!> @ingroup polarization
subroutine induce_print(nrhs, mu)
   use atmlst
   use iounit
   use mpole
   use polpot
   implicit none
   integer nrhs
   real*8 mu(3,nrhs,*)
   integer i, j, pol_nloc, pol_site
1020 format(' induced dipoles',/,&
   &' ipole       mux         muy         muz')
1021 format(' induced p-dipoles',/,&
   &' ipole       mux         muy         muz')
1030 format(i6,2x,f10.7,2x,f10.7,2x,f10.7)
   if (polprt.ge.3) then
      write(iout,1020)
      do i = 1, pol_nloc()
         write(iout,1030) ipole(pol_site(i)), (mu(j,1,i), j = 1, 3)
      end do
   end if
   if (polprt.ge.4) then
      write(iout,1021)
      do i = 1, pol_nloc()
         write(iout,1030) ipole(pol_site(i)), (mu(j,2,i), j = 1, 3)
      end do
   end if
   return
end
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine ulspred  --  induced dipole prediction coeffs  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Uses standard extrapolation or a least squares fit to set the
!> coefficients of the induced dipole predictor polynomial.
!>
!> With separate PME ranks, only the direct space ranks predict (over
!> comm_dir); see ulspred_hist.
!>
!> References: J. Kolafa, "Time-Reversible Always Stable
!> Predictor-Corrector Method for Molecular Dynamics of Polarizable
!> Molecules", J. Comput. Chem. 25, 335-342 (2004).
!> W. Wang and R. D. Skeel, "Fast Evaluation of Polarizable Forces",
!> J. Chem. Phys. 123, 164107 (2005).
!> @ingroup polarization
subroutine ulspred
   use domdec
   use potent
   use uprior
   implicit none
!
!     with separate PME ranks, only the direct space ranks predict
!
   if (use_pmecore) then
      call ulspred_hist (nualt,ihist,udalt,upalt,comm_dir)
   else
      call ulspred_hist (nualt,ihist,udalt,upalt,COMM_TINKER)
   end if
   return
end
!
!> @brief Same as ulspred for the short range induced dipoles of RESPA1.
!>
!> The least squares fit must use their own history, not the one of the
!> full dipoles.
!> @ingroup polarization
subroutine ulspred_short
   use domdec
   use uprior
   implicit none
   call ulspred_hist (nualtshort,ihistshort,udshortalt,upshortalt,&
   &COMM_TINKER)
   return
end
!
!> @brief Sets the coefficients bpred and bpredp of the induced dipole
!> predictor from nhist prior sets of induced dipoles ud, up.
!>
!> Gear and ASPC (polar-predict) use fixed coefficients; LSQR solves the
!> normal equations of a least squares fit, summed over the ranks of comm
!> (each rank holds the history of its own atoms), and falls back to the
!> ASPC coefficients when they are singular.
!> @param[in] nhist number of prior sets in storage
!> @param[in] ihead slot of the latest set in ud and up
!> @param[in] ud prior direct induced dipoles
!> @param[in] up prior polarization induced dipoles
!> @param[in] comm communicator of the ranks sharing the fit (LSQR)
!> @ingroup polarization
subroutine ulspred_hist (nhist,ihead,ud,up,comm)
   use atmlst
   use inform
   use iounit
   use mpole
   use uprior, only: maxualt,gear,aspc,bpred,bpredp,polpred,hslot
   use mpi
   implicit none
   integer nhist,ihead,comm
   integer ii,ierr
   real*8 ud(maxualt,3,*)
   real*8 up(maxualt,3,*)
   integer i,j,k,m
   real*8 coeff,udk,upk
   integer info,infop
   real*8 b(maxualt)
   real*8 bp(maxualt)
   real*8 a(maxualt*(maxualt+1)/2)
   real*8 ap(maxualt*(maxualt+1)/2)
   real*8 cc(maxualt,maxualt,2)
   integer ks(maxualt)
!
   if (deb_Path) write(iout,*), 'ulspred '
!
!     set the Gear predictor binomial coefficients
!
   if (polpred .eq. 'GEAR') then
      do i = 1, nhist
         coeff = gear(i)
         bpred(i) = coeff
         bpredp(i) = coeff
      end do
!
!     set always stable predictor-corrector (ASPC) coefficients
!
   else if (polpred .eq. 'ASPC') then
      do i = 1, nhist
         coeff = aspc(i)
         bpred(i) = coeff
         bpredp(i) = coeff
      end do
!
!     derive normal equations corresponding to least squares fit
!
   else
      do k = 1, nhist
         b(k) = 0.0d0
         bp(k) = 0.0d0
      end do
!
!     each rank holds the history of its own atoms: sum their contributions
!
      cc = 0.0d0
      do k = 1, nhist
         ks(k) = hslot(ihead,k)
      end do
      do ii = 1, npoleloc
         i = poleglob(ii)
         do j = 1, 3
            do k = 1, nhist
               udk = ud(ks(k),j,i)
               upk = up(ks(k),j,i)
               do m = k, nhist
                  cc(k,m,1) = cc(k,m,1) + udk*ud(ks(m),j,i)
                  cc(k,m,2) = cc(k,m,2) + upk*up(ks(m),j,i)
               end do
            end do
         end do
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,cc,2*maxualt*maxualt,MPI_REAL8,&
      &MPI_SUM,comm,ierr)
      i = 0
      do k = 2, nhist
         b(k-1) = cc(1,k,1)
         bp(k-1) = cc(1,k,2)
         do m = k, nhist
            i = i + 1
            a(i) = cc(k,m,1)
            ap(i) = cc(k,m,2)
         end do
      end do
!
!     solve the normal equations (a and ap hold the lower triangles,
!     packed by columns); when they are singular, for instance when the
!     same dipoles were stored twice, use the ASPC coefficients instead
!
      k = nhist - 1
      call dpptrf ("L",k,a,info)
      if (info.eq.0) call dpptrs ("L",k,1,a,b,k,info)
      call dpptrf ("L",k,ap,infop)
      if (infop.eq.0) call dpptrs ("L",k,1,ap,bp,k,infop)
!
!     transfer the final solution to the coefficient vector
!
      do k = 1, nhist-1
         bpred(k) = b(k)
         bpredp(k) = bp(k)
      end do
      bpred(nhist) = 0.0d0
      bpredp(nhist) = 0.0d0
      if (info.ne.0) bpred(1:nhist) = aspc(1:nhist)
      if (infop.ne.0) bpredp(1:nhist) = aspc(1:nhist)
   end if
   return
end
!
!
!> @brief Multiplies a set of vectors on the npolebloc sites by the
!> polarizabilities.
!> @param[in] nrhs number of right hand sides
!> @param[in] A input vectors (3,nrhs,npolebloc)
!> @param[out] B products of A with the polarizabilities; may be the same
!>               array as A
!> @ingroup polarization
subroutine diagvec(nrhs, A, B)
   use atmlst
   use mpole
   use polar
   implicit none

   integer, intent(in) :: nrhs
   real*8, dimension(3,nrhs,npolebloc) :: A
   real*8, dimension(3,nrhs,npolebloc) :: B
   integer :: i,iipole, irhs, j

   do i = 1, npolebloc
      iipole = poleglob(i)
      do irhs = 1, nrhs
         do j = 1,3
            B(j,irhs,i) = A(j,irhs,i)*polarity(iipole)
         end do
      end do
   end do

   return
end
