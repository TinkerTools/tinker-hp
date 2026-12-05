!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     building blocks of the polarization solvers (induce.f90 and the TCG
!     routines): permanent field, T products and dipole communications, and
!     the cache of the direct space T matrix
!
!     ################################################################
!     ##                                                            ##
!     ##  building blocks of the polarization solvers               ##
!     ##                                                            ##
!     ################################################################
!
!     They hide the two parallel layouts: without separate PME ranks
!     (pme-procs), every rank does both the direct and the reciprocal
!     space work; with them (use_pmecore), the ranks rank < ndir do the
!     direct space and the others the reciprocal space, and each
!     routine below does the part of the calling rank. Every rank
!     must call them at the same point of the algorithm.
!
!     For the short range real space polarization of respa1
!     (use_polarshortreal), there is no reciprocal space and no self
!     term: every rank does direct space work, with the short range
!     communications.
!
!     Direct space vectors x(3,nrhs,npolebloc) are valid on the local
!     sites 1:npoleloc (and on the neighbours after pol_dirdir);
!     reciprocal space ones xbis(3,nrhs,npolerecloc) on the local
!     reciprocal sites.
!
!> @file polstuff.f90
!> @brief Building blocks of the polarization solvers: permanent field, T
!> products, dipole communications and the cache of the direct space T
!> matrix.
!
!> @brief Whether the calling rank does direct space work.
!>
!> True for the group polarization, the short range real space
!> polarization, without separate PME ranks, or on the direct space
!> ranks (rank lower than ndir).
!> @return true if the calling rank does direct space work
!> @ingroup polarization
logical function pol_dodir()
   use domdec
   use polpot
   use potent
   implicit none
   pol_dodir = group_solve .or. use_polarshortreal .or.&
   &.not.use_pmecore .or. rank.le.ndir-1
end
!
!> @brief Whether the calling rank does reciprocal space work.
!>
!> False for the group polarization and the short range real space
!> polarization; otherwise true without separate PME ranks or on the
!> reciprocal space ranks (rank ndir and above).
!> @return true if the calling rank does reciprocal space work
!> @ingroup polarization
logical function pol_dorec()
   use domdec
   use polpot
   use potent
   implicit none
   pol_dorec = .not.group_solve .and. .not.use_polarshortreal .and.&
   &(.not.use_pmecore .or. rank.gt.ndir-1)
end
!
!     sizes and sites of the direct space vectors: the polarizable sites of
!     the rank, or those of the groups (group polarization, newinduce_group)
!
!> @brief Number of local direct space sites (npoleloc, or npolelocgroup
!> for the group polarization).
!> @return number of local direct space sites
!> @ingroup polarization
integer function pol_nloc()
   use group
   use mpole
   use polpot
   implicit none
   if (group_solve) then
      pol_nloc = npolelocgroup
   else
      pol_nloc = npoleloc
   end if
end
!
!> @brief Number of local and neighbouring direct space sites (npolebloc,
!> or npolegroup for the group polarization).
!> @return number of local and neighbouring direct space sites
!> @ingroup polarization
integer function pol_nbloc()
   use group
   use mpole
   use polpot
   implicit none
   if (group_solve) then
      pol_nbloc = npolegroup
   else
      pol_nbloc = npolebloc
   end if
end
!
!> @brief Total number of polarizable sites, used to normalize the
!> residuals (npolar, or npolegroup for the group polarization).
!> @return number of polarizable sites
!> @ingroup polarization
integer function pol_ntot()
   use group
   use polar
   use polpot
   implicit none
   if (group_solve) then
      pol_ntot = npolegroup
   else
      pol_ntot = npolar
   end if
end
!
!> @brief Multipole index of the local direct space site i.
!> @param[in] i local direct space site
!> @return global multipole index of the site
!> @ingroup polarization
integer function pol_site(i)
   use atmlst
   use group
   use mpole
   use polpot
   implicit none
   integer i
   if (group_solve) then
      pol_site = pollist(globglobgroup(ipolegroup(poleglobgroup(i))))
   else
      pol_site = poleglob(i)
   end if
end
!
!> @brief Multiplies a by the polarizabilities on the reciprocal space
!> sites (the reciprocal space counterpart of diagvec).
!> @param[in] nrhs number of right hand sides
!> @param[in] a vector on the reciprocal sites, (3,nrhs,npolerecloc)
!> @param[out] b polarizabilities times a, same shape
!> @ingroup polarization
subroutine diagvecrec(nrhs, a, b)
   use atmlst
   use mpole
   use polar
   implicit none
   integer nrhs
   real*8 a(3,nrhs,*), b(3,nrhs,*)
   integer i, iipole
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      b(:,:,i) = polarity(iipole)*a(:,:,i)
   end do
end
!
!> @brief Sends the local sites of x to the neighbouring direct space ranks
!> and receives theirs.
!>
!> Uses commdirdirfull for the group polarization, commdirdirshort for
!> the short range polarization, commdirdir otherwise. Does nothing on
!> the reciprocal space ranks. Collective over the direct space ranks.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] x direct space vector, (3,nrhs,*), completed on the
!>                  neighbouring sites
!> @ingroup polarization
subroutine pol_dirdir(nrhs, x)
   use domdec
   use mpole
   use polpot
   use potent
   implicit none
   integer nrhs
   real*8 x(3,nrhs,*)
   integer, allocatable :: reqrec(:), reqsend(:)
   logical pol_dodir
   if (.not.pol_dodir()) return
   allocate (reqrec(nproc), reqsend(nproc))
   if (group_solve) then
      call commdirdirfull(nrhs,0,x,reqrec,reqsend)
      call commdirdirfull(nrhs,1,x,reqrec,reqsend)
      call commdirdirfull(nrhs,2,x,reqrec,reqsend)
   else if (use_polarshortreal) then
      call commdirdirshort(nrhs,0,x,reqrec,reqsend)
      call commdirdirshort(nrhs,1,x,reqrec,reqsend)
      call commdirdirshort(nrhs,2,x,reqrec,reqsend)
   else
      call commdirdir(nrhs,x)
   end if
end
!
!> @brief Sums the contributions of the neighbours to the field ef on the
!> local sites (after a direct space product such as dbletmatxb).
!>
!> Uses commfieldfull, commfieldshort or commfield depending on the
!> case. Collective over the direct space ranks.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] ef field, (3,nrhs,*)
!> @ingroup polarization
subroutine pol_commfield(nrhs, ef)
   use polpot
   use potent
   implicit none
   integer nrhs
   real*8 ef(3,nrhs,*)
   if (group_solve) then
      call commfieldfull(nrhs, ef)
   else if (use_polarshortreal) then
      call commfieldshort(nrhs, ef)
   else
      call commfield(nrhs, ef)
   end if
end
!
!> @brief Copies the direct space vector x to the reciprocal space sites
!> xbis (commrecdirdip).
!>
!> Does nothing for the group or short range polarization. Collective
!> over the MPI processes.
!> @param[in] nrhs number of right hand sides
!> @param[in] x direct space vector, (3,nrhs,*)
!> @param[out] xbis the same vector on the reciprocal sites,
!>                  (3,nrhs,npolerecloc)
!> @ingroup polarization
subroutine pol_dir2rec(nrhs, x, xbis)
   use domdec
   use mpole
   use polpot
   use potent
   implicit none
   integer nrhs
   real*8 x(3,nrhs,*), xbis(3,nrhs,*)
   real*8, allocatable :: bufdir(:,:,:), bufrec(:,:,:)
   integer, allocatable :: reqrec(:), reqsend(:)
   if (use_polarshortreal .or. group_solve) return
   allocate (bufdir(3,nrhs,max(1,npoleloc)), bufrec(3,nrhs,max(1,npolerecloc)))
   allocate (reqrec(nproc), reqsend(nproc))
   if (.not.use_pmecore) then
      call commrecdirdip(nrhs,0,xbis,x,bufdir,bufrec,reqrec,reqsend)
      call commrecdirdip(nrhs,1,xbis,x,bufdir,bufrec,reqrec,reqsend)
      call commrecdirdip(nrhs,2,xbis,x,bufdir,bufrec,reqrec,reqsend)
   else if (rank.le.ndir-1) then
      call commrecdirdip(nrhs,1,xbis,x,bufdir,bufrec,reqrec,reqsend)
      call commrecdirdip(nrhs,2,xbis,x,bufdir,bufrec,reqrec,reqsend)
   else
      call commrecdirdip(nrhs,0,xbis,x,bufdir,bufrec,reqrec,reqsend)
      call commrecdirdip(nrhs,2,xbis,x,bufdir,bufrec,reqrec,reqsend)
   end if
end
!
!> @brief Permanent electric field (direct, reciprocal and self parts) on
!> the local direct space sites, also sent to the neighbours.
!>
!> Allocates fphirec and cphirec on the reciprocal ranks, combines
!> efld0_direct and efld0_recip with the self term
!> \f$ \frac{4}{3} a^3/\sqrt{\pi} \f$ (a = aewald) times the dipole, and adds the
!> external field of a QM/MM run (use_efext). For the short range
!> polarization only the direct part is computed. Collective over the
!> MPI processes.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] ef field, (3,nrhs,npolebloc), incremented
!> @ingroup polarization
subroutine pol_efld0(nrhs, ef)
   use atmlst
   use domdec
   use ewald
   use math
   use mpole
   use pme
   use potent
   use qmmm, only: use_efext
   implicit none
   integer nrhs
   real*8 ef(3,nrhs,*)
   integer i, j, k, iipole
   real*8 term
   real*8, allocatable :: cphi(:,:), bufdir(:,:), bufrec(:,:)
   integer, allocatable :: reqrec(:), reqsend(:)
   logical pol_dodir, pol_dorec
!
   if (use_polarshortreal) then
      call efld0_direct(nrhs,ef)
      call commfieldshort(nrhs,ef)
      call pol_dirdir(nrhs, ef)
      return
   end if
   allocate (cphi(10,max(1,npoleloc)))
   allocate (bufdir(10,max(1,npoleloc)), bufrec(10,max(1,npolerecloc)))
   allocate (reqrec(nproc), reqsend(nproc))
   cphi = 0d0
   if (pol_dorec()) then
      if (allocated(fphirec)) deallocate(fphirec)
      allocate(fphirec(20,max(1,npolerecloc)))
      if (allocated(cphirec)) deallocate(cphirec)
      allocate(cphirec(10,max(1,npolerecloc)))
!
!     efld0_recip leaves them untouched without Ewald (aewald = 0), and
!     commrecdirfields still sends cphirec to the direct space sites
!
      fphirec = 0d0
      cphirec = 0d0
   end if
   if (.not.use_pmecore) then
      call efld0_recip(cphi)
      call commrecdirfields(0,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
      call commrecdirfields(1,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
      call commrecdirfields(2,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
      call efld0_direct(nrhs,ef)
      call commfield(nrhs,ef)
   else if (rank.le.ndir-1) then
      call commrecdirfields(0,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
      call efld0_direct(nrhs,ef)
      call commfield(nrhs,ef)
      call commrecdirfields(2,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
   else
      call efld0_recip(cphi)
      call commrecdirfields(1,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
      call commrecdirfields(2,cphirec,cphi,bufdir,bufrec,reqrec,reqsend)
   end if
   if (.not.pol_dodir()) return
   term = (4.0d0/3.0d0) * aewald**3 / sqrtpi
   do i = 1, npoleloc
      iipole = poleglob(i)
      do k = 1, nrhs
         do j = 1, 3
            ef(j,k,i) = ef(j,k,i) - cphi(j+1,i) + term*rpole(j+1,iipole)
         end do
      end do
   end do
!
!     add the external field of a QM/MM run
!
   if (use_efext) call qmmm_add_efext(nrhs,ef)
   call pol_dirdir(nrhs, ef)
end
!
!> @brief Product Tx = T.x with the Ewald T matrix (direct, reciprocal and
!> self parts) on the local direct space sites, not sent to the neighbours.
!>
!> x must be valid on the neighbours (pol_dirdir). For the group or the
!> short range polarization, only the direct space part. Collective over
!> the MPI processes.
!> @param[in] nrhs number of right hand sides
!> @param[in] x direct space vector, (3,nrhs,*)
!> @param[in,out] xbis x on the reciprocal sites; input with havebis,
!>                     else filled here
!> @param[in,out] Tx result, (3,nrhs,*); with dirdone it already holds
!>                   the direct space part (dbletmatxb) on input
!> @param[in] dosave also return the potential of x
!> @param[out] fphix with dosave, potential of x and its derivatives at
!>                   the reciprocal sites (as tmatxbrecipsave), (20,2,*)
!> @param[in] havebis xbis already holds x
!> @param[in] dirdone Tx already holds the direct space part
!> @ingroup polarization
subroutine pol_apply_T(nrhs, x, xbis, Tx, dosave, fphix, havebis, dirdone)
   use domdec
   use ewald
   use math
   use mpole
   use polpot
   use potent
   implicit none
   integer nrhs
   real*8 x(3,nrhs,*), xbis(3,nrhs,*), Tx(3,nrhs,*), fphix(20,2,*)
   logical dosave, havebis, dirdone
   real*8 term
   real*8, allocatable :: Txrec(:,:,:), Txrecbis(:,:,:)
   real*8, allocatable :: bufdir(:,:,:), bufrec(:,:,:)
   integer, allocatable :: reqrec(:), reqsend(:)
!
   if (group_solve) then
      if (.not.dirdone) then
         call tmatxb_group(nrhs, .true., x, Tx)
         call commfieldfull(nrhs, Tx)
      end if
      return
   end if
   if (use_polarshortreal) then
      if (.not.dirdone) then
         call tmatxb(nrhs, x, Tx)
         call commfieldshort(nrhs, Tx)
      end if
      return
   end if
   allocate (Txrec(3,nrhs,max(1,npoleloc)), Txrecbis(3,nrhs,max(1,npolerecloc)))
   allocate (bufdir(3,nrhs,max(1,npoleloc)), bufrec(3,nrhs,max(1,npolerecloc)))
   allocate (reqrec(nproc), reqsend(nproc))
!
!     tmatxbrecip_core leaves them untouched without Ewald (aewald = 0)
!
   Txrec = 0d0
   Txrecbis = 0d0
   term = (4.0d0/3.0d0) * aewald**3 / sqrtpi
   if (.not.use_pmecore) then
      if (.not.dirdone) then
         call tmatxb(nrhs, x, Tx)
         call commfield(nrhs, Tx)
      end if
      if (.not.havebis) call pol_dir2rec(nrhs, x, xbis)
      call pol_recipT(nrhs, x, xbis, Txrec, Txrecbis, dosave, fphix)
      call commrecdirsolv(nrhs,0,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
      call commrecdirsolv(nrhs,1,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
      call commrecdirsolv(nrhs,2,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
   else if (rank.le.ndir-1) then
      if (.not.havebis) call pol_dir2rec(nrhs, x, xbis)
      call commrecdirsolv(nrhs,0,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
      if (.not.dirdone) then
         call tmatxb(nrhs, x, Tx)
         call commfield(nrhs, Tx)
      end if
      call commrecdirsolv(nrhs,2,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
   else
      if (.not.havebis) call pol_dir2rec(nrhs, x, xbis)
      call pol_recipT(nrhs, x, xbis, Txrec, Txrecbis, dosave, fphix)
      call commrecdirsolv(nrhs,1,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
      call commrecdirsolv(nrhs,2,Txrecbis,Txrec,bufdir,bufrec,reqrec,reqsend)
      return
   end if
   Tx(:,:,1:npoleloc) = Tx(:,:,1:npoleloc) + Txrec(:,:,1:npoleloc)&
   &- term*x(:,:,1:npoleloc)
end
!
!> @brief Reciprocal space part of T.x, through tmatxbrecip_core.
!>
!> tmatxbrecip_core transforms the two right hand sides together, so a
!> single one (nrhs = 1, d equals p) is duplicated.
!> @param[in] nrhs number of right hand sides (1 or 2)
!> @param[in] x direct space vector, (3,nrhs,*)
!> @param[in] xbis x on the reciprocal sites, (3,nrhs,*)
!> @param[out] Tx reciprocal T.x on the owned local sites, (3,nrhs,*)
!> @param[out] Txbis reciprocal T.x on the other reciprocal sites
!> @param[in] dosave also return the potential in fphix
!> @param[out] fphix potential and derivatives at the reciprocal sites,
!>                   (20,2,*), with dosave
!> @ingroup polarization
subroutine pol_recipT(nrhs, x, xbis, Tx, Txbis, dosave, fphix)
   use mpole
   implicit none
   integer nrhs
   real*8 x(3,nrhs,*), xbis(3,nrhs,*), Tx(3,nrhs,*), Txbis(3,nrhs,*)
   real*8 fphix(20,2,*)
   logical dosave
   real*8, allocatable :: x2(:,:,:), xbis2(:,:,:), Tx2(:,:,:), Txbis2(:,:,:)
   integer k
!
   if (nrhs.eq.2) then
      call tmatxbrecip_core(x, xbis, 2, Tx, Txbis, dosave, fphix)
      return
   end if
   allocate (x2(3,2,max(1,npolebloc)), Tx2(3,2,max(1,npoleloc)))
   allocate (xbis2(3,2,max(1,npolerecloc)), Txbis2(3,2,max(1,npolerecloc)))
   do k = 1, 2
      x2(:,k,1:npolebloc) = x(:,1,1:npolebloc)
      xbis2(:,k,1:npolerecloc) = xbis(:,1,1:npolerecloc)
   end do
   Tx2 = 0d0
   Txbis2 = 0d0
   call tmatxbrecip_core(x2, xbis2, 2, Tx2, Txbis2, dosave, fphix)
   Tx(:,1,1:npoleloc) = Tx2(:,1,1:npoleloc)
   Txbis(:,1,1:npolerecloc) = Txbis2(:,1,1:npolerecloc)
end
!
!     ################################################################
!     ##                                                            ##
!     ##  cache of the direct space T matrix (module tmatcache)     ##
!     ##                                                            ##
!     ################################################################
!
!     The T products of one energy or gradient evaluation all use the same
!     pairs and damping: tmat_build stores the 3x3 block of each pair once,
!     and tmatxb, tmatxb_off and dbletmatxb apply them. The cache is
!     invalidated at the start of each evaluation (tmat_reset, called by
!     induce, epolar1tcg and epolar3tcg).
!
!> @brief Invalidates the cached T matrix and halo lists (positions or
!> lists may have changed).
!> @ingroup polarization
subroutine tmat_reset
   use tmatcache
   implicit none
   tmc_valid = .false.
   tmc_halo = .false.
end
!
!> @brief Lists of the polarization sites that commdirdir and commfield
!> exchange with the neighbouring direct space processes.
!>
!> A process only uses the sites within mbuf/2 of its domain (half the
!> multipole list cutoff plus the 2 Angstrom margin of the domain
!> decomposition), the distance that selects these neighbours (p_recep1)
!> in ddpme3d: the dipoles of the other sites of their domains are not
!> sent, and their fields are zero. The sender selects them and sends
!> their positions in its list of multipoles for the receiver
!> (halo_pole_lists), the order of the block the receiver holds. Fills
!> tmc_sndbeg, tmc_snd, tmc_rcvbeg, tmc_rcv and tmc_held; done once until
!> tmat_reset. Collective over the neighbouring processes.
!> @ingroup parallel
subroutine pol_halo_setup
   use atmlst
   use atoms
   use domdec
   use mpole
   use neigh
   use tmatcache
   use iounit
   use mpi
   implicit none
   integer i, j, k, proc, ierr
   integer, allocatable :: scnt(:), rcnt(:), req(:), posq(:), sidx(:)
   integer q
   real*8 h
   logical pol_near
   if (tmc_halo) return
   h = 0.5d0*(sqrt(mbuf2) + 2.0d0)
   if (allocated(tmc_sndbeg)) deallocate (tmc_sndbeg, tmc_snd, tmc_rcvbeg, tmc_rcv, tmc_held)
   allocate (tmc_sndbeg(n_send1+1), tmc_snd(max(1,n_send1*npoleloc)))
   allocate (tmc_rcvbeg(n_recep1+1), tmc_rcv(max(1,npolebloc)))
   allocate (tmc_held(max(1,npolebloc)))
   tmc_held = .false.
   tmc_held(1:npoleloc) = .true.
   k = 0
   do i = 1, n_send1
      tmc_sndbeg(i) = k + 1
      do j = 1, npoleloc
         if (pol_near(ipole(poleglob(j)), p_send1(i), h)) then
            k = k + 1
            tmc_snd(k) = j
         end if
      end do
   end do
   tmc_sndbeg(n_send1+1) = k + 1
!
!     the receiving lists are the sending ones of the neighbours, which
!     send their local indexes: the halo block of a process holds its
!     sites in the order of its own list (kpolar_update). Selecting them
!     again here could disagree with the sender on the sites at exactly h
!     (the two tests can round differently), and the counts of the
!     messages would not match
!
   allocate (scnt(max(1,n_send1)), rcnt(max(1,n_recep1)))
   allocate (req(n_send1+n_recep1+1))
   req = MPI_REQUEST_NULL
   do i = 1, n_recep1
      call MPI_IRECV(rcnt(i),1,MPI_INT,p_recep1(i),1,COMM_TINKER,req(i),&
      &ierr)
   end do
   do i = 1, n_send1
      scnt(i) = tmc_sndbeg(i+1) - tmc_sndbeg(i)
      call MPI_ISEND(scnt(i),1,MPI_INT,p_send1(i),1,COMM_TINKER,&
      &req(n_recep1+i),ierr)
   end do
   call MPI_WAITALL(n_send1+n_recep1,req,MPI_STATUSES_IGNORE,ierr)
   k = 0
   do i = 1, n_recep1
      tmc_rcvbeg(i) = k + 1
      k = k + rcnt(i)
   end do
   tmc_rcvbeg(n_recep1+1) = k + 1
   if (k.gt.size(tmc_rcv)) then
      deallocate (tmc_rcv)
      allocate (tmc_rcv(k))
   end if
   req = MPI_REQUEST_NULL
   do i = 1, n_recep1
      if (rcnt(i).eq.0) cycle
      call MPI_IRECV(tmc_rcv(tmc_rcvbeg(i)),rcnt(i),MPI_INT,p_recep1(i),1,&
      &COMM_TINKER,req(i),ierr)
   end do
   call halo_pole_lists
   allocate (posq(max(1,npoleloc)), sidx(max(1,tmc_sndbeg(n_send1+1)-1)))
   posq = 0
   do i = 1, n_send1
      q = p_send1(i)
      call halo_check(q)
      do k = hpbeg(q+1), hpbeg(q+1)+hpcnt(q+1)-1
         posq(hpidx(k)) = k - hpbeg(q+1) + 1
      end do
      do k = tmc_sndbeg(i), tmc_sndbeg(i+1)-1
         sidx(k) = posq(tmc_snd(k))
         if (sidx(k).eq.0) then
            write(iout,'(a,i6,a,i6)') ' pol_halo_setup: a site of process',&
            &rank,' is not in the halo of process',q
            call fatal
         end if
      end do
      do k = hpbeg(q+1), hpbeg(q+1)+hpcnt(q+1)-1
         posq(hpidx(k)) = 0
      end do
   end do
   do i = 1, n_send1
      if (scnt(i).eq.0) cycle
      call MPI_ISEND(sidx(tmc_sndbeg(i)),scnt(i),MPI_INT,p_send1(i),1,&
      &COMM_TINKER,req(n_recep1+i),ierr)
   end do
   call MPI_WAITALL(n_send1+n_recep1,req,MPI_STATUSES_IGNORE,ierr)
   do i = 1, n_recep1
      proc = p_recep1(i)
      do k = tmc_rcvbeg(i), tmc_rcvbeg(i+1)-1
         j = bufbegpole(proc+1) + tmc_rcv(k) - 1
         tmc_rcv(k) = j
         tmc_held(j) = .true.
      end do
   end do
   deallocate (scnt, rcnt, req, posq, sidx)
   tmc_halo = .true.
end
!
!> @brief Whether atom iglob is within h of the domain of process proc
!> along each of the three axes.
!>
!> The distances are perpendicular to the faces, as in ddpme3d; they are
!> lower bounds of the distance to the domain.
!> @param[in] iglob global atom index
!> @param[in] proc process whose domain is tested
!> @param[in] h distance (Angstrom)
!> @return true if the atom is within h of the domain
!> @ingroup parallel
logical function pol_near(iglob, proc, h)
   use atoms
   use boxes
   use domdec
   implicit none
   integer iglob, proc
   real*8 h, xr, yr, zr, ar, br, cr, wa, wb, wc
   real*8 pol_gap
   xr = x(iglob)
   yr = y(iglob)
   zr = z(iglob)
   call ctfvec(xr,yr,zr,ar,br,cr)
   call imagefrac(ar,br,cr)
   wa = xbox/nxdd
   wb = ybox/nydd
   wc = zbox/nzdd
   pol_near = scala*pol_gap(ar+xbox2,mod(proc,nxdd)*wa,wa,xbox).le.h&
   &.and. scalb*pol_gap(br+ybox2,mod(proc/nxdd,nydd)*wb,wb,ybox).le.h&
   &.and. scalc*pol_gap(cr+zbox2,(proc/(nxdd*nydd))*wc,wc,zbox).le.h
end
!
!> @brief Distance from u to the interval [lo, lo+w], modulo box.
!> @param[in] u coordinate
!> @param[in] lo start of the interval
!> @param[in] w width of the interval
!> @param[in] box period
!> @return distance (zero inside the interval)
!> @ingroup parallel
real*8 function pol_gap(u, lo, w, box)
   implicit none
   real*8 u, lo, w, box, t
   t = u - lo
   t = t - box*floor(t/box)
   if (t.le.w) then
      pol_gap = 0d0
   else
      pol_gap = min(t-w, box-t)
   end if
end
!
!> @brief Stores the 3x3 blocks of the direct space T matrix of each pair,
!> with Ewald and Thole or charge penetration damping.
!>
!> Uses the short range lists with use_polarshortreal. Fills tmc_i,
!> tmc_k, tmc_t and tmc_npair of module tmatcache, and with the sparse
!> preconditioner of the conjugate gradient (usolvcut, polar-alg 1) the
!> pairs within usolvcut (tmc_pi, tmc_pk, tmc_m). Sets tmc_valid.
!> @ingroup polarization
subroutine tmat_build
   use atmlst
   use atoms
   use bound
   use chgpen
   use couple
   use domdec
   use ewald
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   use tmatcache
   implicit none
   integer i,iglob,kglob,iipole,kkpole,kkpoleloc,nnelst,ipoleloc
   integer j,ii,kkk,np,np0,p,maxpair,it
   real*8 xr,yr,zr,r,r2,rr1,rr3,rr5,scalek,dmp3,dmp5
   real*8 ralpha,bn0,bn1,bn2,exp2a,aesq2,afac,pdi,damp,pgamma,expdamp
   real*8 sc3,sc5,alphai,dmpik(5),usolv2,poli,polik
   real*8, allocatable, save :: uscale(:),wscale(:)
   real*8, allocatable :: r2k(:)
   integer, allocatable :: kpole(:)
   logical shortrange,prec
   character*11 mode
!
   shortrange = use_polarshortreal
   if (shortrange) then
      mode = 'SHORTEWALD'
      call switch (mode)
      maxpair = sum(nshortelst(1:npolelocnl))
   else
      mode = 'EWALD'
      call switch (mode)
      maxpair = sum(nelst(1:npolelocnl))
   end if
   if (allocated(tmc_i)) then
      if (size(tmc_i).lt.maxpair) deallocate (tmc_i,tmc_k,tmc_t)
   end if
   if (.not.allocated(tmc_i)) then
      allocate (tmc_i(max(1,maxpair)),tmc_k(max(1,maxpair)))
      allocate (tmc_t(6,max(1,maxpair)))
   end if
!
!     the pairs within usolvcut, for the sparse preconditioner of the
!     conjugate gradient
!
   prec = usolvcut.gt.0.0d0 .and. polalg.eq.1
   usolv2 = usolvcut**2
   tmc_nprec = 0
   if (prec) then
      if (allocated(tmc_pi)) then
         if (size(tmc_pi).lt.maxpair) deallocate (tmc_pi,tmc_pk,tmc_m)
      end if
      if (.not.allocated(tmc_pi)) then
         allocate (tmc_pi(max(1,maxpair)),tmc_pk(max(1,maxpair)))
         allocate (tmc_m(6,max(1,maxpair)))
      end if
   end if
   if (shortrange) then
      allocate (kpole(size(shortelst,1)), r2k(size(shortelst,1)))
   else
      allocate (kpole(size(elst,1)), r2k(size(elst,1)))
   end if
   call scale_setup(uscale,n)
   call scale_setup(wscale,n)
   aesq2 = 2.0d0 * aewald**2
   afac = 0.0d0
   if (aewald .gt. 0.0d0) afac = 1.0d0 / (sqrtpi*aewald)
   np = 0
   do ii = 1, npolelocnl
      iipole   = poleglobnl(ii)
      iglob    = ipole     (iipole)
      i        = loc       (iglob)
      ipoleloc = poleloc(iipole)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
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
      if (shortrange) then
         nnelst = nshortelst(ii)
      else
         nnelst = nelst(ii)
      end if
!
!     pairs within the cutoff: their separation goes in tmc_t(1:4,:)
!     for now, so that the damping loop below vectorizes
!
      np0 = np
      do kkk = 1, nnelst
         if (shortrange) then
            kkpole = shortelst(kkk,ii)
         else
            kkpole = elst(kkk,ii)
         end if
         kglob = ipole(kkpole)
         kkpoleloc = poleloc(kkpole)
         if (kkpoleloc.eq.0) cycle
         xr = x(kglob) - x(iglob)
         yr = y(kglob) - y(iglob)
         zr = z(kglob) - z(iglob)
         if (use_bounds)  call image (xr,yr,zr)
         r2 = xr*xr + yr* yr + zr*zr
         if (r2 .le. off2) then
            np = np + 1
            kpole(np-np0) = kkpole
            r2k(np-np0) = r2
            tmc_i(np) = ipoleloc
            tmc_k(np) = kkpoleloc
            tmc_t(1,np) = xr
            tmc_t(2,np) = yr
            tmc_t(3,np) = zr
            tmc_t(4,np) = r2
         end if
      end do
!
!     Ewald (as dampewald) and Thole (as dampthole) damped T blocks
!
      if (use_thole) then
      pdi = pdamp(iipole)
      it = jpolar(iglob)
      do p = np0+1, np
         kkpole = kpole(p-np0)
         kglob = ipole(kkpole)
         xr = tmc_t(1,p)
         yr = tmc_t(2,p)
         zr = tmc_t(3,p)
         r2 = tmc_t(4,p)
         r = sqrt(r2)
         rr1 = 1.0d0 / r
         rr3 = rr1 * rr1 * rr1
         rr5 = 3.0d0 * rr3 * rr1 * rr1
         ralpha = aewald * r
         bn0 = erfc(ralpha) / r
         exp2a = afac * exp(-ralpha**2)
         bn1 = (bn0 + aesq2*exp2a) / r2
         bn2 = (3.0d0*bn1 + aesq2**2*exp2a) / r2
         sc3 = 1.0d0
         sc5 = 1.0d0
         damp = pdi * pdamp(kkpole)
         pgamma = thlval(it,jpolar(kglob))
         if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
            damp = pgamma * (r/damp)**3
            if (damp .lt. 50.0d0) then
               expdamp = exp(-damp)
               sc3 = 1.0d0 - expdamp
               sc5 = 1.0d0 - expdamp*(1.0d0+damp)
            end if
         end if
         scalek = uscale(kglob)
         dmp3 = bn1 - (1.0d0-scalek*sc3)*rr3
         dmp5 = bn2 - (1.0d0-scalek*sc5)*rr5
         tmc_t(1,p) = -dmp3 + dmp5*xr*xr
         tmc_t(2,p) = dmp5*xr*yr
         tmc_t(3,p) = dmp5*xr*zr
         tmc_t(4,p) = -dmp3 + dmp5*yr*yr
         tmc_t(5,p) = dmp5*yr*zr
         tmc_t(6,p) = -dmp3 + dmp5*zr*zr
      end do
!
!     charge penetration damping (as dampmut), or none
!
      else
      alphai = palpha(iipole)
      do p = np0+1, np
         kkpole = kpole(p-np0)
         kglob = ipole(kkpole)
         xr = tmc_t(1,p)
         yr = tmc_t(2,p)
         zr = tmc_t(3,p)
         r2 = tmc_t(4,p)
         r = sqrt(r2)
         rr1 = 1.0d0 / r
         rr3 = rr1 * rr1 * rr1
         rr5 = 3.0d0 * rr3 * rr1 * rr1
         ralpha = aewald * r
         bn0 = erfc(ralpha) / r
         exp2a = afac * exp(-ralpha**2)
         bn1 = (bn0 + aesq2*exp2a) / r2
         bn2 = (3.0d0*bn1 + aesq2**2*exp2a) / r2
         if (use_chgpen) then
            call dampmut (r,alphai,palpha(kkpole),dmpik)
            scalek = wscale(kglob)
            sc3 = dmpik(3)
            sc5 = dmpik(5)
         else
            scalek = uscale(kglob)
            sc3 = 1.0d0
            sc5 = 1.0d0
         end if
         dmp3 = bn1 - (1.0d0-scalek*sc3)*rr3
         dmp5 = bn2 - (1.0d0-scalek*sc5)*rr5
         tmc_t(1,p) = -dmp3 + dmp5*xr*xr
         tmc_t(2,p) = dmp5*xr*yr
         tmc_t(3,p) = dmp5*xr*zr
         tmc_t(4,p) = -dmp3 + dmp5*yr*yr
         tmc_t(5,p) = dmp5*yr*zr
         tmc_t(6,p) = -dmp3 + dmp5*zr*zr
      end do
      end if
      if (prec) then
         poli = polarity(iipole)
         do p = np0+1, np
            if (r2k(p-np0) .gt. usolv2) cycle
            polik = poli * polarity(kpole(p-np0))
            if (polik .eq. 0.0d0) cycle
            tmc_nprec = tmc_nprec + 1
            tmc_pi(tmc_nprec) = tmc_i(p)
            tmc_pk(tmc_nprec) = tmc_k(p)
            do j = 1, 6
               tmc_m(j,tmc_nprec) = polik * tmc_t(j,p)
            end do
         end do
      end if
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
   tmc_npair = np
   tmc_valid = .true.
   deallocate (kpole, r2k)
end
!
!> @brief Product efi = T.mu (direct space and diagonal parts) from the
!> cached T matrix.
!>
!> The diagonal term is mu divided by the polarizability (tinypol for a
!> zero one). Builds the cache if needed.
!> @param[in] nrhs number of right hand sides
!> @param[in] mu dipoles, (3,nrhs,*), valid on the neighbours
!> @param[out] efi product, (3,nrhs,npolebloc)
!> @ingroup polarization
subroutine tmatxb(nrhs, mu, efi)
   use atmlst
   use mpole
   use polar
   use polpot
   use potent
   use tmatcache
   implicit none
   integer nrhs
   real*8 mu(3,nrhs,*), efi(3,nrhs,npolebloc)
   integer i, j, irhs, iipole
   real*8 pol
!
   if (.not.tmc_valid) call tmat_build
   call tmat_pairs(nrhs, mu, efi, .false.)
   do i = 1, npoleloc
      iipole = poleglob(i)
      if (polarity(iipole).eq.0.0d0) then
         pol = tinypol ** -1
      else
         pol  = polarity(iipole) ** -1
      endif
      do irhs = 1, nrhs
         do j = 1, 3
            efi(j,irhs,i) = efi(j,irhs,i) + mu(j,irhs,i)*pol
         end do
      end do
   end do
end
!
!> @brief Product efi = T.mu without the diagonal (1/alpha) term, from the
!> cached T matrix.
!>
!> With blocks, also without the pairs within a divide and conquer block
!> (grplst); for the group polarization, tmatxb_group.
!> @param[in] nrhs number of right hand sides
!> @param[in] mu dipoles, (3,nrhs,*)
!> @param[out] efi product, (3,nrhs,*)
!> @param[in] blocks skip the pairs within a divide and conquer block
!> @ingroup polarization
subroutine tmatxb_off(nrhs, mu, efi, blocks)
   use polpot
   use tmatcache
   implicit none
   integer nrhs
   real*8 mu(3,nrhs,*), efi(3,nrhs,*)
   logical blocks
!
   if (group_solve) then
      call tmatxb_group(nrhs, .false., mu, efi)
      return
   end if
   if (.not.tmc_valid) call tmat_build
   call tmat_pairs(nrhs, mu, efi, blocks)
end
!
!> @brief Minus the sum over the cached pairs of their T blocks times mu,
!> without diagonal term.
!>
!> With blocks, without the pairs within a divide and conquer block. The
!> usual case (two right hand sides, all pairs) has its own unrolled
!> loop, which is faster.
!> @param[in] nrhs number of right hand sides
!> @param[in] mu dipoles, (3,nrhs,*)
!> @param[out] efi result, (3,nrhs,*), zeroed on 1:npolebloc first
!> @param[in] blocks skip the pairs within a divide and conquer block
!> @ingroup polarization
subroutine tmat_pairs(nrhs, mu, efi, blocks)
   use atmlst
   use divcon
   use mpole
   use tmatcache
   implicit none
   integer nrhs
   real*8 mu(3,nrhs,*), efi(3,nrhs,*)
   logical blocks
   integer p, i, k, j, l, irhs
   real*8 d1, d2, d3, d4, d5, d6
   real*8 fid(3), fkd(3), fip(3), fkp(3)
!
   efi(:,:,1:npolebloc) = 0d0
   if (nrhs.eq.2 .and. .not.blocks) then
      do p = 1, tmc_npair
         i = tmc_i(p)
         k = tmc_k(p)
         d1 = tmc_t(1,p)
         d2 = tmc_t(2,p)
         d3 = tmc_t(3,p)
         d4 = tmc_t(4,p)
         d5 = tmc_t(5,p)
         d6 = tmc_t(6,p)
         fid(1) = d1*mu(1,1,k)+d2*mu(2,1,k)+d3*mu(3,1,k)
         fid(2) = d2*mu(1,1,k)+d4*mu(2,1,k)+d5*mu(3,1,k)
         fid(3) = d3*mu(1,1,k)+d5*mu(2,1,k)+d6*mu(3,1,k)
         fkd(1) = d1*mu(1,1,i)+d2*mu(2,1,i)+d3*mu(3,1,i)
         fkd(2) = d2*mu(1,1,i)+d4*mu(2,1,i)+d5*mu(3,1,i)
         fkd(3) = d3*mu(1,1,i)+d5*mu(2,1,i)+d6*mu(3,1,i)
         fip(1) = d1*mu(1,2,k)+d2*mu(2,2,k)+d3*mu(3,2,k)
         fip(2) = d2*mu(1,2,k)+d4*mu(2,2,k)+d5*mu(3,2,k)
         fip(3) = d3*mu(1,2,k)+d5*mu(2,2,k)+d6*mu(3,2,k)
         fkp(1) = d1*mu(1,2,i)+d2*mu(2,2,i)+d3*mu(3,2,i)
         fkp(2) = d2*mu(1,2,i)+d4*mu(2,2,i)+d5*mu(3,2,i)
         fkp(3) = d3*mu(1,2,i)+d5*mu(2,2,i)+d6*mu(3,2,i)
         do j = 1, 3
            efi(j,1,i) = efi(j,1,i) - fid(j)
            efi(j,1,k) = efi(j,1,k) - fkd(j)
            efi(j,2,i) = efi(j,2,i) - fip(j)
            efi(j,2,k) = efi(j,2,k) - fkp(j)
         end do
      end do
      return
   end if
   do p = 1, tmc_npair
      i = tmc_i(p)
      k = tmc_k(p)
      if (blocks) then
         l = grplst(ipole(poleglob(i)))
         if (l.gt.0 .and. l.eq.grplst(ipole(poleglob(k)))) cycle
      end if
      d1 = tmc_t(1,p)
      d2 = tmc_t(2,p)
      d3 = tmc_t(3,p)
      d4 = tmc_t(4,p)
      d5 = tmc_t(5,p)
      d6 = tmc_t(6,p)
      do irhs = 1, nrhs
         fid(1) = d1*mu(1,irhs,k)+d2*mu(2,irhs,k)+d3*mu(3,irhs,k)
         fid(2) = d2*mu(1,irhs,k)+d4*mu(2,irhs,k)+d5*mu(3,irhs,k)
         fid(3) = d3*mu(1,irhs,k)+d5*mu(2,irhs,k)+d6*mu(3,irhs,k)
         fkd(1) = d1*mu(1,irhs,i)+d2*mu(2,irhs,i)+d3*mu(3,irhs,i)
         fkd(2) = d2*mu(1,irhs,i)+d4*mu(2,irhs,i)+d5*mu(3,irhs,i)
         fkd(3) = d3*mu(1,irhs,i)+d5*mu(2,irhs,i)+d6*mu(3,irhs,i)
         do j = 1, 3
            efi(j,irhs,i) = efi(j,irhs,i) - fid(j)
            efi(j,irhs,k) = efi(j,irhs,k) - fkd(j)
         end do
      end do
   end do
end
!
!> @brief Two T products at once (tmatxb), from the cached T matrix.
!> @param[in] nrhs number of right hand sides
!> @param[in] mu first dipoles, (3,nrhs,*)
!> @param[in] mu2 second dipoles, (3,nrhs,*)
!> @param[out] efi T.mu, (3,nrhs,npolebloc)
!> @param[out] efi2 T.mu2, (3,nrhs,npolebloc)
!> @ingroup polarization
subroutine dbletmatxb(nrhs, mu, mu2, efi, efi2)
   use mpole
   implicit none
   integer nrhs
   real*8 mu(3,nrhs,*), mu2(3,nrhs,*)
   real*8 efi(3,nrhs,npolebloc), efi2(3,nrhs,npolebloc)
   call tmatxb(nrhs, mu, efi)
   call tmatxb(nrhs, mu2, efi2)
end
