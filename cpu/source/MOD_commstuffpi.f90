!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module commstuffpi  --  MPI communications of the ring polymer  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_commstuffpi.f90
!> @brief MPI communications of path integral dynamics: beads, centroid and bead forces.
!
!> @brief MPI communications of the ring polymer beads for path integral
!> dynamics: preparation of the gradient, reassignment of the atoms among
!> the domains, halo positions and forces of the beads, and the exchanges
!> between the two repartitions within a polymer communicator.
!>
!> Within COMM_POLYMER the propagation repartition gives each process all
!> the beads of a slice of the local atoms (ilocpi_beg to ilocpi_end,
!> nlocpi atoms), the gradient repartition gives it a range of beads
!> (ibead_beg to ibead_end) of all the local atoms.
!> @ingroup nqe
module commstuffpi
   implicit none

!> @brief Position triplet, the message element of the contracted polymer.
   type real3
      real*8 x,y,z
   end type real3
!> @brief Position, velocity and force of one bead (or centroid) of an atom,
!> the message element of reassignpi.
   type t_elt
      real*8 :: x,y,z,vx,vy,vz,ax,ay,az
   end type
   integer:: max_atoms_send=0 !< largest number of atoms sent to one neighbor in reassignpi
   integer:: max_atoms_recv=0 !< largest number of atoms received from one neighbor in reassignpi
   save

contains

!> @brief Prepare a full gradient evaluation of the beads: communications to
!> the gradient repartition, reassignment of the atoms by centroid position,
!> halo positions, reciprocal space positions, new neighbor lists.
!>
!> With a contracted polymer (contract and more than one contracted bead),
!> it is contracted and communicated too. The centroid is loaded in x, y, z
!> (load_bead), the normal modes are rebuilt after the reassignment
!> (comm_for_normal_modes, update_normal_modes_pi), the bead positions are
!> sent to the reciprocal space processes unless centroid_recip, then
!> reinitnl, mechanic_up_para(_respa), allocstep(respa) and nblist.
!> Collective over the MPI processes.
!> @param[in,out] polymer ring polymer
!> @param[in,out] polymer_ctr contracted ring polymer
!> @param[in] istep step number
!> @param[in] respa RESPA integrator (also redistribute polymer%forces, use
!>                  the RESPA updates)
!> @ingroup nqe
   subroutine full_gradient_prepare_pi(polymer,polymer_ctr&
   &,istep,respa)
      use beads
      use domdec
      use atoms
      use cutoff, only: use_list
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer_ctr
      integer, intent(in) :: istep
      logical, intent(in) :: respa
      integer :: iloc,i

      !! UPDATE DIRECT SPACE BEFORE GRADIENT CALCULATION !!
      call update_direct_space_pi(polymer)

      !! COMMUNICATE FOR GRADIENT CALCULATIONS !!
      !! PROPAGATION REPARTITION -> GRADIENT REPARTITION !!
      call comm_for_gradient(polymer,.TRUE.,send_vel=nproc>1)
      if(contract .AND. polymer_ctr%nbeads>1) then
         !! PREPARE AND COMMUNICATE CONTRACTED POLYMER !!
         call contract_polymer(polymer,polymer_ctr)
         call comm_for_gradient(polymer_ctr,.FALSE.)
         !! REASSIGN DOFs ACCORDING TO CENTROID POSITION !!
         !! -> COMMUNICATE ALSO CONTRACTED POLYMER !!
         call reassignpi(polymer,polymer_ctr)
         !! GET NECESSARY CONTRACTED DOFs FROM NEIGHBOURING PROCS !!
         call commpospi(polymer_ctr,.FALSE.,.FALSE.)
      else
         !! REASSIGN DOFs ACCORDING TO CENTROID POSITION !!
         call reassignpi(polymer)
      endif
      !! GET NECESSARY DOFs FROM NEIGHBOURING PROCS !!
      call commpospi(polymer,.TRUE.,.FALSE.)

      !! LOAD CENTROID !!
      call load_bead(polymer,0)

      !! REASSIGN AND COMMUNICATE POSITIONS FOR RECIPROCAL SPACE !!
      call reassignpme(.false.)
      call commposrec
      if(nproc>1) then
         !SYNCHRONIZE CENTROID
         DO iloc=1,nbloc
            i=glob(iloc)
            polymer%eigpos(1,i,1)=x(i)
            polymer%eigpos(2,i,1)=y(i)
            polymer%eigpos(3,i,1)=z(i)
         ENDDO
         ! REORGANIZE POSITIONS AND VELOCITIES AFTER REASSIGN
         if(respa) then
            call comm_for_normal_modes(polymer&
            &,polymer%pos,polymer%vel,polymer%forces)
         else
            call comm_for_normal_modes(polymer&
            &,polymer%pos,polymer%vel)
         endif
         call update_normal_modes_pi(polymer)
      endif

      if(.not. centroid_recip) then
         if(contract .AND. nbeads_ctr>1) then
            call commposrecpi(polymer_ctr,.FALSE.)
         else
            call commposrecpi(polymer,.FALSE.)
         endif
      endif

      !! CENTROID IS LOADED !!
      call reinitnl(istep)
      if(respa) then
         call mechanic_up_para_respa(istep,.FALSE.)
         call allocsteprespa(.false.)
      else
         call mechanic_up_para(istep)
         call allocstep
      endif
      if (use_list) call nblist(istep)

   end subroutine full_gradient_prepare_pi

!> @brief Prepare a fast (bonded, RESPA inner step) gradient of the beads:
!> communications to the gradient repartition and halo positions, without
!> reassignment, then the centroid is loaded and the fast RESPA updates run.
!>
!> Collective over the MPI processes.
!> @param[in,out] polymer ring polymer
!> @param[in] istep step number
!> @ingroup nqe
   subroutine fast_gradient_prepare_pi(polymer,istep)
      use beads
      use domdec
      use atoms
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      integer, intent(in) :: istep

      !! UPDATE DIRECT SPACE BEFORE GRADIENT CALCULATION !!
      call update_direct_space_pi(polymer)

      !! COMMUNICATE FOR GRADIENT CALCULATIONS !!
      !! PROPAGATION REPARTITION -> GRADIENT REPARTITION !!
      !! (don't send velocities as there is no reassign) !!
      call comm_for_gradient(polymer,.TRUE.,.false.)
      !! GET NECESSARY DOFs FROM NEIGHBOURING PROCS (RESPA FAST) !!
      call commpospi(polymer,.TRUE.,.TRUE.)

      !! LOAD CENTROID !!
      call load_bead(polymer,0,fast=.true.)
      call mechanic_up_para_respa(istep,.true.)
      call allocsteprespa(.true.)

   end subroutine fast_gradient_prepare_pi

!> @brief Reassign the local atoms to the domains of their centroid
!> positions, sending to the neighbor domains the centroid position and
!> velocity and the positions, velocities and forces of this process's
!> beads (and the contracted bead positions if polymer_ctr is present).
!>
!> An atom moving beyond the neighbor domains is a fatal error. Rebuilds
!> nloc and glob, calls reassignqtb with piqtb, then orderbuffer and
!> update_nlocpi. Collective over COMM_TINKER; nothing is exchanged with a
!> single process.
!> @param[in,out] polymer ring polymer
!> @param[in,out] polymer_ctr contracted ring polymer (optional)
!> @ingroup nqe
   subroutine reassignpi(polymer,polymer_ctr)
      use atoms ,only : n
      use beads
      use bound ,only : use_bounds
      use cell  ,only : xcell2, ycell2, zcell2
      use domdec,only : nloc,nproc,glob,comm_dir,rank,rank_bis,ndir,&
      &xbegproc,ybegproc,zbegproc,&
      &xendproc,yendproc,zendproc,&
      &repart, loc, domlen, COMM_TINKER,&
      &nneig_send, nneig_recep,&
      &pneig_recep, pneig_send,&
      &rank_polymer
      use iounit,only : iout
      use potent,only : use_pmecore
      use mpi
      use qtb
      implicit none

      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      type(POLYMER_COMM_TYPE), intent(inout),optional :: polymer_ctr
      integer,allocatable :: iglob_send(:,:) ! Global index to send to each proc
      integer,allocatable :: iglob_recv(:,:) ! Global index to recieve from procs

      real*8 xr, yr, zr ! adjusted position
      type(t_elt),pointer :: d
      type(real3),pointer :: d_ctr

      integer  n_data_send(0:nneig_send),   n_data_recv(nneig_recep)
      integer req_iglob_send(nneig_send),req_iglob_recv(nneig_recep)
      integer  req_data_send(nneig_send), req_data_recv(nneig_recep)
      integer  mpi_status1(MPI_STATUS_SIZE)
      type(t_elt), allocatable,target :: data_send(:,:)&
      &, data_recv(:,:)
      type(real3), allocatable,target :: data_send_ctr(:,:)&
      &, data_recv_ctr(:,:)

      integer ibeadbeg,ibeadend, nbeadsproc
      integer ibeadbeg_ctr,ibeadend_ctr, nbeadsproc_ctr
      integer nprocloc, commloc, rankloc ! local (pme) mpi info
      integer i,k,ierr, iglob, iproc, ineighbor
      integer nloc_save
      integer s_bufi
      integer domainof
      real*8 :: sqrtnu
      logical :: send_ctr

      send_ctr = present(polymer_ctr)

      if (use_pmecore) then
         nprocloc = ndir
         commloc  = comm_dir
         rankloc  = rank_bis
      else
         nprocloc = nproc
         commloc  = COMM_TINKER
         rankloc  = rank
      end if
      if (nproc.eq.1) return
      if (use_pmecore.and.ndir.eq.1) then
         goto 20
      end if

      s_bufi = nloc*(nneig_send+1)
      !Associate iglob_send pointer to buffer
      allocate(iglob_send(1:nloc,0:nneig_send))

      ibeadbeg=polymer%ibead_beg(rank_polymer+1)
      ibeadend=polymer%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1

      if(send_ctr) then
         ibeadbeg_ctr=polymer_ctr%ibead_beg(rank_polymer+1)
         ibeadend_ctr=polymer_ctr%ibead_end(rank_polymer+1)
         nbeadsproc_ctr = ibeadend_ctr-ibeadbeg_ctr+1
      else
         nbeadsproc_ctr = 0
      endif

      n_data_send(:) = 0
      ! Get process domain of each atom (from the centroid position)
      do i = 1, nloc
         iglob = glob(i)
         iproc = domainof(polymer%eigpos(1,iglob,1)&
         &,polymer%eigpos(2,iglob,1),polymer%eigpos(3,iglob,1))
         if (iproc.eq.rankloc) then  ! (Rank domain)
            n_data_send(0) = n_data_send(0) + 1
            iglob_send(n_data_send(0),0) = glob(i)
         else  ! (not in rank domain)
            do ineighbor = 1, nneig_send   ! Look among neighbour
               if (pneig_send(ineighbor).eq.iproc) then
                  n_data_send(ineighbor) = n_data_send(ineighbor) + 1
                  iglob_send(n_data_send(ineighbor),ineighbor) = glob(i)
                  exit ! if found
               endif
            enddo
            if (ineighbor.gt.nneig_send) then
               write(iout,'(a,i8,a,i6,a,i6)') ' reassignpi: atom',iglob&
               &,' moved from domain',rankloc,' beyond its neighbours to'&
               &,iproc
               call fatal
            endif
         endif ! (Find atom domain)
      enddo

      ! Allocate and fill data to send (Optimzed reallocation)
      max_atoms_send = maxval(n_data_send(1:nneig_send))
      allocate(data_send((nbeadsproc+1)*max_atoms_send,nneig_send))


      do ineighbor = 1, nneig_send  ! Gather Data for each neighbor domain
         do i = 1, n_data_send(ineighbor)
            iglob = iglob_send(i,ineighbor)
            d => data_send((i-1)*(nbeadsproc+1)+1, ineighbor )
            d%x  = polymer%eigpos(1,iglob,1)
            d%y  = polymer%eigpos(2,iglob,1)
            d%z  = polymer%eigpos(3,iglob,1)
            d%vx = polymer%eigvel(1,iglob,1)
            d%vy = polymer%eigvel(2,iglob,1)
            d%vz = polymer%eigvel(3,iglob,1)
            d%ax = 0.d0
            d%ay = 0.d0
            d%az = 0.d0
            do k=1,nbeadsproc
               d => data_send((i-1)*(nbeadsproc+1)+k+1, ineighbor)
               d%x  = polymer%pos(1,iglob,k+ibeadbeg-1)
               d%y  = polymer%pos(2,iglob,k+ibeadbeg-1)
               d%z  = polymer%pos(3,iglob,k+ibeadbeg-1)
               d%vx = polymer%vel(1,iglob,k+ibeadbeg-1)
               d%vy = polymer%vel(2,iglob,k+ibeadbeg-1)
               d%vz = polymer%vel(3,iglob,k+ibeadbeg-1)
               d%ax = polymer%forces(1,iglob,k+ibeadbeg-1)
               d%ay = polymer%forces(2,iglob,k+ibeadbeg-1)
               d%az = polymer%forces(3,iglob,k+ibeadbeg-1)
            enddo
         end do
      end do

      ! Initiate send data
      req_iglob_send(:) = MPI_REQUEST_NULL
      req_data_send (:) = MPI_REQUEST_NULL
!Wait for iglob_send and data_send
      do ineighbor = 1, nneig_send
         call MPI_Isend(iglob_send(1,ineighbor)&
         &,n_data_send(ineighbor)&
         &,MPI_INT,   pneig_send(ineighbor), 0, COMM_TINKER,&
         &req_iglob_send(ineighbor), ierr)
      end do

      ! Probe for sizes
      n_data_recv(:) = 0
      do ineighbor = 1, nneig_recep
         call MPI_Probe(pneig_recep(ineighbor), 0, COMM_TINKER,&
         &mpi_status1, ierr)
         call MPI_Get_count( mpi_status1, MPI_INT,&
         &n_data_recv(ineighbor), ierr )
      end do

      ! Allocate and recv data depending on message size
      max_atoms_recv = maxval(n_data_recv)
      allocate(iglob_recv(1:max_atoms_recv,1:nneig_recep))
      allocate(data_recv((nbeadsproc+1)*max_atoms_recv,nneig_recep))

      req_iglob_recv(:) = MPI_REQUEST_NULL
      req_data_recv(:)  = MPI_REQUEST_NULL
!Wait for iglob_recv and data_recv
      do ineighbor = 1, nneig_recep
         call MPI_Irecv(iglob_recv(1,ineighbor),n_data_recv(ineighbor)&
         &,MPI_INT, pneig_recep(ineighbor), 0, COMM_TINKER,&
         &req_iglob_recv(ineighbor), ierr)
         call MPI_Irecv(data_recv(1,ineighbor)&
         &,9*n_data_recv(ineighbor)*(nbeadsproc+1)&
         &,MPI_REAL8, pneig_recep(ineighbor), 1, COMM_TINKER,&
         &req_data_recv(ineighbor), ierr)
      end do

      ! Wait for iglob exchange before sending datas
      ! Overlaping those comms like before disrupts mpi with
      ! multi-node running
      call MPI_Waitall(nneig_recep,req_iglob_recv,MPI_STATUSES_IGNORE,&
      &ierr)
      call MPI_Waitall(nneig_send ,req_iglob_send,MPI_STATUSES_IGNORE,&
      &ierr)

      do ineighbor = 1, nneig_send
         call MPI_Isend(data_send(1,ineighbor)&
         &,9*n_data_send(ineighbor)*(nbeadsproc+1)&
         &,MPI_REAL8, pneig_send(ineighbor), 1, COMM_TINKER,&
         &req_data_send(ineighbor), ierr)
      end do

      nloc_save = nloc
      ! Rebuild glob(:) with old local atoms
      nloc = n_data_send(0)
      do i=1,nloc
         glob(i) = iglob_send(i, 0)
      enddo

      ! Wait all communications
      call MPI_Waitall(nneig_recep,req_data_recv ,MPI_STATUSES_IGNORE,&
      &ierr)
      call MPI_Waitall(nneig_send ,req_data_send ,MPI_STATUSES_IGNORE,&
      &ierr)

      sqrtnu = sqrt(real(nbeads,8))

      ! Add new atoms to glob(:) and add data
      do ineighbor = 1, nneig_recep
         do i = 1, n_data_recv(ineighbor)
            iglob = iglob_recv(i,ineighbor)
            nloc = nloc+1
            glob(nloc) = iglob
            d => data_recv((i-1)*(nbeadsproc+1)+1,ineighbor)
            polymer%eigpos(1,iglob,1) = d%x
            polymer%eigpos(2,iglob,1) = d%y
            polymer%eigpos(3,iglob,1) = d%z
            polymer%eigvel(1,iglob,1) = d%vx
            polymer%eigvel(2,iglob,1) = d%vy
            polymer%eigvel(3,iglob,1) = d%vz
            do k=1,nbeadsproc
               d => data_recv((i-1)*(nbeadsproc+1)+k+1,ineighbor)
               polymer%pos(1,iglob,k+ibeadbeg-1)   = d%x
               polymer%pos(2,iglob,k+ibeadbeg-1)   = d%y
               polymer%pos(3,iglob,k+ibeadbeg-1)   = d%z
               polymer%vel(1,iglob,k+ibeadbeg-1)  = d%vx
               polymer%vel(2,iglob,k+ibeadbeg-1)  = d%vy
               polymer%vel(3,iglob,k+ibeadbeg-1)  = d%vz
               polymer%forces(1,iglob,k+ibeadbeg-1)   = d%ax
               polymer%forces(2,iglob,k+ibeadbeg-1)   = d%ay
               polymer%forces(3,iglob,k+ibeadbeg-1)   = d%az
            enddo
         end do
      end do

      ! (orderbuffer sets loc and repart)
      domlen(rank+1) = nloc


      if(send_ctr) then
         ! SEND AND RECEIVE DATA FOR CONTRACTED POLYMER
         allocate(data_send_ctr(nbeadsproc_ctr*max_atoms_send&
         &,nneig_send))
         allocate(data_recv_ctr(nbeadsproc_ctr*max_atoms_recv&
         &,nneig_recep))

         req_data_recv(:)  = MPI_REQUEST_NULL
         req_data_send(:)  = MPI_REQUEST_NULL
         do ineighbor = 1, nneig_recep
            call MPI_Irecv(data_recv_ctr(1,ineighbor)&
            &,3*n_data_recv(ineighbor)*nbeadsproc_ctr&
            &,MPI_REAL8, pneig_recep(ineighbor), 1, COMM_TINKER,&
            &req_data_recv(ineighbor), ierr)
         end do


         do ineighbor = 1, nneig_send  ! Gather Data for each neighbor domain
            do i = 1, n_data_send(ineighbor)
               iglob = iglob_send(i,ineighbor)
               do k=1,nbeadsproc_ctr
                  d_ctr => data_send_ctr((i-1)*nbeadsproc_ctr+k&
                  &, ineighbor)
                  d_ctr%x  = polymer_ctr%pos(1,iglob,k+ibeadbeg_ctr-1)
                  d_ctr%y  = polymer_ctr%pos(2,iglob,k+ibeadbeg_ctr-1)
                  d_ctr%z  = polymer_ctr%pos(3,iglob,k+ibeadbeg_ctr-1)
               enddo
            end do
         end do

         do ineighbor = 1, nneig_send
            call MPI_Isend(data_send_ctr(1,ineighbor)&
            &,3*n_data_send(ineighbor)*nbeadsproc_ctr&
            &,MPI_REAL8, pneig_send(ineighbor), 1, COMM_TINKER,&
            &req_data_send(ineighbor), ierr)
         end do

         call MPI_Waitall(nneig_recep,req_data_recv&
         &,MPI_STATUSES_IGNORE,ierr)
         call MPI_Waitall(nneig_send ,req_data_send&
         &,MPI_STATUSES_IGNORE, ierr)

         do ineighbor = 1, nneig_recep
            do i = 1, n_data_recv(ineighbor)
               iglob = iglob_recv(i,ineighbor)
               do k=1,nbeadsproc_ctr
                  d_ctr => data_recv_ctr((i-1)*nbeadsproc_ctr+k&
                  &,ineighbor)
                  polymer_ctr%pos(1,iglob,k+ibeadbeg_ctr-1)   = d_ctr%x
                  polymer_ctr%pos(2,iglob,k+ibeadbeg_ctr-1)   = d_ctr%y
                  polymer_ctr%pos(3,iglob,k+ibeadbeg_ctr-1)   = d_ctr%z
               enddo
            end do
         end do

      endif

      if(piqtb) call reassignqtb(nloc_save,max_atoms_recv&
      &,nneig_recep, n_data_recv, iglob_recv, pneig_recep&
      &,nneig_send , n_data_send, iglob_send, pneig_send&
      &,max_atoms_recv, max_atoms_send)


20    call orderbuffer(.false.)
      call update_nlocpi(nloc)

   end subroutine reassignpi


!> @brief Send the bead positions (and the centroid) of the local atoms to
!> the neighbor domains that need them, and receive those of the halo atoms.
!>
!> With fast, the neighbors pneig (or the bonded halo, commpospi_bonded,
!> when bonded_halo_used), otherwise the pbig neighbors. Collective over
!> COMM_TINKER.
!> @param[in,out] polymer ring polymer, pos (and eigpos of the centroid) of
!>                        the halo atoms updated
!> @param[in] send_centroid also exchange the centroid (eigpos mode 1)
!> @param[in] fast exchange for the fast (bonded) steps only
!> @ingroup nqe
   subroutine commpospi(polymer,send_centroid,fast)
      use atoms
      use beads
      use domdec
      use freeze
      use mpi
      use potent
      use beads
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      logical, intent(in) :: send_centroid
      logical, intent(in) :: fast
      integer i,k,tag,ierr,iproc
      integer iloc,iglob,idomlen,ibufbeg
      real*8, allocatable:: buffer(:,:,:),buffers(:,:,:)
      integer, allocatable :: reqrec(:),reqsend(:)
      integer,dimension(nproc):: ptemp_recep,ptemp_send
      integer status(MPI_STATUS_SIZE)
      integer ntemp_recep,ntemp_send
      integer nbeadsproc,ibeadbeg,ibeadend,nbeadssend
      integer cshift
      logical bonded_halo_used

      if (nproc.eq.1.or.(use_pmecore).and.(rank.gt.ndir-1)) return
!
!     the fast steps compute the bonded terms only: as in commposbonded,
!     exchange the atoms within two bonds of the other domain
!
      if (fast .and. bonded_halo_used()) then
         call commpospi_bonded(polymer,send_centroid)
         return
      end if

      if (fast) then
         ptemp_recep = pneig_recep
         ptemp_send  = pneig_send
         ntemp_recep = nneig_recep
         ntemp_send  = nneig_send
      else
         ptemp_recep = pbig_recep
         ptemp_send  = pbig_send
         ntemp_recep = nbig_recep
         ntemp_send  = nbig_send
      end if

      if(send_centroid) then
         cshift=1
      else
         cshift=0
      endif

      ibeadbeg=polymer%ibead_beg(rank_polymer+1)
      ibeadend=polymer%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1
      nbeadssend = nbeadsproc+cshift
!
!     communicate positions
!
      !Fetch memory from pool
      allocate(reqsend(nproc))
      allocate(reqrec(nproc))
      allocate(buffer (1:3,1:nbeadssend,1:nbloc))
      allocate(buffers(1:3,1:nbeadssend,1:nloc))
!
!     MPI : begin reception in buffer
!
      do i = 1, ntemp_recep
         tag = 1
         call MPI_IRECV(buffer(1,1,bufbeg(ptemp_recep(i)+1)),&
         &3*domlen(ptemp_recep(i)+1)*nbeadssend,&
         &MPI_REAL8,ptemp_recep(i),tag,COMM_TINKER,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      if(send_centroid) then
         do i = 1, nloc
            iglob = glob(i)
            buffers(:,1,i) = polymer%eigpos(:,iglob,1)
         end do
      endif
      do i = 1, nloc
         iglob = glob(i)
         do k=1,nbeadsproc
            buffers(:,k+cshift,i) = polymer%pos(:,iglob,k+ibeadbeg-1)
         enddo
      end do
!
!     MPI : begin sending
!
      do i = 1, ntemp_send
         tag = 1
         call MPI_ISEND(buffers,3*nloc*nbeadssend&
         &,MPI_REAL8,&
         &ptemp_send(i),tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, ntemp_recep
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, ntemp_send
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      do iproc = 1, ntemp_recep
         idomlen = domlen(ptemp_recep(iproc)+1)
         ibufbeg = bufbeg(ptemp_recep(iproc)+1)
         if(send_centroid) then
            do i = 1, idomlen
               iloc   = ibufbeg+i-1
               iglob  = glob(iloc)
               polymer%eigpos(:,iglob,1)=buffer(:,1,iloc)
            end do
         endif
         do i = 1, idomlen
            iloc   = ibufbeg+i-1
            iglob  = glob(iloc)
            do k = 1, nbeadsproc
               polymer%pos(:,iglob,k+ibeadbeg-1)&
               &= buffer(:,k+cshift,iloc)
            enddo
         end do
      end do
!
   end subroutine commpospi

!> @brief Send the bead positions (and the centroid) needed by the reciprocal
!> space: direct to reciprocal processes, then between reciprocal processes.
!>
!> Collective over COMM_TINKER (and comm_rec with use_pmecore).
!> @param[in,out] polymer ring polymer, pos (and centroid eigpos) updated
!> @param[in] send_centroid also exchange the centroid (eigpos mode 1)
!> @ingroup nqe
   subroutine commposrecpi(polymer,send_centroid)
      use atoms
      use domdec
      use mpi
      use potent   ,only: use_pmecore
      use beads
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      logical, intent(in) :: send_centroid
      integer i,iproc
      integer iglob,iloc,k
      integer tag,ierr,ibufbeg,idomlen
      integer rankloc,commloc,nprocloc
      integer status(MPI_STATUS_SIZE)
      real*8,allocatable :: buffer(:,:,:),buffers(:,:,:)
      integer nbeadsproc,ibeadbeg,ibeadend,nbeadssend
      integer cshift
      integer, allocatable :: reqrec(:),reqsend(:)

      if (nproc.eq.1) return

      if(send_centroid) then
         cshift=1
      else
         cshift=0
      endif
!
      ibeadbeg=polymer%ibead_beg(rank_polymer+1)
      ibeadend=polymer%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1
      nbeadssend = nbeadsproc+cshift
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

      allocate (reqsend(nproc))
      allocate (reqrec(nproc))
!
!     allocate some arrays
!
      allocate(buffer (1:3,1:nbeadssend,1:nblocrecdir))
      allocate(buffers(1:3,1:nbeadssend,1:nloc))
!
!     first do dir rec communications
!
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_recep2
         if (precdir_recep2(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,bufbeg(precdir_recep2(i)+1)),&
            &3*domlen(precdir_recep2(i)+1)*nbeadssend,MPI_REAL8,&
            &precdir_recep2(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!     MPI : move in buffer
!
      if(send_centroid) then
         do i = 1, nloc
            iglob = glob(i)
            buffers(:,1,i) = polymer%eigpos(:,iglob,1)
         enddo
      endif
      do i = 1, nloc
         iglob = glob(i)
         do k=1,nbeadsproc
            buffers(:,k+cshift,i) = polymer%pos(:,iglob,k+ibeadbeg-1)
         enddo
      end do
!
!     MPI : begin sending
!
      do i = 1, nrecdir_send2
         if (precdir_send2(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers,3*nloc*nbeadssend&
            &,MPI_REAL8,precdir_send2(i),&
            &tag,COMM_TINKER,reqsend(i),ierr)
         end if
      end do
!
!     MPI : move in global arrays
!
      do iproc = 1, nrecdir_recep2
         if (precdir_recep2(iproc)==rank) cycle
         call MPI_WAIT(reqrec(iproc),status,ierr)
         ibufbeg = bufbeg(precdir_recep2(iproc)+1)
         idomlen = domlen(precdir_recep2(iproc)+1)
         if(send_centroid) then
            do i = 1, idomlen
               iloc     = ibufbeg+i-1
               iglob    = glob(iloc)
               polymer%eigpos(:,iglob,1) = buffer(:,1,iloc)
            enddo
         endif
         do i = 1, idomlen
            iloc     = ibufbeg+i-1
            iglob    = glob(iloc)
            do k=1,nbeadsproc
               polymer%pos(:,iglob,k+ibeadbeg-1)&
               &= buffer(:,k+cshift,iloc)
            enddo
         enddo
      end do
!
      do i = 1, nrecdir_send2
         if (precdir_send2(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!     then do rec rec communications
!
      deallocate(buffer,buffers)
      allocate(buffer (1:3,1:nbeadssend,1:nlocrec2))
      allocate(buffers(1:3,1:nbeadssend,1:nlocrec))

!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_IRECV(buffer(1,1,bufbegrec(prec_recep(i)+1))&
         &,3*domlenrec(prec_recep(i)+1)*nbeadssend,MPI_REAL8&
         &,prec_recep(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      if(send_centroid) then
         do i = 1, nlocrec
            iglob = globrec(i)
            buffers(:,1,i) = polymer%eigpos(:,iglob,1)
         end do
      endif
      do i = 1, nlocrec
         iglob = globrec(i)
         do k=1,nbeadsproc
            buffers(:,k+cshift,i) = polymer%pos(:,iglob,k+ibeadbeg-1)
         enddo
      end do
!
!     MPI : begin sending
!
      do i = 1, nrec_send
         tag = 1
         call MPI_ISEND(buffers,3*nlocrec*nbeadssend&
         &,MPI_REAL8,prec_send(i)&
         &,tag,commloc,reqsend(i),ierr)
      end do
!
!     MPI : move in global arrays
!
      do iproc = 1, nrec_recep
         call MPI_WAIT(reqrec(iproc),status,ierr)
         ibufbeg = bufbegrec(prec_recep(iproc)+1)
         idomlen = domlenrec(prec_recep(iproc)+1)
         if(send_centroid) then
            do i = 1, idomlen
               iloc     = ibufbeg+i-1
               iglob    = globrec(iloc)
               polymer%eigpos(:,iglob,1) = buffer(:,1,iloc)
            enddo
         endif
         do i = 1, idomlen
            iloc     = ibufbeg+i-1
            iglob    = globrec(iloc)
            do k=1,nbeadsproc
               polymer%pos(:,iglob,k+ibeadbeg-1)&
               &= buffer(:,k+cshift,iloc)
            enddo
         enddo
      end do
      ! Wait for sending requests
      do i = 1, nrec_send
         call MPI_WAIT(reqsend(i),status,ierr)
      end do

   end subroutine commposrecpi


!> @brief Send the bead gradients of the halo atoms back to their owner
!> domains and add them to the local gradient.
!>
!> With fast, the pneig neighbors (or the bonded halo,
!> commforcesblocpi_bonded, when bonded_halo_used), otherwise the pbig
!> neighbors. Collective over COMM_TINKER.
!> @param[in,out] derivs gradient of the local beads (3,nbloc,nbeadsproc),
!>                       complete on the local atoms on exit
!> @param[in] nbeadsproc number of beads of this process
!> @param[in] fast forces of the fast (bonded) steps only
!> @ingroup nqe
   subroutine commforcesblocpi(derivs,nbeadsproc,fast)
      use beads
      use deriv
      use domdec
      use mpi
      use potent
      use sizes
      implicit none
      integer, intent(in) :: nbeadsproc
      real*8, intent(inout) :: derivs(3,nbloc,*)
      logical, intent(in) :: fast
      integer i,j,k,tag,ierr,sz,sz2,ii
      integer reqsend(nproc),reqrec(nproc)
      real*8, allocatable :: buffer(:,:,:,:),buffers(:,:,:)
!      real*8 derivs(3,nbloc,nbeads)
      integer,dimension(nproc):: ptemp_recep,ptemp_send
      integer status(MPI_STATUS_SIZE)
      integer ntemp_recep,ntemp_send
      logical bonded_halo_used

!
      if (nproc.eq.1.or.((use_pmecore).and.(rank.gt.ndir-1))) return
!
!     the bonded forces of the fast steps: the bonded halo only
!
      if (fast .and. bonded_halo_used()) then
         call commforcesblocpi_bonded(derivs,nbeadsproc)
         return
      end if

      if (fast) then
         ptemp_recep = pneig_recep
         ptemp_send  = pneig_send
         ntemp_recep = nneig_recep
         ntemp_send  = nneig_send
      else
         ptemp_recep = pbig_recep
         ptemp_send  = pbig_send
         ntemp_recep = nbig_recep
         ntemp_send  = nbig_send
      end if
!
!     allocate some arrays
!
      sz = 3*max(1,nloc)*ntemp_send*nbeadsproc
      sz2 = 3*nbloc*nbeadsproc
      allocate(buffer(1:3,1:nbeadsproc,1:max(1,nloc),1:ntemp_send))
      allocate(buffers(1:3,1:nbeadsproc,1:nbloc))

      do k=1,nbeadsproc; do i=1,nbloc; do j=1,3
               buffers(j,k,i) = derivs(j,i,k)
            end do ; enddo ; enddo
!
!     communicate forces
!
!     MPI : begin reception in buffer
!
      do i = 1, ntemp_send
         tag = 1
         call MPI_IRECV(buffer(1,1,1,i),3*nloc*nbeadsproc,&
         &MPI_REAL8,ptemp_send(i),tag,&
         &COMM_TINKER,reqrec(i),ierr)
      end do
!
!     MPI : begin sending
!

      do i = 1, ntemp_recep
         tag = 1
         call MPI_ISEND(buffers(1,1,bufbeg(ptemp_recep(i)+1)),&
         &3*domlen(ptemp_recep(i)+1)*nbeadsproc&
         &,MPI_REAL8,ptemp_recep(i),tag,&
         &COMM_TINKER,reqsend(i),ierr)
      end do
!
      do i = 1, ntemp_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, ntemp_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      do ii = 1, ntemp_send
         do k=1,nbeadsproc; do i = 1, nloc; do j = 1, 3
                  derivs(j,i,k) = derivs(j,i,k) + buffer(j,k,i,ii)
               enddo ; enddo; enddo
      end do
!
   end subroutine commforcesblocpi

!
!> @brief Bead positions (and centroid) of the bonded halo for the fast
!> steps, as commposbonded.
!>
!> Sets up the bonded halo (bonded_halo_setup) if needed. Collective over
!> COMM_TINKER.
!> @param[in,out] polymer ring polymer, pos (and centroid eigpos) of the
!>                        bonded halo atoms updated
!> @param[in] send_centroid also exchange the centroid (eigpos mode 1)
!> @ingroup nqe
   subroutine commpospi_bonded(polymer,send_centroid)
      use beads
      use domdec
      use mpi
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      logical, intent(in) :: send_centroid
      integer i,k,m,ip,tag,ierr,nr,ns,cshift,nsend,ibeadbeg,nbeadsproc
      integer, allocatable :: reqsend(:),reqrec(:)
      real*8, allocatable :: buffer(:,:,:),buffers(:,:,:)

      if (.not.bhalo_ok) call bonded_halo_setup
      cshift = merge(1,0,send_centroid)
      ibeadbeg = polymer%ibead_beg(rank_polymer+1)
      nbeadsproc = polymer%ibead_end(rank_polymer+1)-ibeadbeg+1
      nsend = nbeadsproc+cshift
      nr = bh_rcvbeg(nneig_recep+1) - 1
      ns = bh_sndbeg(nneig_send+1) - 1
      allocate (reqsend(max(1,nneig_send)),reqrec(max(1,nneig_recep)))
      allocate (buffer(3,nsend,max(1,nr)),buffers(3,nsend,max(1,ns)))
      do ip = 1, nneig_recep
         tag = 1
         call MPI_IRECV(buffer(1,1,bh_rcvbeg(ip)),&
         &3*nsend*(bh_rcvbeg(ip+1)-bh_rcvbeg(ip)),MPI_REAL8,&
         &pneig_recep(ip),tag,COMM_TINKER,reqrec(ip),ierr)
      end do
      do m = 1, ns
         i = bh_snd(m)
         if (send_centroid) buffers(:,1,m) = polymer%eigpos(:,i,1)
         do k = 1, nbeadsproc
            buffers(:,k+cshift,m) = polymer%pos(:,i,k+ibeadbeg-1)
         end do
      end do
      do ip = 1, nneig_send
         tag = 1
         call MPI_ISEND(buffers(1,1,bh_sndbeg(ip)),&
         &3*nsend*(bh_sndbeg(ip+1)-bh_sndbeg(ip)),MPI_REAL8,&
         &pneig_send(ip),tag,COMM_TINKER,reqsend(ip),ierr)
      end do
      call MPI_WAITALL(nneig_recep,reqrec,MPI_STATUSES_IGNORE,ierr)
      call MPI_WAITALL(nneig_send,reqsend,MPI_STATUSES_IGNORE,ierr)
      do m = 1, nr
         i = bh_rcv(m)
         if (send_centroid) polymer%eigpos(:,i,1) = buffer(:,1,m)
         do k = 1, nbeadsproc
            polymer%pos(:,i,k+ibeadbeg-1) = buffer(:,k+cshift,m)
         end do
      end do
      deallocate (reqsend,reqrec,buffer,buffers)
   end subroutine commpospi_bonded
!
!> @brief Bonded gradients of the beads on the bonded halo sent back to
!> their owners and added there, as commforcesbondedhalo.
!>
!> Collective over COMM_TINKER.
!> @param[in,out] derivs gradient of the local beads (3,nbloc,nbeadsproc)
!> @param[in] nbeadsproc number of beads of this process
!> @ingroup nqe
   subroutine commforcesblocpi_bonded(derivs,nbeadsproc)
      use domdec
      use mpi
      implicit none
      integer, intent(in) :: nbeadsproc
      real*8, intent(inout) :: derivs(3,nbloc,*)
      integer i,k,m,ip,tag,ierr,nr,ns
      integer, allocatable :: reqsend(:),reqrec(:)
      real*8, allocatable :: buffer(:,:,:),buffers(:,:,:)

      if (.not.bhalo_ok) call bonded_halo_setup
      nr = bh_rcvbeg(nneig_recep+1) - 1
      ns = bh_sndbeg(nneig_send+1) - 1
      allocate (reqsend(max(1,nneig_recep)),reqrec(max(1,nneig_send)))
      allocate (buffer(3,nbeadsproc,max(1,ns)))
      allocate (buffers(3,nbeadsproc,max(1,nr)))
      do ip = 1, nneig_send
         tag = 1
         call MPI_IRECV(buffer(1,1,bh_sndbeg(ip)),&
         &3*nbeadsproc*(bh_sndbeg(ip+1)-bh_sndbeg(ip)),MPI_REAL8,&
         &pneig_send(ip),tag,COMM_TINKER,reqrec(ip),ierr)
      end do
      do m = 1, nr
         i = loc(bh_rcv(m))
         do k = 1, nbeadsproc
            buffers(:,k,m) = derivs(:,i,k)
         end do
      end do
      do ip = 1, nneig_recep
         tag = 1
         call MPI_ISEND(buffers(1,1,bh_rcvbeg(ip)),&
         &3*nbeadsproc*(bh_rcvbeg(ip+1)-bh_rcvbeg(ip)),MPI_REAL8,&
         &pneig_recep(ip),tag,COMM_TINKER,reqsend(ip),ierr)
      end do
      call MPI_WAITALL(nneig_send,reqrec,MPI_STATUSES_IGNORE,ierr)
      call MPI_WAITALL(nneig_recep,reqsend,MPI_STATUSES_IGNORE,ierr)
      do m = 1, ns
         i = loc(bh_snd(m))
         do k = 1, nbeadsproc
            derivs(:,i,k) = derivs(:,i,k) + buffer(:,k,m)
         end do
      end do
      deallocate (reqsend,reqrec,buffer,buffers)
   end subroutine commforcesblocpi_bonded


!> @brief From the propagation to the gradient repartition: each process of
!> COMM_POLYMER receives the positions (and velocities) of its beads for all
!> the local atoms from the processes that propagate them.
!>
!> Writes a trace to pi_comm_unit if pi_comm_report. Collective over
!> COMM_POLYMER; returns at once with a single polymer process.
!> @param[in,out] polymer ring polymer, pos, vel (and centroid eigpos,
!>                        eigvel) updated
!> @param[in] send_centroid also send the centroid (eigpos, eigvel mode 1)
!> @param[in] send_vel also send the velocities if allocated (optional,
!>                     default true)
!> @ingroup nqe
   subroutine comm_for_gradient(polymer,send_centroid,send_vel)
      use beads
      use mpi
      use beads
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE),intent(inout) :: polymer
      logical, intent(in) :: send_centroid
      logical, intent(in), optional :: send_vel
      integer :: ibead,k,i,j,iproc,maxloc
      integer :: ii,ierr,iloc,kk
      integer, parameter :: mptag_size=0,mptag_data=1
      integer :: reqs(2*nproc_polymer)
      real*8 :: sqrtnu
      integer :: nbeadslocmax, nlocproc
      integer :: ibeadbeg,ibeadend,nu
      integer :: ilocend,ilocbeg
      integer :: cshift,nelt
      logical :: send_vel_
      real*8, allocatable :: bufferpi_s(:,:,:)
      real*8, allocatable :: bufferpi_r(:,:,:)

      if(nproc_polymer==1) return
      reqs(:)=MPI_REQUEST_NULL

      if(send_centroid) then
         cshift=1
      else
         cshift=0
      endif

      send_vel_=.true.
      if(present(send_vel)) send_vel_=send_vel
      if(allocated(polymer%vel) .and. send_vel_) then
         nelt=2
      else
         nelt=1
      endif

      nu=polymer%nbeads
      sqrtnu=sqrt(real(nu))

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  entering comm_for_gradient"
         FLUSH(pi_comm_unit)
      endif

      maxloc=maxval(nlocpis)
      nbeadslocmax=polymer%nbeadsloc(nproc_polymer)
      nlocproc=max(1,nloc/nproc_polymer)

      allocate(bufferpi_s(nelt*3,maxloc*(nbeadslocmax+cshift)&
      &,nproc_polymer))
      allocate(bufferpi_r(nelt*3,maxloc*(nbeadslocmax+cshift)&
      &,nproc_polymer))

      !PUT DATA INTO BUFFER ARRAYS

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)

      DO k=1,nu; DO iloc=0,ilocend-ilocbeg !; DO j=1,3
            iproc=polymer%iproc(k)
            if(rank_polymer==iproc-1)  CYCLE
            ibeadbeg=polymer%ibead_beg(iproc)
            i=glob(ilocbeg+iloc)
            if(k-ibeadbeg==0 .and. send_centroid) then
               kk=iloc +1
               DO j=1,3
                  bufferpi_s(j,kk,iproc) = polymer%eigpos(j,i,1)
               ENDDO
               if(nelt==2) then
                  DO j=1,3
                     bufferpi_s(3+j,kk,iproc) = polymer%eigvel(j,i,1)
                  ENDDO
               endif
            endif
            kk=(k-ibeadbeg + cshift)*nlocpi+ iloc +1
            DO j=1,3
               bufferpi_s(j,kk,iproc)=polymer%pos(j,i,k)
            ENDDO
            if(nelt==2) then
               DO j=1,3
                  bufferpi_s(3+j,kk,iproc)=polymer%vel(j,i,k)
               ENDDO
            endif
         ENDDO; ENDDO !; ENDDO

      ii=0
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ibeadbeg = polymer%ibead_beg(iproc)
         ibeadend = polymer%ibead_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) "  send"&
            &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1+cshift)&
            &,"ats to",iproc-1
         endif
         call MPI_ISEND(bufferpi_s(1,1,iproc)&
         &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1+cshift)&
         &,MPI_REAL8&
         &,iproc-1, mptag_data, COMM_POLYMER, reqs(ii),ierr)
      ENDDO

      ibeadbeg = polymer%ibead_beg(rank_polymer+1)
      ibeadend = polymer%ibead_end(rank_polymer+1)
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ilocbeg=ilocpi_beg(iproc)
         ilocend=ilocpi_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) "  receive"&
            &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1+cshift)&
            &,"ats from",iproc-1
         endif
         call MPI_IRECV(bufferpi_r(1,1,iproc)&
         &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1+cshift)&
         &,MPI_REAL8,iproc-1,mptag_data, COMM_POLYMER&
         &,reqs(ii),ierr)
      ENDDO

      !WAIT FOR COMMUNICATIONS
      if(pi_comm_report) then
         write(pi_comm_unit,*) "  Wait for data"
         FLUSH(pi_comm_unit)
      endif
      call MPI_WAITALL(ii,reqs,MPI_STATUSES_IGNORE,ierr)


      !PUT DATA INTO POLYMER ARRAYS

      if(send_centroid) then
         DO iloc=1,nloc
            iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
            if(rank_polymer==iproc-1) CYCLE
            ilocbeg=ilocpi_beg(iproc)
            ilocend=ilocpi_end(iproc)
            i=glob(iloc)
            kk=iloc-ilocbeg + 1
            DO j=1,3
               polymer%eigpos(j,i,1)=bufferpi_r(j,kk,iproc)
            ENDDO
            if(nelt==2) then
               DO j=1,3
                  polymer%eigvel(j,i,1)=bufferpi_r(3+j,kk,iproc)
               ENDDO
            endif
         enddo
      endif
      DO k=1,ibeadend-ibeadbeg+1; DO iloc=1,nloc !; DO j=1,3
            iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
            if(rank_polymer==iproc-1) CYCLE
            ilocbeg=ilocpi_beg(iproc)
            ilocend=ilocpi_end(iproc)
            i=glob(iloc)

            ibead=k+ibeadbeg-1
            kk=(k+cshift-1)*(ilocend-ilocbeg+1)+ iloc-ilocbeg +1
            DO j=1,3
               polymer%pos(j,i,ibead)=bufferpi_r(j,kk,iproc)
            ENDDO
            if(nelt==2) then
               DO j=1,3
                  polymer%vel(j,i,ibead)=bufferpi_r(3+j,kk,iproc)
               ENDDO
            endif
         ENDDO; ENDDO !; ENDDO

      deallocate(bufferpi_s,bufferpi_r)

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  exiting comm_for_gradient"
         FLUSH(pi_comm_unit)
      endif

   end subroutine comm_for_gradient

!> @brief From the gradient to the propagation repartition: each process of
!> COMM_POLYMER receives all the beads of its slice of atoms of up to four
!> per-bead arrays.
!>
!> An optional array present without the previous one is a fatal error.
!> Collective over COMM_POLYMER; returns at once with a single polymer
!> process.
!> @param[in,out] polymer ring polymer (repartition of the beads)
!> @param[in,out] array1 per-bead array (3,n,nbeads), e.g. polymer%pos
!> @param[in,out] array2 second array (optional)
!> @param[in,out] array3 third array (optional, needs array2)
!> @param[in,out] array4 fourth array (optional, needs array3)
!> @ingroup nqe
   subroutine comm_for_normal_modes(polymer&
   &,array1,array2,array3,array4)
      use beads
      use mpi
      use beads
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE),intent(inout) :: polymer
      real*8, intent(inout) :: array1(:,:,:)
      real*8, intent(inout), optional :: array2(:,:,:)
      real*8, intent(inout), optional :: array3(:,:,:)
      real*8, intent(inout), optional :: array4(:,:,:)
      integer :: ibead,k,i,j,iproc,maxloc
      integer :: ii,ierr,iloc,kk
      integer, parameter :: mptag_size=0,mptag_data=1
      integer :: reqs(2*nproc_polymer)
      real*8 :: sqrtnu
      integer :: nbeadslocmax,nlocproc
      integer :: ibeadbeg,ibeadend,nu
      integer :: ilocend,ilocbeg,nelt
      real*8, allocatable :: bufferpi_s(:,:,:)
      real*8, allocatable :: bufferpi_r(:,:,:)

      if(nproc_polymer==1) return

      reqs(:)=MPI_REQUEST_NULL

      nu=polymer%nbeads
      sqrtnu=sqrt(real(nu,8))

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  entering comm_for_normal_modes"
         FLUSH(pi_comm_unit)
      endif

      maxloc=maxval(nlocpis)
      nbeadslocmax=polymer%nbeadsloc(nproc_polymer)
      nlocproc=max(1,nloc/nproc_polymer)

      nelt=1
      if(present(array2)) then
         nelt=nelt+1
      endif
      if(present(array3)) then
         if(.not. present(array2)) then
            write(*,*) 'Error in comm_for_normal_modes: array3'&
            &,' is present but array2 is not'
            call fatal
         endif
         nelt=nelt+1
      endif
      if(present(array4)) then
         if(.not. present(array3)) then
            write(*,*) 'Error in comm_for_normal_modes: array4'&
            &,' is present but array3 is not'
            call fatal
         endif
         nelt=nelt+1
      endif
      allocate(bufferpi_s(nelt*3,maxloc*nbeadslocmax,nproc_polymer))
      allocate(bufferpi_r(nelt*3,maxloc*nbeadslocmax,nproc_polymer))

      !PUT DATA INTO BUFFER ARRAYS
      ibeadbeg = polymer%ibead_beg(rank_polymer+1)
      ibeadend = polymer%ibead_end(rank_polymer+1)
      DO k=0,ibeadend-ibeadbeg; DO iloc=1,nloc !; DO j=1,3
            iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
            if(rank_polymer==iproc-1) cycle
            ilocbeg=ilocpi_beg(iproc)
            ilocend=ilocpi_end(iproc)
            i=glob(iloc)
            ibead=k+ibeadbeg
            kk=k*(ilocend-ilocbeg+1)+ iloc-ilocbeg + 1
            do j=1,3
               bufferpi_s(  j,kk,iproc)=array1(j,i,ibead)
            enddo
            if(nelt==1) cycle
            do j=1,3
               bufferpi_s(3+j,kk,iproc)=array2(j,i,ibead)
            enddo
            if(nelt==2) cycle
            do j=1,3
               bufferpi_s(6+j,kk,iproc)=array3(j,i,ibead)
            enddo
            if(nelt==3) cycle
            do j=1,3
               bufferpi_s(9+j,kk,iproc)=array4(j,i,ibead)
            enddo
         ENDDO; ENDDO !; ENDDO

      ii=0
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ilocbeg=ilocpi_beg(iproc)
         ilocend=ilocpi_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) rank_polymer,"  send"&
            &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
            &,"ats to",iproc-1
         endif
         call MPI_ISEND(bufferpi_s(1,1,iproc)&
         &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
         &,MPI_REAL8&
         &,iproc-1, mptag_data, COMM_POLYMER, reqs(ii),ierr)
      ENDDO

      !RECEIVE DATA
      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ibeadbeg = polymer%ibead_beg(iproc)
         ibeadend = polymer%ibead_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) rank_polymer,"  receive"&
            &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
            &,"ats from",iproc-1
         endif
         call MPI_IRECV(bufferpi_r(1,1,iproc)&
         &,nelt*3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
         &,MPI_REAL8,iproc-1,mptag_data, COMM_POLYMER&
         &,reqs(ii),ierr)
      ENDDO

      !WAIT FOR COMMUNICATIONS
      call MPI_WAITALL(ii,reqs,MPI_STATUSES_IGNORE,ierr)

      !PUT DATA INTO POLYMER ARRAYS

      DO k=1,nu;
         iproc=polymer%iproc(k)
         if(rank_polymer==iproc-1) cycle

         DO iloc=0,ilocend-ilocbeg !; DO j=1,3
            ibeadbeg=polymer%ibead_beg(iproc)
            i=glob(ilocbeg+iloc)
            kk=(k-ibeadbeg)*nlocpi + iloc + 1
            do j=1,3
               array1(j,i,k)=bufferpi_r(j,kk,iproc)
            enddo
            if(nelt==1) cycle
            do j=1,3
               array2(j,i,k)=bufferpi_r(3+j,kk,iproc)
            enddo
            if(nelt==2) cycle
            do j=1,3
               array3(j,i,k)=bufferpi_r(6+j,kk,iproc)
            enddo
            if(nelt==3) cycle
            do j=1,3
               array4(j,i,k)=bufferpi_r(9+j,kk,iproc)
            enddo
         ENDDO
      ENDDO  !; ENDDO

      deallocate(bufferpi_s,bufferpi_r)

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  exiting comm_for_normal_modes"
         FLUSH(pi_comm_unit)
      endif


   end subroutine comm_for_normal_modes

!> @brief Save the sum of the reciprocal space gradients (demrec, deprec,
!> decrec, dedsprec) of the current bead and reset them to zero.
!> @param[out] temprec reciprocal space gradient (3,nlocrec2)
!> @ingroup nqe
   subroutine save_deriv_rec(temprec)
      use domdec
      use deriv
      implicit none
      real*8, intent(inout) :: temprec(3,nlocrec2)
      integer :: i,j

      do i = 1, nlocrec2
         do j = 1, 3
            temprec(j,i)= demrec(j,i)&
            &+ deprec(j,i)&
            &+ decrec(j,i)&
            &+ dedsprec(j,i)
            demrec(j,i)=0.d0
            deprec(j,i)=0.d0
            decrec(j,i)=0.d0
            dedsprec(j,i)=0.d0
         end do
      end do


   end subroutine save_deriv_rec

!> @brief Add the reciprocal space gradients of the beads to the direct space
!> gradient of the local atoms: reciprocal to reciprocal, then reciprocal to
!> direct communications.
!>
!> Collective over COMM_TINKER (and comm_rec with use_pmecore).
!> @param[in,out] derivs gradient of the local beads (3,nbloc,nbeadsproc)
!> @param[in,out] temprec reciprocal space gradient of the beads
!>                        (3,nlocrec2,nbeadsproc), summed over the
!>                        reciprocal processes
!> @param[in] nbeadsproc number of beads of this process
!> @ingroup nqe
   subroutine commforcesrecpi(derivs,temprec,nbeadsproc)
      use deriv
      use domdec
      use mpi
      use potent
      use sizes
      implicit none
      integer, intent(in) :: nbeadsproc
      real*8, intent(inout) :: derivs(3,nbloc,*)
      real*8, intent(inout) :: temprec(3,nlocrec2,*)
      integer i,k,tag,ierr,iglob,iloc,ilocrec,ibufbeg
      integer ii
      integer sz1,sz2,sz3
      integer rankloc,commloc,nprocloc
      integer reqsend(nproc),reqrec(nproc)
      integer status(MPI_STATUS_SIZE)
      real*8,allocatable:: buffer(:,:,:,:)
      real*8,allocatable:: buffers(:,:,:),temprecbuf(:,:,:)

      !case sequential
      if (nproc.eq.1) then

         do k= 1,nbeadsproc; do i = 1, nloc
               derivs(:,i,k) = derivs(:,i,k) + temprec(:,i,k)
            end do; end do

         return
      end if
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
!     allocate some arrays
!
      sz1=3*max(max(1,nloc)*nrecdir_send1,nlocrec*nrec_send)*nbeadsproc
      sz2=3*max(1,nblocrecdir)*nbeadsproc
      sz3=3*max(1,nlocrec2)*nbeadsproc

      allocate(buffer(1:3,1:nbeadsproc,1:max(1,nlocrec),1:nrec_send))
      allocate(buffers(1:3,1:nbeadsproc,1:max(1,nblocrecdir)))
      allocate(temprecbuf(1:3,1:nbeadsproc,1:max(1,nlocrec2)))
!
!     first do rec rec communications
!
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer(1,1,1,i),3*nlocrec*nbeadsproc,MPI_REAL8&
         &,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!

      do k= 1,nbeadsproc; do i = 1, nlocrec2
            temprecbuf(:,k,i) = temprec(:,i,k)
         end do; end do
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(temprecbuf(1,1,bufbegrec(prec_recep(i)+1))&
         &,3*domlenrec(prec_recep(i)+1)*nbeadsproc&
         &,MPI_REAL8&
         &,prec_recep(i),tag,commloc,reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     mpi : move in global arrays
!
      do ii = 1,nrec_send
         do k=1,nbeadsproc; do i = 1,nlocrec
               temprec(:,i,k) = temprec(:,i,k) + buffer(:,k,i,ii)
            end do; enddo
      end do

      sz1 = 3*max(1,nloc)*nrecdir_send1*nbeadsproc
      deallocate(buffer)
      allocate(buffer(1:3,1:nbeadsproc,1:max(1,nloc),1:nrecdir_send1))
!
!     then do rec dir communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,1,i),3*nloc*nbeadsproc,MPI_REAL8&
            &,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!     Move in array
!
      do ii = 1, nrecdir_recep1
         if (precdir_recep1(ii)==rank) cycle
         ibufbeg =bufbeg(precdir_recep1(ii)+1)-1
         do k=1,nbeadsproc; do i = 1, domlen(precdir_recep1(ii)+1)
               iloc = ibufbeg+i
               iglob = glob(iloc)
               if (repartrec(iglob).eq.rankloc) then
                  ilocrec = locrec(iglob)
                  buffers(:,k,iloc) = temprec(:,ilocrec,k)
               else
                  buffers(:,k,iloc) = 0
               end if
            end do; enddo
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,1,bufbeg(precdir_recep1(i)+1))&
            &,3*domlen(precdir_recep1(i)+1)*nbeadsproc,MPI_REAL8&
            &,precdir_recep1(i),tag,COMM_TINKER,reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
!
!     MPI : move in global arrays
!
      do ii = 1, nrecdir_send1
         if (precdir_send1(ii).ne.rank) then
            do k=1,nbeadsproc; do i = 1,nloc
                  derivs(:,i,k) = derivs(:,i,k) + buffer(:,k,i,ii)
               end do; enddo
         else
            do k=1,nbeadsproc; do i = 1, nlocrec
                  iglob = globrec(i)
                  iloc  = loc(iglob)
                  if (repart(iglob).eq.rank) then
                     derivs(:,iloc,k) = derivs(:,iloc,k) + temprec(:,i,k)
                  end if
               end do; enddo
         end if
      end do

      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do

   end subroutine commforcesrecpi


!> @brief Store the forces of the contracted beads in polymer_ctr%forces_slow
!> and send them to the processes that propagate the atoms (propagation
!> repartition).
!>
!> Collective over COMM_POLYMER when it has more than one process.
!> @param[in,out] polymer_ctr contracted ring polymer, forces_slow set
!> @param[in] derivs_ctr gradient of the local contracted beads
!>                       (3,nbloc,beads of this process)
!> @ingroup nqe
   subroutine commforces_ctr(polymer_ctr,derivs_ctr)
      use beads
      use mpi
      use beads
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE),intent(inout) :: polymer_ctr
      real*8, intent(inout) :: derivs_ctr(3,nbloc,*)
      integer :: k,i,iproc,maxloc
      integer :: ii,ierr,iloc,kk
      integer, parameter :: mptag_size=0,mptag_data=1
      integer :: reqs(2*nproc_polymer)
      integer :: nbeadslocmax,nlocproc,nbeadsproc
      integer :: ibeadbeg,ibeadend,nu
      integer :: ilocend,ilocbeg
      real*8, allocatable :: bufferpi_s(:,:,:)
      real*8, allocatable :: bufferpi_r(:,:,:)

      nu=polymer_ctr%nbeads

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      ibeadbeg = polymer_ctr%ibead_beg(rank_polymer+1)
      ibeadend = polymer_ctr%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1

      DO k=1,nbeadsproc; DO iloc=1,nloc
            i=glob(iloc)
            polymer_ctr%forces_slow(:,i,k+ibeadbeg-1)&
            &=-derivs_ctr(:,iloc,k)
         ENDDO; ENDDO

      if(nproc_polymer==1)   return

      reqs(:)=MPI_REQUEST_NULL

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  entering commforces_ctr"
         FLUSH(pi_comm_unit)
      endif

      maxloc=maxval(nlocpis)
      nbeadslocmax=polymer_ctr%nbeadsloc(nproc_polymer)
      nlocproc=max(1,nloc/nproc_polymer)

      allocate(bufferpi_s(3,maxloc*nbeadslocmax,nproc_polymer))
      allocate(bufferpi_r(3,maxloc*nbeadslocmax,nproc_polymer))

      !PUT DATA INTO BUFFER ARRAYS

      DO k=1,ibeadend-ibeadbeg+1; DO iloc=1,nloc !; DO j=1,3
            iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
            if(rank_polymer==iproc-1) cycle
            ilocbeg=ilocpi_beg(iproc)
            ilocend=ilocpi_end(iproc)
            kk=(k-1)*(ilocend-ilocbeg+1)+ iloc-ilocbeg + 1
            bufferpi_s(:,kk,iproc)=derivs_ctr(:,iloc,k)
         ENDDO; ENDDO !; ENDDO

      ii=0
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ilocbeg=ilocpi_beg(iproc)
         ilocend=ilocpi_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) "  send"&
            &,3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
            &,"ats to",iproc-1
         endif
         call MPI_ISEND(bufferpi_s(1,1,iproc)&
         &,3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
         &,MPI_REAL8&
         &,iproc-1, mptag_data, COMM_POLYMER, reqs(ii),ierr)
      ENDDO

      !RECEIVE DATA
      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ibeadbeg = polymer_ctr%ibead_beg(iproc)
         ibeadend = polymer_ctr%ibead_end(iproc)
         if(pi_comm_report) then
            write(pi_comm_unit,*) "  receive"&
            &,3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
            &,"ats to",iproc-1
         endif
         call MPI_IRECV(bufferpi_r(1,1,iproc)&
         &,3*(ilocend-ilocbeg+1)*(ibeadend-ibeadbeg+1)&
         &,MPI_REAL8,iproc-1,mptag_data, COMM_POLYMER&
         &,reqs(ii),ierr)
      ENDDO

      !WAIT FOR COMMUNICATIONS
      call MPI_WAITALL(ii,reqs,MPI_STATUSES_IGNORE,ierr)

      !PUT DATA INTO POLYMER ARRAYS
      DO k=1,nu
         iproc=polymer_ctr%iproc(k)
         if(rank_polymer==iproc-1) cycle
         DO iloc=0,ilocend-ilocbeg
            ibeadbeg=polymer_ctr%ibead_beg(iproc)
            i=glob(ilocbeg+iloc)
            kk=(k-ibeadbeg)*nlocpi + iloc + 1
            polymer_ctr%forces_slow(:,i,k)=-bufferpi_r(:,kk,iproc)
         enddo
      ENDDO

      deallocate(bufferpi_s,bufferpi_r)

      if(pi_comm_report) then
         write(pi_comm_unit,*) "  exiting commforces_ctr"
         FLUSH(pi_comm_unit)
      endif

   end subroutine commforces_ctr

end module commstuffpi
