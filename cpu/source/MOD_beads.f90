!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module beads   --  pimd variables                              ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file MOD_beads.f90
!> @brief Path integral (PIMD) state: ring polymers, normal modes and observables.
!
!> @brief Path integral state: the number of beads and options read by
!> read_bead_config, the ring polymer type, the normal mode transformation
!> and the PIMD observables, with the routines operating on them.
!>
!> The beads of a polymer are split over the processes of the polymer
!> communicator (nproc_polymer); the normal mode transformations work on a
!> slice of the local atoms per process (ilocpi_beg, ilocpi_end).
!> @ingroup nqe
module beads
   use dcdmod
   implicit none
   logical :: path_integral_md=.FALSE. !< path integral molecular dynamics is run
   integer :: nbeads,nbeadsloc !< number of beads (keyword NBEADS) and number of beads on this process

   character(len=80) :: save_beads !< beads written to the trajectory (keyword SAVE_BEADS)

   logical :: contract !< ring polymer contraction is used (0 less than nbeads_ctr less than nbeads)
   logical :: centroid_longrange !< long range forces on the centroid only (keyword CENTROID_LONGRANGE)
   logical :: centroid_recip !< reciprocal space on the centroid only
   logical :: polar_allbeads !< polarization on all the beads (false with keyword POLAR_CENTROID)
   logical :: cay_correction !< use the Cayley form of the free ring polymer propagation (keyword CAY_CORR)
   integer :: nbeads_ctr, nbeadsloc_ctr !< beads of the contracted polymer (keyword NBEADS_CTR), and on this process

   logical :: pi_comm_report !< write a report of the PI communications to pi_comm_unit (keyword PI_COMM_REPORT)
   integer :: pi_comm_unit !< output unit of the PI communication report
   logical :: PITIMER !< time the steps of the PIMD integrator (keyword PITIMER)

   integer :: max_polymer_index=0 !< last identifier given to an allocated polymer
   integer :: ipolymer_loaded=-1 !< identifier of the polymer whose bead is loaded in x, y, z (-1 if none)
   integer :: ibead_loaded=-1 !< bead loaded in x, y, z (0 for the centroid, -1 if none)
   logical :: loaded_fast=.false. !< the loaded bead holds only the atoms of the bonded halo (fast step)
   logical :: add_buffer_pi !< enlarge the neighbor list buffer for PIMD (keyword ADD_BUFFER_PI)


   integer, allocatable :: ilocpi_beg(:) !< first local atom handled by each polymer process for the normal modes
   integer, allocatable :: ilocpi_end(:) !< last local atom handled by each polymer process for the normal modes
   integer, allocatable :: nlocpis(:) !< number of local atoms handled by each polymer process
   integer :: nlocpi,nlocpiproc !< number of local atoms handled by this process and slice size

   real*8  :: pi_start_isobaric !< time (ps) at which pressure control starts (keyword PI_START_ISOBARIC)
   real*8  :: lambda_trpmd !< scaling of the normal mode frequencies in the TRPMD friction (keyword LAMBDA_TRPMD)
   logical :: default_lambda_trpmd=.TRUE. !< lambda_trpmd was not given in the keyfile
   real*8 :: gyrpi !< mass-weighted radius of gyration of the ring polymers
   real*8 :: temppi,temppi_cl,temppi_centroid !< temperatures (K): centroid virial, classical, centroid
   real*8 :: epotpi_loc,etotpi_loc !< unused local accumulators, only reset
   real*8 :: eksumpi_loc,ekinpi_loc(3,3) !< unused local accumulators, only reset
   real*8 :: ekdynpi, epotpi, eintrapi, einterpi !< normal mode kinetic energy, potential energy; intra, inter unused
   real*8 :: ekprim,ekvir,presvir !< primitive and centroid virial kinetic energy estimators, virial pressure (atm)
   real*8 :: ekvir_fast !< centroid virial contribution of the fast (RESPA) forces
   real*8 :: ekcentroid !< kinetic energy of the centroid (kcal/mol)
   real*8 :: eintrapi_loc !< unused, only reset
   real*8 :: einterpi_loc !< unused, only reset
   real*8 :: virpi(3,3),ekinpi(3,3),ekinpi_fast(3,3) !< virial, centroid virial kinetic tensor and its fast part
   real*8 :: stresspi(3,3) !< stress tensor (atm)
   real*8 :: dedvpi,dedvintrapi,dedvinterpi !< derivative of the energy with respect to the volume
   real*8 :: dippi(3), dipindpi(3) !< dipole and induced dipole moments averaged over the beads
   real*8 :: delambdavpi=0.d0, delambdaepi=0.d0 !< lambda derivatives averaged over the beads (lambda dynamics)

   logical :: pot_gathered=.TRUE. !< unused

   real(8), allocatable :: eigmat(:,:) !< orthonormal eigenvectors of the ring polymer Laplacian (beads, modes)
   real(8), allocatable ::  omkpi(:) !< normal mode frequencies of the free ring polymer

   real(8), allocatable :: contractor_mat(:,:) !< transformation from the full to the contracted polymer beads

!> @brief Ring polymer: bead positions, velocities and forces in direct and
!> normal mode coordinates, per-bead observables, and the distribution of
!> the beads over the processes of the polymer communicator.
   TYPE POLYMER_COMM_TYPE
      integer :: nbeads !< number of beads (keyword NBEADS) and number of beads on this process
      integer :: nbeadsproc !< beads per polymer process (rounded down)
      integer,allocatable :: nbeadsloc(:) !< number of beads of each polymer process
      integer,allocatable :: ibead_beg(:) !< first bead of each polymer process
      integer,allocatable :: ibead_end(:) !< last bead of each polymer process
      integer,allocatable :: iproc(:) !< polymer process (1-based) holding each bead
      integer :: index !< unique identifier of the polymer, set at allocation

      logical :: allocated=.FALSE. !< the arrays of the polymer are allocated

      real*8, allocatable :: pos(:,:,:),vel(:,:,:) !< bead positions and velocities (3,n,nbeads)
      real*8, allocatable :: eigpos(:,:,:),eigvel(:,:,:) !< normal mode positions, velocities (1 = centroid)
      real*8, allocatable :: forces(:,:,:) !< forces on the beads
      real*8, allocatable :: eigforces(:,:,:) !< forces projected on the normal modes
      real*8, allocatable :: forces_slow(:,:,:) !< slow (RESPA) or contracted forces

      real*8, allocatable :: epot(:) !< potential energy of each bead
      real*8, allocatable :: vir(:,:,:) !< virial of each bead

      real*8, allocatable :: dip(:,:) !< dipole moment of each bead
      real*8, allocatable :: dipind(:,:) !< induced dipole moment of each bead

      real*8 :: gyr !< radius of gyration of the polymer

      type(dcdinfo_t),allocatable :: dcdinfo(:) !< DCD output state of each bead
   END TYPE

   save

contains

!> @brief Allocates a ring polymer of nu beads and distributes the beads over
!> the polymer processes.
!>
!> Gives the polymer a new identifier and zeroes its per-bead energy, virial
!> and dipoles.
!> @param[in,out] polymer polymer to (re)allocate
!> @param[in] nu number of beads
!> @param[in] allocate_vel allocate the velocities
!> @param[in] allocate_forces allocate the forces
!> @param[in] allocate_slow allocate the slow forces
!> @ingroup nqe
   subroutine allocate_polymer(polymer,nu,allocate_vel&
   &,allocate_forces,allocate_slow)
      use atoms, only: n
      use domdec, only: nproc_polymer
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      integer, intent(in) :: nu
      LOGICAL, intent(in) :: allocate_vel, allocate_slow
      LOGICAL, intent(in) :: allocate_forces
      integer :: i

      call deallocate_polymer(polymer)

      max_polymer_index = max_polymer_index +1
      polymer%index = max_polymer_index

      polymer%nbeads=nu
      polymer%nbeadsproc = int(nu/nproc_polymer)
      allocate(polymer%ibead_beg(nproc_polymer))
      allocate(polymer%ibead_end(nproc_polymer))
      allocate(polymer%nbeadsloc(nproc_polymer))

      do i=1,nproc_polymer
         polymer%ibead_beg(i)=1+(i-1)*polymer%nbeadsproc
         polymer%ibead_end(i)=i*polymer%nbeadsproc
      enddo
      polymer%ibead_end(nproc_polymer)=nu
      do i=1,nproc_polymer
         polymer%nbeadsloc(i)=polymer%ibead_end(i)&
         &-polymer%ibead_beg(i)+1
      enddo
      if(nproc_polymer>1) then
         allocate(polymer%iproc(nu))
         do i=1,nu
            polymer%iproc(i)=&
            &min(nproc_polymer,int((i-1)/polymer%nbeadsproc)+1)
         enddo
      endif

      allocate(polymer%epot(nu))
      allocate(polymer%vir(3,3,nu))
      allocate(polymer%dip(3,nu))
      allocate(polymer%dipind(3,nu))
      polymer%epot(:)=0.0d0
      polymer%vir(:,:,:)=0.0d0
      polymer%dip(:,:)=0.0d0
      polymer%dipind(:,:)=0.0d0

      allocate(polymer%pos(3,n,nu))
      if(allocate_vel) allocate(polymer%vel(3,n,nu))
      if(allocate_forces) allocate(polymer%forces(3,n,nu))
      if(allocate_slow) allocate(polymer%forces_slow(3,n,nu))

      polymer%allocated=.true.

   end subroutine allocate_polymer

!> @brief Deallocates the arrays of a ring polymer.
!> @param[in,out] polymer polymer to deallocate
!> @ingroup nqe
   subroutine deallocate_polymer(polymer)
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer

      if(.not. polymer%allocated) return
      polymer%allocated=.false.

      if(allocated(polymer%pos)) then
         deallocate(polymer%pos)
      endif
      if(allocated(polymer%eigpos)) then
         deallocate(polymer%eigpos)
      endif
      if(allocated(polymer%vel)) then
         deallocate(polymer%vel)
      endif
      if(allocated(polymer%eigvel)) then
         deallocate(polymer%eigvel)
      endif
      if(allocated(polymer%forces)) then
         deallocate(polymer%forces)
      endif
      if(allocated(polymer%eigforces)) then
         deallocate(polymer%eigforces)
      endif

      if(allocated(polymer%forces_slow)) then
         deallocate(polymer%forces_slow)
      endif

      if(allocated(polymer%epot)) then
         deallocate(polymer%epot)
      endif

      if(allocated(polymer%vir)) then
         deallocate(polymer%vir)
      endif

      if(allocated(polymer%dip)) then
         deallocate(polymer%dip)
      endif

      if(allocated(polymer%dipind)) then
         deallocate(polymer%dipind)
      endif

      if(allocated(polymer%nbeadsloc)) then
         deallocate(polymer%nbeadsloc)
      endif

      if(allocated(polymer%ibead_beg)) then
         deallocate(polymer%ibead_beg)
      endif

      if(allocated(polymer%ibead_end)) then
         deallocate(polymer%ibead_end)
      endif

      if(allocated(polymer%iproc)) then
         deallocate(polymer%iproc)
      endif

   end subroutine deallocate_polymer

!> @brief Allocates and zeroes the normal mode positions, velocities and
!> forces of a polymer.
!> @param[in,out] polymer polymer
!> @param[in] verbose unused
!> @ingroup nqe
   subroutine initialize_normal_modes(polymer,verbose)
      use domdec
      use atoms
      use ascii, only: int_to_str
      use mpi
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      logical, intent(in) :: verbose
      integer :: k,nu,i,j

      nu=polymer%nbeads

      if(allocated(polymer%eigpos)) then
         deallocate(polymer%eigvel,polymer%eigpos)
      endif
      allocate(polymer%eigpos(3,n,nu))
      allocate(polymer%eigvel(3,n,nu))

      if(allocated(polymer%eigforces)) then
         deallocate(polymer%eigforces)
      endif
      allocate(polymer%eigforces(3,n,nu))

      do k=1,nu; do i=1,n; do j=1,3
               polymer%eigpos(j,i,k)=0.d0
               polymer%eigvel(j,i,k)=0.d0
               polymer%eigforces(j,i,k)=0.d0
            enddo ;enddo; enddo

      if(ranktot==0) write(0,*) "normal modes initialized"
   end subroutine initialize_normal_modes

!> @brief Splits the local atoms into slices, one per polymer process, for the
!> normal mode transformations (ilocpi_beg, ilocpi_end, nlocpis, nlocpi).
!> @param[in] nloc number of local atoms
!> @ingroup nqe
   subroutine update_nlocpi(nloc)
      use domdec, only: nproc_polymer,rank_polymer
      implicit none
      integer, intent(in) :: nloc
      integer :: i

      if(.not.allocated(ilocpi_beg)) then
         allocate(ilocpi_beg(nproc_polymer))
         allocate(ilocpi_end(nproc_polymer))
         allocate(nlocpis(nproc_polymer))
      endif

!
!     slices of nloc/nproc_polymer atoms, the last one with the rest; one
!     atom per slice (and empty last slices) when there are fewer atoms
!     than processes, as in comm_for_normal_modes
!
      nlocpiproc = max(1,nloc/nproc_polymer)
      do i=1,nproc_polymer
         ilocpi_beg(i)=min(nloc+1,1+(i-1)*nlocpiproc)
         ilocpi_end(i)=min(nloc,i*nlocpiproc)
      enddo
      ilocpi_end(nproc_polymer)=nloc
      do i=1,nproc_polymer
         nlocpis(i)=ilocpi_end(i) - ilocpi_beg(i) + 1
      enddo
      nlocpi = nlocpis(rank_polymer+1)

   end subroutine update_nlocpi

!> @brief Builds the normal mode transformation of the ring polymer and
!> allocates the polymer and the contracted polymer.
!>
!> The eigenvectors of the ring Laplacian (eigmat) and the free ring
!> polymer frequencies (omkpi, square roots of the Laplacian eigenvalues
!> times \f$\nu k_B T/\hbar\f$) are computed by rank 0 (LAPACK DSYEV) and broadcast, as is the
!> contraction matrix (contractor_mat). Collective over MPI_COMM_WORLD.
!> @param[in,out] polymer full ring polymer
!> @param[in,out] polymer_ctr contracted ring polymer (if contraction is used)
!> @ingroup nqe
   subroutine allocpi(polymer,polymer_ctr)
      use angle
      use atoms
      use bath
      use bitor
      use domdec
      use molcul
      use neigh
      use sizes
      use pitors
      use potent
      use tors
      use uprior
      use units
      use mdstuf
      use mpi
      implicit none
      integer i,ierr,j,k
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer,polymer_ctr
      real(8), allocatable :: WORK(:)
      real(8), allocatable :: WORK_ctr(:),eigMat_ctr(:,:),omkpi_ctr(:)

      call update_nlocpi(nloc)

      if (allocated(eigmat)) then
         deallocate(eigmat)
      end if
      allocate(eigmat(nbeads,nbeads))

      if (allocated(omkpi)) then
         deallocate(omkpi)
      end if
      allocate(omkpi(nbeads))

      if(ranktot==0) then
         allocate(WORK(3*nbeads))
!
!        Laplacian of the ring: each bead bound to the next one, the
!        last to the first (with two beads, both springs join 1 and 2)
!
         eigmat=0
         DO i=1,nbeads
            j=modulo(i,nbeads)+1
            eigmat(i,i)=eigmat(i,i)+2
            eigmat(i,j)=eigmat(i,j)-1
            eigmat(j,i)=eigmat(j,i)-1
         ENDDO
         call DSYEV('V','U',nbeads,eigMat,nbeads,&
         &omkpi,WORK,3*nbeads,ierr)
         omkpi(1)=0
         omkpi(:)=sqrt(omkpi)*(nbeads*boltzmann*kelvin/hbar_planck)
         do i=1,nbeads
            if(eigmat(i,1)<0) eigmat(i,:)=-eigmat(i,:)
         enddo
         deallocate(WORK)
      endif
      call MPI_BCAST(eigmat,nbeads**2,MPI_REAL8&
      &,0,MPI_COMM_WORLD,ierr)
      call MPI_BCAST(omkpi,nbeads,MPI_REAL8&
      &,0,MPI_COMM_WORLD,ierr)


      if (contract .and. nbeads_ctr>1) then
         if (allocated(contractor_mat)) then
            deallocate(contractor_mat)
         endif
         allocate(contractor_mat(nbeads_ctr,nbeads))
         if(ranktot==0) then
            allocate(eigmat_ctr(nbeads_ctr,nbeads_ctr))
            allocate(omkpi_ctr(nbeads_ctr))
            allocate(WORK_ctr(3*nbeads_ctr))
            eigmat_ctr=0
            do i=1,nbeads_ctr-1
               eigmat_ctr(i,i)=2
               eigmat_ctr(i+1,i)=-1
               eigmat_ctr(i,i+1)=-1
            enddo
            eigmat_ctr(1,nbeads_ctr)=-1
            eigmat_ctr(nbeads_ctr,1)=-1
            eigmat_ctr(nbeads_ctr,nbeads_ctr)=2
            call DSYEV('V','U',nbeads_ctr,eigMat_ctr,nbeads_ctr,&
            &omkpi_ctr,WORK_ctr,3*nbeads_ctr,ierr)
            do i=1,nbeads_ctr
               if(eigMat_ctr(i,1)<0) eigMat_ctr(i,:)=-eigMat_ctr(i,:)
            enddo

            contractor_mat(:,:) = 0._8
            do i=1,nbeads_ctr ; do j=1,nbeads
                  do k=1,nbeads_ctr
                     contractor_mat(i,j) = contractor_mat(i,j)&
                     &+ eigmat_ctr(i,k)*eigmat(j,k)
                  enddo
               enddo; enddo
            contractor_mat=contractor_mat*sqrt(nbeads_ctr*1._8/nbeads)
            deallocate(WORK_ctr,eigMat_ctr,omkpi_ctr)
         endif
         call MPI_BCAST(contractor_mat,nbeads*nbeads_ctr,MPI_REAL8&
         &,0,MPI_COMM_WORLD,ierr)
      endif

      call allocate_polymer(polymer,nbeads&
      &,.TRUE., .TRUE., .TRUE. )
      nbeadsloc = polymer%nbeadsloc(rank_polymer+1)
      call initialize_normal_modes(polymer,.TRUE.)

      if(contract .and. nbeads_ctr>1) then
         call allocate_polymer(polymer_ctr,nbeads_ctr&
         &,.FALSE.,.FALSE.,.TRUE.)
         nbeadsloc_ctr = polymer_ctr%nbeadsloc(rank_polymer+1)
      endif

   end subroutine allocpi

!> @brief Transforms the bead positions and velocities of this process slice
!> of atoms to normal modes (eigpos, eigvel), with the
!> \f$1/\sqrt{\nu}\f$ normalization.
!> @param[in,out] polymer polymer
!> @ingroup nqe
   subroutine update_normal_modes_pi(polymer)
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      integer :: i,k,ibead,iloc,ilocbeg,ilocend,nu
      real*8 :: sqrtnuinv

      nu=polymer%nbeads
      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      sqrtnuinv = 1./sqrt(real(nu,8))
      DO k=1,nu; DO iloc=ilocbeg,ilocend
            i=glob(iloc)
            polymer%eigpos(:,i,k) = 0.
            polymer%eigvel(:,i,k) = 0.
            do ibead=1,nu
               polymer%eigpos(:,i,k) = polymer%eigpos(:,i,k)&
               &+ eigmat(ibead,k)*polymer%pos(:,i,ibead)
               polymer%eigvel(:,i,k) = polymer%eigvel(:,i,k)&
               &+ eigmat(ibead,k)*polymer%vel(:,i,ibead)
            enddo
            polymer%eigpos(:,i,k) = polymer%eigpos(:,i,k)&
            &*sqrtnuinv
            polymer%eigvel(:,i,k) = polymer%eigvel(:,i,k)&
            &*sqrtnuinv
         ENDDO ; ENDDO


   end subroutine update_normal_modes_pi

!> @brief Projects bead forces on the normal modes (eigforces) for this
!> process slice of atoms.
!> @param[in,out] polymer polymer
!> @param[in] forces forces on the beads (3,n,nbeads)
!> @ingroup nqe
   subroutine set_eigforces_pi(polymer,forces)
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8, intent(in) :: forces(:,:,:)
      integer :: i,k,ibead,iloc,ilocbeg,ilocend,nu
      real*8 :: sqrtnuinv

      nu=polymer%nbeads
      sqrtnuinv = 1./sqrt(real(nu,8))
      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      DO k=1,nu; DO iloc=ilocbeg,ilocend
            i=glob(iloc)
            polymer%eigforces(:,i,k) = 0.d0
            do ibead=1,nu
               polymer%eigforces(:,i,k) = polymer%eigforces(:,i,k)&
               &+ eigmat(ibead,k)*forces(:,i,ibead)*sqrtnuinv
            enddo
         ENDDO ; ENDDO

   end subroutine set_eigforces_pi

!> @brief Transforms the normal mode positions and velocities back to the
!> beads (pos, vel) for this process slice of atoms.
!> @param[in,out] polymer polymer
!> @ingroup nqe
   subroutine update_direct_space_pi(polymer)
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      integer :: i,k,ibead,iloc,ilocbeg,ilocend,nu
      real*8 :: sqrtnu

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      nu=polymer%nbeads
      sqrtnu = sqrt(real(nu,8))
      DO ibead=1,nu; DO iloc=ilocbeg,ilocend
            i=glob(iloc)
            polymer%pos(:,i,ibead) = 0.d0
            polymer%vel(:,i,ibead) = 0.d0
            do k=1,nu
               polymer%pos(:,i,ibead) = polymer%pos(:,i,ibead)&
               &+ eigmat(ibead,k)*polymer%eigpos(:,i,k)
               polymer%vel(:,i,ibead) = polymer%vel(:,i,ibead)&
               &+ eigmat(ibead,k)*polymer%eigvel(:,i,k)
            enddo
            polymer%pos(:,i,ibead) = polymer%pos(:,i,ibead)&
            &*sqrtnu
            polymer%vel(:,i,ibead) = polymer%vel(:,i,ibead)&
            &*sqrtnu
         ENDDO ; ENDDO

   end subroutine update_direct_space_pi

!> @brief Computes the positions of the contracted polymer beads from the
!> full polymer (contractor_mat), for this process slice of atoms.
!> @param[in] polymer full polymer
!> @param[in,out] polymer_ctr contracted polymer
!> @ingroup nqe
   subroutine contract_polymer(polymer,polymer_ctr)
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(in) :: polymer
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer_ctr
      integer :: i,k,ibead,iloc,ilocbeg,ilocend
      integer :: nu,nuctr

      nuctr=polymer_ctr%nbeads
      nu=polymer%nbeads
      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      DO ibead=1,nuctr; DO iloc=ilocbeg,ilocend
            i=glob(iloc)
            polymer_ctr%pos(:,i,ibead) = 0.d0
            do k=1,nu
               polymer_ctr%pos(:,i,ibead) = polymer_ctr%pos(:,i,ibead)&
               &+ contractor_mat(ibead,k)*polymer%pos(:,i,k)
            enddo
         ENDDO ;ENDDO
   end subroutine contract_polymer

!> @brief Adds the forces of the contracted polymer (its forces_slow) to the
!> forces of the full polymer, scaled by the ratio of bead numbers.
!> @param[in,out] polymer full polymer, forces or forces_slow updated
!> @param[in,out] polymer_ctr contracted polymer
!> @param[in] slow add to forces_slow instead of forces (default false)
!> @ingroup nqe
   subroutine project_forces_ctr(polymer,polymer_ctr,slow)
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer,polymer_ctr
      logical, intent(in), optional :: slow
      integer :: i,k,ibead,iloc,ilocbeg,ilocend,nu,nuctr
      real*8 :: nuratio
      logical :: slow_

      slow_ = .false.
      if(present(slow)) slow_=slow

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
      nu=polymer%nbeads
      nuctr=polymer_ctr%nbeads
      nuratio=real(nu,8)/real(nuctr,8)
      if(slow_) then
         DO ibead=1,nu; do k=1,nuctr; DO iloc=ilocbeg,ilocend
                  i=glob(iloc)
                  polymer%forces_slow(:,i,ibead)=&
                  &polymer%forces_slow(:,i,ibead)&
                  &+ contractor_mat(k,ibead)*nuratio&
                  &*polymer_ctr%forces_slow(:,i,k)
               ENDDO ;ENDDO; ENDDO
      else
         DO ibead=1,nu; do k=1,nuctr; DO iloc=ilocbeg,ilocend
                  i=glob(iloc)
                  polymer%forces(:,i,ibead)=polymer%forces(:,i,ibead)&
                  &+ contractor_mat(k,ibead)*nuratio&
                  &*polymer_ctr%forces_slow(:,i,k)
               ENDDO ;ENDDO; ENDDO
      endif

   end subroutine project_forces_ctr

!> @brief Copies the positions of one bead (or of the centroid if ibead is 0)
!> into the atomic coordinates x, y, z.
!>
!> Loads the local and neighbor atoms and, for a bead, the atoms of the
!> reciprocal space; with fast, only the local atoms and the bonded halo.
!> Nothing is done if this bead is already loaded, unless force_load.
!> @param[in] polymer polymer
!> @param[in] ibead bead to load, 0 for the centroid
!> @param[in] force_load reload even if already loaded
!> @param[in] fast load only the atoms needed by the bonded terms
!> @ingroup nqe
   subroutine load_bead(polymer,ibead,force_load,fast)
      use atoms
      use domdec
      implicit none
      type(POLYMER_COMM_TYPE), intent(in) :: polymer
      integer, intent(in) :: ibead
      logical, intent(in), optional :: force_load
!     fast: the bonded terms only, which need the atoms of the process
!     and of the bonded halo (filled by commpospi in the fast steps)
      logical, intent(in), optional :: fast
      integer :: i,iloc,iproc,ibufbeg,m
      logical :: already_loaded,force_load_,fast_
      logical bonded_halo_used

      force_load_=.false.
      if(present(force_load)) force_load_=force_load
      fast_=.false.
      if(present(fast)) fast_=fast .and. nproc.gt.1
      if(fast_) fast_=bonded_halo_used()

      already_loaded = (ibead_loaded == ibead&
      &.and. ipolymer_loaded == polymer%index&
      &.and. (fast_ .or. .not.loaded_fast))
      if(already_loaded .and. (.not. force_load_)) return

      ibead_loaded = ibead
      ipolymer_loaded = polymer%index
      loaded_fast = fast_
      if (fast_) then
         if (.not.bhalo_ok) call bonded_halo_setup
         DO iloc=1,nloc
            call load_atom(glob(iloc))
         ENDDO
         DO m=1,bh_rcvbeg(nneig_recep+1)-1
            call load_atom(bh_rcv(m))
         ENDDO
         return
      endif
      DO iloc=1,nbloc
         call load_atom(glob(iloc))
      ENDDO
      if(ibead /= 0) then
!
!        and the atoms of the reciprocal space, whose bead positions
!        commposrecpi received from the direct space processes and from
!        the other reciprocal space processes
!
         DO iproc=1,nrecdir_recep2
            if (precdir_recep2(iproc).eq.rank) cycle
            ibufbeg=bufbeg(precdir_recep2(iproc)+1)
            DO iloc=ibufbeg,ibufbeg+domlen(precdir_recep2(iproc)+1)-1
               call load_atom(glob(iloc))
            ENDDO
         ENDDO
         DO iloc=1,nlocrec2
            call load_atom(globrec(iloc))
         ENDDO
      endif

   contains

!> @brief Copies the bead (or centroid) position of one atom into x, y, z.
!> @param[in] k global index of the atom
!> @ingroup nqe
      subroutine load_atom(k)
      integer, intent(in) :: k
      if (ibead == 0) then
         x(k)=polymer%eigpos(1,k,1)
         y(k)=polymer%eigpos(2,k,1)
         z(k)=polymer%eigpos(3,k,1)
      else
         x(k)=polymer%pos(1,k,ibead)
         y(k)=polymer%pos(2,k,ibead)
         z(k)=polymer%pos(3,k,ibead)
      endif
      end subroutine load_atom

   end subroutine load_bead

!> @brief Accumulates elapsed wall time (MPI_Wtime) into a timer, or resets
!> the reference time.
!> @param[in,out] timer accumulated time (s), set to the current time on reset
!> @param[in] barrier synchronize MPI_COMM_WORLD first
!> @param[in] reset reset the reference time instead of accumulating
!> @ingroup nqe
   subroutine stopwatchpi(timer,barrier,reset)
      use mpi
      implicit none
      real(8), intent(inout) :: timer
      logical, intent(in) :: barrier,reset
      real(8), save :: time0, time1
      integer :: ierr

      if(barrier) call MPI_Barrier(MPI_COMM_WORLD,ierr)
      if(reset) then
         time0 = mpi_wtime()
         timer = time0
      else
         time1 = mpi_wtime()
         timer = timer + time1 - time0
         time0 = time1
      endif

   end subroutine stopwatchpi

!> @brief Accumulates the centroid virial contributions of the fast forces
!> (ekvir_fast, ekinpi_fast) over the normal modes of this process slice.
!> @param[in,out] polymer polymer
!> @ingroup nqe
   subroutine kinetic_pi_fast(polymer)
      use units
      use atoms
      use mdstuf
      use domdec
      use atmtyp
      use mpi
      use bath, only: kelvin
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8 :: factor1,rnu,wnu2,ek0
      integer :: i,j,k,l,iloc,ilocbeg,nu

      nu = polymer%nbeads
      if (nu==1) return
      rnu = real(nu,8)
      factor1=0.5d0/convert
      wnu2=(rnu*boltzmann*kelvin/hbar_planck)**2
      ek0 = 3*n*boltzmann*kelvin*factor1

      ekvir_fast=0.d0
      ekinpi_fast=0.d0

      ilocbeg = ilocpi_beg(rank_polymer+1)
      DO k=2,nu; DO iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            DO j=1,3
               ekvir_fast = ekvir_fast + polymer%eigpos(j,i,k)&
               &*polymer%eigforces(j,i,k)
               DO l=1,3
                  ekinpi_fast(l,j) = ekinpi_fast(l,j)&
                  &+ polymer%eigpos(j,i,k)*polymer%eigforces(l,i,k)
               ENDDO
            ENDDO
         ENDDO ; ENDDO

   end subroutine kinetic_pi_fast


!> @brief Kinetic energy estimators of the ring polymer for this process
!> slice of atoms: centroid kinetic energy, primitive and centroid virial
!> estimators, kinetic energy tensor and radius of gyration (not yet summed
!> over processes, see reduce_observables_pi).
!> @param[in,out] polymer polymer
!> @ingroup nqe
   subroutine kinetic_pi(polymer)
      use units
      use atoms
      use mdstuf
      use domdec
      use atmtyp
      use mpi
      use bath, only: kelvin
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8 :: factor1,rnu,wnu2,hbar2beta,lth2
      real*8 :: ekc(3,3)
      integer :: i,j,k,l,iloc,ilocbeg,nu


      nu = polymer%nbeads
      rnu = real(nu,8)
      factor1=0.5d0/convert
      wnu2=(rnu*boltzmann*kelvin/hbar_planck)**2
      hbar2beta=hbar_planck**2/(boltzmann*kelvin)

      ekprim=0.d0
      ekvir=0.d0
      ekdynpi=0.d0
      Ekcentroid=0.d0
      ekinpi=0.d0
      ekc=0.d0
      gyrpi=0.d0

      ilocbeg = ilocpi_beg(rank_polymer+1)

!
!     centroid kinetic energy (and its tensor); the sums below are those
!     of the atoms of this process, reduce_observables_pi adds them up
!
      DO iloc=1,nlocpi
         i=glob(iloc+ilocbeg-1)
         DO j=1,3
            Ekcentroid=Ekcentroid+mass(i)*polymer%eigvel(j,i,1)**2
            DO l=1,3
               ekc(l,j)=ekc(l,j)+mass(i)*polymer%eigvel(l,i,1)&
               &*polymer%eigvel(j,i,1)
            ENDDO
         ENDDO
      ENDDO

!
!     square radius of gyration of the ring polymers over all the beads
!     (eigpos(:,:,1) is the centroid)
!
      DO k=1,nu; DO iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            lth2=hbar2beta/mass(i)
            DO j=1,3
               gyrpi=gyrpi+(polymer%pos(j,i,k)&
               &-polymer%eigpos(j,i,1))**2/lth2
            ENDDO
         ENDDO ; ENDDO

      DO k=2,nu; DO iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            DO j=1,3
               ekdynpi = ekdynpi + mass(i)*polymer%eigvel(j,i,k)**2
               ekvir = ekvir + polymer%eigpos(j,i,k)&
               &*polymer%eigforces(j,i,k)
               ekprim = ekprim + mass(i)*( omkpi(k)&
               &*polymer%eigpos(j,i,k) )**2
               DO l=1,3
                  ekinpi(l,j) = ekinpi(l,j)&
                  &+ polymer%eigpos(j,i,k)*polymer%eigforces(l,i,k)
               ENDDO
            ENDDO
         ENDDO ; ENDDO

!
!     centroid virial kinetic energy tensor, whose trace is ekvir
!
      ekinpi(:,:) = ekc(:,:)*factor1 - 0.5*(ekinpi(:,:)+ekinpi_fast(:,:))
      ! symmetrize ekinpi
      do j=1,3; do l=1,j-1
            ekinpi(j,l) = 0.5*(ekinpi(j,l)+ekinpi(l,j))
            ekinpi(l,j) = ekinpi(j,l)
         enddo; enddo
      ekinpi_fast(:,:) = 0.0d0

      if(nu==1) then
         Ekcentroid = Ekcentroid*factor1
         ekdynpi = ekcentroid
         ekprim = ekcentroid
         ekvir = Ekcentroid
         ekvir_fast = 0.0d0
      else
         Ekcentroid = Ekcentroid*factor1
         ekdynpi = ekdynpi*factor1 + ekcentroid
         ekprim = ekdynpi - ekprim*factor1 !/rnu
         ekvir = Ekcentroid - 0.5d0*(ekvir+ekvir_fast) !/rnu
         ekvir_fast = 0.0d0
      endif

   end subroutine kinetic_pi

!> @brief Sums the PIMD observables over all processes onto rank 0 and
!> derives temperatures, virial pressure, stress and radius of gyration.
!>
!> Collective over MPI_COMM_WORLD; the results are valid on rank 0 only.
!> @param[in] polymer polymer
!> @ingroup nqe
   subroutine reduce_observables_pi(polymer)
      use atoms
      use units
      use mdstuf
      use domdec
      use atmtyp
      use mpi
      use boxes
      use bath, only:prestyp,kelvin
      implicit none
      type(POLYMER_COMM_TYPE), intent(in) :: polymer
      integer ::ierr
      real*8 :: factor2,factor,buffer(13),hbar2beta
      integer,save :: ncomm

      factor2=2.d0/(3*n*gasconst)
      factor=prescon/volbox
      hbar2beta=hbar_planck**2/(boltzmann*kelvin)
      stresspi(:,:)=factor*(2*ekinpi(:,:)-virpi(:,:))

      if(nproctot==1) then
         temppi = factor2 * ekvir
         temppi_cl = factor2 *ekdynpi
         temppi_centroid = factor2*ekcentroid
         dedvpi = (virpi(1,1)+virpi(2,2)+virpi(3,3))/(3.d0*volbox)
         presvir = prescon*( -dedvpi + 2.d0*ekvir&
         &/(3.d0*volbox) )
         gyrpi=sqrt(hbar2beta*gyrpi/real(3*n*polymer%nbeads,8))
         return
      endif

      ncomm=13
      buffer(13)=gyrpi
      buffer(1)=ekdynpi
      buffer(2)=ekcentroid
      buffer(3)=ekprim
      buffer(4)=ekvir
      buffer(5)=epotpi
      buffer(6)=(virpi(1,1)+virpi(2,2)+virpi(3,3))/(3.d0*volbox)
      buffer(7:12)=0.d0
      if (prestyp .ne. 'ISOTROPIC') then
         buffer(7)=stresspi(1,1)
         buffer(8)=stresspi(2,2)
         buffer(9)=stresspi(3,3)
         buffer(10)=0.5*(stresspi(1,2)+stresspi(2,1))
         buffer(11)=0.5*(stresspi(1,3)+stresspi(3,1))
         buffer(12)=0.5*(stresspi(2,3)+stresspi(3,2))
      endif

      if(ranktot==0) then
         call MPI_REDUCE(MPI_IN_PLACE,buffer&
         &,ncomm,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      else
         call MPI_REDUCE(buffer,buffer&
         &,ncomm,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      endif

      if(ranktot==0) then
         ekdynpi=buffer(1)
         ekcentroid=buffer(2)
         ekprim=buffer(3)
         ekvir=buffer(4)
         epotpi=buffer(5)
         dedvpi=buffer(6)
         temppi = factor2 * ekvir
         temppi_cl = factor2 *ekdynpi
         temppi_centroid = factor2*ekcentroid
         presvir = prescon*( -dedvpi + 2.d0*ekvir&
         &/(3.d0*volbox) )
         gyrpi=sqrt(hbar2beta*buffer(13)/real(3*n*polymer%nbeads,8))
         if(prestyp .ne. 'ISOTROPIC') then
            stresspi(1,1)=buffer(7)
            stresspi(2,2)=buffer(8)
            stresspi(3,3)=buffer(9)
            stresspi(1,2)=buffer(10)
            stresspi(1,3)=buffer(11)
            stresspi(2,3)=buffer(12)
            stresspi(2,1)=buffer(10)
            stresspi(3,1)=buffer(11)
            stresspi(3,2)=buffer(12)
         endif
      endif

   end subroutine reduce_observables_pi

!> @brief Sets the PIMD observables to zero.
!> @param[in] init unused
!> @ingroup nqe
   subroutine reset_observables(init)
      implicit none
      logical, intent(in) :: init
      epotpi_loc = 0
      eksumpi_loc = 0
      ekinpi_loc = 0
      eintrapi_loc = 0
      einterpi_loc = 0
      temppi = 0
      temppi_cl = 0
      temppi_centroid = 0
      eintrapi = 0
      einterpi = 0
      epotpi = 0
      dedvintrapi = 0
      dedvinterpi = 0
      dedvpi = 0
      Ekcentroid = 0
      ekdynpi = 0
      ekvir = 0
      ekvir_fast = 0
      ekprim = 0
      presvir = 0
      virpi(:,:) = 0
      ekinpi(:,:) = 0
      ekinpi_fast(:,:) = 0
      stresspi(:,:) = 0
      dippi(:) = 0
      dipindpi(:) = 0
      gyrpi = 0

   end subroutine reset_observables

!> @brief Reads the path integral keywords (NBEADS, NBEADS_CTR, SAVE_BEADS,
!> POLAR_CENTROID, CENTROID_LONGRANGE, LAMBDA_TRPMD, ...) and sets
!> contract and centroid_recip.
!> @ingroup nqe
   subroutine read_bead_config()
      use keys
      use domdec
      implicit none
      character*20  :: keyword
      character*240 :: record
      character*240 :: string
      integer :: next,i,ios

!
!     check for keywords containing any altered parameters
!
      nbeads = 1
      nbeads_ctr = 0
      pi_start_isobaric=-1.
      centroid_longrange=.FALSE.
      polar_allbeads=.TRUE.
      PITIMER=.FALSE.
      cay_correction=.FALSE.
      save_beads="ALL"
      add_buffer_pi=.FALSE.
      lambda_trpmd=1.0d0
      default_lambda_trpmd=.TRUE.

      do i = 1, nkey
         ios = 0
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)

         select case (trim(keyword))
          case ('NBEADS')
            read (string,*,iostat=ios) nbeads
          case ('NBEADS_CTR')
            read (string,*,iostat=ios) nbeads_ctr
          case ('PI_COMM_REPORT')
            pi_comm_report=.TRUE.
          case ('SAVE_BEADS')
            call getword (record,save_beads,next)
            call upcase (save_beads)
          case ('PITIMER')
            PITIMER=.TRUE.
          case ('PI_START_ISOBARIC')
            read (string,*,iostat=ios) pi_start_isobaric
          case ('POLAR_CENTROID')
            polar_allbeads = .FALSE.
          case ('CENTROID_LONGRANGE')
            centroid_longrange = .TRUE.
          case ('CAY_CORR')
            cay_correction = .TRUE.
          case ('ADD_BUFFER_PI')
            add_buffer_pi=.TRUE.
          case ('LAMBDA_TRPMD')
            read (string,*,iostat=ios) lambda_trpmd
            default_lambda_trpmd=.FALSE.
         end select

         if (ios /= 0) then
            write(*,*) "Warning: keyword ",trim(keyword)&
            &," not correctly read!"
         endif
      end do


      if(nbeads_ctr>nbeads) then
         write(0,*) "INPUT ERROR: nbeads_ctr must be lower than nbeads"
         call fatal
      endif

      contract = nbeads_ctr > 0 .AND. nbeads_ctr<nbeads
      centroid_recip=(contract.and.nbeads_ctr==1)&
      &.OR. centroid_longrange

      if(.not. contract) nbeads_ctr = 0

   end subroutine read_bead_config


end module
