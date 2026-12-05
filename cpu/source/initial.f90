!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine initial  --  initial values and program setup  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file initial.f90
!> @brief Initial values, program setup and MPI communicators.
!
!> @brief Sets up original values for some parameters and variables that
!> might not otherwise get initialized.
!>
!> Reads the command line (command), gets the size and rank of
!> comm_universe (MPI_COMM_WORLD unless set by the caller), prints the
!> copyright notice on rank 0, sets the machine precision constants,
!> zeroes the counters, flags, optimization parameters and timers, and
!> sets the atomic symbols (initatom) and residue names (initres).
!> @ingroup setup
subroutine initial
   use atoms
   use bath
   use beads, only: nbeads,nbeads_ctr
   use bound
   use cell
   use deriv
   use domdec
   use files
   use inform
   use iounit
   use keys
   use linmin
   use minima
   use neigh
   use output
   use params
   use precis
   use replicas
   use timestat
   use mpi
   implicit none
!$ integer omp_get_num_procs
   integer ierr
   real*8 precise
!
!     replicas
!
   nreps = 0
!
!     cores, thread count and options for OpenMP
!
   nbeads = 1
   nbeads_ctr = 0
   nproc = 1
   nthread = 1
!     call omp_set_num_threads (nthread)
   nrec = 0
!
!     default unit numbers for input and output
!
   input = 5
   iout = 6
!
!     command line arguments to the program
!
   call command
!
!     Number of MPI processes and rank of the current MPI process
!
   if (.not.comm_universe_set) comm_universe = MPI_COMM_WORLD
   call MPI_COMM_SIZE(comm_universe,nproctot,ierr)
   call MPI_COMM_RANK(comm_universe,ranktot,ierr)
!
!     Display copyright notice and license number
   if (ranktot.eq.0) call promo

!
!     values of machine precision constants
!
   tiny = precise (1)
   small = precise (2)
   huge = precise (3)
!
!     number of lines in the keyfile
!
   nkey = 0
!
!     number of lines in the parameter file
!
   nprm = 0
!
!     number of atoms in the system
!
   n = 0
!
!     number of molecules in the system
!
!      nmol = 0
!c
!c     number of unit cell replicates
!c
!      ncell = 0
!
!
!     number of mutated atoms in the system
!
   nprior = 0
!
!     flags for information levels within the program
!
   silent = .false.
   verbose = .false.
   debug = .false.
   abort = .false.
!
!     flags for periodic boundaries
!
   use_bounds = .false.
!      use_replica = .false.
   use_polymer = .false.
!
!     flags for temperature and pressure baths
!
   isothermal = .false.
   isobaric = .false.
!
!     type of coordinates file
!
   coordtype = 'NONE'
!
!     atomic symbols for elements
!
   call initatom
!
!     names of biopolymer residue types
!
   call initres
!
!     default parameters used by optimizations
!
   fctmin = 0.0d0
   maxiter = 0
   nextiter = 0
   iprint = -1
   iwrite = -1
   stpmax = 0.0d0
!
!     initialize timer values
!
   timestep = 0d0
   timeinte = 0.0d0
   timereneig = 0.0d0
   timecommpos = 0.0d0
   timeparam = 0.0d0
   timenl = 0d0
   timegrad = 0.0d0
   timered = 0.0d0
   timetp = 0.0d0
   timecommforces = 0.0d0
   timebonded = 0d0
   timevdw = 0d0
   timeelec = 0d0
   timepolar = 0d0
   timecleargrad = 0d0
   timereal = 0d0
   timerec = 0d0
   timecommforcesrec = 0d0
   timecommforcesreal = 0d0
   timegrid = 0d0
   timefft = 0d0
   timescalar = 0d0
   timegrid2 = 0d0
   timerecreccomm = 0d0
   dotstgrad = .false.
   return
end
!
!> @brief Sets the number nproc of MPI processes per spatial communicator,
!> for standard, multiple replica or PIMD runs.
!>
!> With classical replicas nproc is nproctot/nreps, with PIMD
!> nproctot divided by the number of beads computed in parallel (one with
!> centroid_recip, nbeads_ctr with contraction, else nbeads), or 1 if
!> there are fewer processes than beads; otherwise nproc is nproctot.
!> Stops on inconsistent numbers of replicas, beads and processes, or if
!> PIMD and classical replicas are both requested.
!> @ingroup parallel
subroutine set_nproc()
   use domdec
   use iounit
   use replicas
   use mpi
   use beads
   implicit none
   integer ierr,nbeads_para

   if (path_integral_md .AND. use_reps) then
      if (ranktot.eq.0) then
         write(iout,*) 'Error: PIMD and classical replicas&
         &     cannot be used together'
      end if
      call MPI_BARRIER(comm_universe,ierr)
      call fatal
   end if

   if (use_reps) then
      ! check consistency of replica numbers for classical replicas
      ! and define nproc
      if(nreps<=0) then
         if (ranktot.eq.0) then
            write(iout,*) 'Error: number of replicas should be > 0'
         end if
         call MPI_BARRIER(comm_universe,ierr)
         call fatal
      endif
      if (nproctot.lt.nreps) then
         nproc = 1
         if (ranktot.eq.0) then
            write(iout,*) 'each process should deal with max 1 replica'
         end if
         call MPI_BARRIER(comm_universe,ierr)
         call fatal
      else if (mod(nproctot,nreps).ne.0) then
         if (ranktot.eq.0) then
            write(iout,*) 'Error: inconsistent number&
            &     of process for parallelism'
            write(iout,*) 'the total number of processors&
            &      should be lower&
            &     or a multiple of nreps'
            call fatal
         end if
      else
         nproc = nproctot/nreps
      end if
      if (ranktot==0) then
         write(iout,*) 'Using multiple replicas, nreps = ',nreps
      endif

   elseif(path_integral_md) then
      ! check consistency of replica numbers for PIMD
      if(centroid_recip) then
         nbeads_para = 1
      elseif(contract .and. nbeads_ctr>1) then
         nbeads_para = nbeads_ctr
      else
         nbeads_para = nbeads
      endif
      if(nbeads_para<=0) then
         if (ranktot.eq.0) then
            write(iout,*) 'Error: number of beads should be > 0'
         end if
         call MPI_BARRIER(comm_universe,ierr)
         call fatal
      endif


      if (nproctot.lt.nbeads_para) then
         nproc = 1
      else if (mod(nproctot,nbeads_para).ne.0) then
         if (ranktot.eq.0) then
            write(iout,*) 'Error: inconsistent number&
            &     of process for parallelism'
            write(iout,*) 'the total number of processors&
            &      should be lower&
            &     or a multiple of nbeads'
            call fatal
         end if
      else
         nproc = nproctot/nbeads_para
      end if

   else ! standard parallelization (no replicas)
      nproc = nproctot
   end if

end subroutine set_nproc

!> @brief Sets up the MPI communicators of the run.
!>
!> Calls set_nproc, then splits comm_universe into the spatial
!> communicators COMM_TINKER (of size nproc, rank rank, one per replica or
!> bead group), the shared-memory node communicator hostcomm, and either
!> the polymer communicator COMM_POLYMER (PIMD) or the communicator
!> COMM_ROOT2ROOT of the ranks 0 of COMM_TINKER. Collective over
!> comm_universe.
!> @ingroup parallel
subroutine initmpi
   use domdec
   use inform
   use mpi
   use replicas
   use beads
   use potent
   implicit none
   integer ierr
   integer ncomm,color

   call set_nproc()

   ! compute rank for spatial communicator
   rank_reploc = int(ranktot/nproc)
   ncomm = int(nproctot/nproc)
   if ((ncomm-nproc*nproctot).gt.0) ncomm = ncomm+1

   ! split MPI_COMM_WORLD into spatial communicator COMM_TINKER
   CALL MPI_Comm_split(comm_universe,rank_reploc,&
   &ranktot,COMM_TINKER,ierr)
   call MPI_COMM_SIZE(COMM_TINKER,nproc,ierr)
   call MPI_COMM_RANK(COMM_TINKER,rank,ierr)

   call initDebugEnv

   CALL MPI_Comm_split_type(COMM_TINKER, MPI_COMM_TYPE_SHARED, 0,&
   &MPI_INFO_NULL, hostcomm,ierr)
   CALL MPI_Comm_rank(hostcomm,hostrank,ierr)

   !!! replica-specific communicators
   COMM_ROOT2ROOT = MPI_COMM_NULL
   if(path_integral_md) then
      ! create polymer communicator
      CALL MPI_Comm_split(comm_universe,rank,&
      &ranktot,COMM_POLYMER,ierr)
      call MPI_COMM_SIZE(COMM_POLYMER,nproc_polymer,ierr)
      call MPI_COMM_RANK(COMM_POLYMER,rank_polymer,ierr)

   else
      ! create inter root communicator
      color = 1
      if (rank.eq.0) color = 0
      call MPI_Comm_split(comm_universe,color,ranktot,COMM_ROOT2ROOT,&
      &ierr)

   endif

end
