!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine mdinit  --  initialize a dynamics trajectory  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file mdinit.f90
!> @brief Initialization of a molecular dynamics trajectory and checks of the dynamics options.
!
!> @brief Initializes the velocities and accelerations for a molecular
!> dynamics trajectory, including restarts.
!>
!> Sets the default dynamics parameters, reads the dynamics keywords
!> (integrator, thermostat, barostat, PLUMED, lambda dynamics, RESPA time
!> steps...), checks their compatibility, sets the number of degrees of
!> freedom (nfree), performs the first domain decomposition and neighbor
!> lists, then either reads the velocities and accelerations from a .dyn
!> restart file or draws Maxwell-Boltzmann velocities at the target
!> temperature (kelvin) and computes the accelerations from the gradient
!> (split into fast/intermediate/slow parts for the RESPA integrators).
!> Also counts the prior coordinate archives (nprior) and initializes the
!> Langevin piston, IR spectra, QTB and replicas when requested (with
!> PIMD, mdinitbead initializes the QTB). Collective over the MPI processes.
!> @ingroup dynamics
subroutine mdinit
   use atmtyp
   use atoms
   use bath
   use beads, only: path_integral_md
   use bound
   use couple
   use cutoff
   use deriv
   use domdec
   use files
   use group
   use keys
   use freeze
   use inform
   use iounit
   use langevin
   use mdstuf
   use molcul
   use moldyn
   use mpole
   use neigh
   use polpot
   use qtb
   use potent
   use units
   use uprior
   use usage
   use virial
   use replicas
   use pyoverride, only: apply_python_overrides, apply_python_respa_overrides,&
   &py_tinker_started, py_error, py_md_rejected
#ifdef PLUMED
   use plumed
#endif
   use mpi
   use math, only:pi
   use spectra
   use wrapgroups, only: wrap_join_keyword
   implicit none
   integer i,j,idyn,iglob,ierr
   integer next
   integer lext,freeunit,ios
   real*8 e
   real*8 speed
   real*8 normal
   real*8 vec(3)
   real*8, allocatable :: derivs(:,:)
   real*8 eps
   logical exist,langevin_int
   character*240 mdmsg
   character*7 ext
   character*20 keyword
   character*20 text
   character*240 dynfile
   character*240 record
   character*240 string
   interface
      !> @brief Interface of the maxwell function (speed drawn from a
      !> Maxwell-Boltzmann distribution).
      !> @param[in] mass atomic mass (g/mol)
      !> @param[in] temper temperature (K)
      !> @return speed in Angstrom/ps
      !> @ingroup dynamics
      function maxwell (mass,temper)
         real*8 maxwell
         real*8 mass
         real*8 temper
      end function
   end interface
!
   if (deb_Path) write(iout,*), 'mdinit '
!
!
!     set default parameters for the dynamics trajectory
!
   integrate = 'VERLET'
   mts = .false.
   bmnmix = 8
   nfree = 0
   dorest = .true.
   irest = 0
   velsave = .false.
   frcsave = .false.
   uindsave = .false.
   use_pred = .true.
   polpred = 'ASPC'
!
!     output frequencies are -1 until set by the caller (dynamic, pimd or python)
!
   if (iprint.eq.-1) iprint = 100
   if (iwrite.eq.-1) iwrite = 1000
!
!     steps between neighbor list updates (NLUPDATE overrides it): the
!     time for the list buffer to be crossed at 1/0.015 A/ps, or 1/0.02
!     A/ps with a thermostat or barostat (30 steps of 1 fs for the
!     default 2 A buffer in NVE)
!
   if (isothermal .or. isobaric) then
      ineigup = max(1,int(lbuffer*0.02d0/dt+1d-3))
   else
      ineigup = max(1,int(lbuffer*0.015d0/dt+1d-3))
   end if
!
!     set default values for temperature and pressure control
!
   if(path_integral_md) then
      barostat = 'LANGEVIN'
      thermostat = 'LANGEVIN'
   else
      barostat   = 'BUSSI'
      thermostat = 'BUSSI'
   endif
   tautemp = 0.2d0
   collide = 0.1d0
   prestyp = 'ISOTROPIC'
   taupres = 2.0d0
   compress = 0.000046d0
   voltrial = 20
   volmove = 100.0d0
   volscale = 'ATOMIC'
   gamma = 1.0d0
   gammapiston = 20.0d0
   masspiston=100000.d0
   virsave = 0d0

   ! spectra parameters
   omegacut = 15000.d0/cm1 !0.45*pi/dt
   Tseg = 1
   ir=.false.
   full_dipole=.TRUE.
   deconvolute_IR = .FALSE.
   niter_deconvolution = 20
   startsavespec=25

   qtb_thermostat=.false.
   adaptive_qtb=.false.
   piqtb=.false.
!
!     set default values for lambda dynamic
!
   use_lambdadyn = .false.
   use_OSRW = .false.
!
!     set default for pbc unwrapping
!
   pbcunwrap = .false.
!
!     allocate array of positions to be printed
!
   if (allocated(xwrite)) deallocate (xwrite)
   allocate (xwrite(n))
   xwrite = 0d0
   if (allocated(ywrite)) deallocate (ywrite)
   allocate (ywrite(n))
   ywrite = 0d0
   if (allocated(zwrite)) deallocate (zwrite)
   allocate (zwrite(n))
   zwrite = 0d0
!
!
!     check for keywords containing any altered parameters (mdmsg: the
!     first refused one, reported with the refused combinations below)
!
   mdmsg = ' '
   do i = 1, nkey
      ios = 0
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)

      select case(trim(keyword))
       case ('INTEGRATOR')
         call getword (record,integrate,next)
         call upcase (integrate)
         if (integrate.eq.' ' .and. mdmsg.eq.' ')&
         &mdmsg = 'The INTEGRATOR Keyword Needs a Name'
       case('BEEMAN-MIXING')
         read (string,*,iostat=ios)  bmnmix
       case ('REMOVE-INERTIA')
         read (string,*,iostat=ios)  irest
       case ('SAVE-VELOCITY')
         velsave = .true.
       case ('SAVE-FORCE')
         frcsave = .true.
       case ('SAVE-INDUCED')
         uindsave = .true.
       case ('POLAR-PREDICT')
         use_pred = .true.
         call getword (record,polpred,next)
         call upcase (polpred)
         if (polpred .eq. '    ') polpred = 'ASPC'
         if (polpred .eq. 'NONE') use_pred = .false.
       case ('THERMOSTAT')
         call getword (record,thermostat,next)
         call upcase (thermostat)
         if (thermostat.eq.' ' .and. mdmsg.eq.' ')&
         &mdmsg = 'The THERMOSTAT Keyword Needs a Name'
       case ('TAU-TEMPERATURE')
         read (string,*,iostat=ios)  tautemp
       case ('COLLISION')
         read (string,*,iostat=ios)  collide
       case ('BAROSTAT')
         call getword (record,barostat,next)
         call upcase (barostat)
         if (barostat.eq.' ' .and. mdmsg.eq.' ')&
         &mdmsg = 'The BAROSTAT Keyword Needs a Name'
       case ('PRESSURE')
         call getword (record,text,next)
         call upcase (text)
         if (text(1:3) .eq. 'ISO') then
            prestyp = 'ISOTROPIC'
         else if (text(1:4) .eq. 'SEMI') then
            prestyp = 'SEMIISO'
         else if (text(1:5) .eq. 'ANISO') then
            prestyp = 'ANISO'
         else if (mdmsg .eq. ' ') then
            mdmsg = 'Unknown Pressure Control '//trim(text)//&
            &' (ISOTROPIC, SEMIISO or ANISO)'
         end if
       case ('ANISO-PRESSURE')
         if (mdmsg .eq. ' ')  mdmsg = 'The ANISO-PRESSURE Keyword'//&
         &' was Replaced by PRESSURE ANISO'
       case ('FREEZE-A-AXIS','FREEZE-B-AXIS','FREEZE-C-AXIS')
         if (mdmsg .eq. ' ')  mdmsg = 'The '//trim(keyword)//&
         &' Keyword was Removed: use PRESSURE SEMIISO (x and y'//&
         &' coupled, z alone) or PRESSURE ANISO'
       case ('TAU-PRESSURE')
         read (string,*,iostat=ios)  taupres
       case ('COMPRESS')
         read (string,*,iostat=ios)  compress
       case ('VOLUME-TRIAL')
         read (string,*,iostat=ios)  voltrial
       case ('VOLUME-MOVE')
         read (string,*,iostat=ios)  volmove
       case ('VOLUME-SCALE')
         call getword (record,volscale,next)
         call upcase (volscale)
         if (volscale.ne.'MOLECULAR' .and. volscale.ne.'ATOMIC') then
            write (iout,'(/," MDINIT  --  Unknown VOLUME-SCALE ",a,&
            &"; use MOLECULAR or ATOMIC")') trim(volscale)
            call fatal
         end if
       case ('PRINTOUT')
         read (string,*,iostat=ios)  iprint
       case ('PBCUNWRAP')
         pbcunwrap = .true.
       case ('NLUPDATE')
         read (string,*,iostat=ios) ineigup
       case ('FRICTION')
         read (string,*,iostat=ios) gamma
       case ('OMEGACUT')
         read (string,*,iostat=ios) omegacut
         omegacut = omegacut/cm1
       case ('TSEG')
         read (string,*,iostat=ios) TSEG
       case ('FRICTIONPISTON')
         read (string,*,iostat=ios) gammapiston
       case ('MASSPISTON')
         read (string,*,iostat=ios) masspiston
       case ('VIRNUM')
         virnum=.true.
         if(ranktot.eq.0) then
            write(*,'(a)') ' MDINIT  --  VIRNUM Has No Effect, the'&
            &//' Pressure Comes from the Virial'
         endif
       case ('KIN_PRES_AVG')
         kin_instant=.false.
         if(ranktot.eq.0) then
            write(*,'(a)') ' MDINIT  --  KIN_PRES_AVG Has No Effect, the'&
            &//' Pressure Uses the Instantaneous Kinetic Energy'
         endif
       case ('STARTSAVESPEC')
         read (string,*,iostat=ios) startsavespec
       case ('IR_SPECTRA')
         ir = .true.
       case ('IR_LINEAR_DIPOLE')
         full_dipole = .false.
       case ('IR_DECONVOLUTION')
         deconvolute_IR = .true.
       case ('NITER_DECONV')
         read (string,*,iostat=ios) niter_deconvolution
       case ('LAMBDADYN')
         use_lambdadyn = .true.
       case ('OSRW')
!
!     orthogonal space random walk needs the derivatives of the forces with
!     respect to lambda (dxdelambdae, dxdelambdav) and d2E/dlambda2, which
!     are not computed
!
         if (ranktot.eq.0) write(iout,'(/," MDINIT  --  OSRW is not ",&
         &"implemented in this version (use LAMBDADYN)")')
         call fatal
       case ('WRAP-TOGETHER')
         call wrap_join_keyword(string)
#ifdef PLUMED
!
! initialise PLUMED
!
       case ('PLUMED')
!
!          PIMD switches PLUMED off in all its force evaluations
!          (utilbaoabpi), so it would silently do nothing
!
         if (path_integral_md) then
            if (ranktot.eq.0) write(iout,'(/,a)') ' MDINIT  --  PLUMED is not'//&
               &' supported with PIMD (pimd): remove the PLUMED keyword'
            call fatal
         end if
         lplumed = .true.
         allocate(pl_force(3,n))
         allocate(pl_pos  (3,n))
         allocate(pl_mass (  n))
         allocate(pl_glob (  n))
         call getword (record,pl_input,next)
         call getword (record,pl_output,next)
!          if (rank.eq.0) then
!            write(0,*)"  CREATING PLUMED FROM THE PROGRAM"
!          endif
!
!          conversion factors to go from TINKER units to PLUMED
         energyUnits = 4.184d0 ! kcal/mol -> kJ/mol
         lengthUnits = 0.1d0 ! angstrom -> nm
         timeUnits = 1.0d0 ! dt is in ps, PLUMED's time unit
         call plumed_f_gcreate()
         call plumed_f_gcmd("setRealPrecision"//char(0),8)
         call plumed_f_gcmd("setMPIFComm"//char(0),COMM_TINKER)
!
!          multiple replicas: PLUMED exchanges between the ranks 0 of the
!          replicas (intercomm, the communicator of the multiple walkers and
!          of @replicas:), the other ranks follow theirs (intracomm); GREX
!          init numbers the output files of each replica (.0, .1, ...)
!
         if (use_reps) then
           if (rank.eq.0) call plumed_f_gcmd("GREX setMPIFIntercomm"//&
           &char(0),COMM_ROOT2ROOT)
           call plumed_f_gcmd("GREX setMPIFIntracomm"//char(0),&
           &COMM_TINKER)
           call plumed_f_gcmd("GREX init"//char(0),0)
         end if
         call plumed_f_gcmd("setMDEnergyUnits"//char(0),energyUnits)
         call plumed_f_gcmd("setMDLengthUnits"//char(0),lengthUnits)
         call plumed_f_gcmd("setMDTimeUnits"//char(0),timeUnits)
         call plumed_f_gcmd("setPlumedDat"//char(0),trim(pl_input)//&
         &char(0))
!
!          GREX init numbers the files that PLUMED opens, not its log:
!          that of replica i is named <log>.i
!
         if (use_reps) then
           write (string,'(i0)') rank_reploc
           pl_output = trim(pl_output)//'.'//trim(string)
         end if
         call plumed_f_gcmd("setLogFile"//char(0),trim(pl_output)//&
         &char(0))
         call plumed_f_gcmd("setNatoms"//char(0),n)
         call plumed_f_gcmd("setMDEngine"//char(0),"TinkerHP");
         call plumed_f_gcmd("setTimestep"//char(0),dt);
         call plumed_f_gcmd("init"//char(0),0);
!
!          only accepted after init; PLUMED keeps the address of pl_stop
         pl_stop = 0
         pl_stop_step = 0
         call plumed_f_gcmd("setStopFlag"//char(0),pl_stop)
         pl_stop_registered = .true.
!
! end PLUMED initialisation
!
#endif
      end select

      if (ios /= 0) then
         write(*,*) "Warning: keyword ",trim(keyword)&
         &," not correctly read!"
      endif
   end do
!
!     settings chosen explicitly from python take precedence over the keyfile
!
   call apply_python_overrides
!
!     pbcwrapindex initialization
!
   if (allocated (pbcwrapindex)) deallocate (pbcwrapindex)
   allocate (pbcwrapindex(3,n))
   pbcwrapindex = 0
!
!     lambda dynamic initialization
!
   if ((use_lambdadyn).or.(use_osrw)) then
!
!     lambda-dynamics not compatible with pmecore
!
      if (use_pmecore) then
         if (ranktot.eq.0) then
            write(iout,*) 'Lambda-dynamics not compatible with',&
            &'separate cores for PME'
         end if
         call MPI_BARRIER(comm_universe,ierr)
         call fatal
      end if
      if (path_integral_md) then
         call def_lambdadyn_init(ranktot)
      else
         call def_lambdadyn_init(rank)
      endif
   end if

!
!     enforce the use of monte-carlo barostat with the TCG family of solvers
!
   if ((isobaric).and.(polalg.eq.3)) then
      barostat = 'MONTECARLO'
      if (ranktot.eq.0) write(iout,*)'enforcing the use of Monte ',&
      &'Carlo Barostat with TCG'
   end if
!
!     default time steps for respa and respa1 integrators
!
   if ((integrate.eq.'RESPA').or.(integrate.eq.'BAOABRESPA')) then
      eps =  0.00000001d0
      dshort = 0.00025
      mts = .true.
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
   &then
      dinter = 0.002
      dshort = 0.00025
      mts = .true.
   end if
!
!     keywords fr respa and respa1 integrators
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:7) .eq. 'DSHORT ') then
         read (string,*,err=20,end=20) dshort
      else if (keyword(1:7) .eq. 'DINTER ') then
         read (string,*,err=20,end=20) dinter
      end if
20    continue
   end do
   call apply_python_respa_overrides
!
!     convert the respa timesteps (ps) into numbers of inner steps
!
   call respa_ratios
!
!     make sure all atoms or groups have a nonzero mass
!
   do i = 1, n
      if (use(i) .and. mass(i).le.0.0d0) then
         mass(i) = 1.0d0
         totmass = totmass + 1.0d0
         write (iout,30)  i
30       format (/,' MDINIT  --  Warning, Mass of Atom',i6,&
         &' Set to 1.0 for Dynamics')
      end if
   end do
!
   if (thermostat .eq. 'ANDERSEN') then
!     enforce use of velocity Verlet with Andersen thermostat
      if (integrate .eq. 'BEEMAN')  integrate = 'VERLET'
   elseif(thermostat.eq.'QTB') then
      qtb_thermostat=.TRUE.
      adaptive_qtb=.FALSE.
   elseif(thermostat.eq.'ADQTB') then
      qtb_thermostat=.TRUE.
      adaptive_qtb=.TRUE.
   elseif(path_integral_md) then
      thermostat='LANGEVIN'
   end if
!
!     check for use of Monte Carlo barostat with constraints
!
   if (barostat.eq.'MONTECARLO' .and. volscale.eq.'ATOMIC') then
      if (use_rattle) then
         write (iout,40)
40       format (/,' MDINIT  --  Atom-based Monte Carlo',&
         &' Barostat Incompatible with RATTLE')
         call fatal
      end if
   end if
!
!     Andersen collisions of single atoms would break the constraints
!
   if (isothermal .and. thermostat.eq.'ANDERSEN' .and. use_rattle) then
      if (ranktot.eq.0)  write (iout,45)
45    format (/,' MDINIT  --  Andersen Thermostat Incompatible',&
      &' with RATTLE')
      call fatal
   end if

!
!     nblist initialization for respa-n integrators
!
   if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
   &then
      use_shortmlist = use_mlist
      use_shortclist = use_clist
      use_shortvlist = use_vlist
      use_shortdlist = use_dlist
   end if

!
!     initialization for Langevin dynamics
!
   if ((integrate.eq.'BAOAB').or.&
   &(integrate.eq.'BAOABRESPA').or.(integrate.eq.'BAOABRESPA1'))&
   &then
      if (.not.(isothermal)) then
         if (ranktot.eq.0) then
            write(*,*) 'Langevin integrators only available with NVT',&
            &' or NPT ensembles'
         end if
         call MPI_BARRIER(comm_universe,ierr)
         call fatal
      end if
      if(.not.qtb_thermostat) then
         thermostat = 'LANGEVIN'
         if (allocated(Rn)) deallocate (Rn)
         allocate (Rn(3,nloc))
         do i = 1, nloc
            do j = 1, 3
               Rn(j,i) = normal()
            end do
         end do
      endif
   end if

!
!     the semi-isotropic and anisotropic pressure controls exist for the
!     Berendsen and Langevin piston barostats
!
   if (mdmsg.eq.' ' .and. isobaric .and. prestyp.ne.'ISOTROPIC' .and.&
   &barostat.eq.'MONTECARLO') then
      mdmsg = 'PRESSURE '//trim(prestyp)//' Unavailable with the'//&
      &' Monte Carlo Barostat (BERENDSEN, BUSSI or LANGEVIN;'//&
      &' TCG enforces MONTECARLO)'
   end if
!
!     each thermostat and barostat exists in some integrators only (temper,
!     pressure and pressure2 skip the other names): stop instead of running
!     another ensemble silently (pimd checks its own options). From Python,
!     the error is returned by initialize (py_md_rejected) instead
!
   if (mdmsg.eq.' ' .and. .not.path_integral_md) then
      langevin_int = (integrate.eq.'BAOAB').or.&
      &(integrate.eq.'BAOABRESPA').or.(integrate.eq.'BAOABRESPA1')
      if (.not.(langevin_int.or.(integrate.eq.'VERLET').or.&
      &(integrate.eq.'BEEMAN').or.(integrate.eq.'RESPA').or.&
      &(integrate.eq.'RESPA1'))) then
         mdmsg = 'Unknown Integrator '//trim(integrate)//' (VERLET,'//&
         &' BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA or BAOABRESPA1)'
      else if (isothermal .and. .not.langevin_int .and.&
      &.not.qtb_thermostat .and. thermostat.ne.'BERENDSEN' .and.&
      &thermostat.ne.'BUSSI' .and. thermostat.ne.'ANDERSEN' .and.&
      &thermostat.ne.'NONE') then
         mdmsg = 'Thermostat '//trim(thermostat)//' Unavailable with'//&
         &' the '//trim(integrate)//' Integrator (BERENDSEN, BUSSI or'//&
         &' ANDERSEN; LANGEVIN needs the BAOAB, BAOABRESPA or'//&
         &' BAOABRESPA1 integrator)'
      else if (isobaric .and. barostat.ne.'BERENDSEN' .and.&
      &barostat.ne.'BUSSI' .and. barostat.ne.'MONTECARLO' .and.&
      &barostat.ne.'LANGEVIN' .and. barostat.ne.'NONE') then
         mdmsg = 'Unknown Barostat '//trim(barostat)//' (BERENDSEN,'//&
         &' BUSSI, MONTECARLO or LANGEVIN)'
      else if (isobaric .and. barostat.eq.'LANGEVIN' .and.&
      &(integrate.ne.'BAOAB') .and. (integrate.ne.'BAOABRESPA')) then
         mdmsg = 'Langevin Piston Barostat Unavailable with the '//&
         &trim(integrate)//' Integrator (BAOAB or BAOABRESPA)'
      end if
   end if
   if (mdmsg .ne. ' ') then
      if (py_tinker_started) then
         call py_error('initialize: '//trim(mdmsg))
         py_md_rejected = .true.
         return
      end if
      if (ranktot.eq.0)  write (iout,46)  trim(mdmsg)
46    format (/,' MDINIT  --  ',a)
      call fatal_all
   end if
!
!     decide whether to remove center of mass motion
!
   if (irest .eq. 0)  dorest = .false.
   if (nuse .ne. n)  dorest = .false.
   if (isothermal .and. thermostat.eq.'ANDERSEN')  dorest = .false.
   if (qtb_thermostat) dorest = .false.
!
!     set the number of degrees of freedom for the system; a thermostat
!     that scales all the velocities keeps the total momentum, so the
!     center of mass motion is not thermalized even when it is not removed
!     (Andersen, Langevin and the quantum thermal bath thermalize it)
!
   nfree = 3 * nuse
   if (dorest .or. (isothermal .and. thermostat.ne.'ANDERSEN'&
   &.and. thermostat.ne.'LANGEVIN' .and. .not.qtb_thermostat)) then
      if (use_bounds) then
         nfree = nfree - 3
      else
         nfree = nfree - 6
      end if
   end if
   if (use_rattle) then
      nfree = nfree - nrat
   end if
!
!     check for a nonzero number of degrees of freedom
!
   if (nfree .lt. 0)  nfree = 0

   if (debug) then
      write (iout,50)  nfree
50    format (/,' Number of Degrees of Freedom for Dynamics :',i10)
   end if
   if (nfree .eq. 0) then
      write (iout,60)
60    format (/,' MDINIT  --  No Degrees of Freedom for Dynamics')
      call fatal
   end if

!   if (tinkerdebug.gt.0.and.rank.eq.0) call info_dyn
   if (ranktot.eq.0) call info_dyn
!
!     Info Unwraping
!
   if (verbose.and.ranktot.eq.0.and.pbcunwrap) then
26    format(" --- Tinker-HP: Unwrapped Sampling Enabled ")
      write(*,26)
   end if
!
!     try to restart using prior velocities and accelerations
!     (readdyn also restores the state of a Langevin piston)
!
   piston_restart = .false.
   dynfile = filename(1:leng)//'.dyn'
   call version (dynfile,'old')
   inquire (file=dynfile,exist=exist)
   if(.not. exist) then
33    format (/," Tinker-HP find No Restart file for ",A," system",/,&
      &6x,"--- Initiate dynamic from begining ---",/)
      if (verbose.and.ranktot.eq.0) write(*,33) filename(1:leng)
   endif

   if (exist) then
32    format(/," --- Tinker-HP: loading restart file for ",A,&
      &" system --- ")
      if (verbose.and.rank.eq.0) then
         write(*,32) filename(1:leng)
      end if
      idyn = freeunit ()
      open (unit=idyn,file=dynfile,status='old')
      rewind (unit=idyn)
      call readdyn (idyn)
      close (unit=idyn)
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.true.)
      call mechanic_init_para
      call allocstep
      call nblist(0)
!
!     the starting state satisfies the constraints (a no-op for a state
!     saved by a run with them)
!
      if (use_rattle)  call rattle_positions
      if (use_rattle)  call rattle2_novir (dt)
!
!     the fastest accelerations of RESPA1 are not in the restart file:
!     they are those of the fast forces at the saved positions
!
      if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
      &call respa1_fast_accel
!
!     set velocities and fast/slow accelerations for RESPA method
!
   else if ((integrate.eq.'RESPA').or.&
   &(integrate.eq.'BAOABRESPA'))&
   &then
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanic_init_para
      call nblist(0)
      if (use_rattle)  call rattle_positions
      allocate (derivs(3,nbloc))
      derivs = 0d0
      call allocsteprespa(.false.)
      call gradslow (e,derivs)
      call commforcesrespa(derivs,.false.)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            speed = maxwell (mass(iglob),kelvin)
            call ranvec (vec)
            do j = 1, 3
               v(j,iglob) = speed * vec(j)
               a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
            end do
         else
            do j = 1, 3
               v(j,iglob) = 0.0d0
               a(j,iglob) = 0.0d0
               aalt(j,iglob) = 0.0d0
            end do
         end if
      end do
      derivs = 0d0
      call allocsteprespa(.true.)
      call gradfast (e,derivs)
      call commforcesrespa(derivs,.true.)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               aalt(j,iglob) = -convert *&
               &derivs(j,i) / mass(iglob)
            end do
         else
            do j = 1, 3
               v(j,iglob) = 0.0d0
               a(j,iglob) = 0.0d0
               aalt(j,iglob) = 0.0d0
            end do
         end if
      end do
      deallocate (derivs)
      if (use_rattle)  call rattle2_novir (dt)
      if (nuse .eq. n)  call mdrest (0)
!
!     set velocities and fast/inter/slow accelerations for RESPA-n method
!
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
   &then
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanic_init_para
      call nblist(0)
      if (use_rattle)  call rattle_positions
      allocate (derivs(3,nbloc))
      derivs = 0d0
      if (allocated(desave)) deallocate (desave)
      allocate (desave(3,nbloc))
      desave = 0d0
#ifdef COLVARS
      delambdaesave = 0d0
      delambdavsave = 0d0
#endif
      call allocsteprespa(.false.)

      call gradfast1(e,derivs)
      call commforcesrespa1(derivs,0)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               aalt2(j,iglob) = -convert *&
               &derivs(j,i) / mass(iglob)
            end do

         else
            do j = 1, 3
               aalt2(j,iglob) = 0.0d0
            end do
         end if
      end do

      derivs = 0d0
      call gradint1(e,derivs)
      call commforcesrespa1(derivs,1)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               aalt(j,iglob) = -convert *&
               &derivs(j,i) / mass(iglob)
            end do
         else
            do j = 1, 3
               aalt(j,iglob) = 0.0d0
            end do
         end if
      end do

      derivs = 0d0
      call gradslow1(e,derivs)
      call commforcesrespa1(derivs,2)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            speed = maxwell (mass(iglob),kelvin)
            call ranvec (vec)
            do j = 1, 3
               v(j,iglob) = speed * vec(j)
               a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
            end do
         else
            do j = 1, 3
               v(j,iglob) = 0.0d0
               a(j,iglob) = 0.0d0
            end do
         end if
      end do

      deallocate (derivs)
      if (use_rattle)  call rattle2_novir (dt)
      if (nuse .eq. n)  call mdrest (0)
!
   else
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanic_init_para
      call nblist(0)
      if (use_rattle)  call rattle_positions
!
!     set velocities and accelerations for cartesian dynamics
!
      allocate (derivs(3,nbloc))
      derivs = 0d0
      call allocstep
      call gradient (e,derivs)
      call commforces(derivs)
!
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            speed = maxwell (mass(iglob),kelvin)
            call ranvec (vec)
            do j = 1, 3
               v(j,iglob) = speed * vec(j)
               a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
               aalt(j,iglob) = a(j,iglob)
            end do
         else
            do j = 1, 3
               v(j,iglob) = 0.0d0
               a(j,iglob) = 0.0d0
               aalt(j,iglob) = 0.0d0
            end do
         end if
      end do
      deallocate (derivs)
      if (use_rattle)  call rattle2_novir (dt)
      if (nuse .eq. n)  call mdrest (0)
   end if
!
!     check for any prior dynamics coordinate sets
!
   i = 0
   exist = .true.
   do while (exist)
      i = i + 1
      lext = 3
      call numeral (i,ext,lext)
      dynfile = filename(1:leng)//'.'//ext(1:lext)
      inquire (file=dynfile,exist=exist)
      if (.not.exist .and. i.lt.100) then
         lext = 2
         call numeral (i,ext,lext)
         dynfile = filename(1:leng)//'.'//ext(1:lext)
         inquire (file=dynfile,exist=exist)
      end if
      if (.not.exist .and. i.lt.10) then
         lext = 1
         call numeral (i,ext,lext)
         dynfile = filename(1:leng)//'.'//ext(1:lext)
         inquire (file=dynfile,exist=exist)
      end if
   end do
   nprior = i - 1

   ! initialize langevin piston
   if (isobaric .AND. barostat.eq.'LANGEVIN') then
      use_piston = .TRUE.
      call initialize_langevin_piston()
   end if

   !dshort=1. if not respa(1); !dinter=1. if not respa1
   if(ir) then
      if (use_reps) then
         write(0,*) "Error: IR not compatible with replicas yet"
         call fatal
      endif
      call initialize_spectra(dt/dshort/dinter)
   endif

!     INITIALIZE QTB
!     (PIMD initializes it in mdinitbead, once the bead restart files
!     and the normal mode slices have fixed the local atoms)
   if(qtb_thermostat) then
      call check_qtb_compatibility()
      if (.not.path_integral_md) call qtbinit(dt/dinter/dshort)
   else
      corr_fact_qtb=1.d0
      use_corr_fact_qtb=.FALSE.
   endif

   if (use_reps) call mdinitreps

   return
end
!
!> @brief Sets the fastest accelerations of the RESPA1 integrators (aalt2)
!> from the fast forces (gradfast1) at the current positions.
!>
!> Used at a restart, as the restart file does not hold aalt2: the last
!> fast step of the step that wrote it computed them at these positions.
!> The domain decomposition, the neighbor lists and the local bonded terms
!> must be set up. Collective over COMM_TINKER.
!> @ingroup dynamics
subroutine respa1_fast_accel
   use atmtyp
   use atoms
   use domdec
   use moldyn
   use units
   use usage
   implicit none
   integer i,iglob
   real*8 e
   real*8, allocatable :: derivs(:,:)
!
   allocate (derivs(3,nbloc))
   derivs = 0d0
   call allocsteprespa(.false.)
   call gradfast1(e,derivs)
   call commforcesrespa1(derivs,0)
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         aalt2(:,iglob) = -convert * derivs(:,i) / mass(iglob)
      else
         aalt2(:,iglob) = 0.0d0
      end if
   end do
   deallocate (derivs)
   return
end
!
!> @brief Stops the run (on the master process ranktot 0) if the QTB thermostat is
!> combined with an unsupported option.
!>
!> QTB requires no replicas, no RATTLE constraints, the Langevin barostat if
!> isobaric, and one of the BAOAB, BAOABRESPA or BAOABRESPA1 integrators.
!> @ingroup nqe
subroutine check_qtb_compatibility()
   use domdec
   use replicas, only : use_reps
   use freeze, only: use_rattle
   use bath, only: barostat, isobaric
   use mdstuf, only: integrate
   implicit none

   if(ranktot/=0) return

   !if(path_integral_md) then
   !  write(0,*) 'PIQTB not available yet!'
   !  call fatal
   !endif

   if (use_reps) then
      write(0,*) "Error: QTB not compatible with replicas yet"
      call fatal
   endif

   if(use_rattle) then
      write(0,*) "Error: QTB not compatible with RATTLE"
      call fatal
   endif

   if(isobaric .AND. barostat /= 'LANGEVIN') then
      write(0,*) "Error: QTB only compatible",&
      &" with LANGEVIN barostat"
      call fatal
   endif

   if(.NOT. (integrate.eq."BAOAB"&
   &.OR. integrate.eq."BAOABRESPA"&
   &.OR. integrate.eq."BAOABRESPA1" )) then

      write(0,*) "Error: QTB only compatible with ",&
      &"BAOAB, BAOABRESPA and BAOABRESPA1 integrators"
      call fatal
   endif

end subroutine check_qtb_compatibility

!
!> @brief Converts the RESPA/RESPA1 inner time steps dshort and dinter, given in ps,
!> into the numbers of inner steps per outer step (nalt, nalt2).
!>
!> dshort and dinter then hold these ratios as reals, which is what the
!> multi-timestep integrators expect; for the other integrators all four
!> are set to one. The time steps in ps are kept (py_ps_dshort,
!> py_ps_dinter) so that the ratios can be recomputed when the Python
!> interface changes dt.
!> @ingroup dynamics
subroutine respa_ratios
   use mdstuf, only: integrate
   use moldyn, only: dt, dshort, dinter, nalt, nalt2
   use pyoverride, only: py_ps_dshort, py_ps_dinter
   implicit none
   real*8, parameter :: eps = 0.00000001d0
!
   if ((integrate.eq.'RESPA').or.(integrate.eq.'BAOABRESPA')) then
      py_ps_dshort = dshort
      nalt = int(dt/(dshort+eps)) + 1
      nalt2 = 1
      dshort = dble(nalt)
      dinter=1.0d0
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
   &then
      py_ps_dshort = dshort
      py_ps_dinter = dinter
      nalt = int(dt/(dinter+eps)) + 1
      nalt2 = int(dinter/(dshort+eps)) + 1
      dinter = dble(nalt)
      dshort = dble(nalt2)
   else
      dshort = 1.0d0
      dinter = 1.0d0
      nalt   = 1
      nalt2  = 1
   end if
end subroutine respa_ratios
