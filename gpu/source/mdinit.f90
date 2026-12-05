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
!     "mdinit" initializes the velocities and accelerations
!     for a molecular dynamics trajectory, including restarts
!
!
#include "tinker_macro.h"
subroutine mdinit(dt)
   use atmtyp
   use atoms      ,only: pbcunwrap
   use atomsMirror   ,only:n,x,y,z,reCast_position,download_position
   use bath
   use beads, only: path_integral_md
   use bound
   use boxes      ,only:xbox,ybox,zbox,alpha,beta,b_gamma=>gamma,octahedron
   use colvars
   use config     ,only: count_key,fetch_key,has_key
   use couple
   use cutoff
   use deriv
   use domdec
   use energi
   use files
   use freeze
   use group
   use inform
   use iounit
   use langevin
   use mamd
   use mdstate
   use mdstuf
   use mdstuf1 ,only: gpuAllocMdstuf1Data,pres,stress
   use mlpot
   use molcul
   use moldyn
   use mpole
   use neigh
   use plumed
   use polpot
   use potent
   use polar
   use random_mod
   use parallel   ,only: get_domain_comm
   use mpi        ,only: MPI_COMM_WORLD
   use replicas
   use units
   use uprior
   use utils
   use restart     ,only:piston_t,read_restart
   use status      ,only:failed,status_t
   use qtb
#ifdef _OPENACC
#endif
   use tinMemory ,only: mipk,prmem_requestm
   use mdevice, only: main_work
   use usage
   use virial
   use wrapgroups ,only: wrap_join_keyword
   use math, only:pi
   use spectra
   implicit none
   integer i,j,idyn,iglob
   integer next
   integer lext
   integer correc
   integer(mipk) siz_
   real(r_p) e
   real(r_p) speed
   real(t_p) vec(3)
   real(r_p) dt
   real(r_p), allocatable :: derivs(:,:)
   real(r_p), allocatable :: speedvec(:)
   real(r_p) eps,zero,oe6
   mdyn_rtyp zero_md
   logical exist,s_colvars,aalt2_present
   type(status_t) restart_status,key_status
   type(piston_t) piston_state
   logical piston_present
   logical langevin_int
   character*7 ext
   character*20 text
   character*20, parameter :: freeze_keyword(3) = &
      &[character(len=20) :: 'FREEZE-A-AXIS','FREEZE-B-AXIS','FREEZE-C-AXIS']
   character*240 dynfile
   character*240 mdmsg
   character*240 string
   parameter(zero=0.0,zero_md=0,oe6=1d-6)

   interface
      subroutine maxwell_shared (mass,temper,count,max_result,stream_)
         integer  ,intent(in ):: count
         real(r_p),intent(in ):: mass(*)
         real(r_p),intent(in ):: temper
         real(r_p),intent(out):: max_result(*)
         integer  ,intent(in ),optional:: stream_
      end subroutine
      function maxwell (mass,temper)
         real(r_p) maxwell
         real(r_p) mass
         real(r_p) temper
      end function
   end interface
!
!     set default parameters for the dynamics trajectory
!
   integrate = 'VERLET'
   bmnmix    = 8
   nfree     = 0
   dorest    = .true.
   irest     = 0
   velsave   = .false.
   frcsave   = .false.
   uindsave  = .false.
#if (defined(SINGLE) || defined(MIXED))
   iprint =merge(5000,1000,n.lt.10000.or.(use_charge.and.n.lt.50000))
   eps    =  0.000001_ti_p
#else
   iprint = 100
   eps    =  0.00000001_re_p
#endif
!
!      set default for neighbor list update,
!
   if (.not.isothermal.and. .not.isobaric) then  !Microcanonical (NVE)
!        reference = 2\AA buffer allows 30fs integration in double precision
!        reference = 0.7\AA buffer allows 10.5fs integration in mixed or single precision
      ineigup= max( 1,int(((real(lbuffer,r_p)*0.015_re_p)/dt)+1d-3) )
      call fetch_key('POLAR-EPS',poleps,key_status,default=oe6)
      if (failed(key_status)) then
         write(0,'(/,a)') trim(key_status%message)
         call fatal
      end if
   else
!        reference = 2\AA buffer allows 40fs integration in double precision
!        reference = 0.7\AA buffer allows 14fs integration in mixed or single precision
      ineigup= max( 1,int(((real(lbuffer,r_p)*0.02_re_p)/dt)+1d-3) )
   end if
!
!     set default values for temperature and pressure control
!
   tautemp    = 0.2_re_p
   collide    = 0.1_re_p
   if(path_integral_md) then
      barostat = 'LANGEVIN'
      thermostat = 'LANGEVIN'
   else
      barostat   = 'BUSSI'
      thermostat = 'BUSSI'
   endif
   mts=.false.
   prestyp    = 'ISOTROPIC'
   taupres    = 2.0_re_p
   compress   = 0.000046_re_p
   vbar       = 0.0_ti_p
   qbar       = 0.0_ti_p
   gbar       = 0.0_ti_p
   voltrial   = 20
   volmove    = 100.0_re_p
   !volscale   = 'MOLECULAR'
   volscale = 'ATOMIC'
   virnum=.false.
   gamma      = 1.0_ti_p
   use_piston = .FALSE.
   gammapiston = 20.0_re_p
   masspiston  = 100000.0_re_p
   virsave     = 0.0_re_p
   viramdD     = 0.0_re_p

   omegacut = 15000.d0/cm1
   Tseg = 1
   ir=.false.
   full_dipole=.TRUE.
   deconvolute_IR = .FALSE.
   niter_deconvolution = 20
   startsavespec=25
   qtb_thermostat=.false.
   adaptive_qtb=.false.
!
!     set default values for lambda dynamic
!
!      use_lambdadyn = .false.
!      use_OSRW = .false.   (set by prmkey from the keyfile, refused below)

   use_noselangevin = .FALSE.
   use_noselangevin_massive = .FALSE.
   nose_mass=20.0d0
!$acc update device(vir,viramdD)
!
!     set default for pbc unwrapping
!
   pbcunwrap = .false.
!
!     check for keywords containing any altered parameters (mdmsg: the
!     first refused one in the order PRESSURE, ANISO-PRESSURE, FREEZE-*,
!     reported with the refused combinations below)
!
   mdmsg = ' '
   string = integrate
   call fetch_key('INTEGRATOR',string,key_status)
   call warn_unread_key()
   next = 1
   call getword (string,integrate,next)
   call upcase (integrate)
   if (integrate.eq.' ' .and. mdmsg.eq.' ')&
      &mdmsg = 'The INTEGRATOR Keyword Needs a Name'
   call fetch_key('BEEMAN-MIXING',bmnmix,key_status)
   call warn_unread_key()
   call fetch_key('REMOVE-INERTIA',irest,key_status)
   call warn_unread_key()
   if (has_key('SAVE-VELOCITY')) velsave = .true.
   if (has_key('SAVE-FORCE')) frcsave = .true.
   if (has_key('SAVE-INDUCED')) uindsave = .true.
   string = thermostat
   call fetch_key('THERMOSTAT',string,key_status)
   call warn_unread_key()
   next = 1
   call getword (string,thermostat,next)
   call upcase (thermostat)
   if (thermostat.eq.' ' .and. mdmsg.eq.' ')&
      &mdmsg = 'The THERMOSTAT Keyword Needs a Name'
   call fetch_key('TAU-TEMPERATURE',tautemp,key_status)
   call warn_unread_key()
   call fetch_key('COLLISION',collide,key_status)
   call warn_unread_key()
   string = barostat
   call fetch_key('BAROSTAT',string,key_status)
   call warn_unread_key()
   next = 1
   call getword (string,barostat,next)
   call upcase (barostat)
   if (barostat.eq.' ' .and. mdmsg.eq.' ')&
      &mdmsg = 'The BAROSTAT Keyword Needs a Name'
   if (has_key('PRESSURE')) then
      string = ' '
      call fetch_key('PRESSURE',string,key_status)
      call warn_unread_key()
      next = 1
      call getword (string,text,next)
      call upcase (text)
      if (text(1:3) .eq. 'ISO') then
         prestyp = 'ISOTROPIC'
      else if (text(1:4) .eq. 'SEMI') then
         prestyp = 'SEMIISO'
      else if (text(1:5) .eq. 'ANISO') then
         prestyp = 'ANISO'
      else
         mdmsg = 'Unknown Pressure Control '//trim(text)//&
            &' (ISOTROPIC, SEMIISO or ANISO)'
      end if
   end if
   if (mdmsg .eq. ' ' .and. has_key('ANISO-PRESSURE')) then
      mdmsg = 'The ANISO-PRESSURE Keyword was Replaced by PRESSURE ANISO'
   end if
   do i = 1, 3
      if (mdmsg .eq. ' ' .and. has_key(freeze_keyword(i))) then
         mdmsg = 'The '//trim(freeze_keyword(i))//&
            &' Keyword was Removed: use PRESSURE SEMIISO (x and y'//&
            &' coupled, z alone) or PRESSURE ANISO'
      end if
   end do
   call fetch_key('TAU-PRESSURE',taupres,key_status)
   call warn_unread_key()
   call fetch_key('COMPRESS',compress,key_status)
   call warn_unread_key()
   call fetch_key('VOLUME-TRIAL',voltrial,key_status)
   call warn_unread_key()
   call fetch_key('VOLUME-MOVE',volmove,key_status)
   call warn_unread_key()
   call fetch_key('PRINTOUT',iprint,key_status)
   call warn_unread_key()
   if (iprint.eq.1) iprint=100
   if (has_key('PBCUNWRAP')) pbcunwrap = .true.
   if (has_key('NLUPDATE')) then
      call fetch_key('NLUPDATE',idyn,key_status)
      call warn_unread_key()
      if (.not.failed(key_status)) then
         if (idyn.gt.ineigup) then
            write(*,'(A,I0,A,F4.2,A,I0,A)')&
               &' WARNING !!! Nb-list update interval(',idyn&
               &,') is too high compared to the buffer size(',lbuffer,'Ang)'//&
               &' WARNING   - Your dynamic may results unstable !'//&
               &' PROPOSAL  - Please set nlupdate value in keyfile'//&
               &' at least under (',ineigup,') or comment the instruction !'
         endif
         ineigup = idyn
         auto_lst = .false.
      end if
   end if
   call fetch_key('FRICTION',gamma,key_status)
   call warn_unread_key()
   if (has_key('OMEGACUT')) then
      call fetch_key('OMEGACUT',omegacut,key_status)
      call warn_unread_key()
      omegacut=omegacut/cm1
   end if
   call fetch_key('TSEG',TSEG,key_status)
   call warn_unread_key()
   call fetch_key('FRICTIONPISTON',gammapiston,key_status)
   call warn_unread_key()
   call fetch_key('MASSPISTON',masspiston,key_status)
   call warn_unread_key()
   if (has_key('VIRIALTERM')) use_virial=.true.
   if (has_key('VIRNUM')) then
      virnum=.true.
      if(ranktot.eq.0) then
         write(*,'(a)') ' MDINIT  --  VIRNUM Has No Effect, the Pressure'&
            &//' Comes from the Virial'
      endif
   end if
   call fetch_key('STARTSAVESPEC',startsavespec,key_status)
   call warn_unread_key()
   if (has_key('IR_SPECTRA')) ir = .true.
   if (has_key('IR_LINEAR_DIPOLE')) full_dipole = .false.
   if (has_key('IR_DECONVOLUTION')) deconvolute_IR = .true.
   call fetch_key('NITER_DECONV',niter_deconvolution,key_status)
   call warn_unread_key()
   call fetch_key('MASS_NOSE_LGV',nose_mass,key_status)
   call warn_unread_key()
   if (has_key('TRACK-MDSTATE')) track_mds=.true.
!
!     molecules that bounds wraps together, one block per line (lines
!     sharing a molecule are merged)
!
   do i = 1, count_key('WRAP-TOGETHER')
      string = ' '
      call fetch_key('WRAP-TOGETHER',string,key_status,occurrence=i)
      call warn_unread_key()
      call wrap_join_keyword(string)
   end do
   if (has_key('PLUMED')) then
      lplumed = .true.
      string = ' '
      call fetch_key('PLUMED',string,key_status)
      call warn_unread_key()
      next = 1
      call getword(string,pl_input ,next)
      call getword(string,pl_output,next)
   end if

!
!     enforce the use of monte-carlo barostat with the TCG family of solvers
!
   if ((isobaric).and.(polalg.eq.3)) then
      barostat = 'MONTECARLO'
      if (rank.eq.0) write(iout,*)'enforcing the use of Monte Carlo ',&
         &'Barostat with TCG'
   end if
!
!     the semi-isotropic and anisotropic pressure controls exist for the
!     Berendsen, Bussi and Langevin piston barostats, and need a box whose
!     lengths may differ (not a truncated octahedron, built on a cube);
!     stop on the first refused keyword or combination
!
   if (mdmsg.eq.' ' .and. isobaric .and. prestyp.ne.'ISOTROPIC' .and.&
      &barostat.eq.'MONTECARLO') then
      mdmsg = 'PRESSURE '//trim(prestyp)//' Unavailable with the'//&
         &' Monte Carlo Barostat (BERENDSEN, BUSSI or LANGEVIN;'//&
         &' TCG enforces MONTECARLO)'
   end if
   if (mdmsg.eq.' ' .and. isobaric .and. prestyp.ne.'ISOTROPIC' .and.&
      &octahedron) then
      mdmsg = 'PRESSURE '//trim(prestyp)//' Unavailable with a'//&
         &' Truncated Octahedron (PRESSURE ISOTROPIC)'
   end if
!
!     the trial energy of the Monte Carlo barostat (energy) has no PLUMED
!     bias, which only gradient applies (Colvars refuses it in colvars_init)
!
   if (mdmsg.eq.' ' .and. isobaric .and. barostat.eq.'MONTECARLO' .and.&
      &lplumed) then
      mdmsg = 'The Monte Carlo Barostat Cannot Include the PLUMED Bias'//&
         &' in its Trial Energy (BERENDSEN, BUSSI or LANGEVIN)'
   end if
!
!     refuse an unknown integrator, thermostat or barostat name (dynamic
!     would run Beeman for an unknown integrator, temper and pressure skip
!     the names they do not know): stop instead of running another
!     ensemble silently (pimd checks its own options)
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
         &thermostat.ne.'BERENDSEN' .and. thermostat.ne.'BUSSI' .and.&
         &thermostat.ne.'ANDERSEN' .and. thermostat.ne.'NONE' .and.&
         &thermostat.ne.'QTB' .and. thermostat.ne.'ADQTB') then
         mdmsg = 'Thermostat '//trim(thermostat)//' Unavailable with'//&
            &' the '//trim(integrate)//' Integrator (BERENDSEN, BUSSI or'//&
            &' ANDERSEN; LANGEVIN, NOSE_LGV and NOSE_MLGV need the'//&
            &' BAOAB, BAOABRESPA or BAOABRESPA1 integrator)'
      else if (isobaric .and. barostat.ne.'BERENDSEN' .and.&
         &barostat.ne.'BUSSI' .and. barostat.ne.'MONTECARLO' .and.&
         &barostat.ne.'LANGEVIN' .and. barostat.ne.'NONE') then
         mdmsg = 'Unknown Barostat '//trim(barostat)//' (BERENDSEN,'//&
            &' BUSSI, MONTECARLO or LANGEVIN)'
      end if
   end if
   if (mdmsg .ne. ' ') then
      if (ranktot.eq.0)  write (iout,46)  trim(mdmsg)
46    format (/,' MDINIT  --  ',a)
      call fatal
   end if
!
!     default time steps for respa and respa1 integrators
!
   if ((integrate.eq.'RESPA').or.(integrate.eq.'BAOABRESPA')) then
      dshort = 0.001
      mts=.true.
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
      &then
      dinter = 0.002
      dshort = 0.00025
      mts=.true.
   end if
!
!  DMTS requires RESPA or BAOABRESPA integration
!
   if (use_dmts.and.(integrate.ne.'RESPA'.and.integrate.ne.'BAOABRESPA')) then
     if (rank.eq.0) then
       write(*,*) 'DMTS requires RESPA or BAOABRESPA integrator'
     end if
     call fatal
   end if

   if (use_ml_embedding.and.use_dmts) then
      if (rank.eq.0) then
         write(*,*) 'ML embedding and DMTS cannot share the desave force buffer'
      end if
      call fatal
   end if

   if (use_ml_embedding.and.(integrate.eq.'RESPA1'.or.&
      &integrate.eq.'BAOABRESPA1')) then
      if (rank.eq.0) then
         write(*,*) 'ML embedding is unsupported with RESPA1 and BAOABRESPA1'
      end if
      call fatal
   end if
!
!     keywords for respa and respa1 integrators
!
   call fetch_key('DSHORT',dshort,key_status)
   call warn_unread_key()
   call fetch_key('DINTER',dinter,key_status)
   call warn_unread_key()
!
   if ((integrate.eq.'RESPA').or.(integrate.eq.'BAOABRESPA')) then
      nalt   = int(dt/(dshort+eps)) + 1
      nalt2  = 1
      dshort = real(nalt,r_p)
      dinter = 1.d0
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
      &then
      nalt   = int(dt/(dinter+eps)) + 1
      nalt2  = int(dinter/(dshort+eps)) + 1
      dinter = real(nalt,r_p)
      dshort = real(nalt2,r_p)
   else
      dshort = 1.d0
      dinter = 1.d0
      nalt   = 1
      nalt2  = 1
   end if
!
!     make sure all atoms or groups have a nonzero mass
!
   correc=0
   do i = 1, n
      if (use(i) .and. mass(i).le.0.0_re_p) then
         correc = correc+1
         mass(i) = 1.0_re_p
         totmass = totmass + 1.0_re_p
         write (iout,30)  i
30       format (/,' MDINIT  --  Warning, Mass of Atom',i6,&
            &' Set to 1.0 for Dynamics')
      end if
   end do
   if (correc.gt.0) then
!$acc update device(mass)
   end if
!
!     enforce use of velocity Verlet with Andersen thermostat
!

   if(thermostat.eq.'QTB') then
      qtb_thermostat=.TRUE.
      adaptive_qtb=.FALSE.
   elseif(thermostat.eq.'ADQTB') then
      qtb_thermostat=.TRUE.
      adaptive_qtb=.TRUE.
   elseif(path_integral_md) then
      thermostat='LANGEVIN'
   elseif (thermostat .eq. 'ANDERSEN') then
      if (integrate .eq. 'BEEMAN')  integrate = 'VERLET'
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
!     Plumed feature initialisation; PIMD switches PLUMED off in all its
!     force evaluations (utilbaoabpi), so it would silently do nothing
!
   if (lplumed.and.path_integral_md) then
      if (rank == 0) then
         write(0,*) "PLUMED is not supported with PIMD (pimd): remove the PLUMED keyword"
      endif
      __TINKER_FATAL__
   end if
   if (lplumed) call plumed_init(dt)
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
         if (rank.eq.0) then
            write(*,*) 'Langevin integrators only available',&
               &' with NVT or NPT ensembles'
         end if
         __TINKER_FATAL__
      end if
      if (.not.qtb_thermostat) then
         if (thermostat=='NOSE_LGV') then
            write(*,*) "NOSE_LGV thermostat"
            nose = 0.d0
!$acc enter    data copyin(nose)
            use_noselangevin=.TRUE.
         elseif(thermostat=='NOSE_MLGV') then
            allocate(noses(3,n))
!$acc enter data create(noses) async
!$acc parallel loop collapse(2) async
            do i = 1, n
               do j = 1, 3
                  noses(j,i) = 0.d0
               end do
            end do
            use_noselangevin_massive=.TRUE.
         else
            thermostat = 'LANGEVIN'
         end if
         if (allocated(Rn)) then
!$acc exit data delete(Rn) async
            deallocate (Rn)
         end if
!
!        noise for all the atoms, indexed by the global atom and drawn
!        from the stream shared by the processes of the domain
!
         allocate (Rn(3,n+1))
!$acc enter data create(Rn)
         if (.not.shared_noise_started()) &
            &call start_shared_noise(merge(MPI_COMM_WORLD,get_domain_comm(),&
            &path_integral_md))
         call normal_shared(Rn,3*n,main_work%queue)
         if (track_mds) call init_rand_engine
      end if
      dorest = .false.
      if (barostat.eq.'LANGEVIN'.and.integrate.eq.'BAOABRESPA1') then
39       format(/," --- Tinker-HP : Alert! "&
            &,/,6x,'Langevin Barostat cannot be used with BAOABRESPA1 '&
            &,'integrator')
         write(0,39); __TINKER_FATAL__
      end if
   else if (barostat.eq.'LANGEVIN') then
41    format(/," --- Tinker-HP : Alert! "&
         &,/,6x,'Langevin Barostat can only be use with Langevin '&
         &,'integrators like BAOABRESPA')
      write(0,41); __TINKER_FATAL__
   end if
!
!     Initiate Track of MD_state
!     ! Do not move that call upstream
!
   if (app_id.eq.dynamic_a) call mds_init
!
!     Colvars Feature Initialization
!
   if (use_reps.and.use_lambdadyn) call lambda_init_reps
   call colvars_init(dt)
!
!     orthogonal space random walk needs the derivatives of the forces with
!     respect to lambda (dxdelambdae, dxdelambdav) and d2E/dlambda2, which
!     are not computed
!
   if (use_osrw) then
      if (rank.eq.0) write(0,'(/," --- Tinker-HP : OSRW is not ",&
         &"implemented in this version (use LAMBDADYN)")')
      __TINKER_FATAL__
   end if
!
!     lambda dynamic initialization
!
   if (use_lambdadyn.or.use_osrw) then
      if (use_colvars) then
         call def_lambdadyn_init
      else
42       format(/," --- Tinker-HP : "&
            &,"cannot perform lambda dynamic without colvar",/,6x&
            &,"PROPOSAL : Either remove -lambdadyn- keyword or activate "&
            &,"colvar feature")
         write(0,42)
         !use_lambdadyn = .false.
         __TINKER_FATAL__
      end if
   end if
!
!     check wether or not to compute virial
!
   if (isobaric .AND. barostat.eq.'LANGEVIN') then
      use_piston = .TRUE.
      use_virial=.true.
   endif
   if (isobaric.and.(barostat.eq.'BERENDSEN'.or.barostat.eq.'BUSSI')&
      &.or.use_piston) use_virial=.true.
#ifdef _OPENACC
   if (use_virial.and.use_polar.and.&
      &(integrate.eq.'RESPA1'.or.integrate.eq.'BAOABRESPA1' ) )&
      &then
      call detach_mpolar_pointer
      use_mpolar_ker = .false.
   end if
#endif
!
!     decide whether to remove center of mass motion
!
   if (irest.eq.0.or.nuse.ne.n)  dorest = .false.
   if (isothermal.and.thermostat.eq.'ANDERSEN') dorest = .false.
   if (use_smd_velconst.or.use_smd_forconst.or.&
      &use_amd_dih.or.use_amd_ene.or.use_amd_wat1) dorest = .false.
   if (qtb_thermostat) dorest = .false.
!
!     set the number of degrees of freedom for the system; the Bussi and
!     Berendsen thermostats scale all the velocities, so they keep the total
!     momentum and the center of mass motion is not thermalized even when it
!     is not removed (Andersen, Langevin and the quantum thermal bath
!     thermalize it)
!
   nfree = 3 * nuse
   if (dorest .or. (isothermal .and. (thermostat.eq.'BUSSI' .or.&
      &thermostat.eq.'BERENDSEN'))) then
      if (use_bounds) then
         nfree = nfree - 3
      else
         nfree = nfree - 6
      end if
   end if
   if (use_rattle) then
      nfree = nfree - nrat
      do i = 1, nratx
         nfree = nfree - kratx(i)
      end do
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
!
   if (tinkerdebug.gt.0.and.rank.eq.0) call info_dyn
   call up_fuse_bonded  ! Update fuse_bonded
!
!     Info Unwraping
!
   if (verbose.and.ranktot.eq.0.and.pbcunwrap) then
26    format(" --- Tinker-HP: Unwrapped Sampling Enabled ")
      write(*,26)
   end if
!
!     Reinterpret force buffer shape (3,nloc) --> (nloc,3)
!
   if (fdebs_l.and.use_bond.and.fuse_bonded.and..not.use_strtor&
      &.and..not.use_geom.and..not.use_angang.and..not.use_opdist&
      &.and..not.use_mlpot&
      &.and..not.lplumed.and..not.use_colvars) then
      tdes_l=.true.
      if (tinkerdebug.gt.0.and.rank.eq.0) then
         print*
         print*,'--- Reshape force to (n,3) ---'
      end if
   end if

   call set_dumpdyn_freq

   ! Create device Data for mdstuf1
   call gpuAllocMdstuf1Data

   !Disable COLVARS until end of routine
   s_colvars = use_colvars
   use_colvars = .false.
!
!     try to restart using prior velocities and accelerations
!
   if (ms(1)%lddat) then
      dynfile = ms(1)%dumpdyn
      exist   = .true.
   else
      dynfile = filename(1:leng)//'.dyn'
      inquire (file=dynfile,exist=exist)
   end if

   if (exist) then
32    format(/," --- Tinker-HP: loading restart file for ",A,&
         &" system --- ")
      if (verbose.and.rank.eq.0) then
         if (ms(1)%lddat) then
            write(*,32) trim(dynfile)
         else
            write(*,32) filename(1:leng)
         end if
      end if
      call read_restart(trim(dynfile),n,xbox,ybox,zbox,alpha,beta,b_gamma,&
         &x,y,z,v,a,aalt,aalt2,aalt2_present,restart_status,piston_state,&
         &piston_present)
      if (failed(restart_status)) then
         write (iout,'(/,a)') trim(restart_status%message)
         call fatal
      end if
!
!     continue the Langevin piston of the restart file when the run uses
!     the same piston (not PIMD); initialize_langevin_piston keeps it
!     when it has the same number of degrees of freedom
!
      if (piston_present .and. isobaric .and. barostat.eq.'LANGEVIN'&
         &.and. piston_state%prestyp.eq.prestyp .and.&
         &.not.path_integral_md) then
         npiston = piston_state%npiston
         vpiston(1:npiston) = piston_state%velocity(1:npiston)
         pres = piston_state%pres
         stress(1,1) = piston_state%stress(1)
         stress(2,2) = piston_state%stress(2)
         stress(3,3) = piston_state%stress(3)
         stress(1,2) = piston_state%stress(4)
         stress(2,1) = piston_state%stress(4)
         stress(1,3) = piston_state%stress(5)
         stress(3,1) = piston_state%stress(5)
         stress(2,3) = piston_state%stress(6)
         stress(3,2) = piston_state%stress(6)
!$acc update device(pres,stress)
         piston_restart = .true.
      end if
      call lattice
!$acc update device(x(:),y(:),z(:),v,a,aalt)
!
!     DYN files are written without aalt2: the host copy is only
!     meaningful when the file had it, otherwise it is computed below
!
      if (aalt2_present) then
!$acc update device(aalt2)
      end if
      call reCast_position
!$acc wait
      call download_position
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanicstep(0)
      call allocstep
      call nblist(0)
!
!     the starting state satisfies the constraints (a no-op for a
!     state saved by a run with them)
!
      if (use_rattle) call rattle_positions
      if (use_rattle) call rattle2_novir(dt)
!
!     RESPA-n restart without aalt2: get the fast accelerations from the
!     fast forces, as a start without restart does
!
      if ((.not.aalt2_present).and.((integrate.eq.'RESPA1').or.&
         &(integrate.eq.'BAOABRESPA1'))) then
         allocate (derivs(3,nbloc))
!$acc data create(derivs,e) async &
!$acc     present(aalt2,mass,glob)
         siz_=3*nbloc
         call set_to_zero1m(derivs,int(siz_),main_work%queue)
         call allocsteprespa(.false.)
         call gradfast(e,derivs)
         call comm_forces(derivs,cBond)
         if (ftot_l) then
            call get_ftot (derivs,nbloc)
            siz_ = dr_stride3
            call set_to_zero1_md(de_tot, int(siz_), main_work%queue)
!$acc wait(main_work%queue)
         end if
!$acc parallel loop collapse(2) async
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (use(iglob)) then
                  aalt2(j,iglob) = -convert *&
                     &derivs(j,i) / mass(iglob)
               else
                  aalt2(j,iglob) = 0.0_re_p
               end if
            end do
         end do
!$acc end data
!$acc wait
         deallocate (derivs)
         call allocstep
      end if
!
!     set velocities and fast/slow accelerations for RESPA method
!
   else if ((integrate.eq.'RESPA').or.&
      &(integrate.eq.'BAOABRESPA')) then

33    format (/," --- Tinker-HP: No Restart file was found for ",A&
         &," system",/,16x,"Dynamic Initialization")
      if (verbose.and.ranktot.eq.0&
         &.and.(.not. use_reps) .and. (.not. path_integral_md)&
         &) write(*,33) filename(1:leng)
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanicstep(0)
      call nblist(0)
      if (use_rattle) call rattle_positions
      allocate (derivs(3,nbloc))
!$acc data create(derivs,e) &
!$acc     present(glob,mass,v,a,samplevec) async
!
      siz_=3*nbloc
      call set_to_zero1m(derivs,int(siz_),main_work%queue)
      call allocsteprespa(.false.)
      call gradslow (e,derivs)
      call comm_forces(derivs,cNBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
         siz_ = dr_stride3
         call set_to_zero1_md(de_tot, int(siz_), main_work%queue)
!$acc wait(main_work%queue)
      end if

      if(deb_Force) call info_forces(cNBond)
      if(deb_Energy)call info_energy(rank)
#ifdef _OPENACC
!     velocities of all the atoms, read by global atom, from the stream
!     shared by the processes (drawn on the host with HOST-RANDOM-PLATFORM)
         if (.not.shared_noise_started()) &
            &call start_shared_noise(merge(MPI_COMM_WORLD,get_domain_comm(),&
            &path_integral_md))
         allocate(speedvec(n))
!$acc data create(speedvec) async
         call rand_unit_shared(samplevec,n,main_work%queue)
         call maxwell_shared(mass,kelvin,n,speedvec,main_work%queue)
!$acc parallel loop collapse(2) async
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (use(iglob)) then
                  v(j,iglob) = speedvec(iglob)&
                     &* real(samplevec(3*(iglob-1)+j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
               else
                  v(j,iglob)    = 0.0_re_p
                  a(j,iglob)    = 0.0_re_p
                  aalt(j,iglob) = 0.0_re_p
               end if
            end do
         end do
!$acc end data
         deallocate(speedvec)
#endif
#ifndef _OPENACC
      if (host_rand_platform) then
!$acc update host(v,a,derivs) async
!$acc wait
         do i = 1, nloc
            iglob = glob(i)
            if (use(iglob)) then
               speed = maxwell (mass(iglob),kelvin)
               call ranvec (vec)
               do j = 1, 3
                  v(j,iglob) = speed * real(vec(j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
               end do
            else
               do j = 1, 3
                  v(j,iglob)    = 0.0_re_p
                  a(j,iglob)    = 0.0_re_p
                  aalt(j,iglob) = 0.0_re_p
               end do
            end if
         end do
!$acc update device(v,a,aalt) async
      end if
#endif
      siz_=3*nbloc
      call set_to_zero1m(derivs,int(siz_),main_work%queue)
      call allocsteprespa(.true.)
      call gradfast (e,derivs)
      call comm_forces(derivs,cBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
         siz_ = dr_stride3
         call set_to_zero1_md(de_tot, int(siz_), main_work%queue)
!$acc wait(main_work%queue)
      end if

      !Debug Info
      if(deb_Force) call info_forces(cBond)
      if(deb_Energy)call info_energy(rank)

!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            if (use(iglob)) then
               aalt(j,iglob) = -convert * derivs(j,i) / mass(iglob)
            else
               v(j,iglob)    = 0.0_re_p
               a(j,iglob)    = 0.0_re_p
               aalt(j,iglob) = 0.0_re_p
            end if
         end do
      end do
!$acc end data
      deallocate (derivs)
      if (use_rattle) call rattle2_novir(dt)
      if (nuse .eq. n)  call mdrestgpu (0)
!
!     set velocities and fast/inter/slow accelerations for RESPA-n method
!
   else if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
      &then

      if (verbose.and.rank.eq.0 .and. (.not. path_integral_md) )&
         &write(*,33) filename(1:leng)
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanicstep(0)
      call detach_mpolar_pointer
      call nblist(0)
      if (use_rattle) call rattle_positions
      allocate (derivs(3,nbloc))
!$acc data create(derivs,e) async &
!$acc     present(aalt2,mass,aalt,glob,v,a)
      siz_=3*nbloc
      call set_to_zero1m(derivs,int(siz_),main_work%queue)
      call allocsteprespa(.false.)
#ifdef COLVARS
      delambdaesave = 0d0
      delambdavsave = 0d0
#endif
      call gradfast(e,derivs)
      call comm_forces(derivs,cBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
!$acc wait(main_work%queue)
      end if

      !Debug info
      if(deb_Force) call info_forces(cBond)
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            if (use(iglob)) then
               aalt2(j,iglob) = -convert *&
                  &derivs(j,i) / mass(iglob)
            else
               aalt2(j,iglob) = 0.0_re_p
            end if
         end do
      end do

      call set_to_zero1m(derivs,3*nbloc,main_work%queue)
      call gradient_helper(e,derivs,3,.false.)
      call comm_forces(derivs,cSNBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
!$acc wait(main_work%queue)
      end if

      !Debug info
      if(deb_Force) call info_forces(cSNBond)

!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            if (use(iglob)) then
               aalt(j,iglob) = -convert *&
                  &derivs(j,i) / mass(iglob)
            else
               aalt(j,iglob) = 0.0_re_p
            end if
         end do
      end do

      call set_to_zero1m(derivs,3*nbloc,main_work%queue)
      call gradslow(e,derivs)
      call comm_forces(derivs,cNBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
         siz_ = dr_stride3
         call set_to_zero1_md(de_tot, int(siz_), main_work%queue)
!$acc wait(main_work%queue)
      end if

      if(deb_Force) call info_forces(cNBond)
#ifdef _OPENACC
!     velocities of all the atoms, read by global atom, from the stream
!     shared by the processes (drawn on the host with HOST-RANDOM-PLATFORM)
         if (.not.shared_noise_started()) &
            &call start_shared_noise(merge(MPI_COMM_WORLD,get_domain_comm(),&
            &path_integral_md))
         allocate(speedvec(n))
!$acc data create(speedvec) async
         call rand_unit_shared(samplevec,n,main_work%queue)
         call maxwell_shared(mass,kelvin,n,speedvec,main_work%queue)
!$acc parallel loop collapse(2) async
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (use(iglob)) then
                  v(j,iglob) = speedvec(iglob)&
                     &* real(samplevec(3*(iglob-1)+j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
               else
                  v(j,iglob)    = 0.0_re_p
                  a(j,iglob)    = 0.0_re_p
               end if
            end do
         end do
!$acc end data
         deallocate(speedvec)
#endif
#ifndef _OPENACC
      if (host_rand_platform) then
!$acc update host(v,a,derivs) async
!$acc wait
         do i = 1, nloc
            iglob = glob(i)
            if (use(iglob)) then
               speed = maxwell (mass(iglob),kelvin)
               call ranvec (vec)
               do j = 1, 3
                  v(j,iglob) = speed * real(vec(j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
               end do
            else
               do j = 1, 3
                  v(j,iglob) = 0.0_re_p
                  a(j,iglob) = 0.0_re_p
               end do
            end if
         end do
!$acc update device(v,a) async
      end if
#endif

!$acc end data
      deallocate (derivs)
      if (use_rattle) call rattle2_novir(dt)
      if (nuse .eq. n)  call mdrestgpu (0)

   else
      if (verbose.and.rank.eq.0 .and. (.not. path_integral_md) )&
         &write(*,33) filename(1:leng)
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanicstep(0)
      call nblist(0)
      if (use_rattle) call rattle_positions
!
!     set velocities and accelerations for cartesian dynamics
!
      allocate (derivs(3,nbloc))
!$acc data create(e,derivs) &
!$acc     present(glob,mass,v,a,samplevec)
!
      siz_=3*nbloc
      call set_to_zero1m(derivs,int(siz_),main_work%queue)
      call allocstep
      call gradient (e,derivs)
      call comm_forces(derivs,cNBond)
      if (ftot_l) then
         call get_ftot (derivs,nbloc)
         siz_ = dr_stride3
         call set_to_zero1_md(de_tot, int(siz_), main_work%queue)
!$acc wait(main_work%queue)
      end if

      ! Debug informations
      if(deb_Energy) call info_energy(rank)
      if(deb_Force)  call info_forces(cDef)
      if (nproc.eq.1.and.tinkerdebug.eq.64) call prtEForces(derivs,e)
!
#ifdef _OPENACC
!     velocities of all the atoms, read by global atom, from the stream
!     shared by the processes (drawn on the host with HOST-RANDOM-PLATFORM)
         if (.not.shared_noise_started()) &
            &call start_shared_noise(merge(MPI_COMM_WORLD,get_domain_comm(),&
            &path_integral_md))
         allocate(speedvec(n))
!$acc data create(speedvec) async
         call rand_unit_shared(samplevec,n,main_work%queue)
         call maxwell_shared(mass,kelvin,n,speedvec,main_work%queue)
!$acc parallel loop collapse(2) async
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (use(iglob)) then
                  v(j,iglob) = speedvec(iglob)&
                     &* real(samplevec(3*(iglob-1)+j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
                  aalt(j,iglob) = a(j,iglob)
               else
                  v(j,iglob)    = 0.0_re_p
                  a(j,iglob)    = 0.0_re_p
                  aalt(j,iglob) = 0.0_re_p
               end if
            end do
         end do
!$acc end data
         deallocate(speedvec)
#endif
#ifndef _OPENACC
      if (host_rand_platform) then
!$acc wait
!$acc update host(glob,derivs,a)
         do i = 1, nloc
            iglob = glob(i)
            if (use(iglob)) then
               speed = maxwell (mass(iglob),kelvin)
               call ranvec (vec)
               do j = 1, 3
                  v(j,iglob) = speed * real(vec(j),r_p)
                  a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
                  aalt(j,iglob) = a(j,iglob)
               end do
            else
               do j = 1, 3
                  v(j,iglob)    = 0.0_re_p
                  a(j,iglob)    = 0.0_re_p
                  aalt(j,iglob) = 0.0_re_p
               end do
            end if
         end do
!$acc update device(v,a,aalt)
      end if
#endif
!$acc end data
      deallocate (derivs)
      if (use_rattle) call rattle2_novir(dt)
      if (nuse .eq. n)  call mdrestgpu (0)
   end if
!
   if (.not.exist) then
      if (track_mds) call init_rand_engine
#ifdef _OPENACC
      if (track_mds) call reset_curand_seed
#endif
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

!
!     initialize langevin piston
!
   if (use_piston) call initialize_langevin_piston()

   !dshort=1. if not respa(1); !dinter=1. if not respa1
   if(ir) then
      if (use_reps) then
         write(0,*) "Error: IR not compatible with replicas yet"
         call fatal
      endif
      call initialize_spectra(dt/dshort/dinter)
   endif

   if(qtb_thermostat) then
      call check_qtb_compatibility()
      !dshort=1. if not respa(1); !dinter=1. if not respa1
      call qtbinit(dt/dinter/dshort)
   else
      corr_fact_qtb=1.d0
      use_corr_fact_qtb=.FALSE.
   endif

   if (use_reps) call mdinitreps
!
!     Re-Enable COLVARS if necessary
!
   use_colvars = s_colvars
!
!     Colvars step zero on the starting coordinates, those of each replica
!     after mdinitreps; PIMD evaluates Colvars on the centroid and has its
!     own step zero, at the end of mdinitbead (colvars_step_zero_pi)
!
   if (app_id.ne.pimd_a) call colvars_step_zero

contains

   ! A malformed value keeps the legacy non-fatal warning.
   subroutine warn_unread_key()
      if (failed(key_status)) write(*,*) "Warning: ", trim(key_status%message)
   end subroutine warn_unread_key
end

subroutine check_qtb_compatibility()
   use domdec
   use beads, only: path_integral_md
   use tinheader
   use replicas, only : use_reps
   use freeze, only: use_rattle
   use bath, only: barostat, isobaric
   use mdstuf, only: integrate
   implicit none

   if(ranktot/=0) return

   if(path_integral_md .and. isrel_build) then
      write(0,*) 'PIQTB not available yet!'
      __TINKER_FATAL__
   endif

   if (use_reps) then
      write(0,*) "Error: QTB not compatible with replicas yet"
      __TINKER_FATAL__
   endif

   if(use_rattle) then
      write(0,*) "Error: QTB not compatible with RATTLE"
      __TINKER_FATAL__
   endif

   if(isobaric .AND. barostat /= 'LANGEVIN') then
      write(0,*) "Error: QTB only compatible",&
         &" with LANGEVIN barostat"
      __TINKER_FATAL__
   endif

   if(.NOT. (integrate.eq."BAOAB"&
      &.OR. integrate.eq."BAOABRESPA"&
      &.OR. integrate.eq."BAOABRESPA1" )) then

      write(0,*) "Error: QTB only compatible with ",&
         &"BAOAB, BAOABRESPA and BAOABRESPA1 integrators"
      __TINKER_FATAL__
   endif

end subroutine check_qtb_compatibility
!
subroutine info_atoms
   use atoms ,only: n
   use angang,only: nangang
   use angle ,only: nangle
   use bitor ,only: nbitor
   use bond  ,only: nbond
   use bound ,only: use_polymer
   use tors  ,only: ntors
   implicit none

543 format (A15,I12)

   print 543, "n",n
   print 543, "nangle",nangle
   print 543, "ntors",ntors
   print 543, "nbitor",nbitor
   print 543, "nangang",nangang
end subroutine

 ! Update fuse_bonded flag
subroutine up_fuse_bonded
   use bound
   use group
   use inform
   use config ,only: fetch_key
   use potent
   use status ,only: failed,status_t
   use virial
   use sizes  ,only: tinkerdebug
   implicit none
   logical auth
   type(status_t) key_status

   if (disable_fuse_bonded) then
      fuse_bonded=.false.
      return
   endif

#ifdef _OPENACC
   call fetch_key('FUSE-BONDED',auth,key_status,default=.true.)
   if (failed(key_status)) then
      write(0,'(/,a)') trim(key_status%message)
      call fatal
   end if
   if (tinkerdebug.gt.0.and..not.auth)&
      &print*, ' KEY! disable fuse bonded'

   if (auth.and..not.deb_Energy.and..not.use_polymer.and..not.&
      &use_group.and.&
      &(use_bond.or.use_urey.or.use_opbend.or.use_strbnd.or.use_angle&
      &.or.use_tors.or.use_pitors.or.use_tortor&
      &.or.use_improp.or.use_imptor)) then
      fuse_bonded=.true.
   else
      fuse_bonded=.false.
   end if
#endif
end subroutine
