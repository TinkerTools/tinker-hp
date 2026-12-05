!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  program pimd  --  run pimd molecular or stochastic dynamics  ##
!     ##                                                               ##
!     ###################################################################
!
!
!     "pimd" computes a molecular dynamics trajectory
!     in one of the standard statistical mechanical ensembles and using
!     any of several possible integration methods
!
!
#include "tinker_macro.h"
program pimd
   use mpi
   use config, only: raw_cli_t, capture_raw_cli
   use iounit, only: iout
   use mdevice, only: bind_device
   use status, only: failed, status_t
   implicit none
   integer ierr,nthreadsupport,world_rank
   type(raw_cli_t) :: raw_cli
   type(status_t) :: status_value
   call bind_device(status_value)
   if (failed(status_value)) stop 1
   call capture_raw_cli(raw_cli)
   call MPI_INIT(ierr)
!      call MPI_INIT_THREAD(MPI_THREAD_MULTIPLE,nthreadsupport,ierr)
   call MPI_COMM_RANK(MPI_COMM_WORLD,world_rank,ierr)
   iout = 6
   call pimd_bis(raw_cli,status_value)
   if (failed(status_value)) then
      if (world_rank.eq.0) write(iout,*) trim(status_value%message)
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      call MPI_FINALIZE(ierr)
      stop 1
   end if
   call MPI_BARRIER(MPI_COMM_WORLD,ierr)
   call MPI_FINALIZE(ierr)
end
!
subroutine pimd_bis(raw_cli,status_value)
   use atomsMirror
   use bath
   use beads
   use bound
   use boxes, only: volbox
   use cutoff
   use domdec
   use inform
   use config, only: config_t, raw_cli_t, parse_pimd_cli
   use initialization, only: initialize, pimd_application
   use mdevice, only: channel_t, finalize_device
   use parallel, only: parallel_t, domain_size, release, replica_handle, replica_rank, replica_size
   use status, only: failed, status_t, enrich_status
   use structure, only: structure_t
   use iounit
   use mdstuf
   use moldyn
   use neigh
   use timestat
   use mpi
   use neigh, only: lbuffer
   use tinMemory
   use tinheader
   use ascii, only: int_to_str
   use utils, only: set_to_zero2m
   use units
   use usage, only: nuse
   use freeze, only: use_rattle
   use qtb, only: qtb_thermostat,adaptive_qtb,piqtb, configure_piqtb_communication, &
      &clear_piqtb_communication
   use commstuffpi
   use virial, only: use_virial
   implicit none
   integer i,istep,nstep,ierr,k,ibead,ibeadglob!,nstep_therm
   integer iglob
   integer mode,next,nseg
   real(r_p) dt,dtdump,time0,time1,timestep
   real(r_p) timestep_fs,temperature,pressure
   ! sum over the processes, not in place (cmake/TinkerHPProgramSymbols.map)
   real(r_p) timestep_sum
   logical restart,restart_bead
   character*20 keyword
   character*240 record
   real(r_p) maxwell
   integer nbeads_para,j,iloc
   logical :: pi_isobaric,only_long
   real(t_p) :: bufpi
   type(raw_cli_t), intent(in) :: raw_cli
   type(config_t) :: configuration
   type(structure_t) :: molecular_structure
   type(parallel_t) :: platform
   type(channel_t) :: main_work
   type(status_t) :: cleanup_status
   type(status_t), intent(out) :: status_value

   path_integral_md=.TRUE.
!
!     parse the PIMD command-line values without mutating raw argv
!
   call parse_pimd_cli(raw_cli,nstep,timestep_fs,dtdump,mode,&
      &temperature,pressure,status_value)
   if (failed(status_value)) then
      call enrich_status(status_value,'PIMD Command Line')
      return
   end if
!
1000 Format(' Time for ',I4,' Steps: ',f15.4,/,&
      &' Ave. Time per step: ',f15.4)
1010 Format(' ns per day: ',f15.4)
!
!     set up the structure and molecular mechanics calculation
!
   call initialize(pimd_application, raw_cli, configuration, molecular_structure, &
      &platform, main_work, status_value)
   if (failed(status_value)) return
   call configure_piqtb_communication(replica_handle(platform), replica_size(platform), &
      &replica_rank(platform), domain_size(platform))

   write(*,*) ranktot,'polymer',nproc_polymer,rank_polymer
   write(*,*) ranktot,'spatial',nproc,rank

   if(nproctot==1) pi_comm_report=.FALSE.
   if(pi_comm_report) then
      open(newunit=pi_comm_unit,&
         &file="comm_report_rank"//int_to_str(ranktot)//".out")
   endif

   call nblist(0)
!
!     initialize the temperature, pressure and coupling baths
!
   kelvin = 0.0
   atmsph = 0.0
   isothermal = .false.
   isobaric = .false.
!
!     set the time step, the thermostat and barostat coupling times
!     and the dump interval from the parsed command-line values
!
   dt = 0.001 * timestep_fs
   tautemp = max(tautemp,dt)
   taupres = max(taupres,dt)
   iwrite = nint(dtdump/dt)
!
!     apply the choice of statistical ensemble
!
   if (mode.eq.2 .or. mode.eq.4) then
      isothermal = .true.
      kelvin = temperature
   end if
   if (mode.eq.1 .or. mode.eq.3) then
      if (ranktot.eq.0) &
         write(iout,*) ' ERROR! NVE, NPH and NPT not implemented yet!'
      __TINKER_FATAL__
   endif
   if (mode.eq.4) then
      isobaric = .true.
      atmsph   = pressure
   end if
!  end if
!
!     use constant energy or temperature for nonperiodic system
!
!   if (.not. use_bounds) then
!      mode = -1
!      call nextarg (string,exist)
!      if (exist)  read (string,*,err=250,end=250)  mode
!250   continue
!      do while (mode.lt.1 .or. mode.gt.2)
!         write (iout,260)
!260      format (/,' Available Simulation Control Modes :',&
!            &//,4x,'(1) Constant Total Energy Value (E)',&
!            &/,4x,'(2) Constant Temperature via Thermostat (T)',&
!            &//,' Enter the Number of the Desired Choice',&
!            &' [1] :  ',$)
!         read (input,270,err=280)  mode
!270      format (i10)
!         if (mode .le. 0)  mode = 1
!280      continue
!      end do
!      if (mode .eq. 2) then
!         isothermal = .true.
!         kelvin = -1.0
!         call nextarg (string,exist)
!         if (exist)  read (string,*,err=290,end=290)  kelvin
!290      continue
!         do while (kelvin .lt. 0.0)
!            write (iout,300)
!300         format (/,' Enter the Desired Temperature in Degrees',&
!               &' K [298] :  ',$)
!            read (input,310,err=320)  kelvin
!310         format (f20.0)
!            if (kelvin .le. 0.0)  kelvin = 298.0
!320         continue
!         end do
!      end if
!   end if
!
!     setup dynamics
!
   call reset_observables(.true.)
   call allocpi(status_value)
   if (failed(status_value)) return
   if(centroid_longrange) then
      use_shortmlist = use_mlist
      use_shortclist = use_clist
      use_shortvlist = use_vlist
   endif

   if(add_buffer_pi) then
      bufpi = 2.d0*hbar_planck/sqrt(12.d0*boltzmann*kelvin)
      call update_lbuffer(lbuffer+bufpi)
      if (ranktot.eq.0) then
         write(*,*) 'Added buffer of ',bufpi,' Angstroms'
         write(*,*) 'The buffer is now ',lbuffer,' Angstroms'
         write(*,*) 'with nlupdate = ',ineigup
      end if
   endif

   call mdinit(dt)
!
!     stop on every process before the beads are set up
!
   if (integrate.ne.'BAOAB' .and. integrate.ne.'BAOABRESPA') then
      if (ranktot.eq.0) write(iout,'(a)') ' Unknown integrator '&
         &//trim(integrate)//' for PIMD (BAOAB or BAOABRESPA)'
      call fatal
   end if
   if (use_rattle) then
      if (ranktot.eq.0) write(iout,'(a)')&
         &' RATTLE is not available with PIMD'
      call fatal
   end if
!
!     the PIMD steps and estimators move and count every atom
!
   if (nuse.ne.n) then
      if (ranktot.eq.0) write(iout,'(a)') ' Inactive atoms (ACTIVE, INACTIVE,'&
         &//' SPHERE) are not available with PIMD'
      call fatal
   end if
   call mdinitbead(dt,polymer_main)

   pi_isobaric=isobaric
   if(isobaric) then
      if(pi_start_isobaric>dt) isobaric=.FALSE.
      !masspiston=masspiston*nbeads
      !vextvol=vextvol*sqrt(real(nbeads,r_p))
      if(ranktot.eq.0 .and. barostat/='LANGEVIN') then
         write(0,*) "Error: PIMD only compatible"&
            &//" with langevin barostat yet"
         call fatal
      endif
   endif

   only_long = centroid_longrange .and.&
      &(.not. (contract.and.nbeads_ctr==1) )
   if(only_long .and. polar_allbeads) then
      if(ranktot==0 .and. use_virial) then
         write(0,*) "Warning: centroid polarization contribution "//&
            &"to the virial might not be accurate !"//&
            &" Pressure could be WRONG !"
      endif
   endif

!
!     print out a header line for the dynamics computation
!

   if(ranktot==0) then
      write(iout,*)
      write(iout,'(A)')&
         &' Path Integral MD trajectory via the '&
         &//trim(integrate)//' algorithm'
      write(iout,'(A,i3,A)', advance="no")&
         &'  - with ',nbeads,' beads'
      if(contract) then
         write(iout,'(A,i3,A)', advance="no")&
            &' and ',nbeads_ctr,' contracted beads'
      endif
      write(iout,*)
      if (piqtb) then
         if (adaptive_qtb) then
            write(iout,'(A)')&
               &'  - with adaptive PI-QTB thermostat'
         else
            write(iout,'(A)')&
               &'  - with PI-QTB thermostat'
         endif
      endif
      if(cay_correction) then
         write(iout,'(A)')&
            &'  - using CAY correction for fluctuation modes'
      endif
      if(centroid_longrange) then
         write(iout,'(A)')&
            &'  - long-range interactions on centroid only'
         if(.not. polar_allbeads) then
            write(iout,'(A)') '  - polarization on centroid only'
         endif
      endif
      write(iout,*)
   endif

!
!     integrate equations of motion to take a time step
!

   time0 = 0 !mpi_wtime()
   do istep = 1, nstep
      step_c = istep
      call timer_enter( timer_timestep )

      if(istep*dt>pi_start_isobaric) isobaric=pi_isobaric

      ! perform a step of PIMD integration
      if(integrate.eq.'BAOAB') then
         call baoabpi(istep,dt)
      elseif(integrate.eq.'BAOABRESPA') then
         call baoabrespapi(istep,dt)
      endif

      call timer_exit( timer_timestep )

      if (mod(istep,iprint).eq.0) then
         time1 = timer_get_total( timer_timestep )
         timestep = time1-time0
         time0 = time1
         call MPI_REDUCE(timestep,timestep_sum,1,MPI_REAL8,MPI_SUM,&
            &0,MPI_COMM_WORLD,ierr)
         if (ranktot.eq.0) timestep = timestep_sum
         if (verbose.and.ranktot.eq.0) then
            write(6,1000) iprint, (timestep)/nproctot,(timestep)/&
               &dble(nproctot*iprint)
            write(6,1010) 86400*dt*real(iprint*nproctot,t_p)/&
               &(1000*timestep)
         end if
      end if

      ! Abort if any problem detected
      if (abort) call fatal
   end do

!     perform any final tasks before program exit
!
   call clear_piqtb_communication()
   call final(status_value)
   call finalize_device(cleanup_status)
   call release(platform, cleanup_status)
   if (failed(cleanup_status)) status_value = cleanup_status

end subroutine
