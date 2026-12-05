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
!> @file pimd.f90
!> @brief Path integral molecular dynamics program.
!
!> @brief Path integral molecular dynamics program: initializes MPI
!> (MPI_THREAD_MULTIPLE), runs pimd_bis and finalizes MPI.
!> @ingroup programs
program pimd
   use mpi
   implicit none
   integer ierr,nthreadsupport
!      call MPI_INIT(ierr)
   call MPI_INIT_THREAD(MPI_THREAD_MULTIPLE,nthreadsupport,ierr)
   call pimd_bis
   call MPI_BARRIER(MPI_COMM_WORLD,ierr)
   call MPI_FINALIZE(ierr)
end
!
!> @brief Computes a path integral molecular dynamics trajectory of the
!> ring polymer, in the NVT or NPT ensemble.
!>
!> The command line gives the number of steps, the time step (fs), the
!> time between dumps (ps), the ensemble (2 NVT or 4 NPT; periodic
!> systems only), the temperature (K) and, for NPT, the pressure (atm).
!> Only the BAOAB and BAOABRESPA integrators and the Langevin barostat
!> are supported; RATTLE is refused. Optionally adds a buffer
!> \f$ 2\hbar/\sqrt{12 k_B T} \f$ to the neighbor list buffer, handles
!> Colvars and lambda dynamics, and prints timings every iprint steps.
!> Collective over all MPI processes.
!> @ingroup programs
subroutine pimd_bis
   use atoms
   use bath
   use beads
   use bound
   use boxes
   use domdec
   use keys
   use inform
   use iounit
   use mdstuf
   use commstuffpi
   use moldyn
   use neigh
   use timestat
   use mpi
   use cutoff
   use ascii, only: int_to_str
   use qtb, only: adaptive_qtb,piqtb
   use units
   use potent
   use freeze, only: use_rattle
   use usage, only: nuse
   use mutant
#ifdef COLVARS
   use colvars
   use utilbaoabpi, only: prepare_colvars_pi
   use wrapgroups, only: wrap_bcast
#endif
   implicit none
   integer istep,nstep,ierr
   integer mode
   real*8 dtdump,time0,time1,bufpi
   logical exist,query
   character*240 string
   logical pi_isobaric
   TYPE(POLYMER_COMM_TYPE), save :: polymer,polymer_ctr
   INTERFACE
!> @brief Interface of baoabpi: one BAOAB time step of the ring polymer.
!> @param[in,out] polymer ring polymer
!> @param[in,out] polymer_ctr contracted ring polymer
!> @param[in] istep index of the current time step
!> @ingroup nqe
      subroutine baoabpi(polymer,polymer_ctr,istep)
         import :: POLYMER_COMM_TYPE
         TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer,polymer_ctr
         integer, intent(in) :: istep
      end subroutine baoabpi
!> @brief Interface of baoabrespapi: one multiple time step BAOAB-RESPA
!> time step of the ring polymer.
!> @param[in,out] polymer ring polymer
!> @param[in,out] polymer_ctr contracted ring polymer
!> @param[in] istep index of the current time step
!> @ingroup nqe
      subroutine baoabrespapi(polymer,polymer_ctr,istep)
         import :: POLYMER_COMM_TYPE
         TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer,polymer_ctr
         integer, intent(in) :: istep
      end subroutine baoabrespapi
   END INTERFACE

   path_integral_md=.TRUE.
!
!
1000 Format(' Time for 100 Steps: ',f15.4,/,&
   &' Ave. Time per step: ',f15.4)
1010 Format(' ns per day: ',f15.4)
   ! Sign running program
   app_id = pimd_a
!
!     set up the structure and molecular mechanics calculation
!
   call initial
   call init_keys
   call read_bead_config
   call getxyz
   call initmpi
   call MPI_BARRIER(MPI_COMM_WORLD,ierr)

   if(nproctot==1) pi_comm_report=.FALSE.
   if(pi_comm_report) then
      open(newunit=pi_comm_unit,&
      &file="comm_report_rank"//int_to_str(ranktot)//".out")
   endif

   call cutoffs
   call unitcell
   call lattice
!
!     get parameters
!
   call mechanic
!
!     setup for MPI
!
!
!     get nprocforce to do correct allocation of MPI arrays
!
   call drivermpi
   call kewald_2
   call reinitnl(0)
   call mechanic_init_para
!
!     allocate some arrays
!
   if (allocated(v)) deallocate (v)
   allocate (v(3,n))
   if (allocated(a)) deallocate (a)
   allocate (a(3,n))
   if (allocated(aalt)) deallocate (aalt)
   allocate (aalt(3,n))
!
   a = 0d0
   v = 0d0
   aalt = 0d0
!
   call nblist(0)
!
!     initialize the temperature, pressure and coupling baths
!
   kelvin = 0.0d0
   atmsph = 0.0d0
   isothermal = .false.
   isobaric = .false.
!
!     initialize the simulation length as number of time steps
!
   query = .true.
   call nextarg (string,exist)
   if (.not.exist)  then
     if (rank.eq.0) write (iout,*) 'You Need To Enter the Number of Steps'
     call MPI_BARRIER(COMM_TINKER,ierr)
     call fatal
   else
!   if (exist) then
      read (string,*,err=10,end=10)  nstep
      query = .false.
   end if
10 continue
!   call nextarg (string,exist)
!   if (exist) then
!      read (string,*,err=10,end=10)  nstep
!      query = .false.
!   end if
!10 continue
!   if (query) then
!      write (iout,20)
!20    format (/,' Enter the Number of Dynamics Steps to be',&
!      &' Taken :  ',$)
!      read (input,30)  nstep
!30    format (i10)
!   end if

!
!     get the length of the dynamics time step in picoseconds
!
   dt = -1.0d0
   call nextarg (string,exist)
   if (.not.exist)  then
     if (rank.eq.0) write (iout,*) 'You Need To Enter the Time Step Length in Femtoseconds'
     call MPI_BARRIER(COMM_TINKER,ierr)
     call fatal
   else
     read (string,*,err=40,end=40)  dt
   end if
40 continue
!   if (exist)  read (string,*,err=40,end=40)  dt
!40 continue
!   do while (dt .lt. 0.0d0)
!      write (iout,50)
!50    format (/,' Enter the Time Step Length in Femtoseconds',&
!      &' [1.0] :  ',$)
!      read (input,60,err=70)  dt
!60    format (f20.0)
!      if (dt .le. 0.0d0)  dt = 1.0d0
!70    continue
!   end do
   dt = 0.001d0 * dt
!
!     enforce bounds on thermostat and barostat coupling times
!
   tautemp = max(tautemp,dt)
   taupres = max(taupres,dt)
!
!     set the time between trajectory snapshot coordinate dumps
!
   dtdump = -1.0d0
   call nextarg (string,exist)
   if (.not.exist) then
     if (rank.eq.0) write (iout,*) 'You Need To Enter the Time Between Dumps in Picoseconds'
     call MPI_BARRIER(COMM_TINKER,ierr)
     call fatal
   else
     read (string,*,err=80,end=80)  dtdump
   end if
80 continue
!   if (exist)  read (string,*,err=80,end=80)  dtdump
!80 continue
!   do while (dtdump .lt. 0.0d0)
!      write (iout,90)
!90    format (/,' Enter Time between Dumps in Picoseconds',&
!      &' [0.1] :  ',$)
!      read (input,100,err=110)  dtdump
!100   format (f20.0)
!      if (dtdump .le. 0.0d0)  dtdump = 0.1d0
!110   continue
!   end do
   iwrite = nint(dtdump/dt)
!
!     get choice of statistical ensemble for periodic system
!
   if (use_bounds) then
      mode = -1
      call nextarg (string,exist)
      if (.not.exist) then
        if (rank.eq.0) write (iout,*) 'You Need To Enter the Statistical Ensemble:'
        if (rank.eq.0) write (iout,130)
130      format (/,' Available Statistical Mechanical Ensembles :',&
         &//,4x,'(1) Microcanonical (NVE)',&
         &/,4x,'(2) Canonical (NVT)',&
         &/,4x,'(4) Isothermal-Isobaric (NPT)')
        call MPI_BARRIER(COMM_TINKER,ierr)
        call fatal
      else
        read (string,*,err=120,end=120)  mode
      end if
120   continue
!   if (use_bounds) then
!      mode = -1
!      call nextarg (string,exist)
!      if (exist)  read (string,*,err=120,end=120)  mode
!120   continue
!      do while (mode.lt.1 .or. mode.gt.4)
!         write (iout,130)
!130      format (/,' Available Statistical Mechanical Ensembles :',&
!         &//,4x,'(1) Microcanonical (NVE)',&
!         &/,4x,'(2) Canonical (NVT)',&
!         &/,4x,'(3) Isoenthalpic-Isobaric (NPH)',&
!         &/,4x,'(4) Isothermal-Isobaric (NPT)',&
!         &//,' Enter the Number of the Desired Choice',&
!         &' [1] :  ',$)
!         read (input,140,err=150)  mode
!140      format (i10)
         if (mode .le. 0)  mode = 1
!150      continue
!      end do
      if (mode.eq.2 .or. mode.eq.4) then
         isothermal = .true.
         kelvin = -1.0d0
         call nextarg (string,exist)
         if (.not.exist) then
           if (rank.eq.0) write (iout,*) 'You Need To Enter the Temperature in Kelvin'
           call MPI_BARRIER(COMM_TINKER,ierr)
           call fatal
         else
           read (string,*,err=170,end=170)  kelvin
         end if
170      continue
!      if (mode.eq.2 .or. mode.eq.4) then
!         isothermal = .true.
!         kelvin = -1.0d0
!         call nextarg (string,exist)
!         if (exist)  read (string,*,err=170,end=170)  kelvin
!170      continue
!         do while (kelvin .lt. 0.0d0)
!            write (iout,180)
!180         format (/,' Enter the Desired Temperature in Degrees',&
!            &' K [298] :  ',$)
!            read (input,190,err=200)  kelvin
!190         format (f20.0)
            if (kelvin .le. 0.0d0)  kelvin = 298.0d0
!200         continue
!         end do
!      end if
!      if (mode.eq.1 .or. mode.eq.3) then
!         if(ranktot.eq.0) then
!            write(iout,*) 'NVE, NPH and NPT not implemented yet!'
!            call fatal
!         endif
      endif
      if (mode.eq.4) then
         isobaric = .true.
         atmsph = -1.0d0
         call nextarg (string,exist)
         if (.not.exist) then
           if (rank.eq.0) write (iout,*) 'You Need To Enter the Pressure in Atm'
           call MPI_BARRIER(COMM_TINKER,ierr)
           call fatal
         else 
           read (string,*,err=210,end=210)  atmsph
         end if
210      continue
!         do while (atmsph .lt. 0.0d0)
!            write (iout,220)
!220         format (/,' Enter the Desired Pressure in Atm',&
!            &' [1.0] :  ',$)
!            read (input,230,err=240)  atmsph
!230         format (f20.0)
            if (atmsph .le. 0.0d0)  atmsph = 1.0d0
!240         continue
!         end do
      end if
   end if
!      if (mode.eq.4) then
!         isobaric = .true.
!         atmsph = -1.0d0
!         call nextarg (string,exist)
!         if (.not.exist) then
!           if (rank.eq.0) write (iout,*) 'You Need To Enter the Pressure in Atm'
!           call MPI_BARRIER(COMM_TINKER,ierr)
!           call fatal
!         else 
!           read (string,*,err=210,end=210)  atmsph
!         end if
!210      continue
!      if(mode.eq.4) then
!         isobaric = .true.
!         atmsph = -1.0d0
!         call nextarg (string,exist)
!         if (exist)  read (string,*,err=210,end=210)  atmsph
!210      continue
!         do while (atmsph .lt. 0.0d0)
!            write (iout,220)
!220         format (/,' Enter the Desired Pressure in Atm',&
!            &' [1.0] :  ',$)
!            read (input,230,err=240)  atmsph
!230         format (f20.0)
!            if (atmsph .le. 0.0d0)  atmsph = 1.0d0
!240         continue
!         end do
!      end if
!   end if
!!
!!     use constant energy or temperature for nonperiodic system
!!
!   if (.not. use_bounds) then
!      mode = -1
!      call nextarg (string,exist)
!      if (exist)  read (string,*,err=250,end=250)  mode
!250   continue
!      do while (mode.lt.1 .or. mode.gt.2)
!         write (iout,260)
!260      format (/,' Available Simulation Control Modes :',&
!         &//,4x,'(1) Constant Total Energy Value (E)',&
!         &/,4x,'(2) Constant Temperature via Thermostat (T)',&
!         &//,' Enter the Number of the Desired Choice',&
!         &' [1] :  ',$)
!         read (input,270,err=280)  mode
!270      format (i10)
!         if (mode .le. 0)  mode = 1
!280      continue
!      end do
!      if (mode .eq. 2) then
!         isothermal = .true.
!         kelvin = -1.0d0
!         call nextarg (string,exist)
!         if (exist)  read (string,*,err=290,end=290)  kelvin
!290      continue
!         do while (kelvin .lt. 0.0d0)
!            write (iout,300)
!300         format (/,' Enter the Desired Temperature in Degrees',&
!            &' K [298] :  ',$)
!            read (input,310,err=320)  kelvin
!310         format (f20.0)
!            if (kelvin .le. 0.0d0)  kelvin = 298.0d0
!320         continue
!         end do
!      end if
!   end if
!
!     the ring polymer is thermostatted at kelvin: no NVE dynamics, and
!     no nonperiodic system (whose ensemble is not read)
!
   if (.not.isothermal) then
      if (ranktot.eq.0) write(iout,'(a)') ' PIMD needs a periodic system'&
      &//' and the NVT (2) or NPT (4) ensemble'
      call fatal_all
   end if
!
!     setup dynamics
!
   call reset_observables(.true.)
   call allocpi(polymer,polymer_ctr)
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
      end if
   endif

   call mdinit
   if (add_buffer_pi .and. ranktot.eq.0) write(*,*) 'with nlupdate = ',ineigup
   if (integrate.ne.'BAOAB' .and. integrate.ne.'BAOABRESPA') then
      if (ranktot.eq.0) write(iout,'(a)') ' Unknown integrator '&
      &//trim(integrate)//' for PIMD (BAOAB or BAOABRESPA)'
      call fatal_all
   end if
   if (use_rattle) then
      if (ranktot.eq.0) write(iout,'(a)') ' RATTLE is not available with PIMD'
      call fatal_all
   end if
!
!     the PIMD steps and estimators move and count every atom
!
   if (nuse.ne.n) then
      if (ranktot.eq.0) write(iout,'(a)') ' Inactive atoms (ACTIVE, INACTIVE,'&
      &//' SPHERE) are not available with PIMD'
      call fatal_all
   end if
   call mdinitbead(polymer)

#ifdef COLVARS
   dt_sim = dt*1000d0
!
!     only the master does colvars computations, but other ranks need to allocate coord arrays
!
   if (ranktot.eq.0) then
      call allocate_colvars
   end if
   call MPI_BCAST(use_colvars,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
   if (use_colvars) then
      call MPI_BCAST(ncvatoms,1,MPI_INT,0,MPI_COMM_WORLD,ierr)
      if (ranktot.gt.0) then
         allocate (cvatoms_ids(ncvatoms))
      end if
      call MPI_BCAST(cvatoms_ids,ncvatoms,MPI_INT,0,MPI_COMM_WORLD,&
      &ierr)
!
!       the ranks that write beads call boundspi: they need the wrapping
!       blocks that Colvars defined on the master
!
      call wrap_bcast(MPI_COMM_WORLD)
      if (ranktot.gt.0) then
         allocate (cv_pos(3,ncvatoms))
         allocate (decv(3,ncvatoms),decv_tot(3,ncvatoms))
         cv_pos = 0d0
         decv = 0d0
         decv_tot = 0d0
      end if
!
!       Colvars step zero on the starting coordinates, before the first MD
!       step: after a restart, Colvars checks them against its state file,
!       and lambda dynamics takes its starting lambda from it; the bias
!       forces of this evaluation are not applied
!
      call prepare_colvars_pi(polymer)
      if (ranktot.eq.0) call compute_colvars_step_zero_tinker()
      if (use_lambdadyn) then
         call MPI_BCAST(lambda,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
         call def_lambdadyn(ranktot)
      end if
   end if
#endif
#ifndef COLVARS
   if (use_lambdadyn) then
      if (ranktot.eq.0) then
         write(iout,*) 'cannot run lambda dynamics without colvars'
      end if
      call fatal
   end if
#endif

   !if(qtb_thermostat) then
   !  if(ranktot==0) then
   !    write(0,*) 'PIQTB not available yet!'
   !    call fatal
   !  endif
   !endif


   pi_isobaric=isobaric
   if(isobaric) then
      if(pi_start_isobaric>dt) isobaric=.FALSE.
      !masspiston=masspiston*nbeads
      !vextvol=vextvol*sqrt(real(nbeads,8))
      if(ranktot.eq.0 .and. barostat/='LANGEVIN') then
         write(0,*) "Error: PIMD only compatible"&
         &//" with langevin barostat yet"
         call fatal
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
      endif
      write(iout,*)
   endif

!
!     integrate equations of motion to take a time step
!
   time0=mpi_wtime()
   do istep = 1, nstep

      if(istep*dt>pi_start_isobaric) isobaric=pi_isobaric

      ! perform a step of PIMD integration
      if(integrate.eq.'BAOAB') then
         call baoabpi(polymer,polymer_ctr,istep)
      elseif(integrate.eq.'BAOABRESPA') then
        call baoabrespapi(polymer,polymer_ctr,istep)
      endif

      if (mod(istep,iprint).eq.0) then
         time1 = mpi_wtime()
         timestep = time1-time0
         if (ranktot.eq.0) then
            call MPI_REDUCE(MPI_IN_PLACE,timestep,1,MPI_REAL8,MPI_SUM,&
            &0,MPI_COMM_WORLD,ierr)
         else
            call MPI_REDUCE(timestep,timestep,1,MPI_REAL8,MPI_SUM,0,&
            &MPI_COMM_WORLD,ierr)
         end if
         if (ranktot.eq.0) then
            write(6,1000) (timestep)/nproctot&
            &,(timestep)/dble(nproctot*iprint)
            write(6,1010) 86400*dt*dble(iprint*nproctot)/(1000*timestep)
         end if
         time0 = time1
      end if
   end do
#ifdef COLVARS
!
!     end the Colvars run (final output and restart files)
!
   if (rank.eq.0) call delete_colvars
#endif

!     perform any final tasks before program exit
!
   call final

end subroutine




