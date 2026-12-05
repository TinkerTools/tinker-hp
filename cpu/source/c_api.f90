!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module c_api  --  C interface of Tinker-HP (tinkerhp.h)     ##
!     ##                                                              ##
!     ##################################################################
!
!
!     C interface of Tinker-HP (include/tinkerhp.h), used by the Python
!     package: setup, evaluations, dynamics, minimization and the QM/MM
!     extension. The setters and getters are in c_api_setup.f90
!
!> @file c_api.f90
!> @brief C API of libtinkerhp.so: loading, setup, energy and gradient,
!> dynamics, minimization and QM/MM entry points.
!
!> @brief Fortran side of the C interface of libtinkerhp.so (include/tinkerhp.h)
!> and of the Python glue.
!>
!> Bind(c) entry points thp_* for loading a system, setting it up, evaluating
!> the energy and gradient, running dynamics and minimizations, and the QM/MM
!> extension (external potentials and fields, Ewald far field). Error messages
!> go through py_error; the functions return 0 on success.
!> @ingroup api
module c_api
  use iso_c_binding
  use inform
  implicit none
contains

!subroutine initialize_mpi
!  use mpi
!  implicit none
!  integer :: ierr
!  call MPI_INIT(ierr)
!end subroutine initialize_mpi
!
!subroutine finalize_mpi
!  use mpi
!  implicit none
!  integer :: ierr
!  call MPI_FINALIZE(ierr)
!end subroutine finalize_mpi
!> @brief Initializes MPI unless the caller already did, and records whether
!> Tinker-HP owns it (py_mpi_owned).
!> @ingroup api
subroutine initialize_mpi
  use mpi
  use pyoverride, only: py_mpi_owned
  implicit none
  integer :: ierr
  logical :: is_init

  call MPI_INITIALIZED(is_init, ierr)
  if (.not. is_init) then
     call MPI_INIT(ierr)
     py_mpi_owned = .true.
  end if
end subroutine initialize_mpi

!> @brief Finalizes MPI if it is initialized and not yet finalized.
!> @ingroup api
subroutine finalize_mpi
  use mpi
  implicit none
  integer :: ierr
  logical :: is_init, is_final
  
  call MPI_INITIALIZED(is_init, ierr)
  call MPI_FINALIZED(is_final, ierr)
  if (is_init .and. .not. is_final) then
     call MPI_FINALIZE(ierr)
  end if
end subroutine finalize_mpi

!> @brief Replaces the command line of the process (that of the Python
!> interpreter) by the one of a native run, "xyz -k key".
!>
!> getxyz takes the coordinate file as the first argument and getkey the
!> keyfile after -k, which command marks as used, as for the native programs.
!> @param[in] xyz name of the coordinate file
!> @param[in] key name of the keyfile
!> @ingroup api
subroutine set_command_line(xyz, key)
    use argue
    implicit none
    character(*), intent(in) :: xyz, key
    arg(1:) = ' '
    narg = 3
    arg(1) = xyz
    arg(2) = '-k'
    arg(3) = key
    listarg(1:) = .false.
    listarg(1) = .true.
end subroutine set_command_line

!> @brief Starts Tinker-HP from Python: MPI, initial, and defaults that detect
!> external settings.
!>
!> The communicators are set up by thp_load (initmpi), once the keyfile gave
!> the number of replicas, as in the native programs.
!> dt, iprint and iwrite are set to -1 to detect external settings, the
!> temperature and pressure to zero, and Verlet is the default integrator.
!> @ingroup api
subroutine init_tinker
    use bath, only: kelvin, atmsph
    use mdstuf, only: integrate
    use moldyn, only: dt
    use pyoverride, only: py_tinker_started
    implicit none
    call initialize_mpi
    py_tinker_started = .true.
    call initial
!
! we set dt to -1 to detect external settings
!
    dt = -1
!
! we set iprint and iwrite to -1 to detect external setting
!
    iprint = -1
    iwrite = -1
!
! initialization of temperature and pressure
!
    kelvin = 0d0
    atmsph = 0d0
!
! Verlet as default integrator
! 
   integrate = 'VERLET'


end subroutine init_tinker

!> @brief Sets up the periodic box (unitcell, lattice), with the box given from
!> Python (py_box) if any.
!> @ingroup api
subroutine init_pbc
    use boxes, only: xbox, ybox, zbox, alpha, beta, gamma
    use pyoverride, only: py_set_box, py_box
    implicit none
    call unitcell
    if (py_set_box) then
       xbox = py_box(1)
       ybox = py_box(2)
       zbox = py_box(3)
       alpha = py_box(4)
       beta = py_box(5)
       gamma = py_box(6)
    end if
    call lattice
end subroutine init_pbc

!> @brief Sets up the force field terms of the system (mechanic).
!> @ingroup api
subroutine init_mechanic
    implicit none
    call mechanic
end subroutine init_mechanic

!> @brief Sets up the domain decomposition, the Ewald parameters, the neighbor
!> lists and the parallel bookkeeping of the terms; collective.
!> @ingroup api
subroutine init_domdec
    use pyoverride, only: py_domdec_ready
    implicit none
    call drivermpi
    call kewald_2
    call reinitnl(0)
    call mechanic_init_para
    py_domdec_ready = .true.
end subroutine init_domdec


!> @brief Potential energy of the current positions (enrgyze), shared on every
!> process in py_epot.
!>
!> An energy-only call is not an MD step: it is kept out of the induced dipole
!> prediction history, otherwise the next extrapolations diverge. Collective.
!> @ingroup api
subroutine energy_tinker
  use domdec
  use uprior, only: use_pred
  use pyoverride, only: share_potential_energy
  implicit none
  logical :: save_pred
!
! an energy-only call is not an MD step: keep it out of the induced
! dipole prediction history, otherwise the next extrapolations diverge
!
  save_pred = use_pred
  use_pred = .false.
  call enrgyze
  use_pred = save_pred
  if (rank.eq.0) call partyze
  call share_potential_energy
end subroutine energy_tinker

!> @brief Energy and gradient of the current positions, as at an MD step.
!>
!> Fills the accelerations a of the active atoms, the forces of the local atoms
!> py_frc (kcal/mol/Angstrom) and py_vir, and shares the potential energy in
!> py_epot. With a multiple time step integrator, the accelerations are marked
!> stale (py_accel_stale) since their slow and fast parts are needed. Collective.
!> @param[in] istep step number, for the list updates
!> @ingroup api
subroutine gradient_tinker(istep)
  use domdec
  use units, only : convert
  use atmtyp, only : mass
  use pyoverride, only: share_potential_energy, py_frc, py_frc_ok, py_accel_stale,&
  &py_md_initialized, py_vir
  use virial, only: vir
  use mdstuf, only: integrate
  use moldyn
  use usage
  implicit none
  real*8 :: epot
  real*8, allocatable :: derivs(:,:)
  integer :: istep,i,j,iglob
 
  call commpos
  call commposrec
  allocate (derivs(3,nbloc))
  derivs = 0d0
  call reinitnl(istep)
  call mechanic_up_para(istep)
  call allocstep
  call nblist(istep)
  call gradient (epot,derivs)
  call reduceen(epot)
  call commforces(derivs)
  if (deb_Energy) call info_energy(rank)
  !if (deb_Force)  call info_forces(cDef)
  if (deb_Atom)   call info_minmax_pva
  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) then
        do j = 1, 3
           a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
        end do
     end if
  end do
!
!     the forces of the local atoms, for get_forces
!
  if (allocated(py_frc)) deallocate (py_frc)
  allocate (py_frc(3,max(1,nloc)))
  do i = 1, nloc
     py_frc(:,i) = -derivs(:,i)
  end do
  py_frc_ok = .true.
  py_vir = vir
!
!     a now holds the accelerations of all the forces: the multiple time
!     step integrators need their slow (and fast) parts again
!
  if (py_md_initialized .and. (integrate.eq.'RESPA' .or. integrate.eq.'BAOABRESPA'&
  &.or. integrate.eq.'RESPA1' .or. integrate.eq.'BAOABRESPA1')) py_accel_stale = .true.
  deallocate (derivs)
  call share_potential_energy
end subroutine gradient_tinker

!> @brief Saves an MD frame (mdsave) under a given file name, if istep is a
!> multiple of iwrite.
!>
!> The requested name is used without its extension, as basefile does, and the
!> base name of the system is restored afterwards so that later output is
!> unaffected.
!> @param[in] istep MD step number
!> @param[in] fname file name of the output
!> @ingroup api
subroutine mdsave_tinker(istep,fname)
  use domdec
  use files
  use inform
  use iounit
  implicit none
  character(*), intent(in) :: fname
  character*240 :: save_filename
  integer :: istep,i,trimtext,moddump,save_leng
  real*8 epot
  real*8, allocatable :: derivs(:,:)

  allocate (derivs(3,nbloc))
  epot = 0d0
  derivs = 0d0
  moddump = mod(istep,iwrite)
  if (moddump .ne. 0)  then
    if (ranktot.eq.0) write(iout,*) 'istep : ',istep,'iwrite : ',iwrite,'no frames saved'
    deallocate (derivs)
    return
  end if
!
! mdsave writes to filename(1:leng)//'.arc' (or .dcd, .dyn...): use the
! requested name without its extension, as basefile does, and restore the
! base name of the system afterwards so that later output is unaffected
!
  save_filename = filename
  save_leng = leng
  filename = fname
  leng = trimtext (filename)
  do i = leng, 1, -1
     if (filename(i:i).eq.'/') exit
     if (filename(i:i).eq.'.') then
        leng = i - 1
        exit
     end if
  end do
  call mdsave(istep,epot,derivs)
  filename = save_filename
  leng = save_leng
  deallocate (derivs)
end subroutine mdsave_tinker

!> @brief Ends the Tinker-HP run (final), and the Colvars run if compiled in.
!>
!> MPI is finalized at the exit of Python (thp_finalize_mpi), if Tinker-HP
!> initialized it: the caller may use MPI after.
!> @ingroup api
subroutine finalize_tinker
    use colvars
    use domdec, only: rank
    use pyoverride, only: py_tinker_finalized
    implicit none
#ifdef COLVARS
!
!   end the Colvars run (final output and restart files)
!
    if (rank.eq.0) call delete_colvars
#endif
    call final
    py_tinker_finalized = .true.
!
!   MPI is finalized at the exit of Python (thp_finalize_mpi), if Tinker-HP
!   initialized it: the caller may use MPI after
!
end subroutine finalize_tinker

!> @brief Checks the dynamics settings before anything is set up: the time
!> step and the integrator.
!>
!> The integrator is the one set from Python, else that of the keyfile; the
!> Langevin integrators need a thermostated ensemble. Run by thp_initialize
!> before init_pbc, so that a refused initialize leaves the state unchanged.
!> @return 0 on success, 1 without time step, 2 for a Langevin integrator
!>         without thermostat
!> @ingroup api
function check_dynamic() result(ierr)
   use bath, only: isothermal
   use moldyn, only: dt
   use pyoverride, only: py_error, py_set_integrate, py_integrate
   use mdstuf, only: integrate
   use keys, only: nkey, keyline
   implicit none
   integer :: i, next
   character*20 :: keyword
   character*240 :: record
   character*11 :: inte
   integer(c_int) :: ierr
   ierr = 0
   if (dt==-1) then
      call py_error('initialize: no timestep, call set_timestep() first')
      ierr = 1
      return
   end if
!
!     the integrator mdinit will use: from Python, else from the keyfile
!
   inte = integrate
   if (py_set_integrate) then
      inte = py_integrate
   else
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:11) .eq. 'INTEGRATOR ') then
            call getword (record,inte,next)
            call upcase (inte)
         end if
      end do
   end if
   if ((inte.eq.'BAOAB' .or. inte.eq.'BAOABRESPA' .or.&
   &inte.eq.'BAOABRESPA1') .and. .not.isothermal) then
      call py_error('initialize: the Langevin integrators need a thermostated ensemble '&
      &//'(set_ensemble("NVT") or "NPT")')
      ierr = 2
      return
   end if
end function check_dynamic

!> @brief Initializes the dynamics: allocates v, a, aalt and aalt2, then calls
!> mdinit (the settings were checked by check_dynamic).
!>
!> Then sets up the trimmed halo blocks and, with Colvars, the collective
!> variable arrays on every rank.
!> @return 0, 3 for Colvars or PLUMED with the Monte Carlo barostat, or 6 when mdinit
!>         refuses the integrator, thermostat or barostat (both refused after
!>         the setup, unlike the errors of check_dynamic)
!> @ingroup api
function init_dynamic() result(ierr)
!
! at this point everything that do not depend on the timestep(s)
!
   use atoms
   use bath
   use colvars
   use domdec
   use iounit
   use mpi
   use moldyn
   use mutant, only: lambda
#ifdef PLUMED
   use plumed, only: lplumed
#endif
   use potent, only: use_lambdadyn
   use pyoverride, only: py_md_initialized, py_error, py_md_rejected
   implicit none

   integer(c_int) :: ierr
   integer :: jerr
!
!     allocate some arrays
!
   if (allocated(v)) deallocate (v)
   allocate (v(3,n))
   if (allocated(a)) deallocate (a)
   allocate (a(3,n))
   if (allocated(aalt)) deallocate (aalt)
   allocate (aalt(3,n))
   if (allocated(aalt2)) deallocate (aalt2)
   allocate (aalt2(3,n))
!
   a = 0d0
   v = 0d0
   aalt = 0d0
   aalt2 = 0d0
!
!     initialize the temperature, pressure and coupling baths
!
!   kelvin = 0.0d0
!   atmsph = 0.0d0
!   isothermal = .false.
!   isobaric = .false.
!
!  timestep dependant initialization
!
   ierr = 0
!
!     mdinit sets the lambdas from LAMBDA with the LAMBDADYN keyword;
!     otherwise those of the keyfile (VDW-LAMBDA, ELE-LAMBDA) stay. Without
!     Colvars, LAMBDADYN only computes the derivatives dE/dlambda
!
   call mdinit
!
!     mdinit refused the integrator, thermostat or barostat (py_error is set)
!
   if (py_md_rejected) then
      ierr = 6
      return
   end if
!
!     trimmed halo blocks, except for the terms that need atoms further away
!
   call halo_trim_init
   py_md_initialized = .true.
#ifdef PLUMED
!
!     the Monte Carlo trial energy (energy) cannot include the PLUMED bias
!
   if (lplumed .and. isobaric .and. barostat.eq.'MONTECARLO') then
      call py_error('initialize: the Monte Carlo barostat is not '&
      &//'available with PLUMED (no bias in the trial energy)')
      ierr = 3
      return
   end if
#endif

#ifdef COLVARS
   dt_sim = dt*1000d0
!
!     only the master does colvars computations, but other ranks need to allocate coord arrays
!
   if (rank.eq.0) then
      call allocate_colvars
   end if
   call MPI_BCAST(use_colvars,1,MPI_LOGICAL,0,COMM_TINKER,jerr)
!
!     the Monte Carlo trial energy (energy) cannot include the Colvars bias
!
   if (use_colvars .and. isobaric .and. barostat.eq.'MONTECARLO') then
      call py_error('initialize: the Monte Carlo barostat is not '&
      &//'available with Colvars (no bias in the trial energy)')
      ierr = 3
      return
   end if
   if (use_colvars) then
      call MPI_BCAST(ncvatoms,1,MPI_INT,0,COMM_TINKER,jerr)
      if (rank.gt.0) then
         allocate (cvatoms_ids(ncvatoms))
      end if
      call MPI_BCAST(cvatoms_ids,ncvatoms,MPI_INT,0,COMM_TINKER,&
      &jerr)
      if (rank.gt.0) then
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
      call prepare_colvars
      if (rank.eq.0) call compute_colvars_step_zero_tinker()
      if (use_lambdadyn) then
         call MPI_BCAST(lambda,1,MPI_REAL8,0,COMM_TINKER,jerr)
         call def_lambdadyn(rank)
      end if
   end if
#endif
end function init_dynamic

!
!> @brief A step of the operator splitting (C entry thp_apply_a): moves the
!> active atoms, corrects the positions and velocities with RATTLE, and
!> reassigns the atoms that changed of domain.
!>
!> Operator splitting (constrained BAOAB with RATTLE, as the native BAOAB
!> integrators): A moves the active atoms then corrects positions and
!> velocities (rattle, rattle2), B and O are followed by the velocity correction
!> (rattle2). The correction after a kick of dt_ps is that of the native
!> integrators after their half kicks (rattle2(dt) after a kick of dt/2: same
!> tolerance).
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine apply_a_interface(dt_ps) bind(c,name="thp_apply_a")
  use iso_c_binding
  use pyoverride, only: py_frc_ok
  use utilbaoab, only: apply_a_block
  implicit none
  real(c_double), intent(in), value :: dt_ps
  py_frc_ok = .false.
  call apply_a_block(dt_ps)
!
!     Reassign the particules that have changed of domain
!
!     -> real space
!
!
   call reassign
!
!     -> reciprocal space
!
   call reassignpme(.false.)
end subroutine apply_a_interface

!> @brief B step of the operator splitting (C entry thp_apply_b): velocity kick
!> of the local active atoms by a dt_ps, then the RATTLE velocity correction.
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine apply_b_interface(dt_ps) bind(c,name="thp_apply_b")
  use iso_c_binding
  use domdec
  use freeze, only: use_rattle
  use moldyn,only:v,a
  use usage
  implicit none
  integer :: i,iglob
  real(c_double), intent(in), value :: dt_ps
  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) v(:,iglob) = v(:,iglob) + a(:,iglob)*dt_ps
  end do
  if (use_rattle) call rattle2(2.0d0*dt_ps)
end subroutine apply_b_interface

!> @brief O step of the operator splitting (C entry thp_apply_o): the Langevin
!> thermostat part (apply_o_block).
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine apply_o_interface(dt_ps) bind(c,name="thp_apply_o")
  use iso_c_binding
  use utilbaoab, only: apply_o_block
  implicit none
  real(c_double), intent(in), value :: dt_ps
  call apply_o_block(dt_ps)
end subroutine apply_o_interface

!> @brief One MD step with the Verlet integrator (C entry thp_step_verlet).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine verlet_interface(istep,dt_ps) bind(c, name="thp_step_verlet")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call verlet(istep)
  call share_md_potential_energy
end subroutine verlet_interface

!> @brief One MD step with the BAOAB integrator (C entry thp_step_baoab).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine baoab_interface(istep, dt_ps) bind(c, name="thp_step_baoab")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call baoab(istep)
  call share_md_potential_energy
end subroutine baoab_interface

!> @brief One MD step with the Beeman integrator (C entry thp_step_beeman).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine beeman_interface(istep, dt_ps) bind(c, name="thp_step_beeman")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call beeman(istep)
  call share_md_potential_energy
end subroutine beeman_interface

!> @brief One MD step with the BAOABRESPA integrator (C entry thp_step_baoabrespa).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine baoabrespa_interface(istep, dt_ps) bind(c, name="thp_step_baoabrespa")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call baoabrespa(istep)
  call share_md_potential_energy
end subroutine baoabrespa_interface

!> @brief One MD step with the BAOABRESPA1 integrator (C entry thp_step_baoabrespa1).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine baoabrespa1_interface(istep, dt_ps) bind(c, name="thp_step_baoabrespa1")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call baoabrespa1(istep)
  call share_md_potential_energy
end subroutine baoabrespa1_interface

!> @brief One MD step with the RESPA integrator (C entry thp_step_respa).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine respa_interface(istep, dt_ps) bind(c, name="thp_step_respa")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call respa(istep)
  call share_md_potential_energy
end subroutine respa_interface

!> @brief One MD step with the RESPA1 integrator (C entry thp_step_respa1).
!>
!> Sets dt (py_set_dt, which keeps the inner time steps of the multiple
!> time step integrators) without the checks of thp_step and
!> thp_set_timestep (QTB lock, 10 fs limit), which callers should use, recomputes the accelerations first if they are stale
!> (py_refresh_accel) and shares the potential energy (py_epot) afterwards.
!> Collective over the MPI processes.
!> @param[in] istep MD step number
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine respa1_interface(istep, dt_ps) bind(c, name="thp_step_respa1")
  use iso_c_binding
  use moldyn, only: dt
  use pyoverride, only: share_md_potential_energy, py_frc_ok, py_accel_stale
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(in), value :: dt_ps

  py_frc_ok = .false.
  if (dt_ps /= dt) call py_set_dt(dt_ps)
  if (py_accel_stale) call py_refresh_accel
  call respa1(istep)
  call share_md_potential_energy
end subroutine respa1_interface

!
!> @brief Accelerations of the integrator for the current positions, as mdinit
!> computes them (without drawing velocities).
!>
!> Needed after set_positions, or a compute_gradient with a multiple time step
!> integrator: fills a and aalt (slow and fast parts for RESPA and BAOABRESPA),
!> a, aalt and aalt2 (RESPA1, BAOABRESPA1) or a and aalt (other integrators).
!> Collective.
!> @ingroup api
subroutine py_refresh_accel
  use atmtyp, only: mass
  use deriv, only: desave, delambdaesave, delambdavsave
  use domdec
  use mdstuf, only: integrate
  use moldyn
  use pyoverride, only: py_accel_stale
  use units, only: convert
  use usage
  implicit none
  real*8 :: e
  real*8, allocatable :: derivs(:,:)
  integer :: i, iglob
  py_accel_stale = .false.
  allocate (derivs(3,nbloc))
  derivs = 0d0
  if (integrate.eq.'RESPA' .or. integrate.eq.'BAOABRESPA') then
     call allocsteprespa(.false.)
     call gradslow (e,derivs)
     call commforcesrespa(derivs,.false.)
     call py_set_acc(a, derivs)
     derivs = 0d0
     call allocsteprespa(.true.)
     call gradfast (e,derivs)
     call commforcesrespa(derivs,.true.)
     call py_set_acc(aalt, derivs)
  else if (integrate.eq.'RESPA1' .or. integrate.eq.'BAOABRESPA1') then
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
     call py_set_acc(aalt2, derivs)
     derivs = 0d0
     call gradint1(e,derivs)
     call commforcesrespa1(derivs,1)
     call py_set_acc(aalt, derivs)
     derivs = 0d0
     call gradslow1(e,derivs)
     call commforcesrespa1(derivs,2)
     call py_set_acc(a, derivs)
  else
     call allocstep
     call gradient (e,derivs)
     call commforces(derivs)
     call py_set_acc(a, derivs)
     do i = 1, nloc
        iglob = glob(i)
        aalt(:,iglob) = a(:,iglob)
     end do
  end if
  deallocate (derivs)
contains
  !> @brief Accelerations of the local atoms from their gradient, zero for the
  !> inactive ones.
  !> @param[in,out] acc accelerations (3,n) (Angstrom/ps^2)
  !> @param[in] d gradient (3,nbloc) of the local atoms (kcal/mol/Angstrom)
  !> @ingroup api
  subroutine py_set_acc(acc, d)
    real*8, intent(inout) :: acc(3,*)
    real*8, intent(in) :: d(3,*)
    integer :: k, kglob
    do k = 1, nloc
       kglob = glob(k)
       if (use(kglob)) then
          acc(:,kglob) = -convert * d(:,k) / mass(kglob)
       else
          acc(:,kglob) = 0d0
       end if
    end do
  end subroutine py_set_acc
end subroutine py_refresh_accel

!
!     C interface (include/tinkerhp.h): library, lifecycle, evaluations and
!     dynamics
!
!> @brief Version of the C API.
!> @return the version number (1)
!> @ingroup api
function thp_api_version() bind(c, name="thp_api_version") result(res)
  implicit none
  integer(c_int) :: res
  res = 1
end function thp_api_version

!> @brief Name of the platform of the library, "cpu", as a NUL terminated string.
!> @param[out] buf buffer for the name
!> @param[in] buflen size of the buffer
!> @return 0
!> @ingroup api
function thp_platform(buf, buflen) bind(c, name="thp_platform") result(ierr)
  implicit none
  character(kind=c_char), intent(out) :: buf(*)
  integer(c_int), intent(in), value :: buflen
  integer(c_int) :: ierr
  character(len=3), parameter :: platform = 'cpu'
  integer :: i, l
  ierr = 0
  l = min(len(platform), buflen-1)
  do i = 1, l
     buf(i) = platform(i:i)
  end do
  buf(l+1) = c_null_char
end function thp_platform

!
!> @brief Starts Tinker-HP and reads the system as the native programs do: the
!> coordinates and the keyfile (command line "xyz -k key"), then the cutoffs.
!>
!> The parameter file is given as a PARAMETERS line after the keywords, so it
!> replaces that of the keyfile; the force field is read in thp_initialize.
!>
!> The keywords (NULL or lines separated by newlines, at most 240 characters
!> each) follow the lines of the keyfile (py_keys). One system per process.
!>
!> The MPI communicators are then set up (initmpi): with the REPLICAS keyword,
!> the processes of the communicator of the run are split into that many
!> replicas of nproctot/nreps consecutive ranks, each running its own system
!> (check_replicas checks the settings first). Collective over that
!> communicator.
!> @param[in] c_xyz name of the xyz file
!> @param[in] c_key name of the keyfile
!> @param[in] c_prm name of the parameter file
!> @param[in] c_keywords extra keyword lines, or NULL
!> @return 0 on success, 1 if a system is already loaded, 2 if a file is
!>         missing, 3 for a keyword line or a file name too long, 4 for a
!>         number of replicas that the processes cannot run (Tinker-HP is
!>         then started, no other system can be loaded)
!> @ingroup api
function thp_load(c_xyz, c_key, c_prm, c_keywords) bind(c, name="thp_load") result(ierr)
  use pyoverride, only: py_error, py_str, py_tinker_started, py_keys
  implicit none
  character(kind=c_char), intent(in) :: c_xyz(*), c_key(*), c_prm(*)
  type(c_ptr), intent(in), value :: c_keywords
  integer(c_int) :: ierr
  interface
     !> @brief Interface to the C strlen.
     !> @param[in] str NUL terminated C string
     !> @return its length
     !> @ingroup api
     function c_strlen(str) bind(c, name="strlen") result(l)
       import c_ptr, c_size_t
       type(c_ptr), value :: str
       integer(c_size_t) :: l
     end function c_strlen
  end interface
  character(kind=c_char), pointer :: kw(:)
  character(len=:), allocatable :: xyz, key, prm
  character*240 :: line
  character*240, allocatable :: keys(:)
  integer :: i, k, m, lk, nlines, first
  logical :: exist
  ierr = 0
  if (py_tinker_started) then
     call py_error('load: Tinker-HP already runs a system in this process (one system per process)')
     ierr = 1
     return
  end if
  xyz = py_str(c_xyz)
  key = py_str(c_key)
  prm = py_str(c_prm)
  inquire (file=xyz, exist=exist)
  if (exist) inquire (file=key, exist=exist)
  if (exist) inquire (file=prm, exist=exist)
  if (.not.exist) then
     call py_error('load: input file not found (xyz, key or prm)')
     ierr = 2
     return
  end if
  if (max(len(xyz), len(key)) .gt. 240 .or. len(prm) .gt. 240-13) then
     call py_error('load: the file names are limited to 240 characters (227 for the parameter file)')
     ierr = 3
     return
  end if
!
!     the keyword lines, kept for getkey
!
  if (allocated(py_keys)) deallocate (py_keys)
  if (c_associated(c_keywords)) then
     lk = int(c_strlen(c_keywords))
     call c_f_pointer(c_keywords, kw, [max(lk,1)])
     do k = 1, 2
        nlines = 0
        first = 1
        do i = 1, lk+1
           if (i.le.lk) then
              if (kw(i).ne.c_new_line) cycle
           end if
           if (i-first.gt.240) then
              call py_error('load: keyword lines are limited to 240 characters')
              ierr = 3
              if (allocated(py_keys)) deallocate (py_keys)
              return
           end if
           line = ' '
           do m = first, i-1
              line(m-first+1:m-first+1) = kw(m)
           end do
           first = i + 1
           if (len_trim(line).eq.0) cycle
           nlines = nlines + 1
           if (k.eq.2) py_keys(nlines) = line
        end do
        if (k.eq.1) allocate (py_keys(nlines))
     end do
  end if
!
!     the parameter file, after the keyfile and the keyword lines so that it
!     replaces their PARAMETERS keyword
!
  line = 'PARAMETERS "'//prm//'"'
  if (allocated(py_keys)) then
     call move_alloc(py_keys, keys)
     allocate (py_keys(size(keys)+1))
     py_keys(1:size(keys)) = keys
  else
     allocate (py_keys(1))
  end if
  py_keys(size(py_keys)) = line
!
!     then the start of the native programs (dynamic): the coordinates and
!     the keyfile (getxyz, basefile, getkey), the communicators (initmpi,
!     after the REPLICAS keyword) and the cutoffs; the force field is read
!     by mechanic in thp_initialize
!
  call init_tinker
  call set_command_line(xyz, key)
  call getxyz
  if (check_replicas().ne.0) then
     ierr = 4
     return
  end if
  call initmpi
  call cutoffs
end function thp_load

!> @brief Checks before initmpi that the processes agree on the number of
!> replicas (REPLICAS keyword, 1 without) and that they can run them.
!>
!> The replicas take nproctot/nreps processes each, so nproctot must be a
!> multiple of nreps; every process must read the same number. The checks
!> of set_nproc, which ends the run on a failure: here the error goes to
!> Python. Collective over comm_universe.
!> @return 0 if the replicas can run, 1 otherwise (with the message)
!> @ingroup api
function check_replicas() result(ierr)
  use domdec, only: comm_universe, nproctot
  use mpi
  use pyoverride, only: py_error
  use replicas, only: nreps, use_reps
  implicit none
  integer(c_int) :: ierr
  integer :: jerr, nr(2)
  character(len=64) :: s
  ierr = 0
  nr(1) = 1
  if (use_reps) nr(1) = nreps
  nr(2) = -nr(1)
  call MPI_ALLREDUCE(MPI_IN_PLACE,nr,2,MPI_INTEGER,MPI_MIN,comm_universe,jerr)
  if (nr(1).ne.-nr(2)) then
     call py_error('load: the processes read different numbers of replicas (REPLICAS keyword)')
     ierr = 1
  else if (nr(1).le.0) then
     call py_error('load: the number of replicas must be positive (REPLICAS keyword)')
     ierr = 1
  else if (mod(nproctot,nr(1)).ne.0) then
     write (s,'(i0," replicas on ",i0)') nr(1), nproctot
     call py_error('load: the number of processes must be a multiple of the number of&
     & replicas: '//trim(s)//' processes')
     ierr = 1
  end if
end function check_replicas

!
!> @brief Sets up the system once the setup functions are called: box, force
!> field, domain decomposition and dynamics (init_dynamic).
!>
!> The dynamics settings are checked first (check_dynamic), so a refused call
!> changes nothing and can be repeated once they are fixed.
!> @return 0 on success, 4 if already initialized, 5 without system, or the
!>         error of check_dynamic or init_dynamic
!> @ingroup api
function thp_initialize() bind(c, name="thp_initialize") result(ierr)
  use pyoverride, only: py_error, py_not_loaded, py_domdec_ready
  implicit none
  integer(c_int) :: ierr
  ierr = 0
  if (py_not_loaded('initialize')) then
     ierr = 5
     return
  end if
  if (py_domdec_ready) then
     call py_error('initialize: already initialized')
     ierr = 4
     return
  end if
  ierr = check_dynamic()
  if (ierr.ne.0) return
  call init_pbc
  call init_mechanic
  call init_domdec
  ierr = init_dynamic()
end function thp_initialize

!> @brief Ends the Tinker-HP run (finalize_tinker).
!> @return 0 on success, 5 without system
!> @ingroup api
function thp_finalize() bind(c, name="thp_finalize") result(ierr)
  use pyoverride, only: py_not_loaded
  implicit none
  integer(c_int) :: ierr
  ierr = 0
  if (py_not_loaded('finalize')) then
     ierr = 5
     return
  end if
  call finalize_tinker
end function thp_finalize

!> @brief Potential energy of the current positions; collective.
!> @param[out] epot potential energy (kcal/mol), on every process
!> @return 0 on success, 5 if not initialized
!> @ingroup api
function thp_compute_energy(epot) bind(c, name="thp_compute_energy") result(ierr)
  use pyoverride, only: py_not_ready, py_epot
  implicit none
  real(c_double), intent(out) :: epot
  integer(c_int) :: ierr
  ierr = 0
  if (py_not_ready('compute_energy')) then
     ierr = 5
     return
  end if
  call energy_tinker
  epot = py_epot
end function thp_compute_energy

!> @brief Energy and gradient of the current positions, as at an MD step
!> (gradient_tinker); collective.
!> @param[in] istep step number, for the list updates
!> @param[out] epot potential energy (kcal/mol), on every process
!> @return 0 on success, 5 if not initialized
!> @ingroup api
function thp_compute_gradient(istep, epot) bind(c, name="thp_compute_gradient") result(ierr)
  use pyoverride, only: py_not_ready, py_epot
  implicit none
  integer(c_int), intent(in), value :: istep
  real(c_double), intent(out) :: epot
  integer(c_int) :: ierr
  integer :: jstep
  ierr = 0
  if (py_not_ready('compute_gradient')) then
     ierr = 5
     return
  end if
  jstep = istep
  call gradient_tinker(jstep)
  epot = py_epot
end function thp_compute_gradient

!
!> @brief Runs nsteps MD steps of the active integrator; collective.
!> @param[in] nsteps number of steps
!> @param[in] first_step number of the first step
!> @param[in] dt_fs time step (fs)
!> Stops after the step at which PLUMED stops the run (thp_plumed_stop_step),
!> and runs no step once it did. A time step other than dt (beyond rounding)
!> is checked as by set_timestep (bad_timestep: not with QTB, at most 10 fs)
!> and changes dt as it does, keeping the inner time steps of the multiple
!> time step integrators (py_set_dt).
!> @return 0 on success, 1 for a negative nsteps or a refused time step,
!>         2 for an integrator not available here, 5 if not initialized
!> @ingroup api
function thp_step(nsteps, first_step, dt_fs) bind(c, name="thp_step") result(ierr)
  use mdstuf, only: integrate
  use moldyn, only: dt
  use pyoverride, only: py_error, py_not_ready
  use pyoverride, only: bad_timestep
  implicit none
  integer(c_int), intent(in), value :: nsteps, first_step
  real(c_double), intent(in), value :: dt_fs
  integer(c_int) :: ierr
  integer(c_int) :: istep
  real(c_double) :: dt_ps
  ierr = 0
  if (py_not_ready('step')) then
     ierr = 5
     return
  end if
  if (nsteps.lt.0 .or. dt_fs.le.0d0) then
     call py_error('step: needs nsteps >= 0 and a positive time step')
     ierr = 1
     return
  end if
  dt_ps = dt_fs * 0.001d0
!
!     a new time step: the checks of set_timestep, and the quantities
!     derived from dt (a difference of rounding is no change)
!
  if (abs(dt_ps-dt) .gt. 1d-9*dt) then
     if (bad_timestep('step', (/ dt_fs /))) then
        ierr = 1
        return
     end if
     call py_set_dt(dt_ps)
  end if
  do istep = first_step, first_step+nsteps-1
     ! no step after PLUMED stopped the run (COMMITTOR reached a basin)
     if (thp_plumed_stop_step().ne.0) exit
     select case (integrate)
     case ('VERLET')
        call verlet_interface(istep, dt_ps)
     case ('BEEMAN')
        call beeman_interface(istep, dt_ps)
     case ('RESPA')
        call respa_interface(istep, dt_ps)
     case ('RESPA1')
        call respa1_interface(istep, dt_ps)
     case ('BAOAB')
        call baoab_interface(istep, dt_ps)
     case ('BAOABRESPA')
        call baoabrespa_interface(istep, dt_ps)
     case ('BAOABRESPA1')
        call baoabrespa1_interface(istep, dt_ps)
     case default
        call py_error('step: the integrator '//trim(integrate)//' is not available here')
        ierr = 2
        return
     end select
  end do
end function thp_step

!> @brief Step at which PLUMED stopped the run (C entry thp_plumed_stop_step).
!>
!> mdsave agrees on the stop requests of PLUMED (COMMITTOR reaching a basin)
!> at each step; thp_step runs no further step once one is agreed.
!> @return that step, 0 if PLUMED did not stop the run or is not built in
!> @ingroup api
function thp_plumed_stop_step() bind(c, name="thp_plumed_stop_step") result(istep)
#ifdef PLUMED
  use plumed, only: pl_stop_step
#endif
  implicit none
  integer(c_int) :: istep
  istep = 0
#ifdef PLUMED
  istep = pl_stop_step
#endif
end function thp_plumed_stop_step

!> @brief Saves an MD frame under a given file name (mdsave_tinker).
!> @param[in] istep MD step number (a frame is written if it is a multiple of
!>            iwrite)
!> @param[in] c_xyz name of the output file
!> @return 0 on success, 5 if not initialized
!> @ingroup api
function thp_save(istep, c_xyz) bind(c, name="thp_save") result(ierr)
  use pyoverride, only: py_not_ready, py_str
  implicit none
  integer(c_int), intent(in), value :: istep
  character(kind=c_char), intent(in) :: c_xyz(*)
  integer(c_int) :: ierr
  integer :: jstep
  ierr = 0
  if (py_not_ready('save')) then
     ierr = 5
     return
  end if
  jstep = istep
  call mdsave_tinker(jstep, py_str(c_xyz))
end function thp_save

!
!> @brief Energy and gradient for arbitrary positions, as a minimizer needs them.
!>
!> The atoms are given to the processes of their domains from the positions of
!> their owners and the lists are rebuilt (py_redistribute), with no
!> extrapolation of the induced dipoles. Sets py_epot. Collective.
!> @param[out] epot total potential energy (kcal/mol), on every process
!> @param[out] derivs gradient (3,nbloc) of the local atoms (kcal/mol/Angstrom),
!>             allocated here
!> @ingroup api
subroutine fresh_gradient(epot,derivs)
  use domdec
  use uprior, only: use_pred
  use pyoverride, only: py_epot, py_frc_ok
  implicit none
  real*8 :: epot
  real*8, allocatable :: derivs(:,:)
  logical :: save_pred
  integer :: ierr

  save_pred = use_pred
  use_pred = .false.
  call py_redistribute(ierr)
  if (allocated(derivs)) deallocate (derivs)
  allocate (derivs(3,nbloc))
  derivs = 0d0
  call gradient (epot,derivs)
  call commforces(derivs)
  call allreduceen(epot)
  use_pred = save_pred
  py_epot = epot
  py_frc_ok = .false.
end subroutine fresh_gradient
!
!> @brief Gradient of all the atoms on every process from that of the local
!> atoms; inactive atoms get a zero gradient. Collective.
!> @param[in] derivs gradient (3,nbloc) of the local atoms
!> @param[out] grad gradient (3,n) of all the atoms
!> @ingroup api
subroutine gather_gradient(derivs,grad)
  use atoms, only: n
  use domdec
  use usage
  use mpi
  implicit none
  real*8 :: derivs(3,*)
  real*8 :: grad(3,n)
  integer :: i,iglob,ierr

  grad = 0d0
  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) grad(:,iglob) = derivs(:,i)
  end do
  call MPI_ALLREDUCE(MPI_IN_PLACE,grad,3*n,MPI_REAL8,MPI_SUM,&
  &COMM_TINKER,ierr)
end subroutine gather_gradient

!
!> @brief Energy and gradient of the current positions, whatever their distance
!> to the previous ones (see fresh_gradient), on every process.
!>
!> Inactive atoms get a zero gradient. Collective.
!> @param[in] num_atoms size of grad, must be n
!> @param[out] epot potential energy (kcal/mol)
!> @param[out] grad gradient (3,n) (kcal/mol/Angstrom)
!> @return 0 on success, 1 for a wrong number of atoms, 5 if not initialized
!> @ingroup api
function thp_compute_energy_and_gradient(num_atoms,epot,grad)&
  & bind(c, name="thp_compute_energy_and_gradient") result(ierr)
  use atoms, only: n
  use pyoverride, only: py_error, py_not_ready
  implicit none
  integer(c_int), intent(in), value :: num_atoms
  real(c_double), intent(out) :: epot
  real(c_double), intent(out) :: grad(3,*)
  integer(c_int) :: ierr
  real*8, allocatable :: derivs(:,:)

  ierr = 0
  if (py_not_ready('compute_energy_and_gradient')) then
     ierr = 5
     return
  end if
  if (num_atoms /= n) then
     call py_error('compute_energy_and_gradient: the array must have the number of atoms&
     & of the system')
     ierr = 1
     return
  end if
  call fresh_gradient(epot,derivs)
  call gather_gradient(derivs,grad)
  deallocate (derivs)
end function thp_compute_energy_and_gradient

!
!> @brief Energy alone of the current positions, whatever their distance to
!> the previous ones (the redistribution of fresh_gradient), on every process.
!>
!> Goes through energy(), with the QM/MM callback asked for no gradient.
!> Collective.
!> @param[out] epot potential energy (kcal/mol)
!> @return 0 on success, 3 with the QTB thermostat, 5 if not initialized
!> @ingroup api
function thp_compute_fresh_energy(epot) bind(c, name="thp_compute_fresh_energy") result(ierr)
  use domdec
  use uprior, only: use_pred
  use pyoverride, only: py_epot, py_not_ready
  implicit none
  real(c_double), intent(out) :: epot
  integer(c_int) :: ierr
  real*8 energy
  logical :: save_pred

  ierr = 0
  if (py_not_ready('compute_fresh_energy')) then
     ierr = 5
     return
  end if
  save_pred = use_pred
  use_pred = .false.
  call py_redistribute(ierr)
  if (ierr /= 0) then
     use_pred = save_pred
     return
  end if
  epot = energy()
  call allreduceen(epot)
  use_pred = save_pred
  py_epot = epot
end function thp_compute_fresh_energy

!
!> @brief Low storage BFGS minimization in Cartesian coordinates, as in the
!> minimize program but without its output files.
!>
!> The positions are updated, and so are the accelerations a. Collective.
!> @param[in] grdmin RMS gradient per atom at convergence (kcal/mol/Angstrom),
!>            0.01 if not positive
!> @param[in] max_iter maximum number of iterations; negative keeps the MAXITER
!>            keyword (or no limit)
!> @param[out] epot final potential energy (kcal/mol)
!> @param[out] grms final RMS gradient per atom (kcal/mol/Angstrom)
!> @return 0 on success, 5 if not initialized
!> @ingroup api
function thp_minimize(grdmin,max_iter,epot,grms) bind(c, name="thp_minimize") result(ierr)
  use atoms
  use domdec
  use atmtyp, only: mass
  use minima, only: maxiter
  use moldyn, only: a
  use pyoverride, only: py_set_maxiter, py_maxiter, py_not_ready
  use units, only: convert
  use scales
  use usage
  implicit none
  real(c_double), intent(in), value :: grdmin
  integer(c_int), intent(in), value :: max_iter
  real(c_double), intent(out) :: epot, grms
  integer(c_int) :: ierr
  real*8 :: minimum, grdmin_
  real*8, allocatable :: xx(:), derivs(:,:), grad(:,:)
  integer :: i,iglob,save_iprint,save_iwrite

  ierr = 0
  if (py_not_ready('minimize')) then
     ierr = 5
     return
  end if
  grdmin_ = grdmin
  if (grdmin_ .le. 0.0d0) grdmin_ = 0.01d0
!
!     lbfgs sets iprint and iwrite when they are negative, keep the python ones
!
  save_iprint = iprint
  save_iwrite = iwrite
!
!     lbfgs reads MAXITER, a negative max_iter keeps the keyword or the default
!
  maxiter = 0
  py_set_maxiter = max_iter .ge. 0
  py_maxiter = max_iter
!
!     same scaling as the minimize program
!
  if (associated(scale)) deallocate (scale)
  allocate (scale(3*n))
  scale = 12.0d0
  set_scale = .true.
  allocate (xx(3*n))
  xx = 0d0
  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) then
        xx(3*(iglob-1)+1) = x(iglob) * scale(3*(iglob-1)+1)
        xx(3*(iglob-1)+2) = y(iglob) * scale(3*(iglob-1)+2)
        xx(3*(iglob-1)+3) = z(iglob) * scale(3*(iglob-1)+3)
     end if
  end do
  call lbfgs (n,xx,minimum,grdmin_,minimize_fg,minimize_nosave)
  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) then
        x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
        y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
        z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
     end if
  end do
  deallocate (xx)
  deallocate (scale)
  nullify (scale)
  set_scale = .false.
  py_set_maxiter = .false.
  iprint = save_iprint
  iwrite = save_iwrite
!
!     final energy and gradient; the accelerations are those of the new
!     positions (the multiple time step integrators split them again before
!     the next step, see py_redistribute)
!
  allocate (grad(3,n))
  call fresh_gradient(epot,derivs)
  call gather_gradient(derivs,grad)
  grms = sqrt(sum(grad**2)) / sqrt(dble(n))
  if (allocated(a)) then
     do i = 1, nloc
        iglob = glob(i)
        if (use(iglob)) a(:,iglob) = -convert * grad(:,iglob) / mass(iglob)
     end do
  end if
  deallocate (derivs)
  deallocate (grad)
end function thp_minimize
!
!> @brief Energy and gradient in the scaled coordinates of thp_minimize.
!> @param[in] xx scaled coordinates (3n)
!> @param[out] g gradient with respect to the scaled coordinates (3n)
!> @return potential energy (kcal/mol)
!> @ingroup api
function minimize_fg(xx,g)
  use atoms
  use domdec
  use scales
  use usage
  implicit none
  real*8 :: minimize_fg
  real*8 :: xx(*), g(*)
  real*8 :: e
  real*8, allocatable :: derivs(:,:)
  integer :: i,j,iglob

  do i = 1, nloc
     iglob = glob(i)
     if (use(iglob)) then
        x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
        y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
        z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
     end if
  end do
  call fresh_gradient(e,derivs)
  do i = 1, nloc
     iglob = glob(i)
     do j = 1, 3
        if (use(iglob)) then
           g(3*(iglob-1)+j) = derivs(j,i) / scale(3*(iglob-1)+j)
        else
           g(3*(iglob-1)+j) = 0d0
        end if
     end do
  end do
  deallocate (derivs)
  minimize_fg = e
end function minimize_fg
!
!> @brief Saves nothing: thp_minimize writes no intermediate coordinates
!> (optsave prints the xwrite arrays, which only the minimize program fills).
!> @param[in] ncycle iteration number (unused)
!> @param[in] xx scaled coordinates (unused)
!> @ingroup api
subroutine minimize_nosave(ncycle,xx)
  implicit none
  integer :: ncycle
  real*8 :: xx(*)
end subroutine minimize_nosave

!
!     QM/MM (CPU extension, see tinkerhp.h)
!
!> @brief Gradient of the MM charges and multipoles in an external potential,
!> e.g. that of the QM region.
!>
!> u(20,n) holds, in the order of fphi, the potential (kcal/mol/e) and its
!> derivatives up to the third (kcal/mol/e/Angstrom^k) at each atom. The energy
!> of an atom is \f$\sum_k M_k u_k\f$ over its cartesian multipole M; the
!> torques of the multipoles go to their frame atoms. To be called within the
!> QM/MM callback, where every process knows all the positions. Collective.
!> @param[in] num_atoms number of atoms, must be n
!> @param[in,out] u potential and derivatives (20,n), taken from process 0
!> @param[out] grad gradient (3,n) (kcal/mol/Angstrom), complete on every
!>             process
!> @return 0 on success, 1 for a wrong number of atoms
!> @ingroup qmmm
function thp_qmmm_mm_gradient(num_atoms,u,grad) bind(c, name="thp_qmmm_mm_gradient")&
  & result(ierr)
  use atoms, only: n
  use charge, only: chglist, pchg
  use domdec, only: COMM_TINKER, loc
  use mpole, only: npole, ipole, rpole
  use potent, only: use_charge, use_mpole
  use pyoverride, only: py_error
  use mpi
  implicit none
  integer(c_int), intent(in), value :: num_atoms
  real(c_double), intent(inout) :: u(20,*)
  real(c_double), intent(out) :: grad(3,*)
  integer(c_int) :: ierr
  integer :: i,k,l,jerr
  integer, allocatable :: saveloc(:)
  integer, parameter :: deriv1(10) = [2,5,8,9,11,16,18,14,15,20]
  integer, parameter :: deriv2(10) = [3,8,6,10,14,12,19,16,20,17]
  integer, parameter :: deriv3(10) = [4,9,10,7,15,17,13,20,18,19]
  real*8 :: cmp(10),trq(3),frcx(3),frcy(3),frcz(3),a(3,3)

  ierr = 0
  if (num_atoms /= n) then
     call py_error('qmmm_mm_gradient: the arrays must have the number of atoms of the system')
     ierr = 1
     return
  end if
  call MPI_BCAST(u,20*n,MPI_REAL8,0,COMM_TINKER,jerr)
  grad(:,1:n) = 0d0
  if (use_charge) then
     do i = 1, n
        if (chglist(i) > 0) grad(:,i) = pchg(chglist(i)) * u(2:4,i)
     end do
  end if
  if (.not. use_mpole) return
!
!     torque distributes the frame forces to local atoms: every process
!     knows all the positions here, so it is called with the identity as
!     local numbering
!
  allocate (saveloc(n))
  saveloc = loc(1:n)
  do i = 1, n
     loc(i) = i
  end do
  do k = 1, npole
     i = ipole(k)
     call rotmat(k,i,a)
     call rotsite(k,a)
     cmp = [rpole(1,k), rpole(2,k), rpole(3,k), rpole(4,k), rpole(5,k),&
     &  rpole(9,k), rpole(13,k), 2d0*rpole(6,k), 2d0*rpole(7,k), 2d0*rpole(10,k)]
     do l = 1, 10
        grad(1,i) = grad(1,i) + cmp(l)*u(deriv1(l),i)
        grad(2,i) = grad(2,i) + cmp(l)*u(deriv2(l),i)
        grad(3,i) = grad(3,i) + cmp(l)*u(deriv3(l),i)
     end do
     trq(1) = cmp(4)*u(3,i) - cmp(3)*u(4,i)&
     &+ 2.0d0*(cmp(7)-cmp(6))*u(10,i)&
     &+ cmp(9)*u(8,i) + cmp(10)*u(6,i)&
     &- cmp(8)*u(9,i) - cmp(10)*u(7,i)
     trq(2) = cmp(2)*u(4,i) - cmp(4)*u(2,i)&
     &+ 2.0d0*(cmp(5)-cmp(7))*u(9,i)&
     &+ cmp(8)*u(10,i) + cmp(9)*u(7,i)&
     &- cmp(9)*u(5,i) - cmp(10)*u(8,i)
     trq(3) = cmp(3)*u(2,i) - cmp(2)*u(3,i)&
     &+ 2.0d0*(cmp(6)-cmp(5))*u(8,i)&
     &+ cmp(8)*u(5,i) + cmp(10)*u(9,i)&
     &- cmp(8)*u(6,i) - cmp(9)*u(10,i)
     call torque(k,trq,frcx,frcy,frcz,grad)
  end do
  loc(1:n) = saveloc
  deallocate (saveloc)
end function thp_qmmm_mm_gradient
!
!> @brief Polarizable QM/MM: induced dipoles of the MM sites in their permanent
!> field plus an external field.
!>
!> The field stays in every later solve (energy, gradient) until
!> thp_qmmm_clear_field (efext, use_efext). Each solve starts from the previous
!> dipoles. To be called within the QM/MM callback of energy and gradient,
!> whose lists are set up. Collective.
!> @param[in] num_atoms number of atoms, must be n
!> @param[in,out] field external field (3,n) (e/Angstrom^2), taken from
!>                      process 0
!> @param[out] ud direct induced dipoles uind (3,n) (e Angstrom), on every
!>             process
!> @param[out] up induced dipoles uinp (3,n) (e Angstrom), on every process
!> @return 0 on success, 1 for a wrong number of atoms
!> @ingroup qmmm
function thp_qmmm_induce(num_atoms,field,ud,up) bind(c, name="thp_qmmm_induce") result(ierr)
  use atoms, only: n
  use atmlst, only: poleglob
  use domdec
  use ewald
  use mpole
  use polar, only: uind, uinp
  use polpot, only: polgsf
  use potent
  use pyoverride, only: py_error
  use qmmm, only: efext, use_efext
  use uprior, only: use_pred
  use mpi
  implicit none
  integer(c_int), intent(in), value :: num_atoms
  real(c_double), intent(inout) :: field(3,*)
  real(c_double), intent(out) :: ud(3,*), up(3,*)
  integer(c_int) :: ierr
  integer :: i,iipole,save_gsf,jerr
  logical :: save_pred

  ierr = 0
  if (num_atoms /= n) then
     call py_error('qmmm_induce: the arrays must have the number of atoms of the system')
     ierr = 1
     return
  end if
  call MPI_BCAST(field,3*n,MPI_REAL8,0,COMM_TINKER,jerr)
  ud(:,1:n) = 0d0
  up(:,1:n) = 0d0
  if (.not. use_polar) return
  if (.not. allocated(efext)) allocate (efext(3,n))
  efext = field(:,1:n)
  use_efext = .true.
  save_pred = use_pred
  save_gsf = polgsf
  use_pred = .false.
  polgsf = 1
  aewald = apewald
  call induce
  use_pred = save_pred
  polgsf = save_gsf
  do i = 1, npoleloc
     iipole = poleglob(i)
     ud(:,ipole(iipole)) = uind(:,iipole)
     up(:,ipole(iipole)) = uinp(:,iipole)
  end do
  call MPI_ALLREDUCE(MPI_IN_PLACE,ud,3*n,MPI_REAL8,MPI_SUM,COMM_TINKER,jerr)
  call MPI_ALLREDUCE(MPI_IN_PLACE,up,3*n,MPI_REAL8,MPI_SUM,COMM_TINKER,jerr)
end function thp_qmmm_induce
!
!> @brief Removes the external field of thp_qmmm_induce from the induction.
!> @ingroup qmmm
subroutine thp_qmmm_clear_field() bind(c, name="thp_qmmm_clear_field")
  use qmmm, only: use_efext
  implicit none
  use_efext = .false.
end subroutine thp_qmmm_clear_field
!
!> @brief Broadcasts values computed on process 0 (e.g. by a QM code) to every
!> process; collective.
!> @param[in] count number of values
!> @param[in,out] buf the values
!> @ingroup qmmm
subroutine thp_broadcast_doubles(count,buf) bind(c, name="thp_broadcast_doubles")
  use domdec, only: COMM_TINKER
  use mpi
  implicit none
  integer(c_int), intent(in), value :: count
  real(c_double), intent(inout) :: buf(count)
  integer :: ierr

  call MPI_BCAST(buf,count,MPI_REAL8,0,COMM_TINKER,ierr)
end subroutine thp_broadcast_doubles

!
!> @brief Ewald far field of periodic QM/MM (qmmm_far.f90): potential of the MM
!> charges and multipoles and its derivatives at the QM points.
!>
!> The QM points are the QM atoms, then the link atoms held by their QM
!> neighbour; the QM region sees directly the minimum images around center of
!> the near sites. Collective.
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point, numbered from 1
!> @param[in,out] pos positions (3,npt) of the points (Angstrom), taken from
!>                process 0
!> @param[in,out] center centre of the QM region (Angstrom), taken from process 0
!> @param[in] num_atoms number of atoms, must be n
!> @param[in,out] wnear weights (n) of the near sites, 0 for the far ones,
!>                  taken from process 0
!> @param[out] u potential and derivatives (20,npt) in the order of fphi, in
!>           e/Angstrom^(k+1) for the k-th derivative
!> @return 0 on success, 1 for a wrong number of atoms
!> @ingroup qmmm
function thp_qmmm_far_potential(npt,hosts,pos,center,num_atoms,wnear,u)&
  & bind(c, name="thp_qmmm_far_potential") result(ierr)
  use atoms, only: n
  implicit none
  integer(c_int), intent(in), value :: npt, num_atoms
  integer(c_int), intent(in) :: hosts(npt)
  real(c_double), intent(inout) :: pos(3,npt), center(3), wnear(num_atoms)
  real(c_double), intent(out) :: u(20,npt)
  integer(c_int) :: ierr
  integer :: ids(npt)

  ierr = far_args_ok(num_atoms)
  if (ierr /= 0) return
  call bcast_near(npt,pos,center,num_atoms,wnear)
  u = 0d0
  ids = hosts
  call qmmm_far_potential(npt,ids,pos,center,wnear,u)
end function thp_qmmm_far_potential

!> @brief Checks the number of atoms given to the far field entry points.
!> @param[in] num_atoms size of the near weights
!> @return 0 if it is n, 1 otherwise (with an error message)
!> @ingroup qmmm
integer function far_args_ok(num_atoms)
  use atoms, only: n
  use pyoverride, only: py_error
  implicit none
  integer :: num_atoms
  far_args_ok = 0
  if (num_atoms /= n) then
     call py_error('qmmm far field: near_weights must have the number of atoms of the system')
     far_args_ok = 1
  end if
end function far_args_ok

!> @brief Broadcasts the QM points, the centre and the near weights from process
!> 0; collective.
!> @param[in] npt number of QM points
!> @param[in,out] pos positions (3,npt) of the points (Angstrom)
!> @param[in,out] center centre of the QM region (Angstrom)
!> @param[in] num_atoms number of atoms
!> @param[in,out] wnear weights of the near sites
!> @ingroup qmmm
subroutine bcast_near(npt,pos,center,num_atoms,wnear)
  use domdec, only: COMM_TINKER
  use mpi
  implicit none
  integer :: npt, num_atoms, ierr
  real*8 :: pos(3,npt), center(3), wnear(num_atoms)

  call MPI_BCAST(pos,3*npt,MPI_REAL8,0,COMM_TINKER,ierr)
  call MPI_BCAST(center,3,MPI_REAL8,0,COMM_TINKER,ierr)
  call MPI_BCAST(wnear,num_atoms,MPI_REAL8,0,COMM_TINKER,ierr)
end subroutine bcast_near
!
!> @brief As thp_qmmm_far_potential, with given MM dipoles as sources instead
!> of the charges and permanent multipoles.
!>
!> Collective.
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point, numbered from 1
!> @param[in,out] pos positions (3,npt) of the points (Angstrom), taken from
!>                process 0
!> @param[in,out] center centre of the QM region (Angstrom), taken from process 0
!> @param[in] num_atoms number of atoms, must be n
!> @param[in,out] wnear weights (n) of the near sites, 0 for the far ones,
!>                  taken from process 0
!> @param[in,out] dip MM dipoles (3,n) (e Angstrom), taken from process 0
!> @param[out] u potential and derivatives (20,npt) in the order of fphi
!> @return 0 on success, 1 for a wrong number of atoms
!> @ingroup qmmm
function thp_qmmm_far_dipole_potential(npt,hosts,pos,center,num_atoms,wnear,dip,u)&
  & bind(c, name="thp_qmmm_far_dipole_potential") result(ierr)
  use domdec, only: COMM_TINKER
  use mpi
  implicit none
  integer(c_int), intent(in), value :: npt, num_atoms
  integer(c_int), intent(in) :: hosts(npt)
  real(c_double), intent(inout) :: pos(3,npt), center(3), wnear(num_atoms)
  real(c_double), intent(inout) :: dip(3,num_atoms)
  real(c_double), intent(out) :: u(20,npt)
  integer(c_int) :: ierr
  integer :: ids(npt), jerr

  ierr = far_args_ok(num_atoms)
  if (ierr /= 0) return
  call MPI_BCAST(dip,3*num_atoms,MPI_REAL8,0,COMM_TINKER,jerr)
  call bcast_near(npt,pos,center,num_atoms,wnear)
  u = 0d0
  ids = hosts
  call qmmm_far_dipole_potential(npt,ids,pos,center,wnear,dip,u)
end function thp_qmmm_far_dipole_potential
!
!> @brief Potential of the QM multipoles and its derivatives at the MM atoms:
!> Ewald minus the weighted bare Coulomb at the near sites.
!>
!> Collective.
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point, numbered from 1
!> @param[in,out] pos positions (3,npt) of the points (Angstrom), taken from
!>                process 0
!> @param[in,out] mult multipoles (10,npt) = (q, mu, theta xx yy zz xy xz yz)
!>                     in e Angstrom^k at the QM points, taken from process 0
!> @param[in,out] center centre of the QM region (Angstrom), taken from process 0
!> @param[in] num_atoms number of atoms, must be n
!> @param[in,out] wnear weights (n) of the near sites, taken from process 0
!> @param[out] u potential and derivatives (20,n) in e/Angstrom^(k+1), zero for
!>           the atoms without charge, multipole or polarizability
!> @return 0 on success, 1 for a wrong number of atoms
!> @ingroup qmmm
function thp_qmmm_far_mm_potential(npt,hosts,pos,mult,center,num_atoms,wnear,u)&
  & bind(c, name="thp_qmmm_far_mm_potential") result(ierr)
  use domdec, only: COMM_TINKER
  use mpi
  implicit none
  integer(c_int), intent(in), value :: npt, num_atoms
  integer(c_int), intent(in) :: hosts(npt)
  real(c_double), intent(inout) :: pos(3,npt), mult(10,npt)
  real(c_double), intent(inout) :: center(3), wnear(num_atoms)
  real(c_double), intent(out) :: u(20,num_atoms)
  integer(c_int) :: ierr
  integer :: ids(npt), jerr

  ierr = far_args_ok(num_atoms)
  if (ierr /= 0) return
  call MPI_BCAST(mult,10*npt,MPI_REAL8,0,COMM_TINKER,jerr)
  call bcast_near(npt,pos,center,num_atoms,wnear)
  u = 0d0
  ids = hosts
  call qmmm_far_mm_potential(npt,ids,pos,mult,center,wnear,u)
end function thp_qmmm_far_mm_potential

end module c_api
