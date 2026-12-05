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
!     The core functions of include/tinkerhp.h for the GPU code, the same
!     as those of the CPU library: a program (the Python package) selects
!     the platform by loading libtinkerhp_gpu.so instead of libtinkerhp.so.
!     Implementation in sm_c_api.f90.
!
!     Owner: one system per process, as in the native programs. thp_load
!     keeps the inputs, thp_initialize runs the common initialization of the
!     dynamic program then mdinit, thp_finalize releases the runtime
!     owners; a finalized process cannot load again. Copy policy:
!     noncopyable (the runtime owners are noncopyable).
!
!     Differences with the CPU library, reported by status codes:
!     - one process per replica (REPLICAS keyword, MPI_COMM_WORLD of size
!       the number of replicas, refused by thp_initialize otherwise): NVHPC
!       24.7 corrupts in-place MPI collectives in a shared core (several
!       processes per replica deferred until NVHPC 26.1);
!     - the setup functions called before thp_initialize become keyfile
!       lines appended after the keyfile; the masses, the box and the atoms
!       are known after thp_initialize;
!     - the box cannot change after thp_initialize;
!     - alchemical changes: not with HIPPO terms, and the torsion lambda
!       cannot change.
!
#include "tinker_macro.h"
module c_api
   use iso_c_binding, only: c_char, c_double, c_int, c_ptr
   implicit none

   ! status codes of tinkerhp.h (0 = success)
   integer, parameter :: ApiRefused = 1
   integer, parameter :: ApiWrongState = 2
   integer, parameter :: ApiBadValue = 3
   integer, parameter :: ApiRepeated = 4
   integer, parameter :: ApiNotReady = 5
   integer, parameter :: ApiUnsupported = 6

   integer, parameter :: KeyLineLength = 240

   integer, parameter :: EnsembleNve = 1
   integer, parameter :: EnsembleNvt = 2
   integer, parameter :: EnsembleNpt = 3
   integer, parameter :: TrajectoryDcd = 1
   integer, parameter :: TrajectoryArc = 2
   integer, parameter :: TrajectoryNone = 3

   ! phases: thp_load ... thp_finalize, after thp_initialize
   logical :: is_started = .false.
   logical :: is_initialized = .false.
   logical :: is_finalized = .false.
   logical :: is_mpi_owned = .false.

   ! message of the last refused operation, for thp_last_error
   character(len=512) :: error_message = ' '

   ! inputs of thp_load, atom count of the coordinate file
   character(len=KeyLineLength) :: xyz_path = ' '
   character(len=KeyLineLength) :: key_path = ' '
   integer :: xyz_atoms = 0

   ! keyfile lines appended after the keyfile: those given to thp_load,
   ! then those of the setup functions called before thp_initialize
   character(len=KeyLineLength), allocatable :: key_line(:)
   integer :: key_count = 0

   ! settings given before thp_initialize and applied around mdinit
   ! (negative or zero: not given)
   real(8) :: dt_ps = -1.0d0
   real(8) :: kelvin_set = -1.0d0
   real(8) :: atmsph_set = -1.0d0
   integer :: ensemble_set = 0
   integer :: iprint_set = -1
   integer :: iwrite_set = -1
   integer :: trajectory_set = 0
   integer :: prediction_set = -1

   ! results of the last evaluation, in the order of the xyz file
   real(8) :: epot = 0.0d0
   real(8) :: vir(3,3) = 0.0d0
   real(8), allocatable :: forces(:,:)
   logical :: has_forces = .false.

   ! the accelerations of the integrator are not those of the current
   ! positions (new positions, or a full gradient with a multiple time step
   ! integrator): they are computed again before the next step
   logical :: needs_accel = .false.

   ! electrostatic parameters without alchemical scaling (charges, multipoles,
   ! polarizabilities), kept at thp_initialize: every change of elambda or of
   ! the mutated atoms scales them again (the native code keeps such copies
   ! only with LAMBDADYN)
   real(8), allocatable :: chg_ref(:), pole_ref(:,:), polar_ref(:)
   logical :: has_elec_ref = .false.

   ! helpers of sm_c_api
   interface
      module subroutine set_error(message)
         character(*), intent(in) :: message
      end subroutine set_error

      module integer function loaded_status(what)
         character(*), intent(in) :: what
      end function loaded_status

      module integer function ready_status(what)
         character(*), intent(in) :: what
      end function ready_status

      module integer function setup_status(what)
         character(*), intent(in) :: what
      end function setup_status
   end interface

   ! library
   interface
      module function thp_api_version() bind(C, name="thp_api_version") result(version)
         integer(c_int) :: version
      end function thp_api_version

      module function thp_platform(buf, buflen) bind(C, name="thp_platform") result(ierr)
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), intent(in), value :: buflen
         integer(c_int) :: ierr
      end function thp_platform

      module subroutine thp_last_error(buf, buflen) bind(C, name="thp_last_error")
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), intent(in), value :: buflen
      end subroutine thp_last_error

      module function thp_set_comm(fcomm) bind(C, name="thp_set_comm") result(ierr)
         integer(c_int), intent(in), value :: fcomm
         integer(c_int) :: ierr
      end function thp_set_comm

      module subroutine thp_finalize_mpi() bind(C, name="thp_finalize_mpi")
      end subroutine thp_finalize_mpi
   end interface

   ! lifecycle
   interface
      module function thp_load(c_xyz, c_key, c_prm, c_keywords) bind(C, name="thp_load") &
            result(ierr)
         character(kind=c_char), intent(in) :: c_xyz(*), c_key(*), c_prm(*)
         type(c_ptr), intent(in), value :: c_keywords
         integer(c_int) :: ierr
      end function thp_load

      module function thp_initialize() bind(C, name="thp_initialize") result(ierr)
         integer(c_int) :: ierr
      end function thp_initialize

      module function thp_finalize() bind(C, name="thp_finalize") result(ierr)
         integer(c_int) :: ierr
      end function thp_finalize
   end interface

   ! system
   interface
      module function thp_get_n_atoms() bind(C, name="thp_get_n_atoms") result(count)
         integer(c_int) :: count
      end function thp_get_n_atoms

      module function thp_get_rank() bind(C, name="thp_get_rank") result(rank_value)
         integer(c_int) :: rank_value
      end function thp_get_rank

      module function thp_get_nproc() bind(C, name="thp_get_nproc") result(count)
         integer(c_int) :: count
      end function thp_get_nproc

      module function thp_get_masses(n_atoms, buf) bind(C, name="thp_get_masses") result(ierr)
         integer(c_int), intent(in), value :: n_atoms
         real(c_double), intent(out) :: buf(*)
         integer(c_int) :: ierr
      end function thp_get_masses

      module function thp_get_box(buf) bind(C, name="thp_get_box") result(ierr)
         real(c_double), intent(out) :: buf(6)
         integer(c_int) :: ierr
      end function thp_get_box

      module function thp_set_box(a, b, c, alpha_deg, beta_deg, gamma_deg) &
            bind(C, name="thp_set_box") result(ierr)
         real(c_double), intent(in), value :: a, b, c, alpha_deg, beta_deg, gamma_deg
         integer(c_int) :: ierr
      end function thp_set_box
   end interface

   ! setup
   interface
      module function thp_set_integrator(c_name) bind(C, name="thp_set_integrator") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         integer(c_int) :: ierr
      end function thp_set_integrator

      module function thp_get_integrator(buf, buflen) bind(C, name="thp_get_integrator") &
            result(ierr)
         character(kind=c_char), intent(out) :: buf(*)
         integer(c_int), intent(in), value :: buflen
         integer(c_int) :: ierr
      end function thp_get_integrator

      module function thp_set_ensemble(c_name) bind(C, name="thp_set_ensemble") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         integer(c_int) :: ierr
      end function thp_set_ensemble

      module function thp_set_thermostat(c_name) bind(C, name="thp_set_thermostat") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         integer(c_int) :: ierr
      end function thp_set_thermostat

      module function thp_set_barostat(c_name) bind(C, name="thp_set_barostat") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         integer(c_int) :: ierr
      end function thp_set_barostat

      module function thp_set_temperature(kelvin_value) bind(C, name="thp_set_temperature") &
            result(ierr)
         real(c_double), intent(in), value :: kelvin_value
         integer(c_int) :: ierr
      end function thp_set_temperature

      module function thp_set_pressure(atm_value) bind(C, name="thp_set_pressure") result(ierr)
         real(c_double), intent(in), value :: atm_value
         integer(c_int) :: ierr
      end function thp_set_pressure

      module function thp_set_timestep(dt_fs) bind(C, name="thp_set_timestep") result(ierr)
         real(c_double), intent(in), value :: dt_fs
         integer(c_int) :: ierr
      end function thp_set_timestep

      module function thp_set_respa_timesteps(dt_fs, dts_fs) &
            bind(C, name="thp_set_respa_timesteps") result(ierr)
         real(c_double), intent(in), value :: dt_fs, dts_fs
         integer(c_int) :: ierr
      end function thp_set_respa_timesteps

      module function thp_set_respa1_timesteps(dt_fs, dti_fs, dts_fs) &
            bind(C, name="thp_set_respa1_timesteps") result(ierr)
         real(c_double), intent(in), value :: dt_fs, dti_fs, dts_fs
         integer(c_int) :: ierr
      end function thp_set_respa1_timesteps

      module function thp_set_cutoff(c_name, cutoff) bind(C, name="thp_set_cutoff") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         real(c_double), intent(in), value :: cutoff
         integer(c_int) :: ierr
      end function thp_set_cutoff

      module function thp_set_ewald_grid(nx, ny, nz) bind(C, name="thp_set_ewald_grid") &
            result(ierr)
         integer(c_int), intent(in), value :: nx, ny, nz
         integer(c_int) :: ierr
      end function thp_set_ewald_grid

      module function thp_set_io_type(c_name) bind(C, name="thp_set_io_type") result(ierr)
         character(kind=c_char), intent(in) :: c_name(*)
         integer(c_int) :: ierr
      end function thp_set_io_type

      module function thp_set_output_frequency(print_every, write_every) &
            bind(C, name="thp_set_output_frequency") result(ierr)
         integer(c_int), intent(in), value :: print_every, write_every
         integer(c_int) :: ierr
      end function thp_set_output_frequency

      module function thp_set_polar_prediction(enable) bind(C, name="thp_set_polar_prediction") &
            result(ierr)
         integer(c_int), intent(in), value :: enable
         integer(c_int) :: ierr
      end function thp_set_polar_prediction
   end interface

   ! evaluation
   interface
      module function thp_compute_energy(energy_out) bind(C, name="thp_compute_energy") &
            result(ierr)
         real(c_double), intent(out) :: energy_out
         integer(c_int) :: ierr
      end function thp_compute_energy

      module function thp_compute_gradient(istep, energy_out) &
            bind(C, name="thp_compute_gradient") result(ierr)
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(out) :: energy_out
         integer(c_int) :: ierr
      end function thp_compute_gradient

      module function thp_get_potential_energy() bind(C, name="thp_get_potential_energy") &
            result(energy_out)
         real(c_double) :: energy_out
      end function thp_get_potential_energy

      module function thp_get_virial(buf) bind(C, name="thp_get_virial") result(ierr)
         real(c_double), intent(out) :: buf(3,3)
         integer(c_int) :: ierr
      end function thp_get_virial
   end interface

   ! state of the atoms
   interface
      module function thp_get_positions(n_atoms, buf, root) bind(C, name="thp_get_positions") &
            result(ierr)
         integer(c_int), intent(in), value :: n_atoms, root
         real(c_double), intent(inout) :: buf(3,*)
         integer(c_int) :: ierr
      end function thp_get_positions

      module function thp_get_velocities(n_atoms, buf, root) &
            bind(C, name="thp_get_velocities") result(ierr)
         integer(c_int), intent(in), value :: n_atoms, root
         real(c_double), intent(inout) :: buf(3,*)
         integer(c_int) :: ierr
      end function thp_get_velocities

      module function thp_get_forces(n_atoms, buf, root) bind(C, name="thp_get_forces") &
            result(ierr)
         integer(c_int), intent(in), value :: n_atoms, root
         real(c_double), intent(inout) :: buf(3,*)
         integer(c_int) :: ierr
      end function thp_get_forces

      module function thp_set_positions(n_atoms, buf) bind(C, name="thp_set_positions") &
            result(ierr)
         integer(c_int), intent(in), value :: n_atoms
         real(c_double), intent(inout) :: buf(3,*)
         integer(c_int) :: ierr
      end function thp_set_positions

      module function thp_set_velocities(n_atoms, buf) bind(C, name="thp_set_velocities") &
            result(ierr)
         integer(c_int), intent(in), value :: n_atoms
         real(c_double), intent(inout) :: buf(3,*)
         integer(c_int) :: ierr
      end function thp_set_velocities
   end interface

   ! dynamics
   interface
      module function thp_step(n_steps, first_step, dt_fs) bind(C, name="thp_step") result(ierr)
         integer(c_int), intent(in), value :: n_steps, first_step
         real(c_double), intent(in), value :: dt_fs
         integer(c_int) :: ierr
      end function thp_step

      module function thp_save(istep, c_xyz) bind(C, name="thp_save") result(ierr)
         integer(c_int), intent(in), value :: istep
         character(kind=c_char), intent(in) :: c_xyz(*)
         integer(c_int) :: ierr
      end function thp_save
   end interface

   ! RATTLE constraints (extensions of tinkerhp.h)
   interface
      module function thp_get_n_constraints() bind(C, name="thp_get_n_constraints") &
            result(count)
         integer(c_int) :: count
      end function thp_get_n_constraints

      module function thp_get_constraints(n_cons, atoms, lengths) &
            bind(C, name="thp_get_constraints") result(ierr)
         integer(c_int), intent(in), value :: n_cons
         integer(c_int), intent(out) :: atoms(2,*)
         real(c_double), intent(out) :: lengths(*)
         integer(c_int) :: ierr
      end function thp_get_constraints

      module function thp_get_n_dof() bind(C, name="thp_get_n_dof") result(count)
         integer(c_int) :: count
      end function thp_get_n_dof

      module function thp_constrain_positions() bind(C, name="thp_constrain_positions") &
            result(ierr)
         integer(c_int) :: ierr
      end function thp_constrain_positions

      module function thp_constrain_velocities() bind(C, name="thp_constrain_velocities") &
            result(ierr)
         integer(c_int) :: ierr
      end function thp_constrain_velocities
   end interface

   ! alchemical changes (extensions of tinkerhp.h)
   interface
      module subroutine thp_init_mutate() bind(C, name="thp_init_mutate")
      end subroutine thp_init_mutate

      module function thp_set_lambda(lambda_value) bind(C, name="thp_set_lambda") result(ierr)
         real(c_double), intent(in), value :: lambda_value
         integer(c_int) :: ierr
      end function thp_set_lambda

      module function thp_set_lambda_components(v_value, e_value, t_value) &
            bind(C, name="thp_set_lambda_components") result(ierr)
         real(c_double), intent(in), value :: v_value, e_value, t_value
         integer(c_int) :: ierr
      end function thp_set_lambda_components

      module function thp_set_lambda_bounds(bv_value, be_value) &
            bind(C, name="thp_set_lambda_bounds") result(ierr)
         real(c_double), intent(in), value :: bv_value, be_value
         integer(c_int) :: ierr
      end function thp_set_lambda_bounds

      module subroutine thp_set_softcore(sc_alpha, sc_exp, sc_k, sc_t, sc_s) &
            bind(C, name="thp_set_softcore")
         real(c_double), intent(in), value :: sc_alpha, sc_exp, sc_k, sc_t, sc_s
      end subroutine thp_set_softcore

      module function thp_set_vdw_annihilate(annihilate) bind(C, name="thp_set_vdw_annihilate") &
            result(ierr)
         integer(c_int), intent(in), value :: annihilate
         integer(c_int) :: ierr
      end function thp_set_vdw_annihilate

      module function thp_mutate_atom(atom, type_0, type_1) bind(C, name="thp_mutate_atom") &
            result(ierr)
         integer(c_int), intent(in), value :: atom, type_0, type_1
         integer(c_int) :: ierr
      end function thp_mutate_atom

      module function thp_set_ligand_atoms(count, atoms) bind(C, name="thp_set_ligand_atoms") &
            result(ierr)
         integer(c_int), intent(in), value :: count
         integer(c_int), intent(in) :: atoms(*)
         integer(c_int) :: ierr
      end function thp_set_ligand_atoms

      module function thp_get_lambda() bind(C, name="thp_get_lambda") result(lambda_out)
         real(c_double) :: lambda_out
      end function thp_get_lambda

      module function thp_get_vlambda() bind(C, name="thp_get_vlambda") result(lambda_out)
         real(c_double) :: lambda_out
      end function thp_get_vlambda

      module function thp_get_elambda() bind(C, name="thp_get_elambda") result(lambda_out)
         real(c_double) :: lambda_out
      end function thp_get_elambda

      module function thp_get_tlambda() bind(C, name="thp_get_tlambda") result(lambda_out)
         real(c_double) :: lambda_out
      end function thp_get_tlambda

      module function thp_get_lambda_derivatives(derivatives) &
            bind(C, name="thp_get_lambda_derivatives") result(ierr)
         real(c_double), intent(out) :: derivatives(3)
         integer(c_int) :: ierr
      end function thp_get_lambda_derivatives
   end interface

   ! single steps of a given integrator and operator splitting (extensions
   ! of tinkerhp.h)
   interface
      module subroutine thp_step_verlet(istep, step_ps) bind(C, name="thp_step_verlet")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_verlet

      module subroutine thp_step_beeman(istep, step_ps) bind(C, name="thp_step_beeman")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_beeman

      module subroutine thp_step_respa(istep, step_ps) bind(C, name="thp_step_respa")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_respa

      module subroutine thp_step_respa1(istep, step_ps) bind(C, name="thp_step_respa1")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_respa1

      module subroutine thp_step_baoab(istep, step_ps) bind(C, name="thp_step_baoab")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_baoab

      module subroutine thp_step_baoabrespa(istep, step_ps) bind(C, name="thp_step_baoabrespa")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_baoabrespa

      module subroutine thp_step_baoabrespa1(istep, step_ps) bind(C, name="thp_step_baoabrespa1")
         integer(c_int), intent(in), value :: istep
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_step_baoabrespa1

      module subroutine thp_apply_a(step_ps) bind(C, name="thp_apply_a")
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_apply_a

      module subroutine thp_apply_b(step_ps) bind(C, name="thp_apply_b")
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_apply_b

      module subroutine thp_apply_o(step_ps) bind(C, name="thp_apply_o")
         real(c_double), intent(in), value :: step_ps
      end subroutine thp_apply_o
   end interface

   ! atom groups (extensions of tinkerhp.h)
   interface
      module subroutine thp_init_groups() bind(C, name="thp_init_groups")
      end subroutine thp_init_groups

      module function thp_get_n_groups() bind(C, name="thp_get_n_groups") result(count)
         integer(c_int) :: count
      end function thp_get_n_groups

      module function thp_set_atom_group(atom, group) bind(C, name="thp_set_atom_group") &
            result(ierr)
         integer(c_int), intent(in), value :: atom, group
         integer(c_int) :: ierr
      end function thp_set_atom_group

      module function thp_set_group_list(n_atoms, groups) bind(C, name="thp_set_group_list") &
            result(ierr)
         integer(c_int), intent(in), value :: n_atoms
         integer(c_int), intent(in) :: groups(*)
         integer(c_int) :: ierr
      end function thp_set_group_list

      module function thp_set_group_weight(group_a, group_b, weight) &
            bind(C, name="thp_set_group_weight") result(ierr)
         integer(c_int), intent(in), value :: group_a, group_b
         real(c_double), intent(in), value :: weight
         integer(c_int) :: ierr
      end function thp_set_group_weight

      module subroutine thp_update_groups() bind(C, name="thp_update_groups")
      end subroutine thp_update_groups
   end interface

   ! energy and gradient of any positions, minimization, bonds (extensions
   ! of tinkerhp.h)
   interface
      module function thp_compute_energy_and_gradient(n_atoms, energy_out, gradient) &
            bind(C, name="thp_compute_energy_and_gradient") result(ierr)
         integer(c_int), intent(in), value :: n_atoms
         real(c_double), intent(out) :: energy_out
         real(c_double), intent(out) :: gradient(3,*)
         integer(c_int) :: ierr
      end function thp_compute_energy_and_gradient

      module function thp_minimize(grdmin, max_iter, energy_out, grms) &
            bind(C, name="thp_minimize") result(ierr)
         real(c_double), intent(in), value :: grdmin
         integer(c_int), intent(in), value :: max_iter
         real(c_double), intent(out) :: energy_out, grms
         integer(c_int) :: ierr
      end function thp_minimize

      module function thp_get_n_bonds() bind(C, name="thp_get_n_bonds") result(count)
         integer(c_int) :: count
      end function thp_get_n_bonds

      module function thp_get_bonds(n_bonds, atoms, lengths) bind(C, name="thp_get_bonds") &
            result(ierr)
         integer(c_int), intent(in), value :: n_bonds
         integer(c_int), intent(out) :: atoms(2,*)
         real(c_double), intent(out) :: lengths(*)
         integer(c_int) :: ierr
      end function thp_get_bonds

      module function thp_get_replica() bind(C, name="thp_get_replica") result(index)
         integer(c_int) :: index
      end function thp_get_replica

      module function thp_get_n_replicas() bind(C, name="thp_get_n_replicas") result(count)
         integer(c_int) :: count
      end function thp_get_n_replicas
   end interface
end module c_api
