!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  submodule sm_c_api  --  C interface of Tinker-HP            ##
!     ##                                                              ##
!     ##################################################################
!
!     Implementation of the core functions of include/tinkerhp.h (module
!     c_api). Device ordering: the kernels of this submodule run on the
!     main queue, as mdinit; a full wait precedes each host read of
!     device state handed to the caller (positions, velocities, forces,
!     energies), whose producers are the integrators on every queue.
!
#include "tinker_macro.h"
submodule(c_api) sm_c_api
   use iso_c_binding, only: c_associated, c_f_pointer, c_new_line, c_null_char, c_size_t
   use atmtyp, only: atom_class => class, mass
   use atoms, only: atom_type => type, n
   use atomsMirror, only: x, y, z, download_mirror_position, integrate_pos, integrate_vel, &
                          reCast_position, save_atoms_pos
   use bond, only: bl, ibnd, nbond
   use bath, only: atmsph, isobaric, isothermal, kelvin, taupres, tautemp, thermostat
   use boxes, only: alpha, beta, gamma, xbox, ybox, zbox
   use config, only: config_t, fetch_key, raw_cli_t
   use cutoff, only: use_clist, use_dlist, use_mlist, use_shortclist, use_shortdlist, &
                     use_shortmlist, use_shortvlist, use_vlist
   use dcdmod, only: dcdio
   use charge, only: iion, nion, pchg, pchg0, pchg_orig
   use deriv, only: cBond, cNBond, cSNBond, comm_forces, de_tot, delambdae, delambdaesave, &
                    delambdav, delambdavsave, dlambdaelambda, dlambdavlambda, dr_stride3, &
                    ftot_l, get_ftot, zero_forces
   use domdec, only: glob, nbloc, nloc
   use energi, only: allreduceen, calc_e, reduceen
   use files, only: filename, leng
   use freeze, only: irat, krat, nrat, rat_failed, rat_stop, use_rattle
   use group, only: existScaledInter, grplist, grpmass, igrp, kgrp, ngrp, regroup, use_group, &
                    wgrp
   use inform, only: abort, iprint, iwrite
   use initialization, only: dynamic_application, initialize
   use interfaces, only: lbfgs
   use iounit, only: iout
   use katoms, only: atmcls
   use mdevice, only: bind_device, channel_t, finalize_device, main_work
   use mdstate, only: track_mds
   use mdstuf, only: integrate, nfree
   use mdstuf1, only: md_epot => epot
   use minima, only: maxiter
   use mlpot, only: ml_embedding_mode
   use mpole, only: ipole, mono0, npole, pole, pole_orig
   use mutant, only: belambda, bvlambda, class0, class1, elambda, imut, lambda, mut, mutInt, &
                     nmut, scalpha, scexp, sck, scs, sct, tlambda, type0, type1, vcouple, &
                     vlambda
   use moldyn, only: aalt, aalt2, accel => a, dinter, dshort, nalt, nalt2, step_c, v
   use mpi, only: MPI_COMM_WORLD, MPI_CONGRUENT, MPI_IDENT
   use output, only: archive
   use parallel, only: assign_direct, commpos, commposrec, gather_positions, migrate_atoms, &
                       parallel_t, release
   use plumed, only: pl_stop_step
   use polar, only: polarity, polarity_orig
   use potent, only: use_charge, use_chgflx, use_chgpen, use_chgtrn, use_disp, use_lambdadyn, &
                     use_ml_embedding, use_mpole, use_polar, use_repuls
   use qtb, only: qtb_thermostat
   use replicas, only: nreps, rank_reploc, use_reps
   use scales, only: scale, set_scale
   use sizes, only: maxgrp
   use spectra, only: ir
   use status, only: clear_status, failed, status_t, status_unsupported
   use structure, only: structure_t
   use units, only: convert
   use uprior, only: nualt, use_pred
   use usage, only: use
   use utilbaoab, only: apply_langevin_thermostat, set_langevin_thermostat_coeff
   use utils, only: set_to_zero1_md, set_to_zero1m
   use virial, only: md_vir => vir, use_virial
   implicit none
   ! At submodule scope: declared inside thp_load, NVFORTRAN 24.7 fort1
   ! ended with signal 11 on this file, every time (with thp_initialize).
   interface
      function c_strlen(text) bind(C, name="strlen") result(length)
         import c_ptr, c_size_t
         type(c_ptr), value :: text
         integer(c_size_t) :: length
      end function c_strlen
   end interface
   ! RATTLE (rattle.f90, external procedures)
   interface
      subroutine rattle_positions
      end subroutine rattle_positions

      subroutine rattle2_novir(dt)
         real(r_p) dt
      end subroutine rattle2_novir

      subroutine rattle2(dt)
         real(r_p) dt
      end subroutine rattle2

      subroutine rattle_drift(dt)
         real(r_p) dt
      end subroutine rattle_drift
   end interface
   ! alchemical changes (mutate.f90, external procedures)
   interface
      subroutine def_lambdadyn
      end subroutine def_lambdadyn

      subroutine upload_device_mutate
      end subroutine upload_device_mutate
   end interface
   ! runtime owners of the common initialization (only the submodule
   ! holds the runtime systems)
   type(raw_cli_t) :: raw_cli
   type(config_t) :: configuration
   type(structure_t) :: system_structure
   type(parallel_t) :: platform
   type(channel_t) :: init_channel
   ! mutation state of the keyfile (mutate in the initialization), for
   ! thp_init_mutate
   integer :: kept_nmut = 0, kept_vcouple = 0
   integer, allocatable :: kept_imut(:), kept_type(:,:), kept_class(:,:)
   real(8) :: kept_lambda(4) = 1.0d0, kept_bounds(2) = 0.5d0, kept_soft(5) = 0.0d0
   ! inner time steps (ps) requested for the multiple time step
   ! integrators, short and intermediate (RESPA1): the counts of inner
   ! steps of a new outer time step come from them, not from the rounded
   ! steps of the previous one
   real(8) :: inner_ps(2) = 0.0d0
   ! the accelerations are those of all the forces of the current
   ! positions (thp_apply_b kicks with them)
   logical :: accel_full = .false.
   ! thp_apply_a moved the atoms: their domains, reciprocal space and
   ! positions are set before the next evaluation or step, as in baoab
   ! (the Langevin noise of thp_apply_o follows the order of the atoms)
   logical :: pending_migration = .false.
   ! groups and group-group weights given by the setters, applied by
   ! thp_update_groups: those of the run until a change
   integer, allocatable :: api_grplist(:)
   real(8), allocatable :: api_wgrp(:,:)
   ! the run has groups: mechanic chose the kernels with groups
   logical :: groups_at_init = .false.
contains

! ======================================================================
!     Helpers
! ======================================================================

   module subroutine set_error(message)
      character(*), intent(in) :: message
      error_message = message
   end subroutine set_error

   ! 0 when a system is loaded (thp_load ... thp_finalize), else the
   ! status code with the message set
   module integer function loaded_status(what)
      character(*), intent(in) :: what
      loaded_status = 0
      if (is_started .and. .not.is_finalized) return
      call set_error(what//': no system loaded')
      loaded_status = ApiNotReady
   end function loaded_status

   ! 0 after thp_initialize
   module integer function ready_status(what)
      character(*), intent(in) :: what
      ready_status = loaded_status(what)
      if (ready_status /= 0 .or. is_initialized) return
      call set_error(what//': call initialize() first')
      ready_status = ApiNotReady
   end function ready_status

   ! 0 before thp_initialize
   module integer function setup_status(what)
      character(*), intent(in) :: what
      setup_status = loaded_status(what)
      if (setup_status /= 0 .or. .not.is_initialized) return
      call set_error(what//': only before initialize()')
      setup_status = ApiWrongState
   end function setup_status

   ! NUL terminated C string into text (blank padded)
   subroutine c_to_string(c_text, text)
      character(kind=c_char), intent(in) :: c_text(*)
      character(*), intent(out) :: text
      integer :: i
      text = ' '
      do i = 1, len(text)
         if (c_text(i) == c_null_char) exit
         text(i:i) = c_text(i)
      end do
   end subroutine c_to_string

   ! text into a NUL terminated C buffer of buflen bytes
   subroutine string_to_c(text, buf, buflen)
      character(*), intent(in) :: text
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_int), intent(in) :: buflen
      integer :: i, length
      if (buflen <= 0) return
      length = min(len_trim(text), buflen-1)
      do i = 1, length
         buf(i) = text(i:i)
      end do
      buf(length+1) = c_null_char
   end subroutine string_to_c

   ! an upper case keyword from a C string; given keeps the caller's text
   subroutine c_to_keyword(c_text, word, given)
      character(kind=c_char), intent(in) :: c_text(*)
      character(*), intent(out) :: word, given
      call c_to_string(c_text, given)
      word = adjustl(given)
      call upcase(word)
   end subroutine c_to_keyword

   ! a keyfile line for thp_initialize, after those already given
   subroutine add_key_line(line)
      character(*), intent(in) :: line
      character(len=KeyLineLength), allocatable :: grown(:)
      if (key_count == size(key_line)) then
         allocate (grown(2*key_count))
         grown(1:key_count) = key_line(1:key_count)
         call move_alloc(grown, key_line)
      end if
      key_count = key_count + 1
      key_line(key_count) = line
   end subroutine add_key_line

   ! a keyfile line made of a keyword and real values
   subroutine add_key_values(keyword, values)
      character(*), intent(in) :: keyword
      real(8), intent(in) :: values(:)
      character(len=KeyLineLength) :: line
      character(len=32) :: number
      integer :: i
      line = keyword
      do i = 1, size(values)
         write (number, '(es24.16)') values(i)
         line = trim(line)//' '//adjustl(number)
      end do
      call add_key_line(line)
   end subroutine add_key_values

   ! integrator of the run: after thp_initialize the one used, before it
   ! the last INTEGRATOR line of the keyfile and of the appended lines
   subroutine find_integrator(name)
      character(*), intent(out) :: name
      character(len=KeyLineLength) :: record
      integer :: i, unit, io_status
      logical :: exists
      if (is_initialized) then
         name = integrate
         return
      end if
      name = 'VERLET'
      inquire (file=key_path, exist=exists)
      if (exists) then
         open (newunit=unit, file=key_path, status='old', action='read', iostat=io_status)
         do while (io_status == 0)
            read (unit, '(a)', iostat=io_status) record
            if (io_status == 0) call scan_integrator(record, name)
         end do
         close (unit)
      end if
      do i = 1, key_count
         call scan_integrator(key_line(i), name)
      end do
   end subroutine find_integrator

   subroutine scan_integrator(record, name)
      character(*), intent(in) :: record
      character(*), intent(inout) :: name
      character(len=20) :: keyword
      integer :: next
      next = 1
      call gettext(record, keyword, next)
      call upcase(keyword)
      if (keyword(1:11) /= 'INTEGRATOR ') return
      call getword(record, name, next)
      call upcase(name)
   end subroutine scan_integrator

   ! accelerations -convert*derivs/mass of the local atoms into acc
   subroutine set_accelerations(acc, derivs)
      real(r_p), intent(inout) :: acc(3,*)
      real(r_p), intent(in) :: derivs(3,nbloc)
      integer :: i, j, iglob
!$acc parallel loop collapse(2) async(main_work%queue) present(acc,derivs,glob,mass,use)
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            if (use(iglob)) then
               acc(j,iglob) = -convert * derivs(j,i) / mass(iglob)
            else
               acc(j,iglob) = 0.0_re_p
            end if
         end do
      end do
   end subroutine set_accelerations

   ! the accelerations of a single time step integrator, also kept as the
   ! previous ones (aalt, used by Beeman)
   subroutine copy_accelerations
!$acc kernels async(main_work%queue) present(accel,aalt)
      aalt(:,:) = accel(:,:)
!$acc end kernels
   end subroutine copy_accelerations

   ! forces summed over the communication buffers, as mdinit does after
   ! each gradient; cNBond (the full or the slow gradient) also adds the
   ! reciprocal space forces
   subroutine finish_forces(derivs, option)
      real(r_p), intent(inout) :: derivs(3,nbloc)
      integer, intent(in) :: option
      call comm_forces(derivs, option)
      if (.not.ftot_l) return
      call get_ftot(derivs, nbloc)
      call set_to_zero1_md(de_tot, dr_stride3, main_work%queue)
   end subroutine finish_forces

   ! accelerations of the integrator for the current positions, as mdinit
   ! computes them (without drawing velocities): after new positions, or a
   ! full gradient with a multiple time step integrator
   subroutine refresh_accelerations
      real(r_p) :: e
      real(r_p), allocatable :: derivs(:,:)
      needs_accel = .false.
      allocate (derivs(3,nbloc))
!$acc data create(derivs,e)
      call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
      select case (integrate)
      case ('RESPA', 'BAOABRESPA')
         call allocsteprespa(.false.)
         call gradslow(e, derivs)
         call finish_forces(derivs, cNBond)
         call set_accelerations(accel, derivs)
         call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
         call allocsteprespa(.true.)
         call gradfast(e, derivs)
         call finish_forces(derivs, cBond)
         call set_accelerations(aalt, derivs)
      case ('RESPA1', 'BAOABRESPA1')
         call allocsteprespa(.false.)
         call gradfast(e, derivs)
         call finish_forces(derivs, cBond)
         call set_accelerations(aalt2, derivs)
         call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
         call gradient_helper(e, derivs, 3, .false.)
         call finish_forces(derivs, cSNBond)
         call set_accelerations(aalt, derivs)
         call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
         call gradslow(e, derivs)
         call finish_forces(derivs, cNBond)
         call set_accelerations(accel, derivs)
      case default
         call allocstep
         call gradient(e, derivs)
         call finish_forces(derivs, cNBond)
         call set_accelerations(accel, derivs)
         call copy_accelerations
      end select
!$acc wait(main_work%queue)
!$acc end data
      deallocate (derivs)
      accel_full = single_step()
   end subroutine refresh_accelerations

   ! after new positions: domains, reciprocal space and neighbour lists for
   ! them, no extrapolation of the induced dipoles
   subroutine refresh_positions
      pending_migration = .false.
      call assign_direct
      call reassignpme(.false.)
      call reinitnl(0)
      call mechanicstep(0)
      call allocstep
      call nblist(0)
      nualt = 0
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end subroutine refresh_positions

   ! the RESPA1 integrators split the neighbour lists (short range lists, and
   ! only the long range pairs in the full charge list): a full evaluation
   ! builds the full lists, then the split ones again for the integrator
   subroutine full_lists(is_split)
      logical, intent(out) :: is_split
      is_split = use_shortclist .or. use_shortvlist .or. use_shortmlist .or. use_shortdlist
      if (.not.is_split) return
      use_shortclist = .false.
      use_shortvlist = .false.
      use_shortmlist = .false.
      use_shortdlist = .false.
      call nblist(0)
   end subroutine full_lists

   subroutine split_lists(is_split)
      logical, intent(in) :: is_split
      if (.not.is_split) return
      use_shortclist = use_clist
      use_shortvlist = use_vlist
      use_shortmlist = use_mlist
      use_shortdlist = use_dlist
      call nblist(0)
   end subroutine split_lists

   ! electrostatic parameters without alchemical scaling: the native copies
   ! with LAMBDADYN, else the current values, those of the mutated atoms
   ! divided by elambda (the native code scales them once at startup;
   ! unknown with ELE-LAMBDA 0)
   subroutine keep_elec_ref
      integer :: i, k
      real(8) :: unscale
      has_elec_ref = use_lambdadyn .or. elambda > 0.0
      if (.not.has_elec_ref) return
      unscale = 1.0d0
      if (.not.use_lambdadyn) unscale = 1.0d0 / elambda
      if (use_charge) then
         allocate (chg_ref(nion))
         do i = 1, nion
            k = iion(i)
            if (use_lambdadyn) then
               chg_ref(i) = pchg_orig(i)
            else
               chg_ref(i) = merge(pchg(i)*unscale, real(pchg(i),8), mut(k))
            end if
         end do
      end if
      if (use_mpole .or. use_polar) then
         allocate (pole_ref(13,npole))
         do i = 1, npole
            k = ipole(i)
            if (use_lambdadyn) then
               pole_ref(:,i) = pole_orig(:,i)
            else if (mut(k)) then
               pole_ref(:,i) = pole(:,i) * unscale
            else
               pole_ref(:,i) = pole(:,i)
            end if
         end do
      end if
      if (use_polar) then
         allocate (polar_ref(npole))
         do i = 1, npole
            k = ipole(i)
            if (use_lambdadyn) then
               polar_ref(i) = polarity_orig(i)
            else
               polar_ref(i) = merge(polarity(i)*unscale, real(polarity(i),8), mut(k))
            end if
         end do
      end if
   end subroutine keep_elec_ref

   ! mutation state set by the keyfile (mutate), for thp_init_mutate
   subroutine keep_mutation
      kept_nmut = nmut
      allocate (kept_imut(max(nmut,1)), kept_type(2,max(nmut,1)), kept_class(2,max(nmut,1)))
      kept_imut(1:nmut) = imut(1:nmut)
      kept_type(1,1:nmut) = type0(1:nmut)
      kept_type(2,1:nmut) = type1(1:nmut)
      kept_class(1,1:nmut) = class0(1:nmut)
      kept_class(2,1:nmut) = class1(1:nmut)
      kept_lambda = [real(lambda,8), real(vlambda,8), real(elambda,8), real(tlambda,8)]
      kept_bounds = [real(bvlambda,8), real(belambda,8)]
      kept_soft = [real(scalpha,8), real(scexp,8), real(sck,8), real(sct,8), real(scs,8)]
      kept_vcouple = vcouple
   end subroutine keep_mutation

   ! electrostatic parameters of the current elambda and mutated atoms, on
   ! the device, then domains, lists (their copies of the parameters) and
   ! accelerations as for new positions
   subroutine scale_elec
      integer :: i, k
      if (use_charge) then
         do i = 1, nion
            k = iion(i)
            pchg(i) = chg_ref(i)
            if (mut(k)) pchg(i) = chg_ref(i) * elambda
            pchg0(i) = pchg(i)
         end do
      end if
      if (use_mpole .or. use_polar) then
         do i = 1, npole
            k = ipole(i)
            pole(:,i) = pole_ref(:,i)
            if (mut(k)) pole(:,i) = pole_ref(:,i) * elambda
            mono0(i) = pole(1,i)
         end do
      end if
      if (use_polar) then
         do i = 1, npole
            k = ipole(i)
            polarity(i) = polar_ref(i)
            if (mut(k)) polarity(i) = polar_ref(i) * elambda
         end do
      end if
!$acc wait
      call upload_device_mutate
!$acc wait
      call refresh_positions
   end subroutine scale_elec

   ! 0 when the alchemical changes are available, after thp_initialize
   integer function alch_status(what)
      character(*), intent(in) :: what
      alch_status = ready_status(what)
      if (alch_status /= 0) return
      alch_status = ApiUnsupported
      if (use_chgpen .or. use_chgtrn .or. use_chgflx .or. use_repuls .or. use_disp) then
         call set_error(what//': alchemical changes with HIPPO terms are not available '// &
                        'on the gpu platform')
      else if (.not.has_elec_ref) then
         call set_error(what//': the unscaled electrostatic parameters are not known '// &
                        '(ELE-LAMBDA 0 without LAMBDADYN)')
      else
         alch_status = 0
      end if
   end function alch_status

   ! a mutated atom: hybrid of the atom types type_0 and type_1 (0: none)
   subroutine add_mutated(atom, type_0, type_1, class_0, class_1)
      integer, intent(in) :: atom, type_0, type_1, class_0, class_1
      nmut = nmut + 1
      imut(nmut) = atom
      mut(atom) = .true.
      mutInt(atom) = 1
      type0(nmut) = type_0
      type1(nmut) = type_1
      class0(nmut) = class_0
      class1(nmut) = class_1
   end subroutine add_mutated

   ! positions onto the RATTLE constraints, from themselves (SHAKE), the
   ! velocities unchanged; then domains, lists and accelerations as for new
   ! positions. The count of molecules not converged, the positions and
   ! velocities then put back
   integer function constrain_pos()
      real(r_p), allocatable :: x_kept(:), y_kept(:), z_kept(:), v_kept(:,:)
!$acc wait
!$acc update host(x,y,z,v)
      x_kept = x(1:n)
      y_kept = y(1:n)
      z_kept = z(1:n)
      v_kept = v(:,1:n)
      rat_failed = 0
      rat_stop = .false.
      call rattle_positions
!$acc wait
      rat_stop = .true.
      ! the count of this process: the gpu platform runs one (thp_load);
      ! with several, it would need a sum over them before the decision
      constrain_pos = rat_failed
      if (rat_failed > 0) then
         x(1:n) = x_kept
         y(1:n) = y_kept
         z(1:n) = z_kept
         v(:,1:n) = v_kept
!$acc update device(x,y,z,v)
         call reCast_position(main_work%queue)
!$acc wait(main_work%queue)
      end if
      call refresh_positions
   end function constrain_pos

   ! velocities onto the RATTLE constraints, without constraint virial. The
   ! count of molecules not converged, the velocities then put back
   integer function constrain_vel()
      real(r_p) :: step_ps
      real(r_p), allocatable :: v_kept(:,:)
!$acc wait
!$acc update host(v)
      v_kept = v(:,1:n)
      step_ps = dt_ps
      rat_failed = 0
      rat_stop = .false.
      call rattle2_novir(step_ps)
!$acc wait
      rat_stop = .true.
      constrain_vel = rat_failed
      if (rat_failed > 0) then
         v(:,1:n) = v_kept
!$acc update device(v)
      end if
   end function constrain_vel

   ! settings given before thp_initialize that mdinit does not read from
   ! the keyfile, or that it resets
   subroutine apply_output
      if (iprint_set >= 0) then
         iprint = iprint_set
         if (iprint == 0) iprint = huge(iprint)
      end if
      if (iwrite_set >= 0) then
         iwrite = iwrite_set
         if (iwrite == 0) iwrite = huge(iwrite)
      end if
      select case (trajectory_set)
      case (TrajectoryDcd)
         dcdio = .true.
         archive = .false.
      case (TrajectoryArc)
         dcdio = .false.
         archive = .true.
      case (TrajectoryNone)
         dcdio = .false.
         archive = .false.
      end select
   end subroutine apply_output

   subroutine apply_prediction
      if (prediction_set < 0) return
      use_pred = prediction_set == 1
      nualt = 0
   end subroutine apply_prediction

   ! the QTB noise is built for the settings of mdinit
   integer function qtb_status(what)
      character(*), intent(in) :: what
      qtb_status = 0
      if (.not.(is_initialized .and. qtb_thermostat)) return
      call set_error('the '//what//' cannot change after initialize() with the QTB thermostat')
      qtb_status = ApiBadValue
   end function qtb_status

   ! time steps (fs) given to a setup function
   integer function timestep_status(what, dts)
      character(*), intent(in) :: what
      real(8), intent(in) :: dts(:)
      timestep_status = loaded_status(what)
      if (timestep_status /= 0) return
      timestep_status = qtb_status('time step')
      if (timestep_status /= 0) return
      timestep_status = ApiRefused
      if (any(dts <= 0.0d0)) then
         call set_error(what//': the time steps must be positive')
      else if (any(dts > 10.0d0)) then
         call set_error(what//': time steps above 10 fs are refused')
      else
         timestep_status = 0
      end if
   end function timestep_status

   ! time steps (ps) of the initialized run: the outer one and the
   ! requested inner ones, with the counts of inner steps as mdinit counts
   ! them. Nothing changes and 1 is returned when RESPA or BAOABRESPA with
   ! IR spectra would change the count (their dipole arrays hold the count
   ! of the first step)
   integer function set_timesteps(what, dt_new, dts, dti)
      character(*), intent(in) :: what
      real(8), intent(in) :: dt_new, dts, dti
      real(r_p), parameter :: Eps = 0.00000001_re_p
      integer :: counts(2)
      select case (integrate)
      case ('RESPA', 'BAOABRESPA')
         counts = [int(dt_new/(dts+Eps)) + 1, 1]
      case ('RESPA1', 'BAOABRESPA1')
         counts = [int(dt_new/(dti+Eps)) + 1, int(dti/(dts+Eps)) + 1]
      case default
         counts = [nalt, nalt2]
      end select
      set_timesteps = ApiRefused
      if (ir .and. (integrate == 'RESPA' .or. integrate == 'BAOABRESPA') .and. &
          counts(1) /= nalt) then
         call set_error(what//': RESPA and BAOABRESPA with IR spectra keep their count '// &
                        'of inner steps')
         return
      end if
      set_timesteps = 0
      dt_ps = dt_new
      inner_ps = [dts, dti]
      select case (integrate)
      case ('RESPA', 'BAOABRESPA')
         nalt = counts(1)
         nalt2 = 1
         dshort = real(nalt, r_p)
         dinter = 1.0_re_p
      case ('RESPA1', 'BAOABRESPA1')
         nalt = counts(1)
         nalt2 = counts(2)
         dinter = real(nalt, r_p)
         dshort = real(nalt2, r_p)
      end select
   end function set_timesteps

   ! the inner time steps that mdinit read (keyfile, setup functions)
   subroutine keep_inner_steps(key_status)
      type(status_t), intent(out) :: key_status
      call clear_status(key_status)
      select case (integrate)
      case ('RESPA', 'BAOABRESPA')
         call fetch_key('DSHORT', inner_ps(1), key_status, default=0.001d0)
         inner_ps(2) = 1.0d0
      case ('RESPA1', 'BAOABRESPA1')
         call fetch_key('DSHORT', inner_ps(1), key_status, default=0.00025d0)
         if (.not.failed(key_status)) call fetch_key('DINTER', inner_ps(2), key_status, default=0.002d0)
      end select
   end subroutine keep_inner_steps

   ! the atoms moved by thp_apply_a given to their domains, as after the
   ! drifts of baoab
   subroutine settle_atoms
      if (.not.pending_migration) return
      pending_migration = .false.
      call migrate_atoms
      call reassignpme(.false.)
      call commpos
      call commposrec
      call reCast_position
!$acc wait
   end subroutine settle_atoms

   ! VERLET, BEEMAN and BAOAB: their accelerations are those of all the forces
   logical function single_step()
      single_step = integrate == 'VERLET' .or. integrate == 'BEEMAN' .or. integrate == 'BAOAB'
   end function single_step

   ! the void extensions cannot return a status: a refused call stops the
   ! run with the reason
   subroutine stop_refused(ierr)
      integer, intent(in) :: ierr
      if (ierr == 0) return
      write (iout,'(a)') ' '//trim(error_message)
      __TINKER_FATAL__
   end subroutine stop_refused

   ! one step of the named integrator, which must be the one of the run
   ! (mdinit set up its lists, inner steps and accelerations)
   subroutine step_with(name, upper_name, istep, step_ps)
      character(*), intent(in) :: name, upper_name
      integer(c_int), intent(in) :: istep
      real(c_double), intent(in) :: step_ps
      integer :: ierr
      ierr = ready_status('step_'//name)
      if (ierr == 0 .and. integrate /= upper_name) then
         call set_error('step_'//name//': the integrator of the run is '//trim(integrate))
         ierr = ApiWrongState
      end if
      if (ierr == 0) ierr = thp_step(1, istep, step_ps*1000.0d0)
      call stop_refused(ierr)
   end subroutine step_with

   ! number of atoms of group i (cluster)
   integer function group_size(i)
      integer, intent(in) :: i
      group_size = igrp(2,i) - igrp(1,i) + 1
   end function group_size

   ! the groups and weights of the run, before the first change by a setter
   ! (empty groups keep the default weight 1); before thp_initialize no
   ! group and unit weights
   subroutine keep_groups
      integer :: i, j
      if (allocated(api_grplist)) return
      allocate (api_grplist(group_atoms()), api_wgrp(0:maxgrp,0:maxgrp))
      api_grplist = 0
      api_wgrp = 1.0d0
      if (.not.is_initialized) return
      api_grplist(1:n) = grplist(1:n)
      do i = 0, ngrp
         do j = 0, ngrp
            if (group_size(i) > 0 .and. group_size(j) > 0) api_wgrp(j,i) = wgrp(j+1,i+1)
         end do
      end do
   end subroutine keep_groups

   ! atoms of the system: of the coordinate file before thp_initialize
   integer function group_atoms()
      group_atoms = xyz_atoms
      if (is_initialized) group_atoms = n
   end function group_atoms

   ! 0 when the groups can change: before thp_initialize (they become
   ! keyfile lines), or after it when the run has groups
   integer function group_status(what)
      character(*), intent(in) :: what
      group_status = loaded_status(what)
      if (group_status /= 0 .or. .not.is_initialized .or. groups_at_init) return
      call set_error(what//': the GPU code chooses its kernels without groups at '// &
                     'initialize(): give the groups before it')
      group_status = ApiUnsupported
   end function group_status

   ! the groups and weights given before thp_initialize as keyfile lines:
   ! GROUP lines (runs of atoms as ranges, 20 entries a line) and a
   ! GROUP-SELECT line for each weight other than 1
   subroutine add_group_lines
      character(len=KeyLineLength) :: line
      character(len=24) :: word
      integer :: g, h, i, first, entries, natoms
      natoms = size(api_grplist)
      do g = 1, maxval(api_grplist)
         entries = 0
         i = 1
         do while (i <= natoms)
            if (api_grplist(i) /= g) then
               i = i + 1
               cycle
            end if
            first = i
            do while (i < natoms)
               if (api_grplist(i+1) /= g) exit
               i = i + 1
            end do
            if (entries == 0) write (line, '(a,i0)') 'GROUP ', g
            if (i > first) then
               write (word, '(a,i0,1x,i0)') ' -', first, i
               entries = entries + 2
            else
               write (word, '(1x,i0)') first
               entries = entries + 1
            end if
            line = trim(line)//trim(word)
            if (entries >= 19) then
               call add_key_line(line)
               entries = 0
            end if
            i = i + 1
         end do
         if (entries > 0) call add_key_line(line)
      end do
      do g = 0, maxgrp
         do h = g, maxgrp
            if (api_wgrp(g,h) == 1.0d0) cycle
            write (line, '(a,i0,1x,i0,1x,es24.16)') 'GROUP-SELECT ', g, h, api_wgrp(g,h)
            call add_key_line(line)
         end do
      end do
   end subroutine add_group_lines

   ! energy and gradient of the scaled coordinates xx for lbfgs, as minimiz1
   ! of the minimize program
   function minimize_fg(xx, g) result(f)
      real(r_p) :: xx(*), g(*)
      real(r_p) :: f
      real(r_p) :: e
      real(r_p), allocatable :: derivs(:,:)
      integer :: i, iglob
!$acc parallel loop async default(present)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
            y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
            z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
         end if
      end do
      call gather_positions
      call reCast_position
      call assign_direct
      call reassignpme(.false.)
      allocate (derivs(3,nbloc))
!$acc enter data create(derivs,e)
      call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
      call reinitnl(0)
      call mechanicstep(0)
      call allocstep
      call nblist(0)
      call gradient(e, derivs)
      call finish_forces(derivs, cNBond)
      call allreduceen(e)
!$acc update host(e) async
!$acc parallel loop async default(present)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            g(3*(iglob-1)+1) = derivs(1,i) / scale(3*(iglob-1)+1)
            g(3*(iglob-1)+2) = derivs(2,i) / scale(3*(iglob-1)+2)
            g(3*(iglob-1)+3) = derivs(3,i) / scale(3*(iglob-1)+3)
         end if
      end do
!$acc wait
      f = e
!$acc exit data delete(derivs,e)
      deallocate (derivs)
   end function minimize_fg

   ! no output of the iterations (lbfgs optsave argument)
   subroutine minimize_nosave(ncycle, xx)
      integer :: ncycle
      real(r_p) :: xx(*)
   end subroutine minimize_nosave

   ! 0 when buf can hold the atoms of the system for process root
   integer function array_status(what, n_atoms, root)
      character(*), intent(in) :: what
      integer, intent(in) :: n_atoms, root
      array_status = ready_status(what)
      if (array_status /= 0) return
      array_status = ApiRefused
      if (n_atoms /= n) then
         call set_error(what//': the array must have the number of atoms of the system')
      else if (root > 0) then
         call set_error(what//': no process of that rank (one process)')
      else
         array_status = 0
      end if
   end function array_status

! ======================================================================
!     Library
! ======================================================================

   module procedure thp_api_version
      version = 1
   end procedure thp_api_version

   module procedure thp_platform
      ierr = 0
      call string_to_c('gpu', buf, buflen)
   end procedure thp_platform

   module procedure thp_last_error
      call string_to_c(error_message, buf, buflen)
   end procedure thp_last_error

   ! the communicator must hold the processes of MPI_COMM_WORLD, in the same
   ! order (the platform is built on it)
   module procedure thp_set_comm
      integer :: comparison, mpi_status
      logical :: is_ready
      ierr = ApiRefused
      if (is_started) then
         call set_error('the communicator must be given before Tinker-HP starts (first Simulation)')
         return
      end if
      call MPI_INITIALIZED(is_ready, mpi_status)
      if (.not.is_ready) then
         call set_error('set_comm: MPI is not initialized')
         return
      end if
      call MPI_COMM_COMPARE(fcomm, MPI_COMM_WORLD, comparison, mpi_status)
      ierr = 0
      if (comparison == MPI_IDENT .or. comparison == MPI_CONGRUENT) return
      call set_error('set_comm: the gpu platform runs in MPI_COMM_WORLD (or a copy of it)')
      ierr = ApiUnsupported
   end procedure thp_set_comm

   module procedure thp_finalize_mpi
      integer :: mpi_status
      logical :: is_final
      if (.not.is_mpi_owned) return
      if (is_started .and. .not.is_finalized) return
      call MPI_FINALIZED(is_final, mpi_status)
      if (.not.is_final) call MPI_FINALIZE(mpi_status)
   end procedure thp_finalize_mpi

! ======================================================================
!     Lifecycle
! ======================================================================

   ! check the inputs, start the GPU and MPI, keep the keyfile lines; the
   ! system itself is read by thp_initialize
   module procedure thp_load
      character(kind=c_char), pointer :: keywords(:)
      character(len=KeyLineLength) :: xyz, key, prm, line
      type(status_t) :: device_status
      integer :: i, k, length, first, unit, io_status, mpi_status
      logical :: exists, is_ready
      ierr = ApiRefused
      if (is_started) then
         call set_error('load: Tinker-HP already runs a system in this process '// &
                        '(one system per process)')
         return
      end if
      call c_to_string(c_xyz, xyz)
      call c_to_string(c_key, key)
      call c_to_string(c_prm, prm)
      inquire (file=xyz, exist=exists)
      if (exists) inquire (file=key, exist=exists)
      if (exists) inquire (file=prm, exist=exists)
      if (.not.exists) then
         call set_error('load: input file not found (xyz, key or prm)')
         ierr = ApiWrongState
         return
      end if
      ! the keyfile lines: the parameter file, then those of the caller
      if (allocated(key_line)) deallocate (key_line)
      allocate (key_line(16))
      key_count = 0
      call add_key_line('PARAMETERS '//trim(prm))
      if (c_associated(c_keywords)) then
         length = int(c_strlen(c_keywords))
         call c_f_pointer(c_keywords, keywords, [max(length,1)])
         first = 1
         do i = 1, length+1
            if (i <= length) then
               if (keywords(i) /= c_new_line) cycle
            end if
            if (i-first > KeyLineLength) then
               call set_error('load: keyword lines are limited to 240 characters')
               ierr = ApiBadValue
               key_count = 0
               return
            end if
            line = ' '
            do k = first, i-1
               line(k-first+1:k-first+1) = keywords(k)
            end do
            first = i + 1
            if (len_trim(line) > 0) call add_key_line(line)
         end do
      end if
      ! the GPU is bound before MPI_Init, as in the native programs
      call bind_device(device_status)
      if (failed(device_status)) then
         call set_error('load: '//trim(device_status%message))
         return
      end if
      call MPI_INITIALIZED(is_ready, mpi_status)
      if (.not.is_ready) then
         call MPI_INIT(mpi_status)
         is_mpi_owned = .true.
      end if
      ! the atom count of the coordinate file, until the system is read
      xyz_atoms = 0
      open (newunit=unit, file=xyz, status='old', action='read', iostat=io_status)
      if (io_status == 0) read (unit, *, iostat=io_status) xyz_atoms
      close (unit)
      xyz_path = xyz
      key_path = key
      iout = 6
      track_mds = .false.
      is_started = .true.
      ierr = 0
   end procedure thp_load

   ! read and set up the system: common initialization of the dynamic
   ! program with the appended keyfile lines, then mdinit
   module procedure thp_initialize
      type(status_t) :: init_status, cleanup_status
      character(len=20) :: name
      real(r_p) :: dt
      logical :: saved_lambdadyn
      ierr = loaded_status('initialize')
      if (ierr /= 0) return
      if (is_initialized) then
         call set_error('initialize: already initialized')
         ierr = ApiRepeated
         return
      end if
      ierr = ApiRefused
      if (dt_ps < 0.0d0) then
         call set_error('initialize: no timestep, call set_timestep() first')
         return
      end if
      call find_integrator(name)
      if ((name == 'BAOAB' .or. name == 'BAOABRESPA' .or. name == 'BAOABRESPA1') .and. &
          ensemble_set /= EnsembleNvt .and. ensemble_set /= EnsembleNpt) then
         call set_error('initialize: the Langevin integrators need a thermostated ensemble '// &
                        '(set_ensemble("NVT") or "NPT")')
         ierr = ApiWrongState
         return
      end if
      ! the groups given before, as keyfile lines read by cluster
      if (allocated(api_grplist)) then
         call add_group_lines
         deallocate (api_grplist, api_wgrp)
      end if
      ! the command line of the dynamic program, dynamic xyz nstep dt
      ! dtdump -k key: mdinit reads the dump interval, here one step
      raw_cli%count = 6
      raw_cli%argument = ''
      raw_cli%argument(0) = 'dynamic'
      raw_cli%argument(1) = xyz_path
      raw_cli%argument(2) = '1'
      write (raw_cli%argument(3), '(f0.10)') dt_ps*1000.0d0
      write (raw_cli%argument(4), '(f0.12)') dt_ps
      raw_cli%argument(5) = '-k'
      raw_cli%argument(6) = key_path
      ! one process per replica (REPLICAS keyword): a replica of several
      ! processes needs NVHPC >= 26.1 for MPI in the shared library, so
      ! initialize refuses it before any collective in the replicas
      call initialize(dynamic_application, raw_cli, configuration, system_structure, platform, &
                      init_channel, init_status, key_lines=key_line(1:key_count), &
                      single_process_replicas=.true.)
      if (failed(init_status)) then
         call set_error('initialize: '//trim(init_status%message))
         ! release what the initialization set up, as thp_finalize
         ! (statuses ignored: the device or the platform may be missing)
         call finalize_device(cleanup_status)
         call release(platform, cleanup_status)
         is_finalized = .true.
         if (init_status%code == status_unsupported) ierr = ApiUnsupported
         return
      end if
      call nblist(0)
      ! integrator, ensemble and bath, as the dynamic program sets them
      integrate = name
      isothermal = ensemble_set == EnsembleNvt .or. ensemble_set == EnsembleNpt
      isobaric = ensemble_set == EnsembleNpt
      kelvin = 0.0_re_p
      atmsph = 0.0_re_p
      if (kelvin_set >= 0.0d0) kelvin = kelvin_set
      if (atmsph_set >= 0.0d0) atmsph = atmsph_set
      dt = dt_ps
      tautemp = max(tautemp, dt)
      taupres = max(taupres, dt)
      iwrite = huge(iwrite)
      call apply_output
      ! LAMBDADYN gives the lambda derivatives here (as the CPU library):
      ! mdinit refuses it without Colvars, whose lambda dynamics it starts
      ! (mutate already set the lambdas)
      saved_lambdadyn = use_lambdadyn
      use_lambdadyn = .false.
      call mdinit(dt)
      call keep_inner_steps(init_status)
      use_lambdadyn = saved_lambdadyn
      if (failed(init_status)) then
         call set_error('initialize: '//trim(init_status%message))
         call finalize_device(cleanup_status)
         call release(platform, cleanup_status)
         is_finalized = .true.
         return
      end if
      if (use_ml_embedding) then
         ml_embedding_mode = 1
         if (integrate == 'RESPA' .or. integrate == 'BAOABRESPA') ml_embedding_mode = 2
      end if
      call apply_output
      call apply_prediction
      allocate (forces(3,n))
      forces = 0.0d0
      call keep_elec_ref
      call keep_mutation
      accel_full = single_step()
      groups_at_init = use_group
      is_initialized = .true.
      ierr = 0
   end procedure thp_initialize

   ! finalized in every case; 1 when the final output or the release of
   ! the device or the platform failed
   module procedure thp_finalize
      type(status_t) :: final_status, device_status, cleanup_status
      ierr = loaded_status('finalize')
      if (ierr /= 0) return
      if (is_initialized) then
!$acc wait
         call final(final_status)
         call finalize_device(device_status)
         call release(platform, cleanup_status)
         if (failed(final_status)) then
            call set_error('finalize: '//trim(final_status%message))
            ierr = ApiRefused
         else if (failed(device_status)) then
            call set_error('finalize: '//trim(device_status%message))
            ierr = ApiRefused
         else if (failed(cleanup_status)) then
            call set_error('finalize: '//trim(cleanup_status%message))
            ierr = ApiRefused
         end if
      end if
      is_finalized = .true.
   end procedure thp_finalize

! ======================================================================
!     System
! ======================================================================

   module procedure thp_get_n_atoms
      count = xyz_atoms
      if (is_initialized) count = n
   end procedure thp_get_n_atoms

   module procedure thp_get_rank
      rank_value = 0
   end procedure thp_get_rank

   module procedure thp_get_nproc
      count = 1
   end procedure thp_get_nproc

   module procedure thp_get_masses
      ierr = array_status('get_masses', n_atoms, -1)
      if (ierr /= 0) return
      buf(1:n) = mass(1:n)
   end procedure thp_get_masses

   module procedure thp_get_box
      ierr = ready_status('get_box')
      if (ierr /= 0) return
      buf = [xbox, ybox, zbox, alpha, beta, gamma]
   end procedure thp_get_box

   module procedure thp_set_box
      ierr = loaded_status('set_box')
      if (ierr /= 0) return
      ierr = ApiRefused
      if (min(a, b, c) <= 0.0d0) then
         call set_error('set_box: the lengths must be positive')
         return
      end if
      if (is_initialized) then
         call set_error('set_box: the box cannot change after initialize() on the gpu platform')
         ierr = ApiUnsupported
         return
      end if
      call add_key_values('A-AXIS', [a])
      call add_key_values('B-AXIS', [b])
      call add_key_values('C-AXIS', [c])
      call add_key_values('ALPHA', [alpha_deg])
      call add_key_values('BETA', [beta_deg])
      call add_key_values('GAMMA', [gamma_deg])
      ierr = 0
   end procedure thp_set_box

! ======================================================================
!     Setup
! ======================================================================

   module procedure thp_set_integrator
      character(len=64) :: word, given
      ierr = setup_status('set_integrator')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      select case (word)
      case ('VERLET', 'RESPA', 'BAOAB', 'BAOABRESPA', 'BAOABRESPA1', 'RESPA1', 'BEEMAN')
         call add_key_line('INTEGRATOR '//trim(word))
      case default
         call set_error('set_integrator: unknown integrator "'//trim(given)//'" (VERLET, '// &
                        'BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA, BAOABRESPA1)')
         ierr = ApiRefused
      end select
   end procedure thp_set_integrator

   module procedure thp_get_integrator
      character(len=20) :: name
      ierr = 0
      call find_integrator(name)
      call string_to_c(name, buf, buflen)
   end procedure thp_get_integrator

   module procedure thp_set_ensemble
      character(len=64) :: word, given
      ierr = setup_status('set_ensemble')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      select case (word)
      case ('NVE')
         ensemble_set = EnsembleNve
      case ('NVT')
         ensemble_set = EnsembleNvt
         call add_key_line('BAROSTAT NONE')
      case ('NPT')
         ensemble_set = EnsembleNpt
      case default
         call set_error('set_ensemble: unknown ensemble "'//trim(given)//'" (NVE, NVT, NPT)')
         ierr = ApiRefused
      end select
   end procedure thp_set_ensemble

   module procedure thp_set_thermostat
      character(len=64) :: word, given
      ierr = loaded_status('set_thermostat')
      if (ierr /= 0) return
      ierr = qtb_status('thermostat')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      if (is_initialized .and. (word == 'QTB' .or. word == 'ADQTB')) then
         call set_error('set_thermostat: the QTB thermostat has to be set before initialize()')
         ierr = ApiBadValue
         return
      end if
      select case (word)
      case ('NONE', 'BERENDSEN', 'BUSSI', 'ANDERSEN', 'QTB', 'ADQTB')
         if (.not.is_initialized) then
            call add_key_line('THERMOSTAT '//trim(word))
            return
         end if
         thermostat = word
         if (thermostat == 'ANDERSEN' .and. integrate == 'BEEMAN') integrate = 'VERLET'
      case default
         call set_error('set_thermostat: unknown thermostat "'//trim(given)//'" (NONE, '// &
                        'BERENDSEN, BUSSI, ANDERSEN, QTB, ADQTB)')
         ierr = ApiRefused
      end select
   end procedure thp_set_thermostat

   module procedure thp_set_barostat
      character(len=64) :: word, given
      ierr = setup_status('set_barostat')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      select case (word)
      case ('NONE', 'BERENDSEN', 'BUSSI', 'MONTECARLO', 'LANGEVIN')
         call add_key_line('BAROSTAT '//trim(word))
      case default
         call set_error('set_barostat: unknown barostat "'//trim(given)//'" (NONE, '// &
                        'BERENDSEN, BUSSI, MONTECARLO, LANGEVIN)')
         ierr = ApiRefused
      end select
   end procedure thp_set_barostat

   module procedure thp_set_temperature
      ierr = loaded_status('set_temperature')
      if (ierr /= 0) return
      ierr = qtb_status('temperature')
      if (ierr /= 0) return
      if (kelvin_value < 0.0d0) then
         call set_error('set_temperature: the temperature cannot be negative')
         ierr = ApiRefused
         return
      end if
      kelvin_set = kelvin_value
      if (is_initialized) kelvin = kelvin_value
   end procedure thp_set_temperature

   module procedure thp_set_pressure
      ierr = loaded_status('set_pressure')
      if (ierr /= 0) return
      if (atm_value < 0.0d0) then
         call set_error('set_pressure: the pressure cannot be negative')
         ierr = ApiRefused
         return
      end if
      atmsph_set = atm_value
      if (is_initialized) atmsph = atm_value
   end procedure thp_set_pressure

   module procedure thp_set_timestep
      ierr = timestep_status('set_timestep', [dt_fs])
      if (ierr /= 0) return
      if (.not.is_initialized) then
         dt_ps = dt_fs * 0.001d0
         return
      end if
      ! the multiple time step integrators keep their inner time steps
      ierr = set_timesteps('set_timestep', dt_fs*0.001d0, inner_ps(1), inner_ps(2))
      if (ierr /= 0) return
      tautemp = max(tautemp, dt_ps)
      taupres = max(taupres, dt_ps)
   end procedure thp_set_timestep

   module procedure thp_set_respa_timesteps
      ierr = timestep_status('set_respa_timesteps', [dt_fs, dts_fs])
      if (ierr /= 0) return
      if (is_initialized) then
         ierr = set_timesteps('set_respa_timesteps', dt_fs*0.001d0, dts_fs*0.001d0, &
                              inner_ps(2))
      else
         dt_ps = dt_fs * 0.001d0
         call add_key_values('DSHORT', [dts_fs*0.001d0])
      end if
   end procedure thp_set_respa_timesteps

   module procedure thp_set_respa1_timesteps
      ierr = timestep_status('set_respa1_timesteps', [dt_fs, dti_fs, dts_fs])
      if (ierr /= 0) return
      if (is_initialized) then
         ierr = set_timesteps('set_respa1_timesteps', dt_fs*0.001d0, dts_fs*0.001d0, &
                              dti_fs*0.001d0)
      else
         dt_ps = dt_fs * 0.001d0
         call add_key_values('DINTER', [dti_fs*0.001d0])
         call add_key_values('DSHORT', [dts_fs*0.001d0])
      end if
   end procedure thp_set_respa1_timesteps

   module procedure thp_set_cutoff
      character(len=64) :: word, given, keyword
      ierr = loaded_status('set_cutoff')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      select case (word)
      case ('VDW')
         keyword = 'VDW-CUTOFF'
      case ('CHG', 'CHARGE')
         keyword = 'CHG-CUTOFF'
      case ('MPOLE', 'MULTIPOLE')
         keyword = 'MPOLE-CUTOFF'
      case ('REP', 'REPULSION')
         keyword = 'REPULS-CUTOFF'
      case ('DISP', 'DISPERSION')
         keyword = 'DISP-CUTOFF'
      case ('CTRN', 'CHGTR', 'CHARGETRANSFER')
         keyword = 'CHGTRN-CUTOFF'
      case ('EWALD', 'PME')
         keyword = 'EWALD-CUTOFF'
      case default
         call set_error('set_cutoff: unknown interaction "'//trim(given)//'" (vdw, charge, '// &
                        'multipole, repulsion, dispersion, chargetransfer, ewald)')
         ierr = ApiRefused
         return
      end select
      if (is_initialized) then
         call set_error('set_cutoff: the cutoffs can only change before initialize()')
         ierr = ApiWrongState
         return
      end if
      if (cutoff <= 0.0d0) then
         call set_error('set_cutoff: the cutoff must be positive')
         ierr = ApiBadValue
         return
      end if
      call add_key_values(trim(keyword), [cutoff])
   end procedure thp_set_cutoff

   module procedure thp_set_ewald_grid
      character(len=64) :: sizes
      ierr = setup_status('set_ewald_grid')
      if (ierr /= 0) return
      if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
         call set_error('set_ewald_grid: the grid dimensions must be positive')
         ierr = ApiRefused
         return
      end if
      write (sizes, '(3(i0,1x))') nx, ny, nz
      call add_key_line('PME-GRID '//trim(sizes))
   end procedure thp_set_ewald_grid

   module procedure thp_set_io_type
      character(len=64) :: word, given
      ierr = loaded_status('set_io_type')
      if (ierr /= 0) return
      call c_to_keyword(c_name, word, given)
      select case (word)
      case ('DCD')
         trajectory_set = TrajectoryDcd
      case ('ARCHIVE', 'ARC')
         trajectory_set = TrajectoryArc
      case ('NONE')
         trajectory_set = TrajectoryNone
      case default
         call set_error('set_io_type: unknown trajectory format "'//trim(given)//'" (DCD, '// &
                        'ARCHIVE, NONE)')
         ierr = ApiRefused
         return
      end select
      if (is_initialized) call apply_output
   end procedure thp_set_io_type

   module procedure thp_set_output_frequency
      ierr = loaded_status('set_output_frequency')
      if (ierr /= 0) return
      if (print_every < 0 .or. write_every < 0) then
         call set_error('set_output_frequency: the intervals cannot be negative')
         ierr = ApiRefused
         return
      end if
      iprint_set = print_every
      iwrite_set = write_every
      if (is_initialized) call apply_output
   end procedure thp_set_output_frequency

   module procedure thp_set_polar_prediction
      ierr = loaded_status('set_polar_prediction')
      if (ierr /= 0) return
      if (enable /= 0 .and. enable /= 1) then
         call set_error('set_polar_prediction: the flag must be 0 (off) or 1 (on)')
         ierr = ApiRefused
         return
      end if
      prediction_set = enable
      if (is_initialized) call apply_prediction
   end procedure thp_set_polar_prediction

! ======================================================================
!     Evaluation
! ======================================================================

   ! energy of the current positions; an energy-only call is not an MD
   ! step, so it stays out of the induced dipole prediction history
   module procedure thp_compute_energy
      real(r_p), external :: energy
      real(r_p) :: e
      logical :: saved_pred, is_split
      ierr = ready_status('compute_energy')
      if (ierr /= 0) return
      call settle_atoms
      saved_pred = use_pred
      use_pred = .false.
!$acc wait
      call full_lists(is_split)
      e = energy()
      call allreduceen(e)
      call split_lists(is_split)
      use_pred = saved_pred
      epot = e
      energy_out = e
   end procedure thp_compute_energy

   ! energy, forces and virial of the current positions; the forces are
   ! kept, in the order of the xyz file, for thp_get_forces
   module procedure thp_compute_gradient
      real(r_p), allocatable :: derivs(:,:)
      logical :: saved_calc_e, saved_virial, is_split
      integer :: i, step
      ierr = ready_status('compute_gradient')
      if (ierr /= 0) return
      call settle_atoms
      step = istep
      saved_calc_e = calc_e
      saved_virial = use_virial
      calc_e = .true.
      use_virial = .true.
      call reinitnl(step)
      call mechanicstep(step)
      call allocstep
      call full_lists(is_split)
      if (.not.is_split) call nblist(step)
      allocate (derivs(3,nbloc))
!$acc data create(derivs)
      call set_to_zero1m(derivs, 3*nbloc, main_work%queue)
      call zero_forces
      call gradient(md_epot, derivs)
      call finish_forces(derivs, cNBond)
      call reduceen(md_epot)
      ! the accelerations of all the forces: right for the single time
      ! step integrators, the multiple time step ones need their parts;
      ! aalt keeps those of the previous step (Beeman), refreshed with
      ! the accelerations after new positions
      call set_accelerations(accel, derivs)
      select case (integrate)
      case ('RESPA', 'BAOABRESPA', 'RESPA1', 'BAOABRESPA1')
         needs_accel = .true.
      end select
      accel_full = .true.
!$acc wait
!$acc update host(derivs, md_epot, md_vir, glob)
!$acc end data
      call split_lists(is_split)
      do i = 1, nloc
         forces(:,glob(i)) = -derivs(:,i)
      end do
      deallocate (derivs)
      has_forces = .true.
      vir = md_vir
      epot = md_epot
      energy_out = md_epot
      calc_e = saved_calc_e
      use_virial = saved_virial
   end procedure thp_compute_gradient

   module procedure thp_get_potential_energy
      energy_out = epot
   end procedure thp_get_potential_energy

   module procedure thp_get_virial
      ierr = 0
      if (has_forces) then
         buf = vir
         return
      end if
      call set_error('get_virial: no virial for the current positions, '// &
                     'call compute_gradient() first')
      ierr = ApiWrongState
   end procedure thp_get_virial

! ======================================================================
!     State of the atoms (one process: every root is this process)
! ======================================================================

   module procedure thp_get_positions
      integer :: i
      ierr = array_status('get_positions', n_atoms, root)
      if (ierr /= 0) return
!$acc wait
      call download_mirror_position()
      do i = 1, n
         buf(:,i) = [x(i), y(i), z(i)]
      end do
   end procedure thp_get_positions

   module procedure thp_get_velocities
      ierr = array_status('get_velocities', n_atoms, root)
      if (ierr /= 0) return
!$acc wait
!$acc update host(v)
      buf(:,1:n) = v(:,1:n)
   end procedure thp_get_velocities

   module procedure thp_get_forces
      ierr = array_status('get_forces', n_atoms, root)
      if (ierr /= 0) return
      if (.not.has_forces) then
         call set_error('get_forces: no forces for the current positions, '// &
                        'call compute_gradient() first')
         ierr = ApiWrongState
         return
      end if
      buf(:,1:n) = forces(:,1:n)
   end procedure thp_get_forces

   module procedure thp_set_positions
      integer :: i
      ierr = array_status('set_positions', n_atoms, -1)
      if (ierr /= 0) return
      if (qtb_thermostat) then
         call set_error('set_positions: not available with the QTB thermostat (per atom noise)')
         ierr = ApiBadValue
         return
      end if
!$acc wait
      do i = 1, n
         x(i) = buf(1,i)
         y(i) = buf(2,i)
         z(i) = buf(3,i)
      end do
!$acc update device(x,y,z)
      call reCast_position(main_work%queue)
!$acc wait(main_work%queue)
      call refresh_positions
   end procedure thp_set_positions

   module procedure thp_set_velocities
      ierr = array_status('set_velocities', n_atoms, -1)
      if (ierr /= 0) return
!$acc wait
      v(:,1:n) = buf(:,1:n)
!$acc update device(v)
   end procedure thp_set_velocities

! ======================================================================
!     RATTLE constraints (extensions)
! ======================================================================

   module procedure thp_get_n_constraints
      count = 0
      if (is_initialized .and. .not.is_finalized .and. use_rattle) count = nrat
   end procedure thp_get_n_constraints

   ! atoms (numbered from 1) and lengths (Angstrom) of the constraints
   module procedure thp_get_constraints
      integer :: i
      ierr = ready_status('get_constraints')
      if (ierr /= 0) return
      if (n_cons /= thp_get_n_constraints()) then
         call set_error('get_constraints: the arrays must have the number of constraints')
         ierr = ApiRefused
         return
      end if
      do i = 1, n_cons
         atoms(:,i) = irat(:,i)
         lengths(i) = krat(i)
      end do
   end procedure thp_get_constraints

   ! degrees of freedom of the dynamics (mdinit), -1 before thp_initialize
   module procedure thp_get_n_dof
      count = -1
      if (is_initialized .and. .not.is_finalized) count = nfree
   end procedure thp_get_n_dof

   module procedure thp_constrain_positions
      ierr = ready_status('constrain_positions')
      if (ierr /= 0 .or. .not.use_rattle) return
      if (constrain_pos() > 0) then
         call set_error('constrain_positions: constraints not met after the RATTLE '// &
                        'iterations; positions and velocities unchanged')
         ierr = ApiRefused
      end if
   end procedure thp_constrain_positions

   module procedure thp_constrain_velocities
      ierr = ready_status('constrain_velocities')
      if (ierr /= 0 .or. .not.use_rattle) return
      if (constrain_vel() > 0) then
         call set_error('constrain_velocities: constraints not met after the RATTLE '// &
                        'iterations; velocities unchanged')
         ierr = ApiRefused
      end if
   end procedure thp_constrain_velocities

! ======================================================================
!     Alchemical changes (extensions)
! ======================================================================

   ! the mutations of the keyfile again (those of the initialization: the
   ! keyfile is not read again), lambdas and soft core parameters included
   module procedure thp_init_mutate
      integer :: i
      if (alch_status('init_mutate') /= 0) return
      do i = 1, nmut
         mut(imut(i)) = .false.
         mutInt(imut(i)) = 0
      end do
      nmut = 0
      do i = 1, kept_nmut
         call add_mutated(kept_imut(i), kept_type(1,i), kept_type(2,i), kept_class(1,i), &
                          kept_class(2,i))
      end do
      lambda = kept_lambda(1)
      vlambda = kept_lambda(2)
      elambda = kept_lambda(3)
      tlambda = kept_lambda(4)
      bvlambda = kept_bounds(1)
      belambda = kept_bounds(2)
      scalpha = kept_soft(1)
      scexp = kept_soft(2)
      sck = kept_soft(3)
      sct = kept_soft(4)
      scs = kept_soft(5)
      vcouple = kept_vcouple
      call scale_elec
   end procedure thp_init_mutate

   ! lambda, and the component lambdas from it with the bounds
   module procedure thp_set_lambda
      ierr = alch_status('set_lambda')
      if (ierr /= 0) return
      if (lambda_value < 0.0d0 .or. lambda_value > 1.0d0) then
         call set_error('set_lambda: lambda must be between 0 and 1')
         ierr = ApiRefused
         return
      end if
      lambda = lambda_value
      call def_lambdadyn
      call scale_elec
   end procedure thp_set_lambda

   ! the component lambdas; the torsion lambda cannot change on this
   ! platform (no unscaled torsion parameters)
   module procedure thp_set_lambda_components
      ierr = alch_status('set_lambda_components')
      if (ierr /= 0) return
      if (min(v_value, e_value, t_value) < 0.0d0 .or. max(v_value, e_value, t_value) > 1.0d0) then
         call set_error('set_lambda_components: the lambdas must be between 0 and 1')
         ierr = ApiRefused
         return
      end if
      ! compared in the precision of tlambda (single in MIXED builds)
      if (real(t_value, kind(tlambda)) /= tlambda) then
         call set_error('set_lambda_components: the torsion lambda cannot change on the gpu '// &
                        'platform')
         ierr = ApiUnsupported
         return
      end if
      vlambda = v_value
      elambda = e_value
      call scale_elec
   end procedure thp_set_lambda_components

   module procedure thp_set_lambda_bounds
      ierr = alch_status('set_lambda_bounds')
      if (ierr /= 0) return
      if (bv_value <= 0.0d0 .or. bv_value > 1.0d0 .or. be_value < 0.0d0 .or. &
          be_value >= 1.0d0 .or. bv_value < be_value) then
         call set_error('set_lambda_bounds: needs 0 < bvlambda <= 1, 0 <= belambda < 1 and '// &
                        'bvlambda >= belambda')
         ierr = ApiRefused
         return
      end if
      bvlambda = bv_value
      belambda = be_value
      call def_lambdadyn
      call scale_elec
   end procedure thp_set_lambda_bounds

   ! after thp_initialize, as the other alchemical changes: mutate resets
   ! the soft core parameters in the initialization
   module procedure thp_set_softcore
      if (ready_status('set_softcore') /= 0) return
      scalpha = sc_alpha
      scexp = sc_exp
      sck = sc_k
      sct = sc_t
      scs = sc_s
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end procedure thp_set_softcore

   ! van der Waals of the mutated atoms: 0 decoupled, 1 annihilated
   module procedure thp_set_vdw_annihilate
      ierr = ready_status('set_vdw_annihilate')
      if (ierr /= 0) return
      if (annihilate /= 0 .and. annihilate /= 1) then
         call set_error('set_vdw_annihilate: the flag must be 0 (decouple) or 1 (annihilate)')
         ierr = ApiRefused
         return
      end if
      vcouple = annihilate
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end procedure thp_set_vdw_annihilate

   ! an atom already mutated takes the new types
   module procedure thp_mutate_atom
      integer :: class_0, class_1, k
      ierr = alch_status('mutate_atom')
      if (ierr /= 0) return
      ierr = ApiRefused
      if (atom < 1 .or. atom > n) then
         call set_error('mutate_atom: no such atom')
         return
      end if
      if (min(type_0, type_1) < 0 .or. max(type_0, type_1) > ubound(atmcls, 1)) then
         call set_error('mutate_atom: no such atom type')
         return
      end if
      ierr = 0
      class_0 = 0
      class_1 = 0
      if (type_0 > 0) class_0 = atmcls(type_0)
      if (type_1 > 0) class_1 = atmcls(type_1)
      if (mut(atom)) then
         do k = 1, nmut
            if (imut(k) /= atom) cycle
            type0(k) = type_0
            type1(k) = type_1
            class0(k) = class_0
            class1(k) = class_1
         end do
      else
         call add_mutated(atom, type_0, type_1, class_0, class_1)
      end if
      call scale_elec
   end procedure thp_mutate_atom

   ! atoms of the ligand (numbered from 1): mutated from nothing to their
   ! own type
   module procedure thp_set_ligand_atoms
      integer :: k, j
      ierr = alch_status('set_ligand_atoms')
      if (ierr /= 0) return
      ierr = ApiRefused
      if (count <= 0) then
         call set_error('set_ligand_atoms: the list is empty')
         return
      end if
      if (any(atoms(1:count) < 1) .or. any(atoms(1:count) > n)) then
         call set_error('set_ligand_atoms: no such atom')
         return
      end if
      ierr = 0
      do k = 1, count
         j = atoms(k)
         if (.not.mut(j)) call add_mutated(j, 0, atom_type(j), 0, atom_class(j))
      end do
      call scale_elec
   end procedure thp_set_ligand_atoms

   module procedure thp_get_lambda
      lambda_out = lambda
   end procedure thp_get_lambda

   module procedure thp_get_vlambda
      lambda_out = vlambda
   end procedure thp_get_vlambda

   module procedure thp_get_elambda
      lambda_out = elambda
   end procedure thp_get_elambda

   module procedure thp_get_tlambda
      lambda_out = tlambda
   end procedure thp_get_tlambda

   ! dE/dlambda, dE/delambda and dE/dvlambda of the last evaluation, with
   ! LAMBDADYN
   module procedure thp_get_lambda_derivatives
      ierr = ready_status('get_lambda_derivatives')
      if (ierr /= 0) return
      if (.not.use_lambdadyn) then
         call set_error('get_lambda_derivatives: the derivatives are computed with the '// &
                        'keyword LAMBDADYN')
         ierr = ApiRefused
         return
      end if
!$acc wait
!$acc update host(delambdae, delambdav, delambdaesave, delambdavsave)
      derivatives(2) = delambdae + delambdaesave
      derivatives(3) = delambdav + delambdavsave
      derivatives(1) = derivatives(2)*dlambdaelambda + derivatives(3)*dlambdavlambda
   end procedure thp_get_lambda_derivatives

! ======================================================================
!     Dynamics
! ======================================================================

   ! n_steps steps of the active integrator; the energy of the last one is
   ! always computed, for thp_get_potential_energy. A PLUMED stop request
   ! (COMMITTOR) ends the steps after the one mdsave agreed on and saved, as
   ! in dynamic; PLUMED computes the energy at every step (mdstat), so that
   ! of the stopping step is known. The run is then over: later calls are
   ! refused.
   module procedure thp_step
      integer :: step
      real(r_p) :: dt
      character(len=16) :: stop_text
      ierr = ready_status('step')
      if (ierr /= 0) return
      if (pl_stop_step /= 0) then
         write (stop_text, '(i0)') pl_stop_step
         call set_error('step: PLUMED stopped the dynamics at step '//trim(stop_text))
         ierr = ApiWrongState
         return
      end if
      if (n_steps < 0 .or. dt_fs <= 0.0d0) then
         call set_error('step: needs nsteps >= 0 and a positive time step')
         ierr = ApiRefused
         return
      end if
      select case (integrate)
      case ('VERLET', 'BEEMAN', 'RESPA', 'RESPA1', 'BAOAB', 'BAOABRESPA', 'BAOABRESPA1')
      case default
         call set_error('step: the integrator '//trim(integrate)//' is not available here')
         ierr = ApiWrongState
         return
      end select
      if (n_steps == 0) return
      if (abs(dt_fs*0.001d0 - dt_ps) > 1.0d-12) then
         ierr = set_timesteps('step', dt_fs*0.001d0, inner_ps(1), inner_ps(2))
         if (ierr /= 0) return
      end if
      call settle_atoms
      if (needs_accel) call refresh_accelerations
      dt = dt_fs * 0.001d0
      do step = first_step, first_step+n_steps-1
         step_c = step
         if (step == first_step+n_steps-1) calc_e = .true.
         select case (integrate)
         case ('VERLET')
            call verlet(step, dt)
         case ('BEEMAN')
            call beeman(step, dt)
         case ('RESPA')
            call respa(step, dt)
         case ('RESPA1')
            call respa1(step, dt)
         case ('BAOAB')
            call baoab(step, dt)
         case ('BAOABRESPA')
            call baoabrespa(step, dt)
         case ('BAOABRESPA1')
            call baoabrespa1(step, dt)
         end select
         if (abort) __TINKER_FATAL__
         if (pl_stop_step /= 0) then
            write (iout,'(/,a,i0)') ' PLUMED stopped the dynamics at step ', step
            exit
         end if
      end do
!$acc wait
!$acc update host(md_epot)
      epot = md_epot
      has_forces = .false.
      accel_full = single_step()
   end procedure thp_step

   ! the current frame, as at step istep, to the trajectory of xyz (its
   ! name without the extension)
   module procedure thp_save
      character(len=240) :: name, saved_name
      integer :: i, step, saved_leng
      integer, external :: trimtext
      real(r_p) :: dt
      ierr = ready_status('save')
      if (ierr /= 0) return
      step = istep
      if (mod(step, iwrite) /= 0) then
         write (iout,*) 'istep : ', step, 'iwrite : ', iwrite, 'no frames saved'
         return
      end if
      call c_to_string(c_xyz, name)
      saved_name = filename
      saved_leng = leng
      filename = name
      leng = trimtext(filename)
      do i = leng, 1, -1
         if (filename(i:i) == '/') exit
         if (filename(i:i) == '.') then
            leng = i - 1
            exit
         end if
      end do
      dt = dt_ps
!$acc wait
      call mdsave(step, dt, md_epot)
!$acc wait
      filename = saved_name
      leng = saved_leng
   end procedure thp_save

! ======================================================================
!     Single steps and operator splitting (extensions)
! ======================================================================

   module procedure thp_step_verlet
      call step_with('verlet', 'VERLET', istep, step_ps)
   end procedure thp_step_verlet

   module procedure thp_step_beeman
      call step_with('beeman', 'BEEMAN', istep, step_ps)
   end procedure thp_step_beeman

   module procedure thp_step_respa
      call step_with('respa', 'RESPA', istep, step_ps)
   end procedure thp_step_respa

   module procedure thp_step_respa1
      call step_with('respa1', 'RESPA1', istep, step_ps)
   end procedure thp_step_respa1

   module procedure thp_step_baoab
      call step_with('baoab', 'BAOAB', istep, step_ps)
   end procedure thp_step_baoab

   module procedure thp_step_baoabrespa
      call step_with('baoabrespa', 'BAOABRESPA', istep, step_ps)
   end procedure thp_step_baoabrespa

   module procedure thp_step_baoabrespa1
      call step_with('baoabrespa1', 'BAOABRESPA1', istep, step_ps)
   end procedure thp_step_baoabrespa1

   ! A: drift of the active atoms over dt and the RATTLE corrections of the
   ! positions and velocities (the drifts of baoab); the atoms that changed
   ! of domain are reassigned before the next evaluation (settle_atoms)
   module procedure thp_apply_a
      real(r_p) :: dt
      call stop_refused(ready_status('apply_a'))
      dt = step_ps
!$acc wait
      if (use_rattle) call save_atoms_pos
      call integrate_pos(dt)
      if (use_rattle) call rattle_drift(dt)
!$acc wait
      pending_migration = .true.
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end procedure thp_apply_a

   ! B: kick of the active atoms by all the forces of the current positions
   ! (computed first when the accelerations are not theirs), then the RATTLE
   ! velocity correction of a kick of dt (that of a time step 2 dt)
   module procedure thp_apply_b
      real(r_p) :: dt
      real(c_double) :: e
      call stop_refused(ready_status('apply_b'))
      if (.not.accel_full) call stop_refused(thp_compute_gradient(0, e))
      dt = step_ps
!$acc wait
      call integrate_vel(accel, dt)
      if (use_rattle) call rattle2(2*dt)
!$acc wait
   end procedure thp_apply_b

   ! O: Langevin friction and noise over dt, then the RATTLE velocity
   ! correction without constraint virial (as baoab)
   module procedure thp_apply_o
      real(r_p) :: dt
      call stop_refused(ready_status('apply_o'))
      dt = step_ps
!$acc wait
      call set_langevin_thermostat_coeff(dt)
      call apply_langevin_thermostat(dt)
      if (use_rattle) call rattle2_novir(dt)
!$acc wait
   end procedure thp_apply_o

! ======================================================================
!     Atom groups (extensions)
! ======================================================================

   ! the groups of the keyfile lines again (cluster: on this platform those
   ! given before thp_initialize are keyfile lines), the later changes
   ! dropped; before thp_initialize, the changes dropped
   module procedure thp_init_groups
      if (loaded_status('init_groups') /= 0) return
      if (.not.is_initialized) then
         if (allocated(api_grplist)) deallocate (api_grplist, api_wgrp)
         return
      end if
!$acc wait
      if (allocated(wgrp)) then
!$acc exit data delete(wgrp)
         deallocate (wgrp)
      end if
      call cluster
      regroup = .true.
      if (allocated(api_grplist)) deallocate (api_grplist, api_wgrp)
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end procedure thp_init_groups

   module procedure thp_get_n_groups
      count = 0
      if (is_initialized .and. .not.is_finalized) count = ngrp
   end procedure thp_get_n_groups

   module procedure thp_set_atom_group
      ierr = group_status('set_atom_group')
      if (ierr /= 0) return
      ierr = ApiRefused
      if (atom < 1 .or. atom > group_atoms()) then
         call set_error('set_atom_group: no such atom')
      else if (group < 0 .or. group > maxgrp) then
         call set_error('set_atom_group: no such group')
      else
         call keep_groups
         api_grplist(atom) = group
         ierr = 0
      end if
   end procedure thp_set_atom_group

   module procedure thp_set_group_list
      integer :: natoms
      ierr = group_status('set_group_list')
      if (ierr /= 0) return
      natoms = group_atoms()
      if (n_atoms /= natoms) then
         call set_error('set_group_list: the array must have the number of atoms of the system')
         ierr = ApiRefused
         return
      end if
      if (any(groups(1:natoms) < 0) .or. any(groups(1:natoms) > maxgrp)) then
         call set_error('set_group_list: no such group')
         ierr = ApiRefused
         return
      end if
      call keep_groups
      api_grplist(1:natoms) = groups(1:natoms)
   end procedure thp_set_group_list

   module procedure thp_set_group_weight
      ierr = group_status('set_group_weight')
      if (ierr /= 0) return
      if (min(group_a, group_b) < 0 .or. max(group_a, group_b) > maxgrp) then
         call set_error('set_group_weight: no such group')
         ierr = ApiRefused
         return
      end if
      call keep_groups
      api_wgrp(group_a, group_b) = weight
      api_wgrp(group_b, group_a) = weight
   end procedure thp_set_group_weight

   ! the groups of the setters, as cluster builds them: atom lists, masses,
   ! weights (empty groups interact with none), then their device copies
   module procedure thp_update_groups
      integer :: i, j, k, size_i
      integer, allocatable :: list(:)
      if (loaded_status('update_groups') /= 0) return
      ! before thp_initialize: the keyfile lines written there
      if (.not.is_initialized .or. .not.allocated(api_grplist)) return
!$acc wait
      grplist(1:n) = api_grplist(1:n)
      do i = 0, maxgrp
         igrp(1,i) = 1
         igrp(2,i) = 0
      end do
      allocate (list(n))
      list(1:n) = grplist(1:n)
      call sort3(n, list, kgrp)
      ngrp = 0
      k = list(1)
      igrp(1,k) = 1
      do i = 1, n
         j = list(i)
         if (j /= k) then
            igrp(2,k) = i - 1
            igrp(1,j) = i
            k = j
         end if
         ngrp = max(j, ngrp)
      end do
      igrp(2,j) = n
      do i = 0, ngrp
         size_i = group_size(i)
         if (size_i > 0) call sort(size_i, kgrp(igrp(1,i)))
      end do
      deallocate (list)
      do i = 1, ngrp
         grpmass(i) = 0
         do j = igrp(1,i), igrp(2,i)
            grpmass(i) = grpmass(i) + mass(kgrp(j))
         end do
      end do
      if (allocated(wgrp)) then
!$acc exit data delete(wgrp)
         deallocate (wgrp)
      end if
      allocate (wgrp(ngrp+1,ngrp+1))
!$acc enter data create(wgrp)
      do i = 0, ngrp
         do j = 0, ngrp
            wgrp(j+1,i+1) = api_wgrp(j,i)
            if (group_size(i) <= 0 .or. group_size(j) <= 0) wgrp(j+1,i+1) = 0
         end do
      end do
      existScaledInter = any(wgrp(1:ngrp,1:ngrp) /= 1)
      use_group = .true.
      regroup = .true.
!$acc update device(grplist,wgrp,grpmass,kgrp,igrp)
      has_forces = .false.
      needs_accel = .true.
      accel_full = .false.
   end procedure thp_update_groups

! ======================================================================
!     Energy and gradient of any positions, minimization, bonds
!     (extensions)
! ======================================================================

   ! energy and gradient of the current positions, the lists rebuilt and
   ! the induced dipoles solved without extrapolation; zero gradient for the
   ! inactive atoms
   module procedure thp_compute_energy_and_gradient
      logical :: saved_pred
      integer :: i
      ierr = array_status('compute_energy_and_gradient', n_atoms, -1)
      if (ierr /= 0) return
!$acc wait
      call refresh_positions
      saved_pred = use_pred
      use_pred = .false.
      ierr = thp_compute_gradient(0, energy_out)
      use_pred = saved_pred
      if (ierr /= 0) return
      do i = 1, n
         gradient(:,i) = 0.0d0
         if (use(i)) gradient(:,i) = -forces(:,i)
      end do
   end procedure thp_compute_energy_and_gradient

   ! L-BFGS of the minimize program on the positions scaled by 12, without
   ! output; a given max_iter overrides the MAXITER of the keyfile lines,
   ! which lbfgs reads
   module procedure thp_minimize
      real(r_p), allocatable :: xx(:)
      real(r_p) :: minimum, gmin
      real(c_double) :: e
      integer :: i, iglob, saved_iprint, saved_iwrite
      logical :: saved_pred
      ierr = ready_status('minimize')
      if (ierr /= 0) return
      call settle_atoms
      gmin = grdmin
      if (gmin <= 0.0_re_p) gmin = 0.01_re_p
      saved_iprint = iprint
      saved_iwrite = iwrite
      maxiter = 0
!$acc wait
      if (associated(scale)) then
!$acc exit data delete(scale)
         deallocate (scale)
      end if
      allocate (scale(3*n))
!$acc enter data create(scale)
      set_scale = .true.
      allocate (xx(3*n))
!$acc enter data create(xx,minimum)
!$acc parallel loop present(scale,xx)
      do i = 1, 3*n
         scale(i) = 12.0_re_p
         xx(i) = 0.0_re_p
      end do
!$acc parallel loop default(present)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            xx(3*(iglob-1)+1) = x(iglob) * scale(3*(iglob-1)+1)
            xx(3*(iglob-1)+2) = y(iglob) * scale(3*(iglob-1)+2)
            xx(3*(iglob-1)+3) = z(iglob) * scale(3*(iglob-1)+3)
         end if
      end do
      if (max_iter >= 0) then
         call lbfgs(n, xx, minimum, gmin, minimize_fg, minimize_nosave, max_iterations=max_iter)
      else
         call lbfgs(n, xx, minimum, gmin, minimize_fg, minimize_nosave)
      end if
!$acc parallel loop default(present)
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
            y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
            z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
         end if
      end do
!$acc wait
      call gather_positions
      call reCast_position
!$acc wait
!$acc exit data delete(xx,minimum)
      deallocate (xx)
!$acc exit data delete(scale)
      deallocate (scale)
      nullify (scale)
      set_scale = .false.
      maxiter = 0
      iprint = saved_iprint
      iwrite = saved_iwrite
      ! the final energy and forces, the next step starting from them
      call refresh_positions
      saved_pred = use_pred
      use_pred = .false.
      ierr = thp_compute_gradient(0, e)
      use_pred = saved_pred
      if (ierr /= 0) return
      energy_out = e
      grms = 0.0d0
      do i = 1, n
         if (use(i)) grms = grms + sum(forces(:,i)**2)
      end do
      grms = sqrt(grms/n)
   end procedure thp_minimize

   module procedure thp_get_n_bonds
      count = 0
      if (is_initialized .and. .not.is_finalized) count = nbond
   end procedure thp_get_n_bonds

   ! atoms (numbered from 1) and equilibrium lengths (Angstrom) of the bonds
   module procedure thp_get_bonds
      integer :: i
      ierr = ready_status('get_bonds')
      if (ierr /= 0) return
      if (n_bonds /= nbond) then
         call set_error('get_bonds: the arrays must have the number of bonds')
         ierr = ApiRefused
         return
      end if
      do i = 1, n_bonds
         atoms(:,i) = ibnd(:,i)
         lengths(i) = bl(i)
      end do
   end procedure thp_get_bonds

! ======================================================================
!     Multiple replicas (extensions)
! ======================================================================

   ! the replicas of the platform, as the CPU library: they are read in
   ! thp_initialize, so 0 and 1 replica before it, after a refused one and
   ! after thp_finalize (the platform view is then released)
   module procedure thp_get_replica
      index = 0
      if (associated(rank_reploc)) then
         if (use_reps) index = rank_reploc
      end if
   end procedure thp_get_replica

   module procedure thp_get_n_replicas
      count = 1
      if (associated(rank_reploc)) then
         if (use_reps) count = nreps
      end if
   end procedure thp_get_n_replicas
end submodule sm_c_api
