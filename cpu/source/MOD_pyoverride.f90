!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  module pyoverride  --  dynamics settings chosen from python     ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file MOD_pyoverride.f90
!> @brief Settings chosen from Python and state of the Python interface.
!
!> @brief Dynamics, cutoff and minimizer settings chosen from Python, and the
!> state shared by the Python entry points.
!>
!> mdinit resets the dynamics settings to their defaults and then reads
!> the keyfile. Values set through the python interface before mdinit
!> are recorded here and applied again after the keyfile, so that an
!> explicit python call takes precedence over defaults and keywords.
!> @ingroup api
module pyoverride
   implicit none
   logical :: py_set_integrate = .false. !<integrator was set from python
   logical :: py_set_thermostat = .false. !<thermostat was set from python
   logical :: py_set_barostat = .false. !<barostat was set from python
   character*11 :: py_integrate !<integrator chosen from python
   character*11 :: py_thermostat !<thermostat chosen from python
   character*11 :: py_barostat !<barostat chosen from python
   logical :: py_set_dshort = .false. !<short respa timestep was set from python
   logical :: py_set_dinter = .false. !<intermediate respa1 timestep was set from python
   real*8 :: py_dshort !<short respa timestep chosen from python (ps)
   real*8 :: py_dinter !<intermediate respa1 timestep chosen from python (ps)
   real*8 :: py_ps_dshort = 0.00025d0 !<short respa timestep (ps) from which respa_ratios
                                      !< computed the current number of inner steps
   real*8 :: py_ps_dinter = 0.002d0 !<intermediate respa1 timestep (ps) from which
                                    !< respa_ratios computed the current number of steps
   logical :: py_set_pred = .false. !<the dipole predictor was switched on or off from python
   logical :: py_pred !<dipole predictor chosen from python (use_pred)
   logical :: py_set_iprint = .false. !<the print interval was set from python
   integer :: py_iprint !<print interval chosen from python (iprint)
   logical :: py_md_initialized = .false. !<mdinit has been run from python
   logical :: py_md_rejected = .false. !<mdinit refused the dynamics settings (initialize
                                        !< returns the error)
   real*8, allocatable :: py_wgrp(:,:) !< group-group weights requested from python (before masking
                                       !< empty groups)
   real*8 :: py_epot = 0.0d0 !<total potential energy of the last evaluation, known on every rank
   real*8 :: py_md_epot = 0.0d0 !<total potential energy of the last MD step, as passed to mdstat
   logical :: py_set_maxiter = .false. !< maximum number of minimization iterations was set from
                                       !< python
   integer :: py_maxiter !<maximum number of minimization iterations chosen from python
   logical :: py_set_lambda_bounds = .false. !<the lambda bounds were set from python
   real*8 :: py_bvlambda !<bvlambda chosen from python
   real*8 :: py_belambda !<belambda chosen from python
   logical :: py_domdec_ready = .false. !<the domain decomposition is set up (init_domdec)
   logical :: py_frc_ok = .false. !<py_frc holds the forces of the current positions
   logical :: py_accel_stale = .false. !< the accelerations of the integrator are not those of the
                                       !< current positions
   real*8, allocatable :: py_frc(:,:) !< forces of the local atoms (kcal/mol/A) of the last
                                      !< gradient_tinker
   character(len=512) :: py_errmsg = ' ' !<message of the last error returned to Python
   real*8 :: py_cut(7) = -1.0d0 !< cutoffs chosen from python (vdw, charge, mpole, repulsion,
                                !< dispersion, charge transfer, ewald), negative if not set
   logical :: py_set_box = .false. !<the box was set from python before initialize()
   logical :: py_mpi_owned = .false. !<Tinker-HP called MPI_Init, so it calls MPI_Finalize at exit
   logical :: py_tinker_started = .false. !<init_tinker has run
   logical :: py_tinker_finalized = .false. !<finalize_tinker has run
   real*8 :: py_box(6) !<box chosen from python: lengths (A) and angles (degrees)
   real*8 :: py_vir(3,3) = 0.0d0 !<virial of the last gradient_tinker, known on every rank
   character*240, allocatable :: py_keys(:) !< keyword lines given to thp_load, appended to the
                                            !< keyfile
   save
contains
!> @brief Replaces the cutoffs by those chosen from Python (the positive entries of py_cut),
!> called by cutoffs after the keywords.
!> @ingroup api
   subroutine apply_python_cutoffs
      use cutoff, only: vdwcut, chgcut, mpolecut, repcut, dispcut, ctrncut, ewaldcut
      implicit none
      if (py_cut(1).gt.0d0) vdwcut = py_cut(1)
      if (py_cut(2).gt.0d0) chgcut = py_cut(2)
      if (py_cut(3).gt.0d0) mpolecut = py_cut(3)
      if (py_cut(4).gt.0d0) repcut = py_cut(4)
      if (py_cut(5).gt.0d0) dispcut = py_cut(5)
      if (py_cut(6).gt.0d0) ctrncut = py_cut(6)
      if (py_cut(7).gt.0d0) ewaldcut = py_cut(7)
   end subroutine apply_python_cutoffs
!> @brief Records the message of an error returned to Python in py_errmsg.
!> @param[in] msg error message
!> @ingroup api
   subroutine py_error(msg)
      implicit none
      character(*), intent(in) :: msg
      py_errmsg = msg
   end subroutine py_error
!> @brief Converts a NUL terminated C string to a Fortran string.
!>
!> The case is kept: py_upper converts to upper case.
!> @param[in] c NUL terminated C character array
!> @return the characters of c before the NUL, as an allocatable string
!> @ingroup api
   function py_str(c) result(s)
      use iso_c_binding, only: c_char, c_null_char
      implicit none
      character(kind=c_char), intent(in) :: c(*)
      character(len=:), allocatable :: s
      integer :: i, l
      l = 0
      do while (c(l+1) /= c_null_char)
         l = l + 1
      end do
      allocate (character(len=l) :: s)
      do i = 1, l
         s(i:i) = c(i)
      end do
   end function py_str
!> @brief Converts a string to upper case (ASCII letters only).
!> @param[in] s string
!> @return s with the lower case letters a to z made upper case
!> @ingroup api
   function py_upper(s) result(u)
      implicit none
      character(*), intent(in) :: s
      character(len=len(s)) :: u
      integer :: i
      u = s
      do i = 1, len(u)
         if (u(i:i).ge.'a' .and. u(i:i).le.'z') u(i:i) = char(ichar(u(i:i))-32)
      end do
   end function py_upper
!> @brief Appends the keyword lines given to thp_load (py_keys) after those of the keyfile.
!>
!> Called by getkey; stops with a fatal error when the total exceeds maxkey.
!> @ingroup api
   subroutine append_python_keywords
      use iounit, only: iout
      use keys, only: nkey, keyline
      use sizes, only: maxkey
      implicit none
      integer i
      if (.not.allocated(py_keys)) return
      do i = 1, size(py_keys)
         if (nkey+1 .ge. maxkey) then
            write (iout,'(/," GETKEY  --  Keyfile Too Large; Increase MAXKEY")')
            call fatal
         end if
         nkey = nkey + 1
         keyline(nkey) = py_keys(i)
      end do
   end subroutine append_python_keywords
!> @brief Refuses an operation when no system is loaded (see tinkerhp.h).
!>
!> Records the error with py_error when init_tinker has not run or
!> finalize_tinker has run.
!> @param[in] what name of the operation, prefixed to the error message
!> @return true when the operation must be refused
!> @ingroup api
   logical function py_not_loaded(what)
      implicit none
      character(*), intent(in) :: what
      py_not_loaded = .not.py_tinker_started .or. py_tinker_finalized
      if (py_not_loaded) call py_error(what//': no system loaded')
   end function py_not_loaded
!> @brief Refuses an operation before initialize() or when no system is loaded.
!>
!> Records the error with py_error.
!> @param[in] what name of the operation, prefixed to the error message
!> @return true when the operation must be refused
!> @ingroup api
   logical function py_not_ready(what)
      implicit none
      character(*), intent(in) :: what
      py_not_ready = .true.
      if (py_not_loaded(what)) return
      py_not_ready = .not.py_md_initialized
      if (py_not_ready) call py_error(what//': call initialize() first')
   end function py_not_ready
!> @brief Refuses an operation allowed only before initialize().
!>
!> Records the error with py_error when mdinit has already been run from Python.
!> @param[in] what name of the operation, prefixed to the error message
!> @return true when the operation must be refused
!> @ingroup api
   logical function py_too_late(what)
      implicit none
      character(*), intent(in) :: what
      py_too_late = py_md_initialized
      if (py_too_late) call py_error(what//': only before initialize()')
   end function py_too_late
!> @brief Applies the integrator, thermostat, barostat, dipole predictor
!> (use_pred) and print interval (iprint) chosen from Python.
!>
!> Called by mdinit after the keyfile. A predictor switched on from Python
!> while the keyfile has POLAR-PREDICT NONE uses the default ASPC.
!> @ingroup api
   subroutine apply_python_overrides
      use bath, only: thermostat, barostat
      use inform, only: iprint
      use mdstuf, only: integrate
      use uprior, only: use_pred, polpred
      implicit none
      if (py_set_integrate) integrate = py_integrate
      if (py_set_thermostat) thermostat = py_thermostat
      if (py_set_barostat) barostat = py_barostat
      if (py_set_pred) then
         use_pred = py_pred
         if (use_pred .and. polpred.eq.'NONE') polpred = 'ASPC'
      end if
      if (py_set_iprint) iprint = py_iprint
   end subroutine apply_python_overrides
!> @brief Applies the RESPA time steps (ps) chosen from Python.
!>
!> Called by mdinit after the DSHORT/DINTER keywords and before they are
!> converted to step ratios.
!> @ingroup api
   subroutine apply_python_respa_overrides
      use moldyn, only: dshort, dinter
      implicit none
      if (py_set_dshort) dshort = py_dshort
      if (py_set_dinter) dinter = py_dinter
   end subroutine apply_python_respa_overrides
!> @brief Applies the maximum number of iterations given to the Python minimizer.
!>
!> Called by lbfgs after the MAXITER keyword.
!> @ingroup api
   subroutine apply_python_lbfgs_overrides
      use minima, only: maxiter
      implicit none
      if (py_set_maxiter) maxiter = py_maxiter
   end subroutine apply_python_lbfgs_overrides
!> @brief Applies the lambda bounds (bvlambda, belambda) chosen from Python.
!>
!> Called by def_lambdadyn_init after the BOUND-VDW-LAMBDA and
!> BOUND-ELE-LAMBDA keywords.
!> @ingroup api
   subroutine apply_python_lambda_bounds
      use mutant, only: bvlambda, belambda
      implicit none
      if (py_set_lambda_bounds) then
         bvlambda = py_bvlambda
         belambda = py_belambda
      end if
   end subroutine apply_python_lambda_bounds
!> @brief Initializes the Python group-group weights py_wgrp from the current ones.
!>
!> Does nothing when py_wgrp is already allocated; all weights are 1 when wgrp
!> is not allocated. cluster zeroed the weights of the groups that were empty
!> at that time (group 0 when no group is defined), which must not persist
!> once atoms are assigned to them: the weights of empty groups are reset to 1.
!> @ingroup api
   subroutine init_python_group_weights
      use group, only: wgrp, igrp, maxgrp
      implicit none
      integer i
      if (allocated(py_wgrp)) return
      allocate (py_wgrp(0:maxgrp,0:maxgrp))
      py_wgrp = 1.0d0
      if (.not.allocated(wgrp)) return
      py_wgrp = wgrp
      if (.not.allocated(igrp)) return
      do i = 0, maxgrp
         if (igrp(2,i)-igrp(1,i)+1 .le. 0) then
            py_wgrp(i,:) = 1.0d0
            py_wgrp(:,i) = 1.0d0
         end if
      end do
   end subroutine init_python_group_weights
!> @brief Broadcasts the total potential energy esum from rank 0 into py_epot.
!>
!> The potential energy is only reduced on rank 0 (reduceen): broadcast it
!> so that python gets the total energy on every rank. Collective over
!> COMM_TINKER; called at the end of the collective python entry points,
!> never from a getter, so that a getter used on rank 0 only cannot hang.
!> @ingroup api
   subroutine share_potential_energy
      use domdec, only: rank, COMM_TINKER
      use energi, only: esum
      use mpi
      implicit none
      integer ierr
      if (rank.eq.0) py_epot = esum
      call MPI_BCAST(py_epot,1,MPI_REAL8,0,COMM_TINKER,ierr)
   end subroutine share_potential_energy
!> @brief Broadcasts the potential energy of the last MD step (py_md_epot) from rank 0
!> into py_epot.
!>
!> Same as share_potential_energy after an MD step: esum then holds only the
!> last level evaluated by the multi-timestep integrators, the total is the
!> one given to mdstat. Collective over COMM_TINKER.
!> @ingroup api
   subroutine share_md_potential_energy
      use domdec, only: rank, COMM_TINKER
      use mpi
      implicit none
      integer ierr
      if (rank.eq.0) py_epot = py_md_epot
      call MPI_BCAST(py_epot,1,MPI_REAL8,0,COMM_TINKER,ierr)
   end subroutine share_md_potential_energy
!> @brief Whether a quantity cannot change any more because of the QTB thermostat.
!>
!> The QTB noise (kernel, segments) is built for the temperature, the time
!> steps and the thermostat of mdinit: they cannot change afterwards.
!> Records the error when locked.
!> @param[in] what name of the quantity, for the error message
!> @return true after initialize with the QTB thermostat
!> @ingroup api
logical function qtb_locked(what)
        use qtb, only: qtb_thermostat
        implicit none
        character(*), intent(in) :: what
        qtb_locked = py_md_initialized .and. qtb_thermostat
        if (qtb_locked) call py_error('the '//what//' cannot change after initialize() '&
        &//'with the QTB thermostat')
    end function qtb_locked
!> @brief Check time steps given in fs (Tinker-HP uses ps) and record the error if any.
!>
!> Refuses them without a loaded system, with the QTB thermostat after
!> initialize, if not positive or above 10 fs.
!> @param[in] what name of the entry point, for the error message
!> @param[in] dts time steps (fs)
!> @return true if the time steps are refused
!> @ingroup api
logical function bad_timestep(what, dts)
        use iso_c_binding, only: c_double
        implicit none
        character(*), intent(in) :: what
        real(c_double), intent(in) :: dts(:)
        bad_timestep = .true.
        if (py_not_loaded(what)) return
        if (qtb_locked("time step")) return
        if (any(dts <= 0.0_c_double)) then
            call py_error(what//': the time steps must be positive')
            return
        end if
        if (any(dts > 10.0_c_double)) then
            call py_error(what//': time steps above 10 fs are refused')
            return
        end if
        bad_timestep = .false.
    end function bad_timestep
end module pyoverride
