!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module c_api_setup  --  C interface of Tinker-HP: setup,    ##
!     ##  groups, lambda, state of the atoms, constraints, QM/MM      ##
!     ##                                                              ##
!     ##################################################################
!
!
!     C interface of Tinker-HP (include/tinkerhp.h): setup of the system
!     before (and partly after) initialize, state of the atoms
!
!> @file c_api_setup.f90
!> @brief C entry points (thp_*) of libtinkerhp.so used by the Python interface.
!>
!> The functions returning an integer error code return 0 on success; on
!> failure they record the message with py_error (read back with
!> thp_last_error). The usual codes are 1 (invalid argument or array size),
!> 2 (call too late, after initialize, or data not available yet), 3
!> (refused with the QTB thermostat) and 5 (no system loaded, or initialize
!> not called yet).
!
!> @brief C entry points that set the run parameters before (and partly
!> after) initialize and the box of the system.
!> @ingroup api
module c_api_setup
  use iso_c_binding
  use atoms, only: x, y, z, n
  use moldyn, only: v
  use pyoverride, only: py_error, py_str, py_upper, py_not_loaded, py_not_ready,&
  &py_too_late, qtb_locked, bad_timestep
  implicit none
contains


!> @brief Set the periodic box: lengths in Angstrom, angles in degrees.
!>
!> Before initialize it replaces the box of the keyfile (recorded in
!> py_box). After initialize only the lengths may change, as long as the
!> cutoffs plus list buffers stay below half the box width: the domains are
!> rescaled as in NPT runs (ddpme3dnptaniso), the atoms redistributed
!> (py_redistribute, collective over the processes) and the stored forces
!> are invalidated.
!> @param[in] x_len box length along a (Angstrom)
!> @param[in] y_len box length along b (Angstrom)
!> @param[in] z_len box length along c (Angstrom)
!> @param[in] alpha_val angle alpha (degrees)
!> @param[in] beta_val angle beta (degrees)
!> @param[in] gamma_val angle gamma (degrees)
!> @return error code: 0 on success, 1 nonpositive length, 2 angles changed
!> after initialize, 3 box too small for the cutoffs, 5 no system loaded,
!> or the code of py_redistribute
!> @ingroup api
function thp_set_box(x_len, y_len, z_len, alpha_val, beta_val, gamma_val) bind(c, name="thp_set_box") result(ierr)
        use boxes, only: xbox, ybox, zbox, alpha, beta, gamma, recip,&
        &orthogonal, octahedron
        use neigh, only: vbuf2, mbuf2, cbuf2, dbuf2
        use cutoff, only: use_vlist, use_mlist, use_clist, use_dlist
        use pyoverride, only: py_domdec_ready, py_set_box, py_box, py_frc_ok
        implicit none
        real(c_double), intent(in), value :: x_len, y_len, z_len
        real(c_double), intent(in), value :: alpha_val, beta_val, gamma_val
        integer(c_int) :: ierr
        real*8 :: scale(3), maxbuf2, edge, width(3)
        integer :: k
        ierr = 0
        if (py_not_loaded('set_box')) then
           ierr = 5
           return
        end if
        if (min(x_len,y_len,z_len).le.0d0) then
           call py_error('set_box: the lengths must be positive')
           ierr = 1
           return
        end if
        if (.not.py_domdec_ready) then
           xbox = x_len
           ybox = y_len
           zbox = z_len
           alpha = alpha_val
           beta = beta_val
           gamma = gamma_val
           py_set_box = .true.
           py_box = (/ x_len, y_len, z_len, alpha_val, beta_val, gamma_val /)
           call lattice
           return
        end if
        if (abs(alpha_val-alpha).gt.1d-8 .or. abs(beta_val-beta).gt.1d-8&
        &.or. abs(gamma_val-gamma).gt.1d-8) then
           call py_error('set_box: the angles cannot change after initialize()')
           ierr = 2
           return
        end if
!
!     the lists need the cutoff plus buffer below half the smallest
!     width of the new box across a pair of faces (as in nbbuild); with
!     the angles fixed, each width scales with its length
!
        maxbuf2 = 0d0
        if (use_vlist) maxbuf2 = max(maxbuf2,vbuf2)
        if (use_mlist) maxbuf2 = max(maxbuf2,mbuf2)
        if (use_clist) maxbuf2 = max(maxbuf2,cbuf2)
        if (use_dlist) maxbuf2 = max(maxbuf2,dbuf2)
        if (orthogonal .or. octahedron) then
           edge = 0.5d0*min(x_len,y_len,z_len)
        else
           do k = 1, 3
              width(k) = 1d0/sqrt(recip(1,k)**2+recip(2,k)**2+recip(3,k)**2)
           end do
           edge = 0.5d0*min(x_len*width(1)/xbox,y_len*width(2)/ybox,&
           &z_len*width(3)/zbox)
        end if
        if (maxbuf2.gt.edge*edge) then
           call py_error('set_box: the box is too small for the cutoffs (cutoff plus list buffer above half the box width)')
           ierr = 3
           return
        end if
        scale(1) = x_len/xbox
        scale(2) = y_len/ybox
        scale(3) = z_len/zbox
        xbox = x_len
        ybox = y_len
        zbox = z_len
        call lattice
        call ddpme3dnptaniso(scale,0)
        py_frc_ok = .false.
        call py_redistribute(ierr)
end function thp_set_box

!> @brief Set the cutoff (Angstrom) of one interaction, before initialize only.
!>
!> The Ewald parameters and the domain decomposition follow from the
!> cutoffs. The value (in py_cut) takes precedence over the keyfile and the
!> derived quantities (tapers, list buffers) follow, through cutoffs. With
!> Ewald summation the charge or multipole cutoff is the real space Ewald
!> cutoff: such a request is undone and refused.
!> @param[in] c_name interaction (null terminated, case insensitive): vdw,
!>                   charge, multipole, repulsion, dispersion,
!>                   chargetransfer or ewald
!> @param[in] cutoff_val cutoff (Angstrom)
!> @return error code: 0 on success, 1 unknown interaction, 2 after
!> initialize, 3 nonpositive cutoff, 4 cutoff taken from ewald, 5 no system
!> @ingroup api
function thp_set_cutoff(c_name, cutoff_val) bind(c, name="thp_set_cutoff") result(ierr)
        use cutoff, only: vdwcut, chgcut, mpolecut, repcut, dispcut, ctrncut, ewaldcut
        use pyoverride, only: py_domdec_ready, py_cut
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        real(c_double), intent(in), value  :: cutoff_val
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        real*8 :: got, old
        integer :: k
        ierr = 0
        if (py_not_loaded('set_cutoff')) then
           ierr = 5
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        select case (f_name)
        case ("VDW")
           k = 1
        case ("CHG", "CHARGE")
           k = 2
        case ("MPOLE", "MULTIPOLE")
           k = 3
        case ("REP", "REPULSION")
           k = 4
        case ("DISP", "DISPERSION")
           k = 5
        case ("CTRN", "CHGTR", "CHARGETRANSFER")
           k = 6
        case ("EWALD", "PME")
           k = 7
        case default
           call py_error('set_cutoff: unknown interaction "'//py_str(c_name)//'" (vdw, charge, '&
           &//'multipole, repulsion, dispersion, chargetransfer, ewald)')
           ierr = 1
           return
        end select
        if (py_domdec_ready) then
           call py_error('set_cutoff: the cutoffs can only change before initialize()')
           ierr = 2
           return
        end if
        if (cutoff_val.le.0d0) then
           call py_error('set_cutoff: the cutoff must be positive')
           ierr = 3
           return
        end if
        old = py_cut(k)
        py_cut(k) = cutoff_val
        call cutoffs
        select case (k)
        case (1)
           got = vdwcut
        case (2)
           got = chgcut
        case (3)
           got = mpolecut
        case (4)
           got = repcut
        case (5)
           got = dispcut
        case (6)
           got = ctrncut
        case default
           got = ewaldcut
        end select
        if (abs(got-cutoff_val).gt.1d-12) then
           py_cut(k) = old
           call cutoffs
           call py_error('set_cutoff: with Ewald summation this cutoff is the real space '&
           &//'Ewald cutoff: set "ewald" instead')
           ierr = 4
        end if
end function thp_set_cutoff

!> @brief Choose the integrator (integrate), before initialize only.
!>
!> The choice is kept through mdinit (py_integrate). The BAOAB integrators
!> also set the Langevin thermostat, which another integrator drops again.
!> @param[in] c_name VERLET, BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA or
!>                   BAOABRESPA1 (null terminated, case insensitive)
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_integrator(c_name) bind(c, name="thp_set_integrator") result(ierr)
        use bath, only: thermostat
        use mdstuf, only: integrate
        use pyoverride, only: py_set_integrate, py_integrate, py_set_thermostat, py_thermostat
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        ierr = 0
        if (py_not_loaded('set_integrator')) then
           ierr = 5
           return
        end if
        if (py_too_late('set_integrator')) then
           ierr = 2
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        select case (f_name)
        case ("VERLET", "RESPA", "BAOAB", "BAOABRESPA", "BAOABRESPA1", "RESPA1", "BEEMAN")
            integrate = f_name
            ! keep the choice through mdinit, which resets it and reads the keyfile
            py_set_integrate = .true.
            py_integrate = integrate
        case default
            call py_error('set_integrator: unknown integrator "'//py_str(c_name)//'" (VERLET, '&
            &//'BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA, BAOABRESPA1)')
            ierr = 1
            return
        end select
        if (integrate.eq.'BAOAB'.or.integrate.eq.'BAOABRESPA'.or.integrate.eq.'BAOABRESPA1') then
          thermostat = 'LANGEVIN'
          py_set_thermostat = .true.
          py_thermostat = thermostat
!
!         the ensemble may come after: initialize() checks that it is thermostated
!
        else if (py_set_thermostat .and. py_thermostat.eq.'LANGEVIN') then
!
!         drop the Langevin thermostat set by a previous BAOAB choice
!
          py_set_thermostat = .false.
        end if
    end function thp_set_integrator

!> @brief Copy the name of the active integrator, null terminated, into buf.
!> @param[out] buf character buffer
!> @param[in] buflen size of buf, terminating null included
!> @return 0
!> @ingroup api
function thp_get_integrator(buf, buflen) bind(c, name="thp_get_integrator") result(ierr)
    use mdstuf, only: integrate
    implicit none
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), intent(in), value :: buflen
    integer(c_int) :: ierr
    integer :: i, l
    ierr = 0
    l = min(len_trim(integrate), buflen-1)
    do i = 1, l
        buf(i) = integrate(i:i)
    end do
    buf(l+1) = c_null_char
end function thp_get_integrator

!> @brief Choose the thermostat (thermostat), kept through mdinit.
!>
!> QTB and ADQTB only before initialize (they set qtb_thermostat and
!> adaptive_qtb); with Andersen, the Beeman integrator becomes Verlet.
!> @param[in] c_name NONE, BERENDSEN, BUSSI, ANDERSEN, QTB or ADQTB (null
!>                   terminated, case insensitive)
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_thermostat(c_name) bind(c, name="thp_set_thermostat") result(ierr)
        use bath, only: thermostat
        use mdstuf, only: integrate
        use qtb, only: qtb_thermostat,adaptive_qtb
        use pyoverride, only: py_md_initialized, py_set_thermostat, py_thermostat
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        ierr = 0
        if (py_not_loaded('set_thermostat')) then
           ierr = 5
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        if (qtb_locked("thermostat")) then
            ierr = 3
            return
        end if
        if (py_md_initialized .and. (f_name.eq."QTB" .or. f_name.eq."ADQTB")) then
            call py_error('set_thermostat: the QTB thermostat has to be set before initialize()')
            ierr = 3
            return
        end if
        select case (f_name)
        case ("NONE", "BERENDSEN", "BUSSI", "ANDERSEN", "QTB", "ADQTB")
            thermostat = f_name
            py_set_thermostat = .true.
            py_thermostat = thermostat
        case default
            call py_error('set_thermostat: unknown thermostat "'//py_str(c_name)//'" (NONE, '&
            &//'BERENDSEN, BUSSI, ANDERSEN, QTB, ADQTB)')
            ierr = 1
            return
        end select
        if (thermostat .eq. 'ANDERSEN') then
!          enforce use of velocity Verlet with Andersen thermostat
           if (integrate .eq. 'BEEMAN')  integrate = 'VERLET'
        elseif(thermostat.eq.'QTB') then
           qtb_thermostat=.TRUE.
           adaptive_qtb=.FALSE.
        elseif(thermostat.eq.'ADQTB') then
           qtb_thermostat=.TRUE.
           adaptive_qtb=.TRUE.
        end if
    end function thp_set_thermostat

!> @brief Set the target temperature kelvin (K).
!> @param[in] temp_val temperature (K), nonnegative
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_temperature(temp_val) bind(c, name="thp_set_temperature") result(ierr)
        use bath, only: kelvin
        implicit none
        real(c_double), intent(in), value :: temp_val
        integer(c_int) :: ierr
        ierr = 0
        if (py_not_loaded('set_temperature')) then
           ierr = 5
           return
        end if
        if (qtb_locked("temperature")) then
            ierr = 3
            return
        end if
        if (temp_val < 0.0_c_double) then
            call py_error('set_temperature: the temperature cannot be negative')
            ierr = 1
        else
            kelvin = temp_val
        end if
    end function thp_set_temperature

!> @brief Choose the barostat (barostat), before initialize only, kept through mdinit.
!> @param[in] c_name NONE, BERENDSEN, BUSSI, MONTECARLO or LANGEVIN (null
!>                   terminated, case insensitive)
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_barostat(c_name) bind(c, name="thp_set_barostat") result(ierr)
        use bath, only: barostat
        use pyoverride, only: py_set_barostat, py_barostat
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        ierr = 0
        if (py_not_loaded('set_barostat')) then
           ierr = 5
           return
        end if
        if (py_too_late('set_barostat')) then
           ierr = 2
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        select case (f_name)
        case ("NONE", "BERENDSEN", "BUSSI", "MONTECARLO", "LANGEVIN")
            barostat = f_name
            py_set_barostat = .true.
            py_barostat = barostat
        case default
            call py_error('set_barostat: unknown barostat "'//py_str(c_name)//'" (NONE, '&
            &//'BERENDSEN, BUSSI, MONTECARLO, LANGEVIN)')
            ierr = 1
        end select
    end function thp_set_barostat

!> @brief Set the target pressure atmsph (atm).
!> @param[in] pres_val pressure (atm), nonnegative
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_pressure(pres_val) bind(c, name="thp_set_pressure") result(ierr)
        use bath, only: atmsph
        implicit none
        real(c_double), intent(in), value :: pres_val
        integer(c_int) :: ierr
        ierr = 0
        if (py_not_loaded('set_pressure')) then
           ierr = 5
           return
        end if
        if (pres_val < 0.0_c_double) then
            call py_error('set_pressure: the pressure cannot be negative')
            ierr = 1
        else
            atmsph = pres_val
        end if
    end function thp_set_pressure

!> @brief Set the dimensions of the PME grid (nfft1, nfft2, nfft3), before initialize only.
!> @param[in] nx number of grid points along a
!> @param[in] ny number of grid points along b
!> @param[in] nz number of grid points along c
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_ewald_grid(nx, ny, nz) bind(c, name="thp_set_ewald_grid") result(ierr)
        use pme, only: nfft1, nfft2, nfft3
        implicit none
        integer(c_int), intent(in), value :: nx, ny, nz
        integer(c_int) :: ierr
        ierr = 0
        if (py_not_loaded('set_ewald_grid')) then
           ierr = 5
           return
        end if
        if (py_too_late('set_ewald_grid')) then
           ierr = 2
           return
        end if
        if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
            call py_error('set_ewald_grid: the grid dimensions must be positive')
            ierr = 1
        else
            nfft1 = nx
            nfft2 = ny
            nfft3 = nz
        end if
    end function thp_set_ewald_grid

!> @brief Choose the trajectory format: DCD (dcdio), ARCHIVE (archive) or NONE.
!> @param[in] c_name DCD, ARCHIVE (or ARC) or NONE (null terminated, case
!>                   insensitive)
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_io_type(c_name) bind(c, name="thp_set_io_type") result(ierr)
        use output, only: archive
        use dcdmod, only: dcdio
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        ierr = 0
        if (py_not_loaded('set_io_type')) then
           ierr = 5
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        select case (f_name)
        case ("DCD")
            dcdio = .true.
            archive = .false.
        case ("ARCHIVE", "ARC")
            dcdio = .false.
            archive = .true.
        case ("NONE")
            dcdio = .false.
            archive = .false.
        case default
            call py_error('set_io_type: unknown trajectory format "'//py_str(c_name)//'" (DCD, '&
            &//'ARCHIVE, NONE)')
            ierr = 1
        end select
    end function thp_set_io_type



!> @brief Set the time step dt from a value in fs.
!>
!> The thermostat and barostat coupling times (tautemp, taupres) are kept
!> at least dt; after initialize the inner time steps of the multiple time
!> step integrators are kept (py_set_dt).
!> @param[in] dt_fs time step (fs)
!> @return error code: 0 on success, 1 refused (see bad_timestep)
!> @ingroup api
function thp_set_timestep(dt_fs) bind(c, name="thp_set_timestep") result(ierr)
        implicit none
        real(c_double), intent(in), value :: dt_fs
        integer(c_int) :: ierr
        ierr = 0
        if (bad_timestep('set_timestep', (/ dt_fs /))) then
            ierr = 1
            return
        end if
        call py_set_dt(dt_fs * 0.001_c_double)
    end function thp_set_timestep

!> @brief Set the outer (dt) and inner (dshort) time steps of RESPA, in fs.
!>
!> The integrators use dshort as a number of inner steps: the value is kept
!> in ps (py_dshort) for mdinit, or converted at once (py_set_dt,
!> respa_ratios) if mdinit already ran.
!> @param[in] dt_fs outer time step (fs)
!> @param[in] dts_fs inner time step (fs)
!> @return error code: 0 on success, 1 refused (see bad_timestep)
!> @ingroup api
function thp_set_respa_timesteps(dt_fs, dts_fs) bind(c, name="thp_set_respa_timesteps") result(ierr)
        use moldyn, only: dt, dshort, dinter
        use pyoverride, only: py_set_dshort, py_dshort, py_ps_dshort
        implicit none
        real(c_double), intent(in), value :: dt_fs, dts_fs
        integer(c_int) :: ierr
        ierr = 0
        if (bad_timestep('set_respa_timesteps', (/ dt_fs, dts_fs /))) then
            ierr = 1
            return
        end if
!
!     the integrators use dshort as a number of inner steps: keep the
!     value in ps for mdinit; py_set_dt converts it if mdinit already ran
!     and bounds the coupling times
!
        py_set_dshort = .true.
        py_dshort = dts_fs * 0.001_c_double
        dshort = py_dshort
        py_ps_dshort = py_dshort
        call py_set_dt(dt_fs * 0.001_c_double)
    end function thp_set_respa_timesteps

!> @brief Set the outer (dt), intermediate (dinter) and inner (dshort) time steps of RESPA1, in fs.
!>
!> The integrators use dinter and dshort as numbers of inner steps: the
!> values are kept in ps (py_dinter, py_dshort) for mdinit, or converted at
!> once (py_set_dt, respa_ratios) if mdinit already ran.
!> @param[in] dt_fs outer time step (fs)
!> @param[in] dti_fs intermediate time step (fs)
!> @param[in] dts_fs inner time step (fs)
!> @return error code: 0 on success, 1 refused (see bad_timestep)
!> @ingroup api
function thp_set_respa1_timesteps(dt_fs, dti_fs, dts_fs) bind(c, name="thp_set_respa1_timesteps") result(ierr)
        use moldyn, only: dt, dshort, dinter
        use pyoverride, only: py_set_dshort, py_dshort, py_set_dinter, py_dinter,&
        &py_ps_dshort, py_ps_dinter
        implicit none
        real(c_double), intent(in), value :: dt_fs, dti_fs, dts_fs
        integer(c_int) :: ierr
        ierr = 0
        if (bad_timestep('set_respa1_timesteps', (/ dt_fs, dti_fs, dts_fs /))) then
            ierr = 1
            return
        end if
!
!     the integrators use dinter/dshort as numbers of inner steps: keep
!     the values in ps for mdinit; py_set_dt converts them if mdinit
!     already ran and bounds the coupling times
!
        py_set_dinter = .true.
        py_dinter = dti_fs * 0.001_c_double
        py_set_dshort = .true.
        py_dshort = dts_fs * 0.001_c_double
        dinter = py_dinter
        dshort = py_dshort
        py_ps_dinter = py_dinter
        py_ps_dshort = py_dshort
        call py_set_dt(dt_fs * 0.001_c_double)
    end function thp_set_respa1_timesteps

!> @brief Choose the ensemble, before initialize only.
!>
!> NVE sets no thermostat and no barostat; NVT sets isothermal and no
!> barostat; NPT sets isothermal and isobaric (the thermostat and barostat
!> stay those already chosen).
!> @param[in] c_name NVE, NVT or NPT (null terminated, case insensitive)
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_ensemble(c_name) bind(c, name="thp_set_ensemble") result(ierr)
        use bath, only: thermostat, barostat, isobaric, isothermal
        use pyoverride, only: py_set_thermostat, py_thermostat, py_set_barostat, py_barostat
        implicit none
        character(kind=c_char), intent(in) :: c_name(*)
        integer(c_int) :: ierr
        character(len=:), allocatable :: f_name
        ierr = 0
        if (py_not_loaded('set_ensemble')) then
           ierr = 5
           return
        end if
        if (py_too_late('set_ensemble')) then
           ierr = 2
           return
        end if
        f_name = trim(adjustl(py_upper(py_str(c_name))))
        select case (f_name)
        case ("NVE")
            thermostat = "NONE"
            barostat   = "NONE"
            py_set_thermostat = .true.
            py_thermostat = thermostat
            py_set_barostat = .true.
            py_barostat = barostat
        case ("NVT")
            isothermal = .true.
            barostat = "NONE"
            py_set_barostat = .true.
            py_barostat = barostat
        case ("NPT")
            isothermal = .true.
            isobaric = .true.
        case default
            call py_error('set_ensemble: unknown ensemble "'//py_str(c_name)//'" (NVE, NVT, NPT)')
            ierr = 1
        end select
    end function thp_set_ensemble

!> @brief Set the intervals (in steps) of the printed statistics (iprint) and of the
!> trajectory frames (iwrite).
!>
!> 0 disables the output: the MD routines test mod(istep,iprint) and
!> mod(istep,iwrite), so an interval no simulation reaches is used. The
!> print interval takes precedence over the PRINTOUT keyword (pyoverride).
!> @param[in] print_freq interval of the printed output, 0 for none
!> @param[in] write_freq interval of the saved frames, 0 for none
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_output_frequency(print_freq, write_freq) bind(c, name="thp_set_output_frequency") result(ierr)
        use inform, only: iprint, iwrite
        use pyoverride, only: py_set_iprint, py_iprint
        implicit none
        integer(c_int), intent(in), value :: print_freq, write_freq
        integer(c_int) :: ierr
        ierr = 0
        if (py_not_loaded('set_output_frequency')) then
           ierr = 5
           return
        end if
        if (print_freq < 0 .or. write_freq < 0) then
            call py_error('set_output_frequency: the intervals cannot be negative')
            ierr = 1
            return
        end if
!
!     0 disables the output: the MD routines test mod(istep,iprint) and
!     mod(istep,iwrite), so use an interval no simulation will reach
!
        iprint = print_freq
        iwrite = write_freq
        if (iprint == 0) iprint = huge(iprint)
        if (iwrite == 0) iwrite = huge(iwrite)
!
!     mdinit rereads PRINTOUT: record the interval to apply it again
!
        py_set_iprint = .true.
        py_iprint = iprint
    end function thp_set_output_frequency

!> @brief Switch on or off the predictor of the induced dipoles (use_pred).
!>
!> The predictor (key "polar-predict") extrapolates from previous MD steps,
!> so it must be off for geometry optimization or any non time-ordered
!> sequence of gradient calls. The stored dipole history is reset. The
!> choice takes precedence over the POLAR-PREDICT keyword (pyoverride);
!> switched on while the keyfile has POLAR-PREDICT NONE, it uses ASPC.
!> @param[in] enable 1 to switch it on, 0 to switch it off
!> @return error code: 0 on success, see the file description for the others
!> @ingroup api
function thp_set_polar_prediction(enable) bind(c, name="thp_set_polar_prediction") result(ierr)
    use uprior, only: use_pred, polpred, nualt, nualtshort, ihist, ihistshort
    use pyoverride, only: py_set_pred, py_pred
    implicit none
    integer(c_int), intent(in), value :: enable
    integer(c_int) :: ierr
    ierr = 0
    if (py_not_loaded('set_polar_prediction')) then
        ierr = 5
        return
    end if
    if (enable /= 0 .and. enable /= 1) then
        call py_error('set_polar_prediction: the flag must be 0 (off) or 1 (on)')
        ierr = 1
        return
    end if
    use_pred = (enable == 1)
    if (use_pred .and. polpred.eq.'NONE') polpred = 'ASPC'
    ! mdinit resets use_pred and rereads POLAR-PREDICT: record the choice
    py_set_pred = .true.
    py_pred = use_pred
    ! the stored dipole history is no longer consistent, start over
    nualt = 0
    nualtshort = 0
    ihist = 0
    ihistshort = 0
end function thp_set_polar_prediction

end module c_api_setup
! =====================================================================
! ATOM GROUPING & CLUSTER INTERFACE
! =====================================================================

!> @brief Set up the atom groups from the keyfile definitions (cluster).
!> @ingroup api
subroutine thp_init_groups() bind(c, name="thp_init_groups")
    implicit none
    call cluster()
end subroutine thp_init_groups

!> @brief Address of the group of each atom, grplist(1:n), allocated (zero) if needed.
!> @return C pointer to grplist(1)
!> @ingroup api
function thp_ptr_groups() bind(c, name="thp_ptr_groups") result(ptr)
    use iso_c_binding
    use atoms, only: n
    use group, only: grplist
    implicit none
    type(c_ptr) :: ptr

    if (.not. allocated(grplist)) then
        allocate(grplist(n))
        grplist = 0
    end if
    ptr = c_loc(grplist(1))
end function thp_ptr_groups

!> @brief Number of atom groups ngrp.
!> @return ngrp
!> @ingroup api
function thp_get_n_groups() bind(c, name="thp_get_n_groups") result(res_ngrp)
    use iso_c_binding
    use group, only: ngrp
    implicit none
    integer(c_int) :: res_ngrp
    res_ngrp = ngrp
end function thp_get_n_groups

!> @brief Put one atom in a group (grplist) and switch on the groups (use_group).
!>
!> thp_update_groups then rebuilds the group lists.
!> @param[in] atom_id atom, numbered from 1
!> @param[in] group_id group number
!> @return error code: 0 on success, 1 no such atom
!> @ingroup api
function thp_set_atom_group(atom_id, group_id) bind(c, name="thp_set_atom_group") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use atoms, only: n
    use group, only: grplist, use_group, maxgrp
    use domdec, only: ranktot
    implicit none
    integer(c_int), intent(in), value :: atom_id, group_id
    integer(c_int) :: ierr

    ierr = 0
    if (atom_id < 1 .or. atom_id > n) then
        call py_error('set_atom_group: no such atom')
        ierr = 1
        return
    end if

    if (.not. allocated(grplist)) allocate(grplist(n))
    grplist(atom_id) = group_id
    use_group = .true.
end function thp_set_atom_group

!> @brief Set the group of every atom (grplist) and switch on the groups (use_group).
!>
!> thp_update_groups then rebuilds the group lists.
!> @param[in] num_atoms size of the array, must be the number of atoms n
!> @param[in] py_grplist C pointer to num_atoms group numbers
!> @return error code: 0 on success, 1 wrong size
!> @ingroup api
function thp_set_group_list(num_atoms, py_grplist) bind(c, name="thp_set_group_list") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use group, only: grplist, use_group
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    type(c_ptr), intent(in), value :: py_grplist
    integer(c_int) :: ierr
    integer(c_int), pointer :: f_ptr_grp(:)

    ierr = 0
    if (num_atoms /= n) then
        call py_error('set_group_list: the array must have the number of atoms of the system')
        ierr = 1
        return
    end if
    if (.not. allocated(grplist)) allocate(grplist(n))

    call c_f_pointer(py_grplist, f_ptr_grp, [num_atoms])
    grplist(1:num_atoms) = f_ptr_grp
    use_group = .true.
end function thp_set_group_list

!> @brief Set the weight of the interactions between two groups (wgrp, symmetric).
!>
!> The weight is also recorded in py_wgrp, which thp_update_groups applies.
!> @param[in] group_a first group, 0 to maxgrp
!> @param[in] group_b second group, 0 to maxgrp
!> @param[in] weight scaling factor of the interactions
!> @return error code: 0 on success, 1 no such group
!> @ingroup api
function thp_set_group_weight(group_a, group_b, weight) bind(c, name="thp_set_group_weight") result(ierr)
    use iso_c_binding
    use group, only: wgrp, maxgrp, use_group
    use domdec, only: ranktot
    use pyoverride, only: py_error, py_wgrp, init_python_group_weights
    implicit none
    integer(c_int), intent(in), value :: group_a, group_b
    real(c_double), intent(in), value :: weight
    integer(c_int) :: ierr

    ierr = 0
    if (group_a < 0 .or. group_a > maxgrp .or. group_b < 0 .or. group_b > maxgrp) then
        call py_error('set_group_weight: no such group')
        ierr = 1
        return
    end if

    call init_python_group_weights
    py_wgrp(group_a, group_b) = weight
    py_wgrp(group_b, group_a) = weight
    if (.not. allocated(wgrp)) then
        allocate(wgrp(0:maxgrp, 0:maxgrp))
        wgrp = py_wgrp
    end if
    wgrp(group_a, group_b) = weight
    wgrp(group_b, group_a) = weight
    use_group = .true.
end function thp_set_group_weight

!> @brief Rebuild the group lists (kgrp, igrp, ngrp), masses (grpmass) and weights
!> (wgrp) from grplist, as cluster does.
!>
!> The weights are those requested with thp_set_group_weight (py_wgrp),
!> with the interactions of empty groups disabled. Does nothing without
!> groups.
!> @ingroup api
subroutine thp_update_groups() bind(c, name="thp_update_groups")
    use atoms, only: n
    use atmtyp, only: mass
    use group, only: grplist, kgrp, igrp, grpmass, ngrp, wgrp, use_group, maxgrp
    use pyoverride, only: py_wgrp, init_python_group_weights
    implicit none
    integer :: i, j, k, size
    integer, allocatable :: list(:)

    if (.not. use_group .or. .not. allocated(grplist)) return

    if (.not. allocated(igrp)) allocate(igrp(2, 0:maxgrp))
    if (.not. allocated(grpmass)) allocate(grpmass(0:maxgrp))
    if (.not. allocated(wgrp)) allocate(wgrp(0:maxgrp, 0:maxgrp))
    ! must run before igrp is rebuilt: it uses the group sizes seen by cluster
    call init_python_group_weights
    if (allocated(kgrp)) deallocate(kgrp)
    allocate(kgrp(n))

    ! reset the group ranges as in cluster: an empty group has first=1, last=0
    do i = 0, maxgrp
        igrp(1, i) = 1
        igrp(2, i) = 0
    end do

    allocate(list(n))
    do i = 1, n
        list(i) = grplist(i)
    end do
    call sort3(n, list, kgrp)

    ngrp = 0
    k = list(1)
    igrp(1, k) = 1
    do i = 1, n
        j = list(i)
        if (j /= k) then
            igrp(2, k) = i - 1
            igrp(1, j) = i
            k = j
        end if
        ngrp = max(j, ngrp)
    end do
    igrp(2, j) = n

    do i = 0, ngrp
        size = igrp(2, i) - igrp(1, i) + 1
        if (size > 0) call sort(size, kgrp(igrp(1, i)))
    end do

    deallocate(list)

    do i = 1, ngrp
        grpmass(i) = 0.0d0
        do j = igrp(1, i), igrp(2, i)
            grpmass(i) = grpmass(i) + mass(kgrp(j))
        end do
    end do

    ! requested weights, with interactions of empty groups disabled as in cluster
    wgrp = py_wgrp
    do i = 0, ngrp
        if (igrp(2, i) - igrp(1, i) + 1 .le. 0) then
            wgrp(i, :) = 0.0d0
            wgrp(:, i) = 0.0d0
        end if
    end do
end subroutine thp_update_groups
! =====================================================================
! FREE ENERGY PERTURBATION & LAMBDA MUTATION INTERFACE
! =====================================================================

!> @brief Set up the mutated atoms and the lambda parameters from the keyfile (mutate).
!> @ingroup api
subroutine thp_init_mutate() bind(c, name="thp_init_mutate")
    use vdw, only: vcorrok
    implicit none
    call mutate()
    vcorrok = .false.
end subroutine thp_init_mutate

!> @brief Set lambda and the derived vlambda and elambda (def_lambdadyn).
!>
!> As natively in lambda dynamics (distrib_colvars), only the parameters
!> scaled by elambda change (altelec, by the node master): the atoms and
!> the neighbour lists do not depend on lambda. Every process must pass the
!> same value; collective over hostcomm.
!> @param[in] lambda_val lambda, between 0 and 1
!> @return error code: 0 on success, 1 out of range
!> @ingroup api
function thp_set_lambda(lambda_val) bind(c, name="thp_set_lambda") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use mutant, only: lambda
    use domdec, only: rank
    implicit none
    real(c_double), intent(in), value :: lambda_val
    integer(c_int) :: ierr

    ierr = 0
    if (lambda_val < 0.0_c_double .or. lambda_val > 1.0_c_double) then
        call py_error('set_lambda: lambda must be between 0 and 1')
        ierr = 1
        return
    end if

    lambda = lambda_val
    call def_lambdadyn(rank)
end function thp_set_lambda

!> @brief Set vlambda, elambda and tlambda directly and rescale the electrostatic and
!> torsional parameters.
!>
!> The parameters are shared by the processes of a node: the node master
!> calls altelec and scaletors, then the node processes synchronize
!> (collective over hostcomm).
!> @param[in] vlam van der Waals lambda, between 0 and 1
!> @param[in] elam electrostatic lambda, between 0 and 1
!> @param[in] tlam torsional lambda, between 0 and 1
!> @return error code: 0 on success, 1 out of range
!> @ingroup api
function thp_set_lambda_components(vlam, elam, tlam) bind(c, name="thp_set_lambda_components") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use mutant, only: vlambda, elambda, tlambda
    use domdec, only: rank, hostrank, hostcomm
    use mpi
    implicit none
    real(c_double), intent(in), value :: vlam, elam, tlam
    integer(c_int) :: ierr
    integer :: ierror

    ierr = 0
    if (vlam < 0.0d0 .or. vlam > 1.0d0 .or. elam < 0.0d0 .or. elam > 1.0d0 .or. tlam < 0.0d0 .or. tlam > 1.0d0) then
        call py_error('set_lambda_components: the lambdas must be between 0 and 1')
        ierr = 1
        return
    end if

    vlambda = vlam
    elambda = elam
    tlambda = tlam
    ! the parameters are shared by the processes of a node
    if (hostrank .eq. 0) then
        call altelec
        call scaletors
    end if
    call MPI_BARRIER(hostcomm, ierror)
end function thp_set_lambda_components

!> @brief Set the lambda bounds bvlambda and belambda of the vlambda and elambda
!> schedules, then recompute them (def_lambdadyn).
!>
!> The bounds are recorded in pyoverride: they take precedence over the
!> keyfile when initialize() sets up lambda dynamics (def_lambdadyn_init).
!> @param[in] bvlam bvlambda, in (0,1]
!> @param[in] belam belambda, in [0,1), at most bvlam
!> @return error code: 0 on success, 1 invalid bounds
!> @ingroup api
function thp_set_lambda_bounds(bvlam, belam) bind(c, name="thp_set_lambda_bounds") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error, py_set_lambda_bounds, py_bvlambda, py_belambda
    use mutant, only: bvlambda, belambda
    use domdec, only: rank
    implicit none
    real(c_double), intent(in), value :: bvlam, belam
    integer(c_int) :: ierr

    ierr = 0
    if (bvlam <= 0.0d0 .or. bvlam > 1.0d0 .or. belam < 0.0d0 .or. belam >= 1.0d0 .or. bvlam < belam) then
        call py_error('set_lambda_bounds: needs 0 < bvlambda <= 1, 0 <= belambda < 1 and '&
        &//'bvlambda >= belambda')
        ierr = 1
        return
    end if

    bvlambda = bvlam
    belambda = belam
    py_set_lambda_bounds = .true.
    py_bvlambda = bvlam
    py_belambda = belam
    call def_lambdadyn(rank)
end function thp_set_lambda_bounds

!> @brief Set the soft-core van der Waals parameters (scalpha, scexp, sck, sct, scs).
!>
!> The values are not checked.
!> @param[in] sc_alpha scalpha
!> @param[in] sc_exp scexp
!> @param[in] sc_k sck
!> @param[in] sc_t sct
!> @param[in] sc_s scs
!> @ingroup api
subroutine thp_set_softcore(sc_alpha, sc_exp, sc_k, sc_t, sc_s) bind(c, name="thp_set_softcore")
    use iso_c_binding
    use mutant, only: scalpha, scexp, sck, sct, scs
    use domdec, only: rank
    implicit none
    real(c_double), intent(in), value :: sc_alpha, sc_exp, sc_k, sc_t, sc_s

    scalpha = sc_alpha
    scexp   = sc_exp
    sck     = sc_k
    sct     = sc_t
    scs     = sc_s
end subroutine thp_set_softcore

!> @brief Choose between decoupling (0) and annihilation (1) of the mutated van der
!> Waals interactions (vcouple).
!> @param[in] annihilate 0 for decoupling, 1 for annihilation
!> @return error code: 0 on success, 1 invalid flag
!> @ingroup api
function thp_set_vdw_annihilate(annihilate) bind(c, name="thp_set_vdw_annihilate") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use mutant, only: vcouple
    use domdec, only: rank
    implicit none
    integer(c_int), intent(in), value :: annihilate
    integer(c_int) :: ierr

    ierr = 0
    if (annihilate /= 0 .and. annihilate /= 1) then
        call py_error('set_vdw_annihilate: the flag must be 0 (decouple) or 1 (annihilate)')
        ierr = 1
        return
    end if

    vcouple = annihilate
end function thp_set_vdw_annihilate


!> @brief Add an atom to the mutated atoms, between an initial and a final atom type.
!>
!> Appends to imut, type0, type1, class0 and class1 (class 0 for type 0)
!> and sets mut; allocates the shared mutation arrays if needed.
!> @param[in] atom_id atom, numbered from 1
!> @param[in] type0_val atom type at lambda 0 (0 for none)
!> @param[in] type1_val atom type at lambda 1 (0 for none)
!> @return error code: 0 on success, 1 no such atom, 2 atom type above
!> maxtyp
!> @ingroup api
function thp_mutate_atom(atom_id, type0_val, type1_val) bind(c, name="thp_mutate_atom") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use atoms, only: n
    use katoms, only: atmcls
    use sizes, only: maxtyp
    use mutant, only: nmut, imut, mut, type0, type1, class0, class1
    use domdec, only: ranktot
    use vdw, only: vcorrok
    implicit none
    integer(c_int), intent(in), value :: atom_id, type0_val, type1_val
    integer(c_int) :: ierr

    ierr = 0
    if (atom_id < 1 .or. atom_id > n) then
        call py_error('mutate_atom: no such atom')
        ierr = 1
        return
    end if
    if (type0_val > maxtyp .or. type1_val > maxtyp) then
        call py_error('mutate_atom: atom type above maxtyp')
        ierr = 2
        return
    end if

    if (.not. associated(mut)) call alloc_shared_mutate()

    nmut = nmut + 1

    imut(nmut)   = atom_id
    mut(atom_id) = .true.
    vcorrok      = .false.
    type0(nmut)  = type0_val
    type1(nmut)  = type1_val

    if (type0_val > 0) then
        class0(nmut) = atmcls(type0_val)
    else
        class0(nmut) = 0
    end if

    if (type1_val > 0) then
        class1(nmut) = atmcls(type1_val)
    else
        class1(nmut) = 0
    end if

end function thp_mutate_atom

!> @brief Current lambda.
!> @return lambda
!> @ingroup api
function thp_get_lambda() bind(c, name="thp_get_lambda") result(res)
    use iso_c_binding
    use mutant, only: lambda
    implicit none
    real(c_double) :: res
    res = lambda
end function thp_get_lambda

!> @brief Current van der Waals lambda.
!> @return vlambda
!> @ingroup api
function thp_get_vlambda() bind(c, name="thp_get_vlambda") result(res)
    use iso_c_binding
    use mutant, only: vlambda
    implicit none
    real(c_double) :: res
    res = vlambda
end function thp_get_vlambda

!> @brief Current electrostatic lambda.
!> @return elambda
!> @ingroup api
function thp_get_elambda() bind(c, name="thp_get_elambda") result(res)
    use iso_c_binding
    use mutant, only: elambda
    implicit none
    real(c_double) :: res
    res = elambda
end function thp_get_elambda

!> @brief Current torsional lambda.
!> @return tlambda
!> @ingroup api
function thp_get_tlambda() bind(c, name="thp_get_tlambda") result(res)
    use iso_c_binding
    use mutant, only: tlambda
    implicit none
    real(c_double) :: res
    res = tlambda
end function thp_get_tlambda

!> @brief Add atoms to the mutated atoms, appearing from nothing (type 0) to their
!> current type.
!>
!> Atoms already mutated are skipped; allocates the shared mutation arrays
!> if needed.
!> @param[in] num_atoms number of atoms in the list
!> @param[in] py_atoms C pointer to num_atoms atoms, numbered from 1
!> @return error code: 0 on success, 1 empty list or no such atom
!> @ingroup api
function thp_set_ligand_atoms(num_atoms, py_atoms) bind(c, name="thp_set_ligand_atoms") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error
    use atoms, only: n, type
    use atmtyp, only: class
    use mutant, only: nmut, imut, mut, type0, type1, class0, class1
    use domdec, only: ranktot
    use vdw, only: vcorrok
    implicit none

    integer(c_int), intent(in), value :: num_atoms
    type(c_ptr), intent(in), value :: py_atoms
    integer(c_int) :: ierr
    integer(c_int), pointer :: f_atoms(:)
    integer :: k, j

    ierr = 0

    if (num_atoms <= 0) then
        call py_error('set_ligand_atoms: the list is empty')
        ierr = 1
        return
    end if

    if (.not. associated(mut)) call alloc_shared_mutate()

    call c_f_pointer(py_atoms, f_atoms, [num_atoms])

    do k = 1, num_atoms
        j = f_atoms(k)
        if (j < 1 .or. j > n) then
            call py_error('set_ligand_atoms: no such atom')
            ierr = 1
            return
        end if

        ! Add atom to mutation list if not already marked
        if (.not. mut(j)) then
            nmut = nmut + 1
            imut(nmut)   = j
            mut(j)       = .true.
            vcorrok      = .false.
            type0(nmut)  = 0
            type1(nmut)  = type(j)
            class0(nmut) = 0
            class1(nmut) = class(j)
        end if
    end do

end function thp_set_ligand_atoms

!> @brief Number of atoms n of the system.
!> @return n
!> @ingroup api
function thp_get_n_atoms() bind(c, name="thp_get_n_atoms") result(res)
    use iso_c_binding
    use atoms, only: n
    implicit none
    integer(c_int) :: res
    res = n
end function thp_get_n_atoms

!> @brief Rank of the process in the Tinker-HP communicator (COMM_TINKER, that of
!> its replica with multiple replicas).
!> @return rank
!> @ingroup api
function thp_get_rank() bind(c, name="thp_get_rank") result(res)
    use iso_c_binding
    use domdec, only: rank
    implicit none
    integer(c_int) :: res
    res = rank
end function thp_get_rank

!> @brief Number of processes of the run (of the replica with multiple replicas).
!> @return nproc
!> @ingroup api
function thp_get_nproc() bind(c, name="thp_get_nproc") result(res)
    use iso_c_binding
    use domdec, only: nproc
    implicit none
    integer(c_int) :: res
    res = nproc
end function thp_get_nproc

!> @brief Index of the replica of the process (rank_reploc), from 0.
!> @return the index, 0 without replicas
!> @ingroup api
function thp_get_replica() bind(c, name="thp_get_replica") result(res)
    use iso_c_binding
    use replicas, only: rank_reploc, use_reps
    implicit none
    integer(c_int) :: res
    res = 0
    if (use_reps) res = rank_reploc
end function thp_get_replica

!> @brief Number of replicas of the run (REPLICAS keyword).
!> @return nreps, 1 without replicas
!> @ingroup api
function thp_get_n_replicas() bind(c, name="thp_get_n_replicas") result(res)
    use iso_c_binding
    use replicas, only: nreps, use_reps
    implicit none
    integer(c_int) :: res
    res = 1
    if (use_reps) res = nreps
end function thp_get_n_replicas

!> @brief Copy the atomic masses (g/mol) into buf.
!> @param[in] num_atoms size of buf, must be the number of atoms n
!> @param[out] buf masses of the n atoms
!> @return error code: 0 on success, 1 wrong size, 5 no system loaded
!> @ingroup api
function thp_get_masses(num_atoms, buf) bind(c, name="thp_get_masses") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use atmtyp, only: mass
    use pyoverride, only: py_error, py_not_loaded
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(out) :: buf(*)
    integer(c_int) :: ierr
    ierr = 0
    if (py_not_loaded('get_masses')) then
       ierr = 5
       return
    end if
    if (num_atoms.ne.n) then
       call py_error('get_masses: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    buf(1:n) = mass(1:n)
end function thp_get_masses

!> @brief Total potential energy (kcal/mol) of the last evaluation (energy, gradient or MD step).
!>
!> The same on every process; not collective.
!> @return py_epot
!> @ingroup api
function thp_get_potential_energy() bind(c, name="thp_get_potential_energy") result(epot)
    use iso_c_binding
    use pyoverride, only: py_epot
    implicit none
    real(c_double) :: epot
    epot = py_epot
end function thp_get_potential_energy

!> @brief Copy the virial (kcal/mol) of the last compute_gradient into buf.
!>
!> Reduced on every process by reduceen.
!> @param[out] buf 3x3 virial
!> @return error code: 0 on success, 2 no gradient for the current positions
!> @ingroup api
function thp_get_virial(buf) bind(c, name="thp_get_virial") result(ierr)
    use iso_c_binding
    use pyoverride, only: py_error, py_vir, py_frc_ok
    implicit none
    real(c_double), intent(out) :: buf(3,3)
    integer(c_int) :: ierr
    ierr = 0
    if (.not.py_frc_ok) then
       call py_error('get_virial: no virial for the current positions, call compute_gradient() first')
       ierr = 2
       return
    end if
    buf = py_vir
end function thp_get_virial

!> @brief Derivatives of the potential energy (kcal/mol) with respect to lambda,
!> elambda and vlambda of the last evaluation (compute_gradient or MD step).
!>
!> Computed with the keyword LAMBDADYN and summed over the processes
!> (collective over COMM_TINKER). With Colvars, rank 0 already holds the
!> sums (prepare_colvars) and broadcasts them. The lambda derivative is
!> combined with dlambdaelambda and dlambdavlambda.
!> @param[out] buf dE/dlambda, dE/delambda, dE/dvlambda
!> @return error code: 0 on success, 1 without LAMBDADYN, 5 not initialized
!> @ingroup api
function thp_get_lambda_derivatives(buf) bind(c, name="thp_get_lambda_derivatives") result(ierr)
    use iso_c_binding
    use colvars, only: use_colvars
    use deriv, only: delambdae, delambdav, delambdaesave, delambdavsave,&
    &dlambdaelambda, dlambdavlambda
    use domdec, only: rank, COMM_TINKER
    use mpi
    use potent, only: use_lambdadyn
    use pyoverride, only: py_error, py_not_ready
    implicit none
    real(c_double), intent(out) :: buf(3)
    integer(c_int) :: ierr
    real*8 :: t(2)
    integer :: jerr
    ierr = 0
    if (py_not_ready('get_lambda_derivatives')) then
       ierr = 5
       return
    end if
    if (.not.use_lambdadyn) then
       call py_error('get_lambda_derivatives: the derivatives are computed with the keyword LAMBDADYN')
       ierr = 1
       return
    end if
    if (use_colvars) then
       t(1) = delambdae
       t(2) = delambdav
       call MPI_BCAST(t,2,MPI_REAL8,0,COMM_TINKER,jerr)
    else
       t(1) = delambdae + delambdaesave
       t(2) = delambdav + delambdavsave
       call MPI_ALLREDUCE(MPI_IN_PLACE,t,2,MPI_REAL8,MPI_SUM,COMM_TINKER,jerr)
    end if
    buf(2) = t(1)
    buf(3) = t(2)
    buf(1) = t(1)*dlambdaelambda + t(2)*dlambdavlambda
end function thp_get_lambda_derivatives

!> @brief Address of the x coordinates of Tinker-HP (Angstrom).
!>
!> Null if not allocated; with several processes each one only keeps its
!> own atoms up to date there.
!> @return C pointer to x(1)
!> @ingroup api
function thp_ptr_x() bind(c, name="thp_ptr_x") result(ptr)
    use iso_c_binding
    use atoms, only: x
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (allocated(x)) ptr = c_loc(x(1))
end function thp_ptr_x

!> @brief Address of the y coordinates of Tinker-HP (Angstrom).
!>
!> Null if not allocated; with several processes each one only keeps its
!> own atoms up to date there.
!> @return C pointer to y(1)
!> @ingroup api
function thp_ptr_y() bind(c, name="thp_ptr_y") result(ptr)
    use iso_c_binding
    use atoms, only: y
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (allocated(y)) ptr = c_loc(y(1))
end function thp_ptr_y

!> @brief Address of the z coordinates of Tinker-HP (Angstrom).
!>
!> Null if not allocated; with several processes each one only keeps its
!> own atoms up to date there.
!> @return C pointer to z(1)
!> @ingroup api
function thp_ptr_z() bind(c, name="thp_ptr_z") result(ptr)
    use iso_c_binding
    use atoms, only: z
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (allocated(z)) ptr = c_loc(z(1))
end function thp_ptr_z

!> @brief Address of the velocities v(3,n) of Tinker-HP (Angstrom/ps).
!>
!> Null if not allocated; with several processes each one only keeps its
!> own atoms up to date there.
!> @return C pointer to v(1,1)
!> @ingroup api
function thp_ptr_v() bind(c, name="thp_ptr_v") result(ptr)
    use iso_c_binding
    use moldyn, only: v
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (allocated(v)) ptr = c_loc(v(1,1))
end function thp_ptr_v

!> @brief Address of the accelerations a(3,n) of Tinker-HP.
!>
!> Null if not allocated; with several processes each one only keeps its
!> own atoms up to date there.
!> @return C pointer to a(1,1)
!> @ingroup api
function thp_ptr_a() bind(c, name="thp_ptr_a") result(ptr)
    use iso_c_binding
    use moldyn, only: a
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (allocated(a)) ptr = c_loc(a(1,1))
end function thp_ptr_a

!> @brief Address of the atomic masses of Tinker-HP (g/mol).
!>
!> Null if not associated.
!> @return C pointer to mass(1)
!> @ingroup api
function thp_ptr_mass() bind(c, name="thp_ptr_mass") result(ptr)
    use iso_c_binding
    use atmtyp, only: mass
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (associated(mass)) ptr = c_loc(mass(1))
end function thp_ptr_mass
!
!> @brief Gather a (3,n) array of all the atoms from the values of the atoms each
!> process owns.
!>
!> Used for the state transfer with Python: every process gets (or gives)
!> the arrays of all the atoms, whatever the domain decomposition. The
!> arrays are (3,n) in Fortran, (n,3) in C order. Each atom is owned by one
!> process, so the sums of the arrays filled by their owners (zeros
!> elsewhere) are exact. Collective over COMM_TINKER.
!> @param[in] src values of the nloc local atoms, in the order of glob
!> @param[in,out] buf the (3,n) array of all the atoms, on output on the
!>                    receiving processes, left as it was elsewhere
!> @param[in] root process receiving the result, or negative for every process
!> @ingroup api
subroutine py_gather_owned(src, buf, root)
    use atoms, only: n
    use domdec, only: nloc, glob, rank, COMM_TINKER
    use mpi
    implicit none
    real*8, intent(in) :: src(3,*)
    real*8, intent(inout) :: buf(3,n)
    integer, intent(in) :: root
    real*8, allocatable :: tmp(:,:)
    integer i, iglob, ierr
    allocate (tmp(3,n))
    tmp = 0d0
    do i = 1, nloc
       iglob = glob(i)
       tmp(:,iglob) = src(:,i)
    end do
    if (root.lt.0) then
       call MPI_ALLREDUCE(tmp,buf,3*n,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
    else if (rank.eq.root) then
       call MPI_REDUCE(tmp,buf,3*n,MPI_REAL8,MPI_SUM,root,COMM_TINKER,ierr)
    else
       call MPI_REDUCE(tmp,tmp,3*n,MPI_REAL8,MPI_SUM,root,COMM_TINKER,ierr)
    end if
    deallocate (tmp)
end subroutine py_gather_owned

!> @brief Copy the positions (Angstrom) of all the atoms into buf.
!>
!> Before the domain decomposition every process holds every atom and
!> fills buf itself; afterwards the positions are gathered from their
!> owners (py_gather_owned, collective).
!> @param[in] num_atoms number of atoms of buf, must be n
!> @param[in,out] buf (3,n) positions, (n,3) in C order
!> @param[in] root process receiving them, or negative for every process
!> @return error code: 0 on success, 1 wrong size
!> @ingroup api
function thp_get_positions(num_atoms, buf, root) bind(c, name="thp_get_positions") result(ierr)
    use iso_c_binding
    use atoms, only: x, y, z, n
    use domdec, only: nloc, glob
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: num_atoms, root
    real(c_double), intent(inout) :: buf(3,*)
    integer(c_int) :: ierr
    real*8, allocatable :: own(:,:)
    integer i, iglob
    ierr = 0
    if (num_atoms.ne.n) then
       call py_error('get_positions: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    if (.not.allocated(glob)) then
!
!     before the domain decomposition every process holds every atom
!
       do i = 1, n
          buf(1,i) = x(i)
          buf(2,i) = y(i)
          buf(3,i) = z(i)
       end do
       return
    end if
    allocate (own(3,max(1,nloc)))
    do i = 1, nloc
       iglob = glob(i)
       own(1,i) = x(iglob)
       own(2,i) = y(iglob)
       own(3,i) = z(iglob)
    end do
    call py_gather_owned(own, buf, root)
    deallocate (own)
end function thp_get_positions

!> @brief Copy the velocities (Angstrom/ps) of all the atoms into buf, gathered from
!> their owners (collective).
!> @param[in] num_atoms number of atoms of buf, must be n
!> @param[in,out] buf (3,n) velocities, (n,3) in C order
!> @param[in] root process receiving them, or negative for every process
!> @return error code: 0 on success, 1 wrong size, 2 before initialize
!> @ingroup api
function thp_get_velocities(num_atoms, buf, root) bind(c, name="thp_get_velocities") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use domdec, only: nloc, glob
    use moldyn, only: v
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: num_atoms, root
    real(c_double), intent(inout) :: buf(3,*)
    integer(c_int) :: ierr
    real*8, allocatable :: own(:,:)
    integer i
    ierr = 0
    if (num_atoms.ne.n) then
       call py_error('get_velocities: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    if (.not.allocated(v) .or. .not.allocated(glob)) then
       call py_error('get_velocities: the velocities exist after initialize()')
       ierr = 2
       return
    end if
    allocate (own(3,max(1,nloc)))
    do i = 1, nloc
       own(:,i) = v(:,glob(i))
    end do
    call py_gather_owned(own, buf, root)
    deallocate (own)
end function thp_get_velocities

!> @brief Copy the forces (kcal/mol/Angstrom, -dE/dx) of the last compute_gradient
!> into buf, gathered from their owners (collective).
!>
!> The forces are kept by gradient_tinker (py_frc); MD steps and position
!> changes make them obsolete.
!> @param[in] num_atoms number of atoms of buf, must be n
!> @param[in,out] buf (3,n) forces, (n,3) in C order
!> @param[in] root process receiving them, or negative for every process
!> @return error code: 0 on success, 1 wrong size, 2 no forces for the
!> current positions
!> @ingroup api
function thp_get_forces(num_atoms, buf, root) bind(c, name="thp_get_forces") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use domdec, only: nloc
    use pyoverride, only: py_error, py_frc, py_frc_ok
    implicit none
    integer(c_int), intent(in), value :: num_atoms, root
    real(c_double), intent(inout) :: buf(3,*)
    integer(c_int) :: ierr
    ierr = 0
    if (num_atoms.ne.n) then
       call py_error('get_forces: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    if (.not.py_frc_ok) then
       call py_error('get_forces: no forces for the current positions, call compute_gradient() first')
       ierr = 2
       return
    end if
    call py_gather_owned(py_frc, buf, root)
end function thp_get_forces

!> @brief Set the positions (Angstrom) of all the atoms; those of process 0 are given
!> to every process.
!>
!> Collective over COMM_TINKER. Invalidates the stored forces and, after
!> the domain decomposition, redistributes the atoms (py_redistribute).
!> @param[in] num_atoms number of atoms of buf, must be n
!> @param[in,out] buf (3,n) positions, (n,3) in C order, overwritten by
!>                    those of process 0
!> @return error code: 0 on success, 1 wrong size, or the code of py_redistribute
!> @ingroup api
function thp_set_positions(num_atoms, buf) bind(c, name="thp_set_positions") result(ierr)
    use iso_c_binding
    use atoms, only: x, y, z, n
    use domdec, only: COMM_TINKER
    use pyoverride, only: py_error, py_frc_ok, py_domdec_ready
    use mpi
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(inout) :: buf(3,*)
    integer(c_int) :: ierr
    integer i, jerr
    ierr = 0
    if (num_atoms.ne.n) then
       call py_error('set_positions: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    call MPI_BCAST(buf,3*n,MPI_REAL8,0,COMM_TINKER,jerr)
    do i = 1, n
       x(i) = buf(1,i)
       y(i) = buf(2,i)
       z(i) = buf(3,i)
    end do
    py_frc_ok = .false.
    if (py_domdec_ready) call py_redistribute(ierr)
end function thp_set_positions

!> @brief Set the velocities (Angstrom/ps) of all the atoms; those of process 0 are
!> given to every process (collective).
!> @param[in] num_atoms number of atoms of buf, must be n
!> @param[in,out] buf (3,n) velocities, (n,3) in C order, overwritten by
!>                    those of process 0
!> @return error code: 0 on success, 1 wrong size, 2 before initialize
!> @ingroup api
function thp_set_velocities(num_atoms, buf) bind(c, name="thp_set_velocities") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use domdec, only: COMM_TINKER
    use moldyn, only: v
    use pyoverride, only: py_error
    use mpi
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(inout) :: buf(3,*)
    integer(c_int) :: ierr
    integer jerr
    ierr = 0
    if (num_atoms.ne.n) then
       call py_error('set_velocities: the array must have the number of atoms of the system')
       ierr = 1
       return
    end if
    if (.not.allocated(v)) then
       call py_error('set_velocities: the velocities exist after initialize()')
       ierr = 2
       return
    end if
    call MPI_BCAST(buf,3*n,MPI_REAL8,0,COMM_TINKER,jerr)
    v(:,1:n) = buf(:,1:n)
end function thp_set_velocities

!> @brief Redistribute the atoms among the processes after new positions known to
!> every process.
!>
!> Gives each atom to the process of its domain, with what it carries in
!> reassign (velocities, accelerations, RATTLE reference positions),
!> whatever the distance it moved; then rebuilds the halo, the reciprocal
!> space lists and the neighbor lists, and forgets the induced dipoles of
!> the previous positions. Collective over the processes. Refused with
!> the QTB thermostat (per atom noise).
!> @param[out] ierr 0 on success, 3 with the QTB thermostat
!> @ingroup api
subroutine py_redistribute(ierr)
    use atoms
    use boxes
    use domdec
    use freeze, only: use_rattle
    use moldyn, only: v, a, aalt, aalt2
    use mpi
    use potent, only: use_pmecore
    use pyoverride, only: py_error, py_md_initialized, py_accel_stale
    use qtb, only: qtb_thermostat
    use uprior, only: nualt, nualtshort
    implicit none
    integer ierr
    integer i, iglob, iproc, nprocloc, rankloc, jerr, n_ar, n_br, n_cr
    real*8 xr, yr, zr, ar, br, cr, eps1, eps2
    ierr = 0
    if (qtb_thermostat) then
       call py_error('set_positions: not available with the QTB thermostat (per atom noise)')
       ierr = 3
       return
    end if
!
!     every process gets the positions and the arrays carried by the atoms
!
    call py_share_owned1(x)
    call py_share_owned1(y)
    call py_share_owned1(z)
    if (allocated(v)) call py_share_owned(v)
    if (allocated(a)) call py_share_owned(a)
    if (allocated(aalt)) call py_share_owned(aalt)
    if (allocated(aalt2)) call py_share_owned(aalt2)
    if (use_rattle .and. allocated(xold)) then
       call py_share_owned1(xold)
       call py_share_owned1(yold)
       call py_share_owned1(zold)
    end if
!
!     the owners, as in reassign
!
    if (use_pmecore) then
       nprocloc = ndir
       rankloc = rank_bis
    else
       nprocloc = nproc
       rankloc = rank
    end if
    eps1 = 1.0d-10
    eps2 = 1.0d-8
    na_box = xbox/nxdd
    nb_box = ybox/nydd
    nc_box = zbox/nzdd
    nloc = 0
    if (.not.(use_pmecore .and. rank.ge.ndir)) then
       do iglob = 1, n
          xr = x(iglob)
          yr = y(iglob)
          zr = z(iglob)
          call ctfvec(xr,yr,zr,ar,br,cr)
          call imagefrac(ar,br,cr)
          if (abs(ar-xbox2).lt.eps1) ar = ar-eps2
          if (abs(br-ybox2).lt.eps1) br = br-eps2
          if (abs(cr-zbox2).lt.eps1) cr = cr-eps2
          n_ar = int((ar+xbox2)/na_box)
          n_br = int((br+ybox2)/nb_box)
          n_cr = int((cr+zbox2)/nc_box)
          iproc = n_ar + n_br*nxdd + n_cr*nydd*nxdd
          if (iproc.eq.rankloc) then
             nloc = nloc + 1
             glob(nloc) = iglob
          end if
       end do
    end if
    domlen(rank+1) = nloc
    call orderbuffer(.false.)
    call reassignpme(.false.)
!
!     lists for the new positions, no extrapolation of the induced dipoles
!
    call reinitnl(0)
    call mechanic_up_para(0)
    call allocstep
    call nblist(0)
    nualt = 0
    nualtshort = 0
    if (py_md_initialized) py_accel_stale = .true.
end subroutine py_redistribute

!> @brief Make a (3,n) array known by the owners of the atoms known to all the
!> processes (collective).
!> @param[in,out] arr (3,n) array, valid on output for every atom
!> @ingroup api
subroutine py_share_owned(arr)
    use atoms, only: n
    use domdec, only: nloc, glob, COMM_TINKER
    use mpi
    implicit none
    real*8, intent(inout) :: arr(3,n)
    real*8, allocatable :: tmp(:,:)
    integer i, ierr
    allocate (tmp(3,n))
    tmp = 0d0
    do i = 1, nloc
       tmp(:,glob(i)) = arr(:,glob(i))
    end do
    call MPI_ALLREDUCE(tmp,arr,3*n,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
    deallocate (tmp)
end subroutine py_share_owned

!> @brief Make an (n) array known by the owners of the atoms known to all the
!> processes (collective).
!> @param[in,out] arr (n) array, valid on output for every atom
!> @ingroup api
subroutine py_share_owned1(arr)
    use atoms, only: n
    use domdec, only: nloc, glob, COMM_TINKER
    use mpi
    implicit none
    real*8, intent(inout) :: arr(n)
    real*8, allocatable :: tmp(:)
    integer i, ierr
    allocate (tmp(n))
    tmp = 0d0
    do i = 1, nloc
       tmp(glob(i)) = arr(glob(i))
    end do
    call MPI_ALLREDUCE(tmp,arr,n,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
    deallocate (tmp)
end subroutine py_share_owned1

!> @brief Number of RATTLE distance constraints (keywords RATTLE, RATTLE-DISTANCE).
!> @return nrat, or 0 before the domain decomposition or without RATTLE
!> @ingroup api
function thp_get_n_constraints() bind(c, name="thp_get_n_constraints") result(res)
    use iso_c_binding
    use freeze, only: use_rattle, nrat
    use pyoverride, only: py_domdec_ready
    implicit none
    integer(c_int) :: res
    res = 0
    if (py_domdec_ready .and. use_rattle) res = nrat
end function thp_get_n_constraints

!> @brief Copy the atoms and lengths (Angstrom) of the RATTLE distance constraints.
!> @param[in] num number of constraints, must be that of thp_get_n_constraints
!> @param[out] atoms (2,num) atoms of each constraint, numbered from 1
!> @param[out] lengths (num) constrained distances (Angstrom)
!> @return error code: 0 on success, 1 wrong size, 5 not initialized
!> @ingroup api
function thp_get_constraints(num, atoms, lengths) bind(c, name="thp_get_constraints") result(ierr)
    use iso_c_binding
    use freeze, only: use_rattle, nrat, irat, krat
    use pyoverride, only: py_error, py_not_ready
    implicit none
    integer(c_int), intent(in), value :: num
    integer(c_int), intent(out) :: atoms(2,*)
    real(c_double), intent(out) :: lengths(*)
    integer(c_int) :: ierr
    integer :: m
    ierr = 0
    if (py_not_ready('get_constraints')) then
       ierr = 5
       return
    end if
    m = 0
    if (use_rattle) m = nrat
    if (num.ne.m) then
       call py_error('get_constraints: the arrays must have the number of constraints')
       ierr = 1
       return
    end if
    if (m.eq.0) return
    atoms(:,1:m) = irat(:,1:m)
    lengths(1:m) = krat(1:m)
end function thp_get_constraints

!> @brief Number of degrees of freedom of the dynamics (nfree).
!> @return nfree, or -1 before initialize
!> @ingroup api
function thp_get_n_dof() bind(c, name="thp_get_n_dof") result(res)
    use iso_c_binding
    use mdstuf, only: nfree
    use pyoverride, only: py_md_initialized
    implicit none
    integer(c_int) :: res
    res = -1
    if (py_md_initialized) res = nfree
end function thp_get_n_dof

!> @brief Project the positions onto the RATTLE constraints (SHAKE from the current
!> positions, rattle_positions); the velocities are left as they are.
!>
!> Invalidates the stored forces and accelerations; nothing without RATTLE.
!> @return error code: 0 on success, 5 not initialized
!> @ingroup api
function thp_constrain_positions() bind(c, name="thp_constrain_positions") result(ierr)
    use iso_c_binding
    use freeze, only: use_rattle
    use pyoverride, only: py_not_ready, py_frc_ok, py_accel_stale
    implicit none
    integer(c_int) :: ierr
    ierr = 0
    if (py_not_ready('constrain_positions')) then
       ierr = 5
       return
    end if
    if (.not.use_rattle) return
    call rattle_positions
    py_frc_ok = .false.
    py_accel_stale = .true.
end function thp_constrain_positions

!> @brief Project the velocities onto the RATTLE constraints (rattle2_novir), without
!> the constraint virial of an MD step.
!>
!> Nothing without RATTLE.
!> @return error code: 0 on success, 5 not initialized
!> @ingroup api
function thp_constrain_velocities() bind(c, name="thp_constrain_velocities") result(ierr)
    use iso_c_binding
    use freeze, only: use_rattle
    use moldyn, only: dt
    use pyoverride, only: py_not_ready
    implicit none
    integer(c_int) :: ierr
    ierr = 0
    if (py_not_ready('constrain_velocities')) then
       ierr = 5
       return
    end if
    if (.not.use_rattle) return
    call rattle2_novir(dt)
end function thp_constrain_velocities

!> @brief Copy the message of the last error (empty if none), null terminated, into
!> buf, for the Python exceptions.
!> @param[out] buf character buffer
!> @param[in] buflen size of buf, terminating null included
!> @ingroup api
subroutine thp_last_error(buf, buflen) bind(c, name="thp_last_error")
    use iso_c_binding
    use pyoverride, only: py_errmsg
    implicit none
    character(kind=c_char), intent(out) :: buf(*)
    integer(c_int), intent(in), value :: buflen
    integer :: i, l
    l = min(len_trim(py_errmsg), buflen-1)
    do i = 1, l
        buf(i) = py_errmsg(i:i)
    end do
    buf(l+1) = c_null_char
end subroutine thp_last_error

!> @brief Copy the box lengths (Angstrom) and angles (degrees) into buf.
!> @param[out] buf xbox, ybox, zbox, alpha, beta, gamma
!> @return 0
!> @ingroup api
function thp_get_box(buf) bind(c, name="thp_get_box") result(ierr)
    use iso_c_binding
    use boxes, only: xbox, ybox, zbox, alpha, beta, gamma
    implicit none
    real(c_double), intent(out) :: buf(6)
    integer(c_int) :: ierr
    ierr = 0
    buf = (/ xbox, ybox, zbox, alpha, beta, gamma /)
end function thp_get_box

!> @brief Give the MPI communicator of the run (Fortran handle) from Python.
!>
!> Only before init_tinker: Tinker-HP then works within it
!> (comm_universe) instead of MPI_COMM_WORLD.
!> @param[in] fcomm Fortran handle of the communicator
!> @return error code: 0 on success, 1 Tinker-HP already started
!> @ingroup api
function thp_set_comm(fcomm) bind(c, name="thp_set_comm") result(ierr)
    use iso_c_binding
    use domdec, only: comm_universe, comm_universe_set
    use pyoverride, only: py_error, py_tinker_started
    implicit none
    integer(c_int), intent(in), value :: fcomm
    integer(c_int) :: ierr
    ierr = 0
    if (py_tinker_started) then
       call py_error('the communicator must be given before Tinker-HP starts (first Simulation)')
       ierr = 1
       return
    end if
    comm_universe = fcomm
    comm_universe_set = .true.
end function thp_set_comm

!> @brief Call MPI_Finalize if Tinker-HP initialized MPI (Python calls it at exit).
!>
!> A run left unfinished (an error before finalize()) still holds MPI
!> resources (shared memory windows, communicators): it then exits without
!> MPI_Finalize, as an error stop does.
!> @ingroup api
subroutine thp_finalize_mpi() bind(c, name="thp_finalize_mpi")
    use mpi
    use pyoverride, only: py_mpi_owned, py_tinker_started, py_tinker_finalized
    implicit none
    integer :: ierr
    logical :: is_final
    if (.not.py_mpi_owned) return
!
!   a run left unfinished (an error before finalize()) still holds MPI
!   resources (shared memory windows, communicators): exit without
!   MPI_Finalize, as an error stop does
!
    if (py_tinker_started .and. .not.py_tinker_finalized) return
    call MPI_FINALIZED(is_final, ierr)
    if (.not.is_final) call MPI_FINALIZE(ierr)
end subroutine thp_finalize_mpi

!
!     QM/MM (CPU extension, see tinkerhp.h)
!
!> @brief Set the QM region (isqm, nqm), before initialize only.
!>
!> kcharge, kmpole and kpolar then give the QM atoms no MM charge,
!> multipole or polarizability. covalent nonzero allows bonds across the
!> boundary (link atoms, qm_covalent).
!> @param[in] nids number of QM atoms
!> @param[in] ids QM atoms, numbered from 1
!> @param[in] covalent nonzero if bonds may cross the QM/MM boundary
!> @return error code: 0 on success, 1 atom out of range, 5 after initialize
!> @ingroup qmmm
function thp_set_qm_atoms(nids, ids, covalent) bind(c, name="thp_set_qm_atoms") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use pyoverride, only: py_error, py_md_initialized
    use qmmm, only: nqm, isqm, qm_covalent
    implicit none
    integer(c_int), intent(in), value :: nids, covalent
    integer(c_int), intent(in) :: ids(*)
    integer(c_int) :: ierr
    integer :: i
    character(len=16) :: s

    ierr = 0
    if (py_md_initialized) then
        call py_error('set_qm_atoms: the QM region must be set before initialize()')
        ierr = 5
        return
    end if
    do i = 1, nids
        if (ids(i) < 1 .or. ids(i) > n) then
            write (s,'(i0)') ids(i)
            call py_error('set_qm_atoms: QM atom out of range: '//trim(s))
            ierr = 1
            return
        end if
    end do
    if (allocated(isqm)) deallocate(isqm)
    allocate(isqm(n))
    isqm = .false.
    do i = 1, nids
        isqm(ids(i)) = .true.
    end do
    nqm = count(isqm)
    qm_covalent = covalent /= 0
end function thp_set_qm_atoms

!> @brief Check that the energy terms and the QM region are supported by QM/MM.
!>
!> Refuses polarization with another solver than polar-alg 1 or 2 or with
!> short range polarization, charge penetration, charge transfer and charge
!> flux and, unless the QM region is covalent, QM regions that cut a
!> molecule (a bond or a multipole frame across the boundary).
!> @return error code: 0 if none, 1 otherwise (with the message)
!> @ingroup qmmm
function thp_qmmm_check_terms() bind(c, name="thp_qmmm_check_terms") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use couple, only: n12, i12
    use mpole, only: npole, ipole, zaxis, xaxis, yaxis
    use polpot, only: polalg
    use potent
    use pyoverride, only: py_error
    use qmmm, only: nqm, isqm, qm_covalent
    implicit none
    integer(c_int) :: ierr
    integer :: i, j, k, frame(3)
    character(len=64) :: s

    ierr = 0
    if (nqm .eq. 0) return
    if (use_polar) then
        if ((polalg .ne. 1 .and. polalg .ne. 2) .or. use_polarshortreal) then
            call py_error('polarizable QM/MM needs polar-alg 1 or 2 (no TCG, divide and&
            & conquer or short-range polarization)')
            ierr = 1
            return
        end if
    end if
    if (use_chgpen .or. use_chgtrn .or. use_chgflx) then
        call py_error('QM/MM only supports point charges and point multipoles (no&
        & charge penetration, charge transfer or charge flux)')
        ierr = 1
        return
    end if
    if (qm_covalent) return
    do i = 1, n
        if (.not. isqm(i)) cycle
        do j = 1, n12(i)
            if (.not. isqm(i12(j,i))) then
                write (s,'(i0,1x,i0)') i, i12(j,i)
                call py_error('the QM region must be made of whole molecules, it cuts&
                & the bond '//trim(s)//' (set_qm_atoms(..., covalent=True) for link atoms)')
                ierr = 1
                return
            end if
        end do
    end do
    if (use_mpole) then
        do k = 1, npole
            i = ipole(k)
            if (isqm(i)) cycle
            frame = [zaxis(k), xaxis(k), yaxis(k)]
            do j = 1, 3
                if (frame(j) .le. 0) cycle
                if (isqm(frame(j))) then
                    write (s,'(i0," uses the QM atom ",i0)') i, frame(j)
                    call py_error('the QM region must be made of whole molecules: the&
                    & multipole frame of MM atom '//trim(s))
                    ierr = 1
                    return
                end if
            end do
        end do
    end if
end function thp_qmmm_check_terms

!> @brief Set (or remove, with a null pointer) the QM/MM callback of energy and
!> gradient, see qmmm_hook in qmmm_far.f90.
!> @param[in] fptr C function pointer of the callback, or null
!> @ingroup qmmm
subroutine thp_set_qmmm_hook(fptr) bind(c, name="thp_set_qmmm_hook")
    use iso_c_binding
    use qmmm, only: qmmm_hookptr, use_qmmm_hook
    implicit none
    type(c_funptr), intent(in), value :: fptr
    qmmm_hookptr = fptr
    use_qmmm_hook = c_associated(fptr)
end subroutine thp_set_qmmm_hook

!> @brief Smallest box length (Angstrom) the QM/MM callback accepts: the
!> Monte Carlo barostat (pmonte) rejects the trial boxes below it without
!> evaluating them. Local.
!> @param[in] boxmin smallest box length, 0 for no limit
!> @ingroup qmmm
subroutine thp_qmmm_set_box_limit(boxmin) bind(c, name="thp_qmmm_set_box_limit")
    use iso_c_binding
    use qmmm, only: qmmm_boxmin
    implicit none
    real(c_double), intent(in), value :: boxmin
    qmmm_boxmin = boxmin
end subroutine thp_qmmm_set_box_limit

!> @brief Number of bonds nbond of the system, after initialize.
!> @return nbond
!> @ingroup qmmm
function thp_get_n_bonds() bind(c, name="thp_get_n_bonds") result(nb)
    use iso_c_binding
    use bond, only: nbond
    implicit none
    integer(c_int) :: nb
    nb = nbond
end function thp_get_n_bonds

!> @brief Copy the atoms and equilibrium lengths of the bonds, after initialize.
!> @param[in] nb number of bonds, must be nbond
!> @param[out] ib (2,nb) atoms of each bond, numbered from 1
!> @param[out] r0 (nb) equilibrium lengths (Angstrom, zero without bond
!>                stretching parameter)
!> @return error code: 0 on success, 1 wrong size
!> @ingroup qmmm
function thp_get_bonds(nb, ib, r0) bind(c, name="thp_get_bonds") result(ierr)
    use iso_c_binding
    use bond, only: nbond, ibnd, bl
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: nb
    integer(c_int), intent(out) :: ib(2,*)
    real(c_double), intent(out) :: r0(*)
    integer(c_int) :: ierr

    ierr = 0
    if (nb /= nbond) then
        call py_error('get_bonds: the arrays must have the number of bonds')
        ierr = 1
        return
    end if
    if (nb == 0) return
    ib(1:2,1:nb) = ibnd(1:2,1:nb)
    r0(1:nb) = bl(1:nb)
end function thp_get_bonds

!> @brief MM multipoles of each atom in the global frame, zero for the QM atoms.
!>
!> mult(10,n) = (q, mu, theta xx yy zz xy xz yz) in e Angstrom^k, with
!> \f$\theta = \frac{1}{2}(3 r r - r^2 I)\f$: the partial charges plus the
!> rotated permanent multipoles (rotmat, rotsite update rpole). For the
!> positions known to the process (all of them in the QM/MM callback).
!> @param[in] num_atoms number of atoms of mult, must be n
!> @param[out] mult (10,n) multipoles
!> @return error code: 0 on success, 1 wrong size
!> @ingroup qmmm
function thp_get_mm_multipoles(num_atoms, mult) bind(c, name="thp_get_mm_multipoles") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use charge, only: chglist, pchg
    use mpole, only: npole, ipole, rpole
    use potent, only: use_charge, use_mpole
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(out) :: mult(10,*)
    integer(c_int) :: ierr
    integer :: i, k
    real*8 :: a(3,3)

    ierr = 0
    if (num_atoms /= n) then
        call py_error('get_mm_multipoles: the array must have the number of atoms of the system')
        ierr = 1
        return
    end if
    mult(:,1:n) = 0.0d0
    if (use_charge) then
        do i = 1, n
            if (chglist(i) > 0) mult(1,i) = pchg(chglist(i))
        end do
    end if
    if (use_mpole) then
        do k = 1, npole
            i = ipole(k)
            call rotmat(k, i, a)
            call rotsite(k, a)
            mult(1,i) = mult(1,i) + rpole(1,k)
            mult(2:4,i) = rpole(2:4,k)
            ! rpole holds theta/3: xx, yy, zz, xy, xz, yz
            mult(5:10,i) = 3.0d0 * rpole([5,9,13,6,7,10],k)
        end do
    end if
end function thp_get_mm_multipoles

!> @brief Derivatives with respect to elambda of the MM multipoles of the atoms, in
!> the layout of thp_get_mm_multipoles.
!>
!> For the mutated atoms, their charges (pchg_orig) and multipoles
!> (pole_orig) before the scaling by elambda (altelec), in the global
!> frame; zero for the other atoms and for the QM atoms.
!> @param[in] num_atoms number of atoms of mult, must be n
!> @param[out] mult (10,n) multipole derivatives
!> @return error code: 0 on success, 1 wrong size
!> @ingroup qmmm
function thp_get_mm_lambda_multipoles(num_atoms, mult) bind(c, name="thp_get_mm_lambda_multipoles") result(ierr)
    use iso_c_binding
    use atoms, only: n
    use charge, only: nion, iion, pchg_orig
    use mpole, only: npole, ipole, pole_orig
    use mutant, only: nmut, mut
    use potent, only: use_charge, use_mpole
    use pyoverride, only: py_error
    use qmmm, only: nqm, isqm
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(out) :: mult(10,*)
    integer(c_int) :: ierr
    integer :: i, k
    real*8 :: a(3,3), rp(13)

    ierr = 0
    if (num_atoms /= n) then
        call py_error('get_mm_lambda_multipoles: the array must have the number of atoms of the system')
        ierr = 1
        return
    end if
    mult(:,1:n) = 0.0d0
    if (nmut .eq. 0) return
    if (use_charge) then
        do k = 1, nion
            i = iion(k)
            if (.not. mut(i)) cycle
            if (nqm > 0) then
                if (isqm(i)) cycle
            end if
            mult(1,i) = pchg_orig(k)
        end do
    end if
    if (use_mpole) then
        do k = 1, npole
            i = ipole(k)
            if (.not. mut(i)) cycle
            if (nqm > 0) then
                if (isqm(i)) cycle
            end if
            call rotmat(k, i, a)
            call rotmpole(pole_orig(:,k), a, rp)
            mult(1,i) = mult(1,i) + rp(1)
            mult(2:4,i) = rp(2:4)
            ! rp holds theta/3: xx, yy, zz, xy, xz, yz
            mult(5:10,i) = 3.0d0 * rp([5,9,13,6,7,10])
        end do
    end if
end function thp_get_mm_lambda_multipoles

!> @brief Give the QM-MM part of dE/delambda (kcal/mol) of the current QM/MM
!> callback (deqmmm), the same on every process.
!>
!> The gradient adds it to the derivatives (thp_get_lambda_derivatives,
!> Colvars); see qmmm_hook_add.
!> @param[in] de QM-MM dE/delambda (kcal/mol)
!> @ingroup qmmm
subroutine thp_qmmm_set_delambdae(de) bind(c, name="thp_qmmm_set_delambdae")
    use iso_c_binding
    use qmmm, only: deqmmm
    implicit none
    real(c_double), intent(in), value :: de
    deqmmm = de
end subroutine thp_qmmm_set_delambdae

!> @brief Polarizability of each atom in Angstrom^3 (0 without polarization, and for
!> the QM atoms).
!> @param[in] num_atoms number of atoms of alpha, must be n
!> @param[out] alpha (n) polarizabilities (Angstrom^3)
!> @return error code: 0 on success, 1 wrong size
!> @ingroup qmmm
function thp_get_polarizabilities(num_atoms, alpha) bind(c, name="thp_get_polarizabilities")&
    & result(ierr)
    use iso_c_binding
    use atoms, only: n
    use mpole, only: npole, ipole
    use polar, only: polarity
    use potent, only: use_polar
    use pyoverride, only: py_error
    implicit none
    integer(c_int), intent(in), value :: num_atoms
    real(c_double), intent(out) :: alpha(*)
    integer(c_int) :: ierr
    integer :: k

    ierr = 0
    if (num_atoms /= n) then
        call py_error('get_polarizabilities: the array must have the number of atoms of the system')
        ierr = 1
        return
    end if
    alpha(1:n) = 0.0d0
    if (.not. use_polar) return
    do k = 1, npole
        alpha(ipole(k)) = polarity(k)
    end do
end function thp_get_polarizabilities

!> @brief Nonbonded energy terms of the last evaluation (kcal/mol, summed over the
!> processes): van der Waals, charges, multipoles, polarization.
!> @param[out] terms ev, ec, em, ep
!> @return 0
!> @ingroup qmmm
function thp_get_energy_terms(terms) bind(c, name="thp_get_energy_terms") result(ierr)
    use iso_c_binding
    use energi, only: ev, ec, em, ep
    implicit none
    real(c_double), intent(out) :: terms(4)
    integer(c_int) :: ierr
    ierr = 0
    terms = [ev, ec, em, ep]
end function thp_get_energy_terms

!> @brief Address of the atomic numbers of the atoms (atomic).
!> @return C pointer to atomic(1), null if not associated
!> @ingroup qmmm
function thp_ptr_atomic() bind(c, name="thp_ptr_atomic") result(ptr)
    use iso_c_binding
    use atmtyp, only: atomic
    implicit none
    type(c_ptr) :: ptr
    ptr = c_null_ptr
    if (associated(atomic)) ptr = c_loc(atomic(1))
end function thp_ptr_atomic

!> @brief Electrostatic factor of the force field and unit conversions.
!> @param[out] c electric/dielec (kcal/mol Angstrom/e^2), bohr (Angstrom
!>               per Bohr) and hartree (kcal/mol per Hartree)
!> @return 0
!> @ingroup qmmm
function thp_get_coulomb_constants(c) bind(c, name="thp_get_coulomb_constants") result(ierr)
    use iso_c_binding
    use chgpot, only: electric, dielec
    use units, only: bohr, hartree
    implicit none
    real(c_double), intent(out) :: c(3)
    integer(c_int) :: ierr
    ierr = 0
    c = [electric / dielec, bohr, hartree]
end function thp_get_coulomb_constants

!> @brief Ewald coefficient aewald of the charges (1/Angstrom), 0 without reciprocal space.
!> @return aewald
!> @ingroup qmmm
function thp_get_ewald_coefficient() bind(c, name="thp_get_ewald_coefficient") result(res)
    use iso_c_binding
    use ewald, only: aewald
    implicit none
    real(c_double) :: res
    res = aewald
end function thp_get_ewald_coefficient

!> @brief Set dt (ps) and the quantities derived from it, without checks.
!>
!> The thermostat and barostat coupling times (tautemp, taupres) are kept
!> at least dt. After initialize, the numbers of inner steps of the
!> multiple time step integrators (respa_ratios) are recomputed from their
!> inner time steps in ps (py_ps_dshort, py_ps_dinter), which thus stay
!> those chosen. The neighbor list update interval (ineigup) and the time
!> step of PLUMED keep the values of initialize.
!> An external routine, not in the module pyoverride: it calls respa_ratios
!> (mdinit.f90), and the module is also linked into the programs.
!> @param[in] dt_ps time step (ps)
!> @ingroup api
subroutine py_set_dt(dt_ps)
        use bath, only: tautemp, taupres
        use moldyn, only: dt, dshort, dinter
        use pyoverride, only: py_md_initialized, py_ps_dshort, py_ps_dinter
        use iso_c_binding, only: c_double
        implicit none
        real(c_double), intent(in) :: dt_ps
        dt = dt_ps
!
!     enforce bounds on thermostat and barostat coupling times
!
        tautemp = max(tautemp,dt)
        taupres = max(taupres,dt)
!
!     keep the inner time steps (dshort and dinter hold step ratios
!     after mdinit)
!
        if (py_md_initialized) then
            dshort = py_ps_dshort
            dinter = py_ps_dinter
            call respa_ratios
        end if
    end subroutine py_set_dt
