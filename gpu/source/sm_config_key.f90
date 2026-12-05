!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
#include "tinker_macro.h"

submodule (config) config_key
   use iounit    ,only: iout
   use status    ,only: status_missing_argument, status_invalid_argument &
                 ,clear_status, set_status, failed
   implicit none
   ! width of one numeric or logical token of a Keyword record value
   integer, parameter :: ValueWidth = 40
contains

   module subroutine discover_key(raw_cli, configuration, status_value, extra_lines)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      ! keyfile lines of an embedding program (C interface), read after
      ! those of the keyfile so that they take precedence
      character(len=*), intent(in), optional :: extra_lines(:)
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      character(len=raw_cli_length) :: explicit_key
      integer :: value_count, i, candidate_origin
      logical :: explicit_key_requested, exists

      call clear_status(status_value)
      if (configuration%key_discovered) return
      call retire_config()

      call parse_common_cli(raw_cli, configuration%xyz_path, values, value_count, status_value)
      if (failed(status_value)) return

      call xyz_base(configuration%xyz_path, configuration%xyz_base_length, &
         configuration%xyz_directory_length)
      explicit_key_requested = .false.
      explicit_key = ''
      do i = 1, raw_cli%count
         if (.not.key_option(raw_cli%argument(i))) cycle
         explicit_key_requested = .true.
         if (i == raw_cli%count) then
            call set_status(status_value, status_missing_argument, &
               'You Need To Enter the Keyfile Name')
            return
         end if
         explicit_key = raw_cli%argument(i+1)
      end do

      configuration%key_count = 0
      configuration%key_line = ''
      configuration%key_found = .false.
      configuration%key_origin = key_from_none
      configuration%key_path = ''
      if (explicit_key_requested) then
         configuration%key_path = explicit_key
         call suffix(configuration%key_path, 'key', 'old')
         inquire(file=configuration%key_path, exist=exists)
         if (.not.exists) then
            call set_status(status_value, status_invalid_argument, &
               'Keyfile Specified on Command Line was not Found')
            return
         end if
         candidate_origin = key_from_cli
      else
         configuration%key_path = configuration%xyz_path(1:configuration%xyz_base_length)//'.key'
         call version(configuration%key_path, 'old')
         inquire(file=configuration%key_path, exist=exists)
         candidate_origin = key_from_xyz
         if (.not.exists) then
            if (configuration%xyz_directory_length == 0) then
               configuration%key_path = 'tinker.key'
            else
               configuration%key_path = configuration%xyz_path(1: &
                  configuration%xyz_directory_length)//'tinker.key'
            end if
            call version(configuration%key_path, 'old')
            inquire(file=configuration%key_path, exist=exists)
            candidate_origin = key_from_working_dir
         end if
      end if

      configuration%key_found = exists
      if (exists) configuration%key_origin = candidate_origin
      if (exists) then
         call read_key_file(configuration, status_value)
         if (failed(status_value)) return
      end if
      if (present(extra_lines)) then
         do i = 1, size(extra_lines)
            if (configuration%key_count + 1 >= maxkey) then
               call set_status(status_value, status_invalid_argument, 'Keyfile Too Large; Increase MAXKEY')
               return
            end if
            configuration%key_count = configuration%key_count + 1
            configuration%key_line(configuration%key_count) = extra_lines(i)
         end do
      end if
      if (exists .or. present(extra_lines)) then
         call echo_key_comments(configuration)
         call discover_early_key_values(configuration, status_value)
         if (failed(status_value)) return
      end if
      configuration%key_discovered = .true.
      call publish_config(configuration)
   end subroutine discover_key

   module subroutine discover_prm(raw_cli, configuration, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: values(max_raw_cli_args), prm_path, paramdir
      character(len=20) :: keyword
      character(len=raw_cli_length) :: record, string
      integer :: value_count, i, next, length
      logical :: exists

      call clear_status(status_value)
      configuration%prm_count = 0
      configuration%prm_path = ''
      configuration%prm_line = ''
      if (len_trim(configuration%xyz_path) == 0) then
         call set_status(status_value, status_missing_argument, &
            'You Need To Enter the Coordinate File Name')
         return
      end if
      prm_path = configuration%xyz_path(1:configuration%xyz_base_length)//'.prm'
      do i = 1, configuration%key_count
         record = configuration%key_line(i)
         next = 1
         call gettext(record, keyword, next)
         call upcase(keyword)
         if (trim(keyword) /= 'PARAMETERS') cycle
         string = record(next:raw_cli_length)
         next = 1
         call getstring(string, prm_path, next)
         if (next == 1) call gettext(string, prm_path, next)
      end do
      ! TINKER_PARAMS is the directory of a relative parameter file path
      call get_environment_variable('TINKER_PARAMS', paramdir, length)
      if (length /= 0 .and. prm_path(1:1) /= '/') &
         prm_path = trim(paramdir)//'/'//trim(prm_path)
      call suffix(prm_path, 'prm', 'old')
      inquire(file=prm_path, exist=exists)
      if (.not.exists) then
         call parse_common_cli(raw_cli, record, values, value_count, status_value)
         if (failed(status_value)) return
         if (value_count > 0) then
            prm_path = values(1)
            call suffix(prm_path, 'prm', 'old')
            inquire(file=prm_path, exist=exists)
         end if
      end if
      if (.not.exists) then
         call set_status(status_value, status_invalid_argument, &
            'You need to Specify the parameter file in the keyfile or in the command line !')
         return
      end if
      configuration%prm_path = prm_path
      configuration%prm_count = 0
      configuration%prm_line = ''
      call read_prm_file(configuration, status_value)
   end subroutine discover_prm

   ! The ordered transaction: potential defaults, then readprm on the PRM
   ! records filled here, then prmkey on each KEY line. It is the only writer
   ! of the PRM records that readprm consumes.
   module subroutine apply_defaults_prm_key(configuration, status_value)
      use params, only: nprm, prmline
      use potent, only: use_mpole, use_polar
      implicit none
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      integer :: i

      call clear_status(status_value)
      if (len_trim(configuration%prm_path) == 0) then
         call set_status(status_value, status_invalid_argument, 'Parameter File was not Discovered')
         return
      end if
      call validate_ndir_keywords(configuration, status_value)
      if (failed(status_value)) return
      call set_potential_defaults()
      call initprm
      nprm = configuration%prm_count
      prmline = ''
      if (nprm > 0) prmline(1:nprm) = configuration%prm_line(1:nprm)
      call readprm
      do i = 1, configuration%key_count
         call prmkey(configuration%key_line(i))
      end do
      configuration%complete = .true.
      call publish_config(configuration)
   end subroutine apply_defaults_prm_key

   module subroutine set_potential_defaults()
      use potent
      implicit none

      use_bond       = .true.
      use_angle      = .true.
      use_strbnd     = .true.
      use_urey       = .true.
      use_angang     = .true.
      use_opbend     = .true.
      use_opdist     = .true.
      use_improp     = .true.
      use_imptor     = .true.
      use_tors       = .true.
      use_pitors     = .true.
      use_angtor     = .true.
      use_strtor     = .true.
      use_tortor     = .true.
      use_vdw        = .true.
      use_vdwshort   = .false.
      use_vdwlong    = .false.
      use_charge     = .true.
      use_cshortreal = .false.
      use_clong      = .false.
      use_creal      = .true.
      use_crec       = .true.
      use_cself      = .true.
      use_mpole      = .true.
      use_mpoleshortreal = .false.
      use_mpolelong      = .false.
      use_mreal      = .true.
      use_mrec       = .true.
      use_mself      = .true.
      use_polar      = .true.
      use_preal      = .true.
      use_prec       = .true.
      use_pself      = .true.
      use_polarshortreal = .false.
      use_solv       = .false.
      use_geom       = .true.
      use_extra      = .false.
      use_emtp       = .false.
      use_repulsshort    = .false.
      use_repulslong     = .false.
      use_repuls         = .true.
      use_disp           = .true.
      use_dispshortreal  = .false.
      use_displong   = .false.
      use_dispreal   = .true.
      use_disprec    = .true.
      use_dispself   = .true.
      use_chgtrn      = .true.
      use_chgflx      = .true.
      use_lambdadyn   = .false.
      use_OSRW        = .false.
      fuse_chglj      = .false.
      fuse_bonded     = .false.
      use_mlpot       = .false.

      use_mlpot_only    = .false.
      use_ml_embedding  = .false.
      use_embd_potoff   = .false.
      use_embd_bond     = .true.
      use_embd_angle    = .true.
      use_embd_strbnd   = .true.
      use_embd_urey     = .true.
      use_embd_angang   = .true.
      use_embd_opbend   = .true.
      use_embd_opdist   = .true.
      use_embd_improp   = .true.
      use_embd_imptor   = .true.
      use_embd_tors     = .true.
      use_embd_pitors   = .true.
      use_embd_strtor   = .true.
      use_embd_tortor   = .true.

      bonded_l             = .true.
      shortnonbonded_l     = .false.
      nonbonded_l          = .true.
      PotentialAll         = .true.
      PotentialAmoeba      = .false.
      PotentialAmoeba18    = .false.
      PotentialWaterAmoeba = .false.
      PotentialWaterCharmm = .false.
      PotentialCharmm      = .false.
   end subroutine set_potential_defaults

   module subroutine report_retired_keywords(configuration)
      use mpi, only: MPI_COMM_WORLD, MPI_Comm_rank, MPI_Initialized
      implicit none
      type(config_t), intent(in) :: configuration
      integer :: ierr, world_rank
      logical :: mpi_ready

      if (.not.configuration%noversion_seen) return
      world_rank = 0
      call MPI_Initialized(mpi_ready, ierr)
      if (mpi_ready) call MPI_Comm_rank(MPI_COMM_WORLD, world_rank, ierr)
      if (world_rank == 0) write(iout, '(/,a)') &
         ' NOTICE: keyword NOVERSION is retired and has no effect; output files are always versioned'
   end subroutine report_retired_keywords

   subroutine read_key_file(configuration, status_value)
      implicit none
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      integer :: key_unit, io_status

      call clear_status(status_value)
      open(newunit=key_unit, file=configuration%key_path, status='old', &
         action='read', iostat=io_status)
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, 'Unable to Read Keyfile')
         return
      end if
      do
         read(key_unit, '(a)', iostat=io_status) configuration%key_line(configuration%key_count+1)
         if (io_status < 0) exit
         if (io_status /= 0) then
            close(key_unit)
            call set_status(status_value, status_invalid_argument, 'Unable to Read Keyfile')
            return
         end if
         configuration%key_count = configuration%key_count + 1
         if (configuration%key_count >= maxkey) then
            close(key_unit)
            call set_status(status_value, status_invalid_argument, 'Keyfile Too Large; Increase MAXKEY')
            return
         end if
      end do
      close(key_unit)
   end subroutine read_key_file

   subroutine echo_key_comments(configuration)
      implicit none
      type(config_t), intent(in) :: configuration
      character(len=240) :: record, keyword, comment
      integer :: i, next, length, trimtext
      logical :: header

      header = .true.
      do i = 1, configuration%key_count
         next = 1
         record = configuration%key_line(i)
         call gettext(record, keyword, next)
         call upcase(keyword)
         if (keyword(1:5) /= 'ECHO ') cycle
         comment = record(next:240)
         length = trimtext(comment)
         if (header) then
            header = .false.
            write (iout, 10)
10          format ()
         end if
         if (length == 0) then
            write (iout, 20)
20          format ()
         else
            write (iout, '(a)') comment(1:length)
         end if
      end do
   end subroutine echo_key_comments

   subroutine read_prm_file(configuration, status_value)
      implicit none
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      integer :: prm_unit, io_status

      call clear_status(status_value)
      open(newunit=prm_unit, file=configuration%prm_path, status='old', &
         action='read', iostat=io_status)
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, 'Unable to Read Parameter File')
         return
      end if
      do
         if (configuration%prm_count >= maxprm) then
            close(prm_unit)
            call set_status(status_value, status_invalid_argument, &
               'Parameter File Too Large; Increase MAXPRM')
            return
         end if
         read(prm_unit, '(a)', iostat=io_status) &
            configuration%prm_line(configuration%prm_count+1)
         if (io_status < 0) exit
         if (io_status /= 0) then
            close(prm_unit)
            call set_status(status_value, status_invalid_argument, 'Unable to Read Parameter File')
            return
         end if
         configuration%prm_count = configuration%prm_count + 1
      end do
      close(prm_unit)
   end subroutine read_prm_file

   subroutine validate_ndir_keywords(configuration, status_value)
      implicit none
      type(config_t), intent(in) :: configuration
      type(status_t), intent(out) :: status_value
      character(len=20) :: keyword
      character(len=raw_cli_length) :: record, value
      integer :: i, next, io_status, ndir_value

      call clear_status(status_value)
      do i = 1, configuration%key_count
         record = configuration%key_line(i)
         next = 1
         call gettext(record, keyword, next)
         call upcase(keyword)
         if (trim(keyword) /= 'NDIR-BLOCK' .and. trim(keyword) /= 'NDIR-ASYNC-BLOCK') cycle
         value = record(next:raw_cli_length)
         read(value, *, iostat=io_status) ndir_value
         if (io_status /= 0) then
            call set_status(status_value, status_invalid_argument, 'Invalid NDIR Value')
            return
         end if
      end do
   end subroutine validate_ndir_keywords

   subroutine discover_early_key_values(configuration, status_value)
      implicit none
      type(config_t), intent(inout) :: configuration
      type(status_t), intent(out) :: status_value
      character(len=20) :: keyword
      character(len=raw_cli_length) :: record, value
      integer :: i, next, io_status

      call clear_status(status_value)
      configuration%minimize_xyz_enabled = .true.
      configuration%noversion_seen = .false.
      configuration%dcd_enabled = .false.
      configuration%replicas_enabled = .false.
      configuration%pme_enabled = .false.
      configuration%pme_processes = 0
      configuration%replica_count = 0
      do i = 1, configuration%key_count
         record = configuration%key_line(i)
         next = 1
         call gettext(record, keyword, next)
         call upcase(keyword)
         value = record(next:raw_cli_length)
         select case (trim(keyword))
         case ('NO-MINIMIZE-XYZ')
            configuration%minimize_xyz_enabled = .false.
         case ('NOVERSION')
            configuration%noversion_seen = .true.
         case ('DCDIO')
            configuration%dcd_enabled = .true.
         case ('PME-PROCS')
            read(value, *, iostat=io_status) configuration%pme_processes
            if (io_status /= 0 .or. configuration%pme_processes == 0) then
               call set_status(status_value, status_invalid_argument, 'Invalid PME-PROCS Value')
               return
            end if
            configuration%pme_enabled = .true.
         case ('REPLICAS')
            read(value, *, iostat=io_status) configuration%replica_count
            if (io_status /= 0) then
               call set_status(status_value, status_invalid_argument, 'Invalid REPLICAS Value')
               return
            end if
            configuration%replicas_enabled = .true.
         end select
      end do
   end subroutine discover_early_key_values

   ! ---------------------------------------------------------------------
   !  Keyword lookup interface (declared in config)
   ! ---------------------------------------------------------------------

   module logical function has_key(keyword, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      integer :: matches, record_index

      record_index = 0
      if (.not.present(occurrence)) then
         call locate_key(keyword, 0, matches, record_index, text)
      else if (occurrence >= 1) then
         call locate_key(keyword, occurrence, matches, record_index, text)
      end if
      has_key = record_index > 0
      if (present(index)) index = record_index
   end function has_key

   module integer function count_key(keyword)
      implicit none
      character(len=*), intent(in) :: keyword
      character(len=raw_cli_length) :: text
      integer :: record_index

      call locate_key(keyword, 0, count_key, record_index, text)
   end function count_key

   module integer function count_key_records()
      implicit none

      count_key_records = 0
      if (allocated(current_config)) count_key_records = current_config%key_count
   end function count_key_records

   module subroutine fetch_key_record(i, record, status)
      implicit none
      integer, intent(in) :: i
      character(len=*), intent(out) :: record
      type(status_t), intent(out) :: status

      call clear_status(status)
      record = ''
      if (i < 1 .or. i > count_key_records()) then
         call set_status(status, status_invalid_argument, 'Keyword record index out of range')
         return
      end if
      record = current_config%key_line(i)
   end subroutine fetch_key_record

   module subroutine fetch_key_text(keyword, value, status, default, occurrence, index, &
         continuation)
      implicit none
      character(len=*), intent(in) :: keyword
      character(len=*), intent(inout) :: value
      type(status_t), intent(out) :: status
      character(len=*), intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=*), intent(out), optional :: continuation(:)
      character(len=raw_cli_length) :: text
      integer :: record_index, i
      logical :: found

      if (present(continuation)) continuation = ''
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      if (present(continuation)) then
         if (record_index + size(continuation) > current_config%key_count) then
            call set_status(status, status_invalid_argument, &
               'Missing continuation records after keyword '//trim(keyword))
            return
         end if
         do i = 1, size(continuation)
            continuation(i) = current_config%key_line(record_index+i)
         end do
      end if
      value = text
   end subroutine fetch_key_text

   module subroutine fetch_key_logical(keyword, value, status, default, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      logical, intent(inout) :: value
      type(status_t), intent(out) :: status
      logical, intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: token(1)
      integer :: record_index, token_count, io_status, as_integer
      logical :: found, as_logical

      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      call split_value(text, token, token_count)
      as_integer = 0
      read(token(1), *, iostat=io_status) as_integer
      if (io_status == 0) then
         value = btest(as_integer, 0)
         return
      end if
      as_logical = value
      read(token(1), *, iostat=io_status) as_logical
      if (io_status /= 0) then
         call reject_value(keyword, token(1), status)
         return
      end if
      value = as_logical
   end subroutine fetch_key_logical

   module subroutine fetch_key_int(keyword, value, status, default, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(inout) :: value
      type(status_t), intent(out) :: status
      integer, intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: token(1)
      integer :: record_index, token_count, io_status, parsed
      logical :: found

      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      call split_value(text, token, token_count)
      parsed = value
      read(token(1), *, iostat=io_status) parsed
      if (io_status /= 0) then
         call reject_value(keyword, token(1), status)
         return
      end if
      value = parsed
   end subroutine fetch_key_int

   module subroutine fetch_key_int8(keyword, value, status, default, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer(8), intent(inout) :: value
      type(status_t), intent(out) :: status
      integer(8), intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: token(1)
      integer :: record_index, token_count, io_status
      integer(8) :: parsed
      logical :: found

      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      call split_value(text, token, token_count)
      parsed = value
      read(token(1), *, iostat=io_status) parsed
      if (io_status /= 0) then
         call reject_value(keyword, token(1), status)
         return
      end if
      value = parsed
   end subroutine fetch_key_int8

   module subroutine fetch_key_real4(keyword, value, status, default, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      real(4), intent(inout) :: value
      type(status_t), intent(out) :: status
      real(4), intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: token(1)
      integer :: record_index, token_count, io_status
      real(4) :: parsed
      logical :: found

      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      call split_value(text, token, token_count)
      parsed = value
      read(token(1), *, iostat=io_status) parsed
      if (io_status /= 0) then
         call reject_value(keyword, token(1), status)
         return
      end if
      value = parsed
   end subroutine fetch_key_real4

   module subroutine fetch_key_real8(keyword, value, status, default, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      real(8), intent(inout) :: value
      type(status_t), intent(out) :: status
      real(8), intent(in), optional :: default
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: token(1)
      integer :: record_index, token_count, io_status
      real(8) :: parsed
      logical :: found

      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (present(default)) value = default
         return
      end if
      call split_value(text, token, token_count)
      parsed = value
      read(token(1), *, iostat=io_status) parsed
      if (io_status /= 0) then
         call reject_value(keyword, token(1), status)
         return
      end if
      value = parsed
   end subroutine fetch_key_real8

   module subroutine fetch_key_int_array(keyword, values, status, default, count, occurrence, &
         index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(inout) :: values(:)
      type(status_t), intent(out) :: status
      integer, intent(in), optional :: default(:)
      integer, intent(out), optional :: count
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: tokens(size(values))
      integer :: work(size(values))
      integer :: record_index, token_count, io_status, i
      logical :: found

      if (present(count)) count = 0
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (.not.present(default)) return
         if (size(default) /= size(values)) then
            call reject_default(keyword, status)
         else
            values = default
         end if
         return
      end if
      call split_value(text, tokens, token_count)
      work = values
      do i = 1, token_count
         read(tokens(i), *, iostat=io_status) work(i)
         if (io_status /= 0) then
            call reject_value(keyword, tokens(i), status)
            return
         end if
      end do
      call close_values(keyword, size(values), token_count, count, status)
      if (.not.failed(status)) values = work
   end subroutine fetch_key_int_array

   module subroutine fetch_key_real4_array(keyword, values, status, default, count, occurrence, &
         index)
      implicit none
      character(len=*), intent(in) :: keyword
      real(4), intent(inout) :: values(:)
      type(status_t), intent(out) :: status
      real(4), intent(in), optional :: default(:)
      integer, intent(out), optional :: count
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: tokens(size(values))
      real(4) :: work(size(values))
      integer :: record_index, token_count, io_status, i
      logical :: found

      if (present(count)) count = 0
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (.not.present(default)) return
         if (size(default) /= size(values)) then
            call reject_default(keyword, status)
         else
            values = default
         end if
         return
      end if
      call split_value(text, tokens, token_count)
      work = values
      do i = 1, token_count
         read(tokens(i), *, iostat=io_status) work(i)
         if (io_status /= 0) then
            call reject_value(keyword, tokens(i), status)
            return
         end if
      end do
      call close_values(keyword, size(values), token_count, count, status)
      if (.not.failed(status)) values = work
   end subroutine fetch_key_real4_array

   module subroutine fetch_key_real8_array(keyword, values, status, default, count, occurrence, &
         index)
      implicit none
      character(len=*), intent(in) :: keyword
      real(8), intent(inout) :: values(:)
      type(status_t), intent(out) :: status
      real(8), intent(in), optional :: default(:)
      integer, intent(out), optional :: count
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: tokens(size(values))
      real(8) :: work(size(values))
      integer :: record_index, token_count, io_status, i
      logical :: found

      if (present(count)) count = 0
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status)) return
      if (.not.found) then
         if (.not.present(default)) return
         if (size(default) /= size(values)) then
            call reject_default(keyword, status)
         else
            values = default
         end if
         return
      end if
      call split_value(text, tokens, token_count)
      work = values
      do i = 1, token_count
         read(tokens(i), *, iostat=io_status) work(i)
         if (io_status /= 0) then
            call reject_value(keyword, tokens(i), status)
            return
         end if
      end do
      call close_values(keyword, size(values), token_count, count, status)
      if (.not.failed(status)) values = work
   end subroutine fetch_key_real8_array

   module subroutine fetch_key_int_real4(keyword, ivals, rvals, status, count, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(inout) :: ivals(:)
      real(4), intent(inout) :: rvals(:)
      type(status_t), intent(out) :: status
      integer, intent(out), optional :: count
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: tokens(size(ivals)+size(rvals))
      integer :: iwork(size(ivals))
      real(4) :: rwork(size(rvals))
      integer :: record_index, token_count, io_status, i
      logical :: found

      if (present(count)) count = 0
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status) .or. .not.found) return
      call split_value(text, tokens, token_count)
      iwork = ivals
      rwork = rvals
      do i = 1, token_count
         if (i <= size(ivals)) then
            read(tokens(i), *, iostat=io_status) iwork(i)
         else
            read(tokens(i), *, iostat=io_status) rwork(i-size(ivals))
         end if
         if (io_status /= 0) then
            call reject_value(keyword, tokens(i), status)
            return
         end if
      end do
      call close_values(keyword, size(tokens), token_count, count, status)
      if (failed(status)) return
      ivals = iwork
      rvals = rwork
   end subroutine fetch_key_int_real4

   module subroutine fetch_key_int_real8(keyword, ivals, rvals, status, count, occurrence, index)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(inout) :: ivals(:)
      real(8), intent(inout) :: rvals(:)
      type(status_t), intent(out) :: status
      integer, intent(out), optional :: count
      integer, intent(in), optional :: occurrence
      integer, intent(out), optional :: index
      character(len=raw_cli_length) :: text
      character(len=ValueWidth) :: tokens(size(ivals)+size(rvals))
      integer :: iwork(size(ivals))
      real(8) :: rwork(size(rvals))
      integer :: record_index, token_count, io_status, i
      logical :: found

      if (present(count)) count = 0
      call find_value(keyword, occurrence, status, found, record_index, text)
      if (present(index)) index = record_index
      if (failed(status) .or. .not.found) return
      call split_value(text, tokens, token_count)
      iwork = ivals
      rwork = rvals
      do i = 1, token_count
         if (i <= size(ivals)) then
            read(tokens(i), *, iostat=io_status) iwork(i)
         else
            read(tokens(i), *, iostat=io_status) rwork(i-size(ivals))
         end if
         if (io_status /= 0) then
            call reject_value(keyword, tokens(i), status)
            return
         end if
      end do
      call close_values(keyword, size(tokens), token_count, count, status)
      if (failed(status)) return
      ivals = iwork
      rvals = rwork
   end subroutine fetch_key_int_real8

   ! Scans the Keyword records for `keyword`. matches is the number of
   ! records whose first word is `keyword`; record_index and text are those of
   ! the want-th one, or of the last one when want is 0 (0 and blank when
   ! there is none).
   subroutine locate_key(keyword, want, matches, record_index, text)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(in) :: want
      integer, intent(out) :: matches, record_index
      character(len=*), intent(out) :: text
      character(len=raw_cli_length) :: record, word, wanted
      integer :: i, next

      matches = 0
      record_index = 0
      text = ''
      if (.not.allocated(current_config)) return
      wanted = keyword
      call upcase(wanted)
      if (len_trim(wanted) == 0) return
      do i = 1, current_config%key_count
         record = current_config%key_line(i)
         next = 1
         call gettext(record, word, next)
         call upcase(word)
         if (word /= wanted) cycle
         matches = matches + 1
         if (want == 0 .or. matches == want) then
            record_index = i
            text = record(next:)
         end if
      end do
   end subroutine locate_key

   ! The record selected by `occurrence` for a fetch_key specific; an
   ! occurrence below 1 is an error, one past the last record is not found.
   subroutine find_value(keyword, occurrence, status, found, record_index, text)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(in), optional :: occurrence
      type(status_t), intent(out) :: status
      logical, intent(out) :: found
      integer, intent(out) :: record_index
      character(len=*), intent(out) :: text
      integer :: want, matches

      call clear_status(status)
      want = 0
      if (present(occurrence)) want = occurrence
      if (present(occurrence) .and. want < 1) then
         call set_status(status, status_invalid_argument, &
            'Occurrence of keyword '//trim(keyword)//' must be positive')
         found = .false.
         record_index = 0
         text = ''
         return
      end if
      call locate_key(keyword, want, matches, record_index, text)
      found = record_index > 0
   end subroutine find_value

   ! Splits the value text at blanks, tabs and commas into at most size(tokens)
   ! tokens; the unused tokens are blank.
   subroutine split_value(text, tokens, token_count)
      implicit none
      character(len=*), intent(in) :: text
      character(len=*), intent(out) :: tokens(:)
      integer, intent(out) :: token_count
      character(len=len(text)) :: work
      integer :: i, next

      work = text
      do i = 1, len(work)
         if (work(i:i) == ',') work(i:i) = ' '
      end do
      tokens = ''
      token_count = 0
      next = 1
      do while (token_count < size(tokens))
         call gettext(work, tokens(token_count+1), next)
         if (len_trim(tokens(token_count+1)) == 0) exit
         token_count = token_count + 1
      end do
   end subroutine split_value

   ! The shortfall rule of the array and mixed specifics: fewer values than
   ! expected are an error unless the caller asked for their count.
   subroutine close_values(keyword, wanted, token_count, count, status)
      implicit none
      character(len=*), intent(in) :: keyword
      integer, intent(in) :: wanted, token_count
      integer, intent(out), optional :: count
      type(status_t), intent(inout) :: status

      if (present(count)) count = token_count
      if (token_count < wanted .and. .not.present(count)) &
         call set_status(status, status_invalid_argument, &
            'Too few values for keyword '//trim(keyword))
   end subroutine close_values

   subroutine reject_value(keyword, token, status)
      implicit none
      character(len=*), intent(in) :: keyword, token
      type(status_t), intent(out) :: status

      if (len_trim(token) == 0) then
         call set_status(status, status_invalid_argument, 'Missing value for keyword '//trim(keyword))
      else
         call set_status(status, status_invalid_argument, &
            'Invalid value for keyword '//trim(keyword)//': '//trim(token))
      end if
   end subroutine reject_value

   subroutine reject_default(keyword, status)
      implicit none
      character(len=*), intent(in) :: keyword
      type(status_t), intent(out) :: status

      call set_status(status, status_invalid_argument, &
         'Default of keyword '//trim(keyword)//' does not have the shape of its value')
   end subroutine reject_default
end submodule config_key
