!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module config  --  command line, KEY and keyword lookup     ##
!     ##                                                              ##
!     ##################################################################
#include "tinker_macro.h"

module config
   use sizes, only: maxkey, maxprm
   use status_types, only: status_t
   implicit none

   integer, parameter :: max_raw_cli_args = 20
   integer, parameter :: raw_cli_length = 240
   integer, parameter :: key_from_none = 0
   integer, parameter :: key_from_cli = 1
   integer, parameter :: key_from_xyz = 2
   integer, parameter :: key_from_working_dir = 3

   type :: raw_cli_t
      integer :: count = 0
      character(len=raw_cli_length) :: argument(0:max_raw_cli_args) = ''
   end type raw_cli_t

   type :: config_t
      logical :: key_discovered = .false.
      logical :: key_found = .false.
      logical :: complete = .false.
      logical :: minimize_xyz_enabled = .true.
      logical :: noversion_seen = .false.
      logical :: dcd_enabled = .false.
      logical :: replicas_enabled = .false.
      logical :: pme_enabled = .false.
      integer :: pme_processes = 0
      integer :: replica_count = 0
      integer :: key_count = 0
      integer :: prm_count = 0
      integer :: key_origin = key_from_none
      integer :: xyz_base_length = 0
      integer :: xyz_directory_length = 0
      character(len=raw_cli_length) :: xyz_path = ''
      character(len=raw_cli_length) :: key_path = ''
      ! Keyword records: private to config, read through the lookup interface.
      character(len=raw_cli_length), private :: key_line(maxkey) = ''
      character(len=raw_cli_length) :: prm_path = ''
      character(len=raw_cli_length) :: prm_line(maxprm) = ''
   end type config_t

   ! The Configuration of the last KEY discovery. Only sm_config_key writes it,
   ! through publish_config and retire_config: a new discovery retires it, a
   ! successful discovery publishes it, and the ordered transaction publishes
   ! the completed copy. Nothing writes it after the transaction completes.
   ! The lookup procedures below read it implicitly. It is unallocated until
   ! a KEY discovery succeeds, which the lookup reads as an empty KEY document.
   ! The lookups read the KEY records only; the PRM records it carries are
   ! consumed through the params globals by readprm, never through a lookup.
   type(config_t), allocatable, protected :: current_config

   interface

      module subroutine parse_positional_cli(raw_cli, values, value_count, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         character(len=*), intent(out) :: values(:)
         integer, intent(out) :: value_count
         type(status_t), intent(out) :: status_value
      end subroutine parse_positional_cli

      module subroutine select_positional_cli(raw_cli, coordinate_index, key_index, selected_cli, &
         &status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         integer, intent(in) :: coordinate_index, key_index
         type(raw_cli_t), intent(out) :: selected_cli
         type(status_t), intent(out) :: status_value
      end subroutine select_positional_cli

      module subroutine publish_legacy_cli(raw_cli)
         type(raw_cli_t), intent(in) :: raw_cli
      end subroutine publish_legacy_cli

      module subroutine parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         character(*), intent(out) :: xyz_path
         character(*), intent(out) :: values(:)
         integer, intent(out) :: value_count
         type(status_t), intent(out) :: status_value
      end subroutine parse_common_cli

      module subroutine discover_key(raw_cli, configuration, status_value, extra_lines)
         type(raw_cli_t), intent(in) :: raw_cli
         type(config_t), intent(inout) :: configuration
         type(status_t), intent(out) :: status_value
         character(len=*), intent(in), optional :: extra_lines(:)
      end subroutine discover_key

      ! Writes one notice for each retired KEY keyword found in the discovered
      ! KEY lines, on world rank 0 (or on the only process before MPI_Init).
      module subroutine report_retired_keywords(configuration)
         type(config_t), intent(in) :: configuration
      end subroutine report_retired_keywords

      module subroutine apply_early_configuration(configuration)
         type(config_t), intent(in) :: configuration
      end subroutine apply_early_configuration

      module subroutine discover_prm(raw_cli, configuration, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         type(config_t), intent(inout) :: configuration
         type(status_t), intent(out) :: status_value
      end subroutine discover_prm

      module subroutine apply_defaults_prm_key(configuration, status_value)
         type(config_t), intent(inout) :: configuration
         type(status_t), intent(out) :: status_value
      end subroutine apply_defaults_prm_key

      module subroutine set_potential_defaults()
      end subroutine set_potential_defaults

      module subroutine parse_dynamic_cli(raw_cli, periodic, nstep, timestep_fs, &
            dump_interval_ps, ensemble, temperature, pressure, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         logical, intent(in) :: periodic
         integer, intent(out) :: nstep
         real(r_p), intent(out) :: timestep_fs
         real(r_p), intent(out) :: dump_interval_ps
         integer, intent(out) :: ensemble
         real(r_p), intent(out) :: temperature
         real(r_p), intent(out) :: pressure
         type(status_t), intent(out) :: status_value
      end subroutine parse_dynamic_cli

      ! A non-positive criterion becomes 0.01; a missing one is an error.
      module subroutine parse_minimize_cli(raw_cli, rms_gradient, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         real(r_p), intent(out) :: rms_gradient
         type(status_t), intent(out) :: status_value
      end subroutine parse_minimize_cli

      ! The step count, time step, dump interval and ensemble are required; the
      ! temperature is required for ensembles 2 and 4 (non-positive becomes
      ! 298 K); the pressure is read for ensemble 4 and defaults to one
      ! atmosphere. After a failure the outputs read so far are unspecified.
      module subroutine parse_pimd_cli(raw_cli, nstep, timestep_fs, dump_interval_ps, &
            ensemble, temperature, pressure, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         integer, intent(out) :: nstep
         real(r_p), intent(out) :: timestep_fs
         real(r_p), intent(out) :: dump_interval_ps
         integer, intent(out) :: ensemble
         real(r_p), intent(out) :: temperature
         real(r_p), intent(out) :: pressure
         type(status_t), intent(out) :: status_value
      end subroutine parse_pimd_cli

      ! Every value of radial is optional: a missing one is reported through its
      ! "has_" flag so that the caller can prompt for it.
      module subroutine parse_radial_cli(raw_cli, periodic, frame_start, frame_stop, &
            frame_step, has_frames, label_j, label_k, has_labels, max_distance, &
            has_rmax, bin_width, has_width, answer, &
            has_answer, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         logical, intent(in) :: periodic
         integer, intent(out) :: frame_start, frame_stop, frame_step
         logical, intent(out) :: has_frames
         character(len=*), intent(out) :: label_j, label_k
         logical, intent(out) :: has_labels
         real(r_p), intent(out) :: max_distance
         logical, intent(out) :: has_rmax
         real(r_p), intent(out) :: bin_width
         logical, intent(out) :: has_width
         character(len=1), intent(out) :: answer
         logical, intent(out) :: has_answer
         type(status_t), intent(out) :: status_value
      end subroutine parse_radial_cli

      ! A missing analysis choice is reported by has_analysis; a missing
      ! temperature is returned as -1 so that the caller prompts for it.
      module subroutine parse_analyze_beads_cli(raw_cli, analysis, has_analysis, &
            temperature, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         character(len=*), intent(out) :: analysis
         logical, intent(out) :: has_analysis
         real(r_p), intent(out) :: temperature
         type(status_t), intent(out) :: status_value
      end subroutine parse_analyze_beads_cli

      ! Shared by sm_config_cli and sm_config_key; private to config.
      module logical function key_option(argument)
         character(*), intent(in) :: argument
      end function key_option

      module subroutine xyz_base(xyz_path, base_length, directory_length)
         character(*), intent(in) :: xyz_path
         integer, intent(out) :: base_length, directory_length
      end subroutine xyz_base
   end interface
   private :: key_option, xyz_base, publish_config, retire_config

   ! Keyword lookup over the Keyword records of the Configuration, implemented
   ! in sm_config_key. A Keyword record is a KEY line; PRM records are never
   ! exposed.
   !
   ! Matching: `keyword` is never modified; matching ignores case and the
   ! trailing blanks of `keyword` and compares the whole first word of the
   ! record. The value text is the remainder of the record after the keyword,
   ! in its original case. Numeric values are separated by blanks, tabs or
   ! commas.
   !
   ! Occurrence: without `occurrence` the last matching record is used.
   ! `occurrence=k` selects the k-th match in file order; k below 1 is an error
   ! for fetch_key and an absent record for has_key, k above count_key(keyword)
   ! is an absent record. `index` returns the position of the matched record in
   ! file order (1..count_key_records()), or 0 when there is none.
   !
   ! Values: value arguments are intent(inout). An absent keyword is not an
   ! error: the value receives `default` when it is present and is left
   ! unchanged otherwise. `default` has the shape of the value. For arrays,
   ! size(values) is the expected number of values and `count` returns the
   ! number read; fewer values are an error unless `count` is present. The mixed
   ! specifics read the integers first, then the reals, and have no `default`.
   ! `continuation` returns the size(continuation) records after the matched
   ! record, whatever their first word, and is an error when the file has fewer.
   ! A logical value is an integer (odd is true, as the former fetchkey) or a
   ! Fortran logical.
   !
   ! Errors: a malformed value sets `status` to an error that names the keyword
   ! and the offending text. Nothing is printed and nothing stops; the caller
   ! reports the status.
   !
   ! Specifics are chosen by the type, kind and rank of the mandatory value
   ! arguments only; optional arguments never disambiguate. The set is closed.
   interface fetch_key
      module procedure fetch_key_text, fetch_key_logical, fetch_key_int, fetch_key_int8, &
         fetch_key_real4, fetch_key_real8, fetch_key_int_array, fetch_key_real4_array, &
         fetch_key_real8_array, fetch_key_int_real4, fetch_key_int_real8
   end interface fetch_key

   interface

      module subroutine fetch_key_text(keyword, value, status, default, occurrence, index, &
            continuation)
         character(len=*), intent(in) :: keyword
         character(len=*), intent(inout) :: value
         type(status_t), intent(out) :: status
         character(len=*), intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
         character(len=*), intent(out), optional :: continuation(:)
      end subroutine fetch_key_text

      module subroutine fetch_key_logical(keyword, value, status, default, occurrence, index)
         character(len=*), intent(in) :: keyword
         logical, intent(inout) :: value
         type(status_t), intent(out) :: status
         logical, intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_logical

      module subroutine fetch_key_int(keyword, value, status, default, occurrence, index)
         character(len=*), intent(in) :: keyword
         integer, intent(inout) :: value
         type(status_t), intent(out) :: status
         integer, intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_int

      module subroutine fetch_key_int8(keyword, value, status, default, occurrence, index)
         character(len=*), intent(in) :: keyword
         integer(8), intent(inout) :: value
         type(status_t), intent(out) :: status
         integer(8), intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_int8

      module subroutine fetch_key_real4(keyword, value, status, default, occurrence, index)
         character(len=*), intent(in) :: keyword
         real(4), intent(inout) :: value
         type(status_t), intent(out) :: status
         real(4), intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_real4

      module subroutine fetch_key_real8(keyword, value, status, default, occurrence, index)
         character(len=*), intent(in) :: keyword
         real(8), intent(inout) :: value
         type(status_t), intent(out) :: status
         real(8), intent(in), optional :: default
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_real8

      module subroutine fetch_key_int_array(keyword, values, status, default, count, occurrence, &
            index)
         character(len=*), intent(in) :: keyword
         integer, intent(inout) :: values(:)
         type(status_t), intent(out) :: status
         integer, intent(in), optional :: default(:)
         integer, intent(out), optional :: count
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_int_array

      module subroutine fetch_key_real4_array(keyword, values, status, default, count, occurrence, &
            index)
         character(len=*), intent(in) :: keyword
         real(4), intent(inout) :: values(:)
         type(status_t), intent(out) :: status
         real(4), intent(in), optional :: default(:)
         integer, intent(out), optional :: count
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_real4_array

      module subroutine fetch_key_real8_array(keyword, values, status, default, count, occurrence, &
            index)
         character(len=*), intent(in) :: keyword
         real(8), intent(inout) :: values(:)
         type(status_t), intent(out) :: status
         real(8), intent(in), optional :: default(:)
         integer, intent(out), optional :: count
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_real8_array

      module subroutine fetch_key_int_real4(keyword, ivals, rvals, status, count, occurrence, index)
         character(len=*), intent(in) :: keyword
         integer, intent(inout) :: ivals(:)
         real(4), intent(inout) :: rvals(:)
         type(status_t), intent(out) :: status
         integer, intent(out), optional :: count
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_int_real4

      module subroutine fetch_key_int_real8(keyword, ivals, rvals, status, count, occurrence, index)
         character(len=*), intent(in) :: keyword
         integer, intent(inout) :: ivals(:)
         real(8), intent(inout) :: rvals(:)
         type(status_t), intent(out) :: status
         integer, intent(out), optional :: count
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end subroutine fetch_key_int_real8

      ! Presence test; the last matching record unless `occurrence` is given.
      module logical function has_key(keyword, occurrence, index)
         character(len=*), intent(in) :: keyword
         integer, intent(in), optional :: occurrence
         integer, intent(out), optional :: index
      end function has_key

      ! Number of Keyword records of `keyword`.
      module integer function count_key(keyword)
         character(len=*), intent(in) :: keyword
      end function count_key

      ! Total number of Keyword records.
      module integer function count_key_records()
      end function count_key_records

      ! The i-th Keyword record in file order, raw text. Restricted to the
      ! readers whose meaning depends on the relative order of different
      ! keywords: cutoffs, unitcell, kewald, lbfgs, minimize, cluster,
      ! domdecstuff (ddnumber), kamd and mutate.
      module subroutine fetch_key_record(i, record, status)
         integer, intent(in) :: i
         character(len=*), intent(out) :: record
         type(status_t), intent(out) :: status
      end subroutine fetch_key_record
   end interface
contains

   subroutine capture_raw_cli(raw_cli)
      implicit none
      type(raw_cli_t), intent(out) :: raw_cli
      integer :: i

      raw_cli%count = min(command_argument_count(), max_raw_cli_args)
      raw_cli%argument = ''
      do i = 0, raw_cli%count
         call get_command_argument(i, raw_cli%argument(i))
      end do
   end subroutine capture_raw_cli

   ! The only writers of current_config. NVHPC does not let a submodule define a
   ! protected variable of its parent, so the definitions live in the parent and
   ! sm_config_key calls them.
   subroutine publish_config(configuration)
      implicit none
      type(config_t), intent(in) :: configuration

      if (.not.allocated(current_config)) allocate(current_config)
      current_config = configuration
   end subroutine publish_config

   subroutine retire_config()
      implicit none

      if (allocated(current_config)) deallocate(current_config)
   end subroutine retire_config
end module config
