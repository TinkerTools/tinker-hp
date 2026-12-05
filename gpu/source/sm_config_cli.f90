!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
#include "tinker_macro.h"

submodule (config) config_cli
   use ascii,     only: backslash
   use tinheader ,only: re_p
   use status    ,only: status_missing_argument, status_invalid_argument &
                 ,clear_status, set_status, failed
   implicit none
contains

   module subroutine parse_positional_cli(raw_cli, values, value_count, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      character(len=*), intent(out) :: values(:)
      integer, intent(out) :: value_count
      type(status_t), intent(out) :: status_value
      integer :: i

      call clear_status(status_value)
      values = ''
      value_count = 0
      i = 1
      do while (i <= raw_cli%count)
         if (letter_option(raw_cli%argument(i))) then
            i = i + 2
         else
            if (value_count == size(values)) then
               call set_status(status_value, status_invalid_argument, &
                  'Too Many Positional Command Line Arguments')
               return
            end if
            value_count = value_count + 1
            values(value_count) = raw_cli%argument(i)
            i = i + 1
         end if
      end do
   end subroutine parse_positional_cli

   module subroutine select_positional_cli(raw_cli, coordinate_index, key_index, selected_cli, &
      &status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      integer, intent(in) :: coordinate_index, key_index
      type(raw_cli_t), intent(out) :: selected_cli
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      character(len=raw_cli_length) :: key_path
      integer :: value_count, i, n
      integer :: state_arg, key_arg
      logical :: exists

      call parse_positional_cli(raw_cli, values, value_count, status_value)
      if (failed(status_value)) return
      if (coordinate_index < 1 .or. coordinate_index > value_count .or. &
         &key_index < 1 .or. key_index > value_count) then
         call set_status(status_value, status_missing_argument, &
            'BAR/PIBAR requires both coordinate state arguments')
         return
      end if

      selected_cli = raw_cli_t()
      selected_cli%count = 1
      selected_cli%argument(0) = raw_cli%argument(0)
      selected_cli%argument(1) = values(coordinate_index)

      ! the keyfile of state key_index: the first -k after its coordinates,
      ! else the last -k before them (as the CPU getkey), else the one named
      ! after the state
      state_arg = 0
      key_arg = 0
      n = 0
      i = 1
      do while (i <= raw_cli%count)
         if (letter_option(raw_cli%argument(i))) then
            if (key_option(raw_cli%argument(i))) then
               if (i == raw_cli%count) then
                  call set_status(status_value, status_missing_argument, &
                     'You Need To Enter the Keyfile Name')
                  return
               end if
               if (state_arg == 0 .or. key_arg < state_arg) key_arg = i
            end if
            i = i + 2
         else
            n = n + 1
            if (n == key_index) state_arg = i
            i = i + 1
         end if
      end do
      if (key_arg > 0) then
         selected_cli%count = selected_cli%count + 1
         selected_cli%argument(selected_cli%count) = raw_cli%argument(key_arg)
         selected_cli%count = selected_cli%count + 1
         selected_cli%argument(selected_cli%count) = raw_cli%argument(key_arg+1)
         return
      end if

      call state_key_path(values(key_index), key_path)
      inquire(file=trim(key_path), exist=exists)
      if (exists) then
         selected_cli%count = selected_cli%count + 1
         selected_cli%argument(selected_cli%count) = '-K'
         selected_cli%count = selected_cli%count + 1
         selected_cli%argument(selected_cli%count) = key_path
      end if
   end subroutine select_positional_cli

   subroutine state_key_path(xyz_path, key_path)
      implicit none
      character(*), intent(in) :: xyz_path
      character(*), intent(out) :: key_path
      integer :: base_length, directory_length
      logical :: exists

      call xyz_base(xyz_path, base_length, directory_length)
      key_path = xyz_path(1:base_length)//'.key'
      inquire(file=trim(key_path), exist=exists)
      if (.not.exists) then
         if (index(trim(xyz_path), '/') == 0) then
            key_path = 'tinker.key'
         else
            key_path = xyz_path(1:directory_length)//'tinker.key'
         end if
      end if
   end subroutine state_key_path

   module subroutine parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      character(*), intent(out) :: xyz_path
      character(*), intent(out) :: values(:)
      integer, intent(out) :: value_count
      type(status_t), intent(out) :: status_value
      integer :: i

      call clear_status(status_value)
      xyz_path = ''
      values = ''
      value_count = 0
      i = 1
      do while (i <= raw_cli%count)
         if (letter_option(raw_cli%argument(i))) then
            i = i + 2
         else if (len_trim(xyz_path) == 0) then
            xyz_path = raw_cli%argument(i)
            i = i + 1
         else
            if (value_count == size(values)) then
               call set_status(status_value, status_invalid_argument, &
                  'Too Many Command Line Arguments')
               return
            end if
            value_count = value_count + 1
            values(value_count) = raw_cli%argument(i)
            i = i + 1
         end if
      end do

      if (len_trim(xyz_path) == 0) then
         call set_status(status_value, status_missing_argument, &
            'You Need To Enter the Coordinate File Name')
      end if
   end subroutine parse_common_cli

   module subroutine parse_dynamic_cli(raw_cli, periodic, nstep, timestep_fs, &
         dump_interval_ps, ensemble, temperature, pressure, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      logical, intent(in) :: periodic
      integer, intent(out) :: nstep
      real(r_p), intent(out) :: timestep_fs
      real(r_p), intent(out) :: dump_interval_ps
      integer, intent(out) :: ensemble
      real(r_p), intent(out) :: temperature
      real(r_p), intent(out) :: pressure
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: xyz_path
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      integer :: value_count

      nstep = 0
      timestep_fs = 0.0_re_p
      dump_interval_ps = 0.0_re_p
      ensemble = 1
      temperature = 0.0_re_p
      pressure = 0.0_re_p

      call parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      if (failed(status_value)) return

      call parse_dynamic_values(values, value_count, periodic, nstep, timestep_fs, &
         dump_interval_ps, ensemble, temperature, pressure, status_value)
   end subroutine parse_dynamic_cli

   subroutine parse_dynamic_values(values, value_count, periodic, nstep, timestep_fs, &
         dump_interval_ps, ensemble, temperature, pressure, status_value)
      implicit none
      character(*), intent(in) :: values(:)
      integer, intent(in) :: value_count
      logical, intent(in) :: periodic
      integer, intent(out) :: nstep
      real(r_p), intent(out) :: timestep_fs
      real(r_p), intent(out) :: dump_interval_ps
      integer, intent(out) :: ensemble
      real(r_p), intent(out) :: temperature
      real(r_p), intent(out) :: pressure
      type(status_t), intent(out) :: status_value
      integer :: position

      call clear_status(status_value)
      nstep = 0
      timestep_fs = 0.0_re_p
      dump_interval_ps = 0.0_re_p
      ensemble = 1
      temperature = 0.0_re_p
      pressure = 0.0_re_p
      position = 1

      call read_required_integer(values, value_count, position, nstep, &
         'You Need To Enter the Number of Steps', 'Invalid Number of Steps', status_value)
      if (failed(status_value)) return
      call read_required_real(values, value_count, position, timestep_fs, &
         'You Need To Enter the Time Step Length in Femtoseconds', &
         'Invalid Time Step Length in Femtoseconds', status_value)
      if (failed(status_value)) return
      call read_required_real(values, value_count, position, dump_interval_ps, &
         'You Need To Enter the Time Between Dumps in Picoseconds', &
         'Invalid Time Between Dumps in Picoseconds', status_value)
      if (failed(status_value)) return

      if (.not.periodic) return

      call read_required_integer(values, value_count, position, ensemble, &
         'You Need To Enter the Statistical Ensemble', 'Invalid Statistical Ensemble', status_value)
      if (failed(status_value)) return
      if (ensemble <= 0) ensemble = 1
      if (ensemble == 2 .or. ensemble == 4) then
         call read_required_real(values, value_count, position, temperature, &
            'You Need To Enter the Temperature in Kelvin', 'Invalid Temperature in Kelvin', status_value)
         if (failed(status_value)) return
         if (temperature <= 0.0_re_p) temperature = 298.0_re_p
      end if
      if (ensemble == 4) then
         call read_required_real(values, value_count, position, pressure, &
            'You Need To Enter the Pressure in Atm', 'Invalid Pressure in Atm', status_value)
         if (failed(status_value)) return
         if (pressure <= 0.0_re_p) pressure = 1.0_re_p
      end if
   end subroutine parse_dynamic_values

   module subroutine parse_minimize_cli(raw_cli, rms_gradient, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      real(r_p), intent(out) :: rms_gradient
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: xyz_path
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      integer :: value_count, position

      rms_gradient = 0.0_re_p
      call parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      if (failed(status_value)) return
      position = 1
      call read_required_real(values, value_count, position, rms_gradient, &
         'You Need To Enter RMS Gradient per Atom Criterion', &
         'Invalid RMS Gradient per Atom Criterion', status_value)
      if (failed(status_value)) return
      if (rms_gradient <= 0.0_re_p) rms_gradient = 0.01_re_p
   end subroutine parse_minimize_cli

   module subroutine parse_pimd_cli(raw_cli, nstep, timestep_fs, dump_interval_ps, &
         ensemble, temperature, pressure, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      integer, intent(out) :: nstep
      real(r_p), intent(out) :: timestep_fs
      real(r_p), intent(out) :: dump_interval_ps
      integer, intent(out) :: ensemble
      real(r_p), intent(out) :: temperature
      real(r_p), intent(out) :: pressure
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: xyz_path
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      integer :: value_count, position

      nstep = 0
      timestep_fs = 0.0_re_p
      dump_interval_ps = 0.0_re_p
      ensemble = -1
      temperature = 0.0_re_p
      pressure = 0.0_re_p
      call parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      if (failed(status_value)) return
      position = 1

      call read_required_integer(values, value_count, position, nstep, &
         'You Need To Enter the Number of Dynamics Steps', &
         'Invalid Number of Dynamics Steps', status_value)
      if (failed(status_value)) return
      call read_required_real(values, value_count, position, timestep_fs, &
         'You Need To Enter the Time Step Length in Femtoseconds', &
         'Invalid Time Step Length in Femtoseconds', status_value)
      if (failed(status_value)) return
      call read_required_real(values, value_count, position, dump_interval_ps, &
         'You Need To Enter Time between Dumps in Picoseconds', &
         'Invalid Time between Dumps in Picoseconds', status_value)
      if (failed(status_value)) return
      call read_required_integer(values, value_count, position, ensemble, &
         'You Need To Enter the Statistical Ensemble: (1) NVE, (2) NVT, (3) NPH, (4) NPT', &
         'Invalid Statistical Ensemble', status_value)
      if (failed(status_value)) return
      if (ensemble == 2 .or. ensemble == 4) then
         call read_required_real(values, value_count, position, temperature, &
            'You Need To Enter the Desired Temperature in Kelvin', &
            'Invalid Temperature in Kelvin', status_value)
         if (failed(status_value)) return
         if (temperature <= 0.0_re_p) temperature = 298.0_re_p
      end if
      if (ensemble == 4) then
         ! a missing pressure keeps the historical default of one atmosphere
         if (position <= value_count) then
            call read_required_real(values, value_count, position, pressure, &
               'You Need To Enter the Desired Pressure in Atm', &
               'Invalid Pressure in Atm', status_value)
            if (failed(status_value)) return
         end if
         if (pressure <= 0.0_re_p) pressure = 1.0_re_p
      end if
   end subroutine parse_pimd_cli

   module subroutine parse_radial_cli(raw_cli, periodic, frame_start, frame_stop, &
         frame_step, has_frames, label_j, label_k, has_labels, max_distance, &
         has_rmax, bin_width, has_width, answer, &
         has_answer, status_value)
      implicit none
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
      character(len=raw_cli_length) :: xyz_path
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      integer :: value_count, position
      logical :: has_value

      frame_start = 1
      frame_stop = 100000
      frame_step = 1
      has_frames = .false.
      label_j = ''
      label_k = ''
      has_labels = .false.
      max_distance = -1.0_re_p
      has_rmax = .false.
      bin_width = -1.0_re_p
      has_width = .false.
      answer = ' '
      has_answer = .false.
      call parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      if (failed(status_value)) return
      position = 1

      call read_optional_integer(values, value_count, position, frame_start, &
         has_frames, 'Invalid First Frame', status_value)
      if (failed(status_value)) return
      call read_optional_integer(values, value_count, position, frame_stop, &
         has_value, 'Invalid Last Frame', status_value)
      if (failed(status_value)) return
      call read_optional_integer(values, value_count, position, frame_step, &
         has_value, 'Invalid Frame Step Increment', status_value)
      if (failed(status_value)) return

      if (position <= value_count) then
         label_j = values(position)
         position = position + 1
      end if
      if (position <= value_count) then
         label_k = values(position)
         position = position + 1
         has_labels = .true.
      end if

      ! the maximum distance is read only when the system is not periodic
      if (.not.periodic) then
         call read_optional_real(values, value_count, position, max_distance, &
            has_rmax, 'Invalid Maximum Distance to Accumulate', status_value)
         if (failed(status_value)) return
      end if
      call read_optional_real(values, value_count, position, bin_width, &
         has_width, 'Invalid Width of Distance Bins', status_value)
      if (failed(status_value)) return
      if (position <= value_count) then
         answer = values(position)(1:1)
         has_answer = .true.
      end if
   end subroutine parse_radial_cli

   module subroutine parse_analyze_beads_cli(raw_cli, analysis, has_analysis, &
         temperature, status_value)
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      character(len=*), intent(out) :: analysis
      logical, intent(out) :: has_analysis
      real(r_p), intent(out) :: temperature
      type(status_t), intent(out) :: status_value
      character(len=raw_cli_length) :: xyz_path
      character(len=raw_cli_length) :: values(max_raw_cli_args)
      integer :: value_count, position
      logical :: has_value

      analysis = ''
      has_analysis = .false.
      temperature = -1.0_re_p
      call parse_common_cli(raw_cli, xyz_path, values, value_count, status_value)
      if (failed(status_value)) return
      position = 1
      if (value_count >= 1) then
         analysis = values(1)
         has_analysis = .true.
         position = 2
      end if
      call read_optional_real(values, value_count, position, temperature, &
         has_value, 'Invalid Trajectory Temperature', status_value)
   end subroutine parse_analyze_beads_cli

   subroutine read_optional_integer(values, value_count, position, value, has_value, invalid, &
         status_value)
      implicit none
      character(*), intent(in) :: values(:)
      integer, intent(in) :: value_count
      integer, intent(inout) :: position
      integer, intent(inout) :: value
      logical, intent(out) :: has_value
      character(*), intent(in) :: invalid
      type(status_t), intent(out) :: status_value
      integer :: io_status

      call clear_status(status_value)
      has_value = position <= value_count
      if (.not.has_value) return
      read(values(position), *, iostat=io_status) value
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, invalid)
         return
      end if
      position = position + 1
   end subroutine read_optional_integer

   subroutine read_optional_real(values, value_count, position, value, has_value, invalid, &
         status_value)
      implicit none
      character(*), intent(in) :: values(:)
      integer, intent(in) :: value_count
      integer, intent(inout) :: position
      real(r_p), intent(inout) :: value
      logical, intent(out) :: has_value
      character(*), intent(in) :: invalid
      type(status_t), intent(out) :: status_value
      integer :: io_status

      call clear_status(status_value)
      has_value = position <= value_count
      if (.not.has_value) return
      read(values(position), *, iostat=io_status) value
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, invalid)
         return
      end if
      position = position + 1
   end subroutine read_optional_real

   subroutine read_required_integer(values, value_count, position, value, missing, invalid, status_value)
      implicit none
      character(*), intent(in) :: values(:)
      integer, intent(in) :: value_count
      integer, intent(inout) :: position
      integer, intent(out) :: value
      character(*), intent(in) :: missing, invalid
      type(status_t), intent(out) :: status_value
      integer :: io_status

      call clear_status(status_value)
      if (position > value_count) then
         call set_status(status_value, status_missing_argument, missing)
         return
      end if
      read(values(position), *, iostat=io_status) value
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, invalid)
         return
      end if
      position = position + 1
   end subroutine read_required_integer

   subroutine read_required_real(values, value_count, position, value, missing, invalid, status_value)
      implicit none
      character(*), intent(in) :: values(:)
      integer, intent(in) :: value_count
      integer, intent(inout) :: position
      real(r_p), intent(out) :: value
      character(*), intent(in) :: missing, invalid
      type(status_t), intent(out) :: status_value
      integer :: io_status

      call clear_status(status_value)
      if (position > value_count) then
         call set_status(status_value, status_missing_argument, missing)
         return
      end if
      read(values(position), *, iostat=io_status) value
      if (io_status /= 0) then
         call set_status(status_value, status_invalid_argument, invalid)
         return
      end if
      position = position + 1
   end subroutine read_required_real

   logical function letter_option(argument)
      implicit none
      character(*), intent(in) :: argument
      character :: letter

      letter_option = .false.
      if (len_trim(argument) < 2 .or. argument(1:1) /= '-') return
      letter = argument(2:2)
      if (letter >= 'a' .and. letter <= 'z') letter = achar(iachar(letter) - 32)
      letter_option = letter >= 'A' .and. letter <= 'Z'
   end function letter_option

   module logical function key_option(argument)
      implicit none
      character(*), intent(in) :: argument

      key_option = len_trim(argument) >= 2 .and. argument(1:1) == '-'
      if (.not.key_option) return
      key_option = argument(2:2) == 'K' .or. argument(2:2) == 'k'
   end function key_option

   module subroutine xyz_base(xyz_path, base_length, directory_length)
      implicit none
      character(*), intent(in) :: xyz_path
      integer, intent(out) :: base_length, directory_length
      integer :: i, path_length

      path_length = len_trim(xyz_path)
      base_length = path_length
      do i = 1, path_length
         select case (xyz_path(i:i))
         case ('/', ']', ':', '~', achar(backslash))
            base_length = path_length
         case ('.')
            base_length = i - 1
         end select
      end do
      directory_length = 0
      do i = base_length, 1, -1
         select case (xyz_path(i:i))
         case ('/', ']', ':', '~', achar(backslash))
            directory_length = i
            return
         end select
      end do
   end subroutine xyz_base
end submodule config_cli
