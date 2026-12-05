!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module initialization  --  common runtime lifecycle      ##
!     ##                                                           ##
!     ###############################################################
!
#include "tinker_macro.h"
module initialization
   use config, only: raw_cli_t, config_t
   use mdevice, only: channel_t
   use parallel, only: parallel_t
   use status, only: status_t
   use structure, only: structure_t
   implicit none

   type, public :: application_t
      integer :: identity = 0
   end type application_t

   type(application_t), parameter :: dynamic_application = application_t(1)
   type(application_t), parameter :: minimize_application = application_t(2)
   type(application_t), parameter :: radial_application = application_t(3)
   type(application_t), parameter :: analyze_application = application_t(4)
   type(application_t), parameter :: pimd_application = application_t(5)
   type(application_t), parameter :: analyze_beads_application = application_t(6)
   type(application_t), parameter :: bar_application = application_t(7)
   type(application_t), parameter :: pibar_application = application_t(8)
   type(application_t), parameter :: testgrad_application = application_t(9)

   integer, parameter :: energy_generation = 1
   integer, parameter :: bar_file_only = 2
   integer, parameter :: platform_bootstrap = 3

   integer, parameter :: initialization_phase_count = 12
   integer, parameter :: phase_identity = 1
   integer, parameter :: phase_legacy_initial = 2
   integer, parameter :: phase_key_discovery = 3
   integer, parameter :: phase_prm_discovery = 4
   integer, parameter :: phase_topology_configuration = 5
   integer, parameter :: phase_mpi_platform = 6
   integer, parameter :: phase_gpu_platform = 7
   integer, parameter :: phase_structure = 8
   integer, parameter :: phase_complete_configuration = 9
   integer, parameter :: phase_geometry = 10
   integer, parameter :: phase_layout_neighbours = 11
   integer, parameter :: phase_mechanics = 12

   ! Test-only observer; production callers do not provide it.
   type, public :: init_probe_t
      integer :: fail_at = 0
      integer :: count = 0
      integer :: phase(initialization_phase_count) = 0
   end type init_probe_t

   interface
      module subroutine initialize_defaults(raw_cli, status_value)
         type(raw_cli_t), intent(in) :: raw_cli
         type(status_t), intent(out) :: status_value
      end subroutine initialize_defaults

      module subroutine initialize(application, raw_cli, configuration, molecular_structure, &
         &platform, main_work, status_value, probe, mode, key_lines, single_process_replicas)
         type(application_t), intent(in) :: application
         type(raw_cli_t), intent(in) :: raw_cli
         type(config_t), intent(out) :: configuration
         type(structure_t), intent(out) :: molecular_structure
         type(parallel_t), intent(inout) :: platform
         type(channel_t), intent(out) :: main_work
         type(status_t), intent(out) :: status_value
         type(init_probe_t), intent(inout), optional :: probe
         integer, intent(in), optional :: mode
         ! keyfile lines appended after the keyfile (C interface)
         character(len=*), intent(in), optional :: key_lines(:)
         ! refuse (status_unsupported) a replica of several processes right
         ! after the MPI topology, before any collective in the replicas
         ! (GPU C interface)
         logical, intent(in), optional :: single_process_replicas
      end subroutine initialize

      module subroutine initialize_state(application, raw_cli, configuration, molecular_structure, &
         &platform, status_value, state)
         type(application_t), intent(in) :: application
         type(raw_cli_t), intent(in) :: raw_cli
         type(config_t), intent(inout) :: configuration
         type(structure_t), intent(out) :: molecular_structure
         type(parallel_t), intent(inout) :: platform
         type(status_t), intent(out) :: status_value
         integer, intent(in) :: state
      end subroutine initialize_state
   end interface
end module initialization
