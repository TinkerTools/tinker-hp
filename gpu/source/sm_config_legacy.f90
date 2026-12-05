!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
#include "tinker_macro.h"

! Temporary publication of the Configuration to the legacy globals: the early
! configuration and the legacy command line. The Keyword records are reachable
! only through the lookup interface of config.
submodule (config) config_legacy
   implicit none
contains

   module subroutine publish_legacy_cli(raw_cli)
      use argue, only: maxarg, narg, arg
      implicit none
      type(raw_cli_t), intent(in) :: raw_cli
      integer :: i

      narg = min(raw_cli%count, maxarg)
      arg = ''
      do i = 0, narg
         arg(i) = raw_cli%argument(i)
      end do
   end subroutine publish_legacy_cli

   module subroutine apply_early_configuration(configuration)
      use dcdmod, only: dcdio
      use domdec, only: nrec
      use files, only: filename, leng, ldir
      use potent, only: use_pmecore
      use replicas, only: nreps, use_reps
      implicit none
      type(config_t), intent(in) :: configuration

      filename = configuration%xyz_path
      leng = configuration%xyz_base_length
      ldir = configuration%xyz_directory_length
      dcdio = configuration%dcd_enabled
      use_reps = configuration%replicas_enabled
      nreps = configuration%replica_count
      use_pmecore = configuration%pme_enabled
      nrec = configuration%pme_processes
      call control
   end subroutine apply_early_configuration
end submodule config_legacy
