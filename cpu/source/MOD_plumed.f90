!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module plumed -- PLUMED/Tinker-HP interface                  ##
!     ##                                                               ##
!     ###################################################################
!
!> @file MOD_plumed.f90
!> @brief Global data of the PLUMED interface.
!
!> @brief State of the PLUMED interface: input and log files, unit conversions and
!> the local atom data exchanged with PLUMED at each gradient call.
!>
!> Only compiled with PLUMED defined; set up in mdinit and used in gradient.
!> @ingroup freeenergy
module plumed
   implicit none
#ifdef PLUMED
   integer :: ncount !<step counter passed to PLUMED, incremented at each gradient call
   integer, allocatable, dimension(:) :: pl_glob !< 0-based global indices of the local atoms for
                                                 !< PLUMED
   logical :: lplumed = .false. !<flag governing use of PLUMED
   real*8 :: energyUnits !<Tinker-HP energy unit in PLUMED units (kcal/mol to kJ/mol)
   real*8 :: lengthUnits !<Tinker-HP length unit in PLUMED units (Angstrom to nm)
   real*8 :: timeUnits !<MD time unit passed to PLUMED (1, the time step dt is in ps)
   character(len=100) :: pl_input !<name of the PLUMED input file (keyword PLUMED)
   character(len=100) :: pl_output !<name of the PLUMED log file (keyword PLUMED)
   real*8, allocatable :: pl_pos(:,:) !<positions of the local atoms passed to PLUMED (3,n)
   real*8, allocatable :: pl_force(:,:) !< PLUMED forces on the local atoms (3,n), taken off the
                                        !< gradient
   real*8, allocatable :: pl_mass(:) !<masses of the local atoms passed to PLUMED
   real*8 :: pl_virial(3,3) !<virial contribution from PLUMED
   real*8 :: pl_epot !<potential energy passed to PLUMED
   integer, target :: pl_stop = 0 !<set to 1 by PLUMED (setStopFlag) when an action
                                  !< such as COMMITTOR asks for the end of the run
   logical :: pl_stop_registered = .false. !<pl_stop is registered with PLUMED
   integer :: pl_stop_step = 0 !<step at which all the processes agreed to stop
                               !< (plumed_check_stop), 0 before
#endif
   save
#ifdef PLUMED
contains
!
!> @brief Agrees on a PLUMED stop request at step istep.
!>
!> While pl_stop is registered and no stop was agreed yet, takes the max of
!> pl_stop over comm_universe (all the replicas) and sets pl_stop_step to
!> istep on every process when PLUMED asked any of them to stop: a
!> COMMITTOR sees the same collective variables on the processes of a
!> replica, but the replicas reach their basins at different steps. Called
!> by mdsave at each step. Collective over comm_universe (when it does
!> something).
!> @param[in] istep index of the current time step
!> @ingroup freeenergy
   subroutine plumed_check_stop(istep)
      use domdec, only: comm_universe
      use mpi
      implicit none
      integer, intent(in) :: istep
      integer flag,ierr
      if (.not.pl_stop_registered .or. pl_stop_step.ne.0) return
      call MPI_ALLREDUCE(pl_stop,flag,1,MPI_INTEGER,MPI_MAX,comm_universe,&
         &ierr)
      if (flag.ne.0) pl_stop_step = istep
   end subroutine plumed_check_stop
#endif
end
