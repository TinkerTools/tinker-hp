!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module replicas    --  replicas variables                      ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file MOD_replicas.f90
!> @brief Global data of the multiple replica runs.
!
!> @brief Number of replicas, index of the local one, communicator between the
!> replica roots and initial lambda values.
!> @ingroup parallel
module replicas
   implicit none
   integer :: nreps !<number of replicas
   integer :: rank_reploc !<index of the local replica
   integer :: COMM_ROOT2ROOT !<communicator between the ranks 0 of the replicas
   logical :: use_reps=.FALSE. !<logical flag to determine if multiple replicas are used
   real*8, allocatable :: lambdastart(:) !<array of initial lambda values (lambda dynamics)
   save
end module replicas
