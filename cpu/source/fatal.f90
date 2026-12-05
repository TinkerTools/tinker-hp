!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine fatal  --  terminate the program abnormally  ##
!     ##                                                          ##
!     ##############################################################
!
!> @file fatal.f90
!> @brief Abnormal termination of the program.
!
!> @brief Terminates execution due to a user request, a severe error or some other
!> nonstandard condition.
!>
!> Rank 0 of the domain decomposition communicator prints a final warning, then the
!> process stops with exit status 1 so that callers (shell scripts, mpirun, Python
!> through the shared library) can detect the failure.
!> @ingroup utils
subroutine fatal
   use domdec
   use iounit
   implicit none
!
!
!     print a final warning message, then quit
!
   if (rank.eq.0) write (iout,10)
10 format (/,' TINKER is Unable to Continue; Terminating',&
   &' the Current Calculation',/)
!
!     non-zero exit status so that callers (shell scripts, mpirun,
!     Python through the shared library) can detect the failure
!
   stop 1
end
!
!> @brief Terminates every process together, once the reason of the stop is printed.
!>
!> Flushes iout and waits on a barrier over comm_universe before calling fatal, so
!> that the processes printing the reason are not cut short by others (fatal alone
!> may end the run before another process prints; with pimd, every bead group has its
!> rank 0). Collective over comm_universe: every process must call it.
!> @ingroup utils
subroutine fatal_all
   use domdec, only: comm_universe
   use iounit
   use mpi
   implicit none
   integer ierr
!
   flush (iout)
   call MPI_BARRIER(comm_universe,ierr)
   call fatal
end
