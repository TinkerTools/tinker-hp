!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module inform  --  control values for I/O and program flow  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_inform.f90
!> @brief Control values for printing and program flow, debug switches and
!> interfaces of the information routines.
!
!> @brief Printing and output intervals, verbosity and abort flags, the
!> identifier of the running program, the debug switches and the
!> interfaces of the routines implemented in MOD_subInform.f90.
!> @ingroup data
module inform
   implicit none
   integer :: digits !<decimal places output for energy and coordinates
   integer :: iprint !<steps between status printing (0=no printing)
   integer :: iwrite !<steps between coordinate dumps (0=no dumps)
   integer :: isend !<steps between socket communication (0=no sockets)
   logical :: silent !<logical flag to turn off all information printing
   logical :: verbose !<logical flag to turn on extra information printing
   logical :: dd_verbose !<logical flag to turn on extra information printing about dd
   logical :: verbosepmetime !<logical flag to turn on extra timings of PME printing
   logical :: verboseforcestime !<logical flag to turn on extra timings of forces
   logical :: debug !<logical flag to turn on full debug printing
   logical :: holdup !<logical flag to wait for carriage return on exit
   logical :: abort !<logical flag to stop execution at next chance

   ! All program list
   enum,bind(C)
      enumerator analyze_a
      enumerator bar_a
      enumerator dynamic_a
      enumerator minimize_a
      enumerator testgrad_a
      enumerator pimd_a
   end enum
   integer:: app_id=dynamic_a !< program being run (analyze_a, ...), set by the program

   ! Debug static counter
   enum,bind(C)
      enumerator tindPath,tindForce,tindEnergy,tindAtom
   end enum
   logical deb_Path,deb_Force,deb_Energy,deb_Atom !<debug switches (initDebugEnv)


   ! Inform separated Subroutines
   interface
!> @brief Sets the debug switches from the TINKER_DEBUG environment variable.
!> @ingroup utils
      module subroutine initDebugEnv
      end subroutine
   end interface

   interface
!> @brief Prints the minimum, maximum and sum of the positions, velocities and
!> accelerations of the local active atoms.
!> @param[in] opt 0 (default) uses the accelerations a, 1 the accelerations aalt
!> @ingroup utils
      module subroutine info_minmax_pva(opt)
         integer,optional::opt
      end subroutine
   end interface
   interface
!> @brief Prints a summary of the system and the simulation settings.
!> @ingroup utils
      module subroutine info_dyn()
      end subroutine
   end interface

   interface minmaxone
!> @brief Prints the minimum, maximum and L1 norm of an integer array.
!> @param[in] vector array to examine
!> @param[in] sz size of the array
!> @param[in] name label printed with the values
!> @ingroup utils
      module subroutine minmaxonei( vector,sz,name )
         implicit none
         integer sz
         integer vector(*)
         character(*),optional,intent(in)::name
      end subroutine
!> @brief Prints the minimum, maximum and L1 norm of a real array.
!> @param[in] vector array to examine
!> @param[in] sz size of the array
!> @param[in] name label printed with the values
!> @ingroup utils
      module subroutine minmaxonet( vector,sz,name )
         implicit none
         integer sz
         real*8 vector(*)
         character(*),optional,intent(in)::name
      end subroutine
   end interface

   interface normp
!> @brief Computes the sum of the squares (or of the p-th powers) of the
!> absolute values of an array.
!> @param[in] array array to examine
!> @param[in] n size of the array
!> @param[out] val \f$ \sum_i |a_i|^2 \f$, or \f$ \sum_i |a_i|^p \f$
!> @param[in] p optional exponent
!> @ingroup utils
      module subroutine normt( array,n,val,p )
         integer n
         integer,optional::p
         real*8 array(*)
         real*8 val
      end subroutine
   end interface
end
