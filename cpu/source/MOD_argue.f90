!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module argue  --  command line arguments at program startup ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_argue.f90
!> @brief Command line arguments given at program startup.
!
!> @brief Command line arguments of the program and flags marking those
!> not yet used.
!> @ingroup setup
module argue
   implicit none
   integer :: maxarg!<maximum number of command line arguments
   parameter (maxarg=20)
   integer :: narg!<number of command line arguments to the program
   logical :: listarg(0:maxarg)!<flag to mark available command line arguments
   character*240 :: arg(0:maxarg)!<strings containing the command line arguments
   integer :: lastarg = 0!<index of the argument returned by the last nextarg call
   integer :: xyzarg = 0!<index of the argument naming the current coordinate file, 0 if none
   save
end
