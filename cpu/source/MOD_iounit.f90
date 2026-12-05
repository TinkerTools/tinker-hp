!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module iounit  --  Fortran input/output (I/O) unit numbers  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_iounit.f90
!> @brief Fortran unit numbers of the main input and output.
!
!> @brief Fortran input/output unit numbers of the main input and output.
!> @ingroup io
module iounit
   implicit none
   integer :: iout !<Fortran I/O unit for main output (default=6)
   integer :: input !<Fortran I/O unit for main input (default=5)
   save
end
