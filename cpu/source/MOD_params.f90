!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module params  --  contents of force field parameter file  ##
!     ##                                                             ##
!     #################################################################
!
!> @file MOD_params.f90
!> @brief Contents of the force field parameter file.
!
!> @brief Lines of the force field parameter file, kept in memory for readprm.
!> @ingroup setup
module params
   use sizes
   implicit none
   integer :: nprm !<number of nonblank lines in the parameter file
   character*240 :: prmline(maxprm) !<contents of each individual parameter file line
   save
end
