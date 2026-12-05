!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  module kantor  --  angle-torsion forcefield parameters  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file MOD_kantor.f90
!> @brief Force field parameters of the angle-torsion terms.
!
!> @brief Torsional amplitude parameters of the angle-torsion terms and the
!> strings of atom classes they apply to.
!> @ingroup params
module kantor
   implicit none
   integer :: maxnat !<maximum number of angle-torsion parameter entries
   parameter (maxnat=500)
   real*8 :: atcon(6,maxnat) !<torsional amplitude parameters for angle-torsion
   character*16 :: kat(maxnat) !<string of atom classes for angle-torsion terms
   save
end
