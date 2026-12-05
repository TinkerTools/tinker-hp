!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module  sizes  --  parameter values to set array dimensions  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @file MOD_sizes.f90
!> @brief Parameter values that set array dimensions.
!
!> @brief Values for critical array dimensions used throughout the software.
!>
!> maxbnd, maxang, maxtors and maxbitor are not parameters: readxyz sets them from
!> the number of atoms.
!> @ingroup data
module sizes
   implicit none
   integer :: maxvalue !<max allowed number of atoms directly bonded to an atom
   integer :: maxgrp !<max allowed number of user-defined groups of atoms
   integer :: maxtyp !<max allowed number of force field atom type definitions
   integer :: maxclass !<max allowed number of force field atom class definitions
   integer :: maxprm !<max allowed number of lines in the parameter file
   integer :: maxkey !<max allowed number of lines in the keyword file
   integer :: maxfft !<max allowed number of grid points in each FFT dimension
   integer :: maxring !<max allowed number of 3-, 4-, 5- or 6-membered rings
   integer :: maxbio !<max allowed number of biopolymer atom definitions
   integer :: maxele !<max allowed number of elements in periodic table
   integer :: maxamino !<max allowed number of amino acid residue types
   integer :: maxnuc !<max allowed number of nucleic acid residue types
   integer :: maxbnd !<max allowed number of bonds (4*n, set in readxyz)
   integer :: maxang !<max allowed number of angles (6*n, set in readxyz)
   integer :: maxtors !<max allowed number of torsions (18*n, set in readxyz)
   integer :: maxbitor !<max allowed number of bitorsions (54*n, set in readxyz)
   parameter (maxvalue=8)
   parameter (maxgrp=1000)
   parameter (maxtyp=5000)
   parameter (maxclass=2000)
   parameter (maxprm=25000)
   parameter (maxkey=5000)
   parameter (maxfft=864)
   parameter (maxring=10000)
   parameter (maxbio=10000)
   parameter (maxele=112)
   parameter (maxamino=38)
   parameter (maxnuc=12)
   integer :: tinkerdebug !<debug level, read from the environment variable TINKER_DEBUG
   save
end
