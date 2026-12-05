!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module chunks  --  values for PME grid spatial decomposition  ##
!     ##                                                                ##
!     ####################################################################
!
!> @file MOD_chunks.f90
!> @brief Extent of the B-spline stencil on the PME grid.
!
!> @brief Number of PME grid points on each side of a site and offset into the
!> B-spline coefficients, set from bsorder by kewald.
!> @ingroup ewald
module chunks
   implicit none
   integer :: nlpts !<PME grid points to the left of center point
   integer :: nrpts !<PME grid points to the right of center point
   integer :: grdoff !<offset for index into B-spline coefficients
   save
end
