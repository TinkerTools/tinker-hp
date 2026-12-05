!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module uprior  --  previous values of induced dipole moments  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_uprior.f90
!> @brief Previous induced dipoles and coefficients of the dipole predictors.
!
!> @brief Stored sets of previous induced dipoles (and positions) and the
!> coefficients of the predictor of the initial guess of the solvers.
!> @ingroup polarization
module uprior
   implicit none
   integer :: maxualt !<maximum number of sets of induced dipoles to save
   parameter (maxualt=7)
   integer :: nualt !<number of prior sets of induced dipoles in storage
   integer :: nualtshort !<number of prior sets of short range induced dipoles
                        !< in storage (respa1)
   integer :: ihist = 0 !<slot of the latest set in udalt/upalt (the sets rotate in place)
   integer :: ihistshort = 0 !<slot of the latest set in udshortalt/upshortalt
   real*8 :: gear(maxualt) !<coefficients for Gear predictor binomial method
   real*8 :: aspc(maxualt) !<coefficients for always stable predictor-corrector
   real*8 :: bpred(maxualt) !<coefficients for induced dipole predictor polynomial
   real*8 :: bpredp(maxualt) !<coefficients for predictor polynomial in energy field
   real*8, allocatable :: udalt(:,:,:) !<prior values for induced dipoles at each site
   real*8, allocatable :: udshortalt(:,:,:) !<prior values for short range induced
                                                   !< dipoles at each site
   real*8, allocatable :: upalt(:,:,:) !<prior values for induced dipoles in energy field
   real*8, allocatable :: upshortalt(:,:,:) !<prior values for short range induced
                                                   !< dipoles in energy field
   real*8, allocatable :: xalt(:,:) !<positions of the latest dipoles in udalt/upalt
   real*8, allocatable :: xshortalt(:,:) !<positions of the latest dipoles in udshortalt/upshortalt
   logical :: use_pred !<flag to control use of induced dipole prediction
   character*4 :: polpred !<type of predictor polynomial (Gear, ASPC or LSQR)
   save
contains
!
!> @brief Slot of the k-th latest set of a history whose latest set is in slot ihead.
!>
!> The sets rotate in place instead of being shifted at each step.
!> @param[in] ihead slot of the latest set
!> @param[in] k rank of the wanted set (1 for the latest)
!> @return slot index, between 1 and maxualt
!> @ingroup polarization
   integer function hslot(ihead,k)
   integer, intent(in) :: ihead,k
   hslot = modulo(ihead-k,maxualt) + 1
   end function
end
