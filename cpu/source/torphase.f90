!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine torphase  --  torsional amplitude and phase  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file torphase.f90
!> @brief Storage format of the torsional amplitudes and phases.
!
!> @brief Sets the n-fold amplitude and phase values for each torsion via
!> sorting of the input parameters.
!>
!> On output, vt(k) and st(k) hold the amplitude and phase of the k-fold
!> term, the phases being shifted into [-180,180] degrees; the input is
!> read until the first zero fold.
!> @param[in] ft periodicities (folds) of the input terms
!> @param[in,out] vt amplitudes (kcal/mol), sorted by fold on output
!> @param[in,out] st phase angles (degrees), sorted by fold on output
!> @ingroup params
subroutine torphase (ft,vt,st)
   implicit none
   integer i,k
   integer ft(6)
   real*8 vt(6),st(6)
   real*8 ampli(6),phase(6)
!
!
!     copy the input fold, amplitude and phase angles
!
   do i = 1, 6
      ampli(i) = vt(i)
      phase(i) = st(i)
      vt(i) = 0.0d0
      st(i) = 0.0d0
   end do
!
!     shift the phase angles into the standard range
!
   do i = 1, 6
      do while (phase(i) .lt. -180.0d0)
         phase(i) = phase(i) + 360.0d0
      end do
      do while (phase(i) .gt. 180.0d0)
         phase(i) = phase(i) - 360.0d0
      end do
   end do
!
!     convert input torsional parameters to storage format
!
   do i = 1, 6
      k = ft(i)
      if (k .eq. 0) then
         goto 10
      else if (k .le. 6) then
         vt(k) = ampli(i)
         st(k) = phase(i)
      end if
   end do
10 continue
   return
end
