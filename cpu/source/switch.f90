!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine switch  --  get switching function coefficients  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file switch.f90
!> @brief Polynomial switching functions for the cutoffs.
!
!> @brief Sets the coefficients used by the fifth and seventh order
!> polynomial switching functions for spherical cutoffs.
!>
!> The cutoff off and taper cut are taken from the cutoff module for the
!> requested interaction; the 5th degree multiplicative coefficients
!> c0-c5 and, for CHARGE only, the 7th degree additive coefficients
!> f0-f7 are stored in the shunt module (zero for truncation cutoffs).
!> Ewald modes use the Ewald cutoff without any switching window.
!> @param[in] mode interaction type: VDW, REPULS, DISP, CHARGE, CHGTRN,
!>                 MPOLE, EWALD, SHORTEWALD, DEWALD or SHORTDEWALD
!>                 (anything else takes the smallest of the vdW, charge
!>                 and multipole cutoffs)
!> @ingroup neighbors
subroutine switch (mode)
   use cutoff
   use shunt
   implicit none
   real*8 denom,term
   real*8 off3,off4,off5
   real*8 off6,off7
   real*8 cut3,cut4,cut5
   real*8 cut6,cut7
   character*11 mode
!
!
!     get the switching window for the current potential type
!
   if (mode(1:3) .eq. 'VDW') then
      off = vdwcut
      cut = vdwtaper
   else if (mode(1:6) .eq. 'REPULS') then
      off = repcut
      cut = reptaper
   else if (mode(1:4) .eq. 'DISP') then
      off = dispcut
      cut = disptaper
   else if (mode(1:6) .eq. 'CHARGE') then
      off = chgcut
      cut = chgtaper
   else if (mode(1:6) .eq. 'CHGTRN') then
      off = ctrncut
      cut = ctrntaper
   else if (mode(1:5) .eq. 'MPOLE') then
      off = mpolecut
      cut = mpoletaper
   else if (mode(1:5) .eq. 'EWALD') then
      off = ewaldcut
      cut = ewaldcut
   else if (mode(1:10) .eq. 'SHORTEWALD') then
      off = ewaldshortcut
      cut = ewaldshortcut
   else if (mode(1:6) .eq. 'DEWALD') then
      off = dewaldcut
      cut = dewaldcut
   else if (mode(1:11) .eq. 'SHORTDEWALD') then
      off = dewaldshortcut
      cut = dewaldshortcut
   else
      off = min(vdwcut,chgcut,mpolecut)
      cut = min(vdwtaper,chgtaper,mpoletaper)
   end if
!
!     set switching coefficients to zero for truncation cutoffs
!
   c0 = 0.0d0
   c1 = 0.0d0
   c2 = 0.0d0
   c3 = 0.0d0
   c4 = 0.0d0
   c5 = 0.0d0
   f0 = 0.0d0
   f1 = 0.0d0
   f2 = 0.0d0
   f3 = 0.0d0
   f4 = 0.0d0
   f5 = 0.0d0
   f6 = 0.0d0
   f7 = 0.0d0
!
!     store the powers of the switching window cutoffs
!
   off2 = off * off
   off3 = off2 * off
   off4 = off2 * off2
   off5 = off2 * off3
   off6 = off3 * off3
   off7 = off3 * off4
   cut2 = cut * cut
   cut3 = cut2 * cut
   cut4 = cut2 * cut2
   cut5 = cut2 * cut3
   cut6 = cut3 * cut3
   cut6 = cut3 * cut3
   cut7 = cut3 * cut4
!
!     get 5th degree multiplicative switching function coefficients
!
   if (cut .lt. off) then
      denom = (off-cut)**5
      c0 = off*off2 * (off2-5.0d0*off*cut+10.0d0*cut2) / denom
      c1 = -30.0d0 * off2*cut2 / denom
      c2 = 30.0d0 * (off2*cut+off*cut2) / denom
      c3 = -10.0d0 * (off2+4.0d0*off*cut+cut2) / denom
      c4 = 15.0d0 * (off+cut) / denom
      c5 = -6.0d0 / denom
   end if
!
!     get 7th degree additive switching function coefficients
!
   if (cut.lt.off .and. mode(1:6).eq.'CHARGE') then
      term = 9.3d0 * cut*off / (off-cut)
      denom = cut7 - 7.0d0*cut6*off + 21.0d0*cut5*off2&
      &- 35.0d0*cut4*off3 + 35.0d0*cut3*off4&
      &- 21.0d0*cut2*off5 + 7.0d0*cut*off6 - off7
      denom = term * denom
      f0 = cut3*off3 * (-39.0d0*cut+64.0d0*off) / denom
      f1 = cut2*off2&
      &* (117.0d0*cut2-100.0d0*cut*off-192.0d0*off2) / denom
      f2 = cut*off * (-117.0d0*cut3-84.0d0*cut2*off&
      &+534.0d0*cut*off2+192.0d0*off3) / denom
      f3 = (39.0d0*cut4+212.0d0*cut3*off-450.0d0*cut2*off2&
      &-612.0d0*cut*off3-64.0d0*off4) / denom
      f4 = (-92.0d0*cut3+66.0d0*cut2*off&
      &+684.0d0*cut*off2+217.0d0*off3) / denom
      f5 = (42.0d0*cut2-300.0d0*cut*off-267.0d0*off2) / denom
      f6 = (36.0d0*cut+139.0d0*off) / denom
      f7 = -25.0d0 / denom
   end if
   return
end
!
!> @brief Smooth switching function between the short and the long range
!> parts of the RESPA1 splitting, and its derivative.
!>
!> With \f$u = (r - r_c + \lambda)/\lambda\f$, the switch is
!> \f$s = 1 + u^3 (15u - 6u^2 - 10)\f$ for \f$r_c - \lambda \le r \le r_c\f$,
!> 1 below this window and 0 beyond rc.
!> @param[in] r distance (Angstrom)
!> @param[in] rc cutoff where the switch reaches zero (Angstrom)
!> @param[in] lambda width of the switching window (Angstrom)
!> @param[out] s value of the switching function
!> @param[out] ds derivative of s with respect to r (1/Angstrom)
!> @ingroup neighbors
subroutine switch_respa(r,rc,lambda,s,ds)
   implicit none
   real*8 r,rc,lambda,s,ds,u,du

!
   if (r.le.(rc-lambda)) then
      s = 1d0
      ds = 0d0
   else if (((rc-lambda).le.r).and.(r.le.rc)) then
      u = (1d0/lambda)*(r-rc+lambda)
      du = 1d0/lambda
      s = 1 + u**3*(15*u - 6*u**2 - 10)
      ds = 3*du*u**2*(15*u - 6*u**2 - 10) +&
      &u**3*(15*du - 12*du*u)
   else if (r.ge.rc) then
      s = 0d0
      ds = 0d0
   end if
   return
end
!
