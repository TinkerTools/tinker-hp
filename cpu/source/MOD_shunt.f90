!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module shunt  --  polynomial switching function coefficients  ##
!     ##                                                                ##
!     ####################################################################
!
!
!> @file MOD_shunt.f90
!> @brief Cutoff distances and polynomial switching function coefficients.
!
!> @brief Cutoff and switching distances and the coefficients of the multiplicative
!> and additive polynomial switching functions.
!> @ingroup neighbors
module shunt
   implicit none
   real*8 :: off !<distance at which the potential energy goes to zero
   real*8 :: off2 !<square of distance at which the potential goes to zero
   real*8 :: cut !<distance at which switching of the potential begins
   real*8 :: cut2 !<square of distance at which the switching begins
   real*8 :: c0 !<zeroth order coefficient of multiplicative switch
   real*8 :: c1 !<first order coefficient of multiplicative switch
   real*8 :: c2 !<second order coefficient of multiplicative switch
   real*8 :: c3 !<third order coefficient of multiplicative switch
   real*8 :: c4 !<fourth order coefficient of multiplicative switch
   real*8 :: c5 !<fifth order coefficient of multiplicative switch
   real*8 :: f0 !<zeroth order coefficient of additive switch function
   real*8 :: f1 !<first order coefficient of additive switch function
   real*8 :: f2 !<second order coefficient of additive switch function
   real*8 :: f3 !<third order coefficient of additive switch function
   real*8 :: f4 !<fourth order coefficient of additive switch function
   real*8 :: f5 !<fifth order coefficient of additive switch function
   real*8 :: f6 !<sixth order coefficient of additive switch function
   real*8 :: f7 !<seventh order coefficient of additive switch function
   save
contains
!
!> @brief Value and radial derivative of the 5th degree multiplicative switch.
!>
!> Same polynomial as c5*r**5+...+c0, written in s = (off-r)/(off-cut) as
!> s**3*(10-15*s+6*s**2): the expanded form cancels to rounding noise near
!> off (its terms reach c0 ~ 1e5-1e6), so the energy and the count of an
!> interaction just inside the cutoff depended on the compiler.
!> Requires a switching window (cut < off) set by switch.
!> @param[in] r distance
!> @param[out] taper switch value, 1 at cut and 0 at off
!> @param[out] dtaper derivative of the switch with respect to r
   pure subroutine taper5 (r,taper,dtaper)
      real*8, intent(in) :: r
      real*8, intent(out) :: taper,dtaper
      real*8 s,w
      w = off - cut
      s = (off-r) / w
      taper = s*s*s * (10.0d0+s*(-15.0d0+6.0d0*s))
      dtaper = -30.0d0 * s*s * (1.0d0-s)**2 / w
   end subroutine
end
