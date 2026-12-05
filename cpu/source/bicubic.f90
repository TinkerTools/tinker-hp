!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine bcuint  --  bicubic interpolation of function  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file bicubic.f90
!> @brief Bicubic interpolation on a 2D grid cell: value, gradient and Hessian.
!
!> @brief Performs a bicubic interpolation of the function value on a 2D
!> spline grid cell.
!>
!> Reference: W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P.
!> Flannery, Numerical Recipes (Fortran), 2nd Ed., Cambridge University
!> Press, 1992, Section 3.6.
!> @param[in] y   function values at the four corners of the grid cell
!> @param[in] y1  derivatives along x1 at the four corners
!> @param[in] y2  derivatives along x2 at the four corners
!> @param[in] y12 cross derivatives at the four corners
!> @param[in] x1l lower bound of the cell along x1
!> @param[in] x1u upper bound of the cell along x1
!> @param[in] x2l lower bound of the cell along x2
!> @param[in] x2u upper bound of the cell along x2
!> @param[in] x1  first coordinate of the interpolation point
!> @param[in] x2  second coordinate of the interpolation point
!> @param[out] ansy interpolated function value
!> @ingroup utils
subroutine bcuint (y,y1,y2,y12,x1l,x1u,x2l,x2u,x1,x2,ansy)
   implicit none
   integer i
   real*8 x1,x1l,x1u
   real*8 x2,x2l,x2u
   real*8 t,u,ansy
   real*8 y(4),y12(4)
   real*8 y1(4),y2(4)
   real*8 c(4,4)
!
!     get coefficients, then perform bicubic interpolation
!
   call bcucof (y,y1,y2,y12,x1u-x1l,x2u-x2l,c)
   t = (x1-x1l) / (x1u-x1l)
   u = (x2-x2l) / (x2u-x2l)
   ansy = 0.0d0
   do i = 4, 1, -1
      ansy = t*ansy + ((c(i,4)*u+c(i,3))*u+c(i,2))*u + c(i,1)
   end do
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine bcuint1  --  bicubic interpolation of gradient  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Performs a bicubic interpolation of the function value and
!> gradient along the directions of a 2D spline grid cell.
!>
!> Reference: W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P.
!> Flannery, Numerical Recipes (Fortran), 2nd Ed., Cambridge University
!> Press, 1992, Section 3.6.
!> @param[in] y   function values at the four corners of the grid cell
!> @param[in] y1  derivatives along x1 at the four corners
!> @param[in] y2  derivatives along x2 at the four corners
!> @param[in] y12 cross derivatives at the four corners
!> @param[in] x1l lower bound of the cell along x1
!> @param[in] x1u upper bound of the cell along x1
!> @param[in] x2l lower bound of the cell along x2
!> @param[in] x2u upper bound of the cell along x2
!> @param[in] x1  first coordinate of the interpolation point
!> @param[in] x2  second coordinate of the interpolation point
!> @param[out] ansy interpolated function value
!> @param[out] ansy1 interpolated derivative along x1
!> @param[out] ansy2 interpolated derivative along x2
!> @ingroup utils
subroutine bcuint1 (y,y1,y2,y12,x1l,x1u,x2l,x2u,&
&x1,x2,ansy,ansy1,ansy2)
   implicit none
   integer i
   real*8 x1,x1l,x1u
   real*8 x2,x2l,x2u
   real*8 t,u,ansy
   real*8 ansy1,ansy2
   real*8 y(4),y12(4)
   real*8 y1(4),y2(4)
   real*8 c(4,4)
!
!     get coefficients, then perform bicubic interpolation
!
   call bcucof (y,y1,y2,y12,x1u-x1l,x2u-x2l,c)
   t = (x1-x1l) / (x1u-x1l)
   u = (x2-x2l) / (x2u-x2l)
   ansy = 0.0d0
   ansy1 = 0.0d0
   ansy2 = 0.0d0
   do i = 4, 1, -1
      ansy = t*ansy + ((c(i,4)*u+c(i,3))*u+c(i,2))*u + c(i,1)
      ansy1 = u*ansy1 + (3.0d0*c(4,i)*t+2.0d0*c(3,i))*t + c(2,i)
      ansy2 = t*ansy2 + (3.0d0*c(i,4)*u+2.0d0*c(i,3))*u + c(i,2)
   end do
   ansy1 = ansy1 / (x1u-x1l)
   ansy2 = ansy2 / (x2u-x2l)
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine bcuint2  --  bicubic interpolation of Hessian  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Performs a bicubic interpolation of the function value, gradient
!> and Hessian along the directions of a 2D spline grid cell.
!>
!> Reference: W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P.
!> Flannery, Numerical Recipes (Fortran), 2nd Ed., Cambridge University
!> Press, 1992, Section 3.6.
!> @param[in] y   function values at the four corners of the grid cell
!> @param[in] y1  derivatives along x1 at the four corners
!> @param[in] y2  derivatives along x2 at the four corners
!> @param[in] y12 cross derivatives at the four corners
!> @param[in] x1l lower bound of the cell along x1
!> @param[in] x1u upper bound of the cell along x1
!> @param[in] x2l lower bound of the cell along x2
!> @param[in] x2u upper bound of the cell along x2
!> @param[in] x1  first coordinate of the interpolation point
!> @param[in] x2  second coordinate of the interpolation point
!> @param[out] ansy interpolated function value
!> @param[out] ansy1  interpolated derivative along x1
!> @param[out] ansy2  interpolated derivative along x2
!> @param[out] ansy12 interpolated cross second derivative
!> @param[out] ansy11 interpolated second derivative along x1
!> @param[out] ansy22 interpolated second derivative along x2
!> @ingroup utils
subroutine bcuint2 (y,y1,y2,y12,x1l,x1u,x2l,x2u,x1,x2,ansy,&
&ansy1,ansy2,ansy12,ansy11,ansy22)
   implicit none
   integer i
   real*8 x1,x1l,x1u,x2,x2l,x2u
   real*8 ansy,ansy1,ansy2
   real*8 ansy11,ansy22,ansy12
   real*8 y(4),y1(4),y2(4),y12(4)
   real*8 t,u,c(4,4)
!
!
!     get coefficients, then perform bicubic interpolation
!
   call bcucof (y,y1,y2,y12,x1u-x1l,x2u-x2l,c)
   t = (x1-x1l) / (x1u-x1l)
   u = (x2-x2l) / (x2u-x2l)
   ansy = 0.0d0
   ansy1 = 0.0d0
   ansy2 = 0.0d0
   ansy11 = 0.0d0
   ansy22 = 0.0d0
   do i = 4, 1, -1
      ansy = t*ansy + ((c(i,4)*u+c(i,3))*u+c(i,2))*u + c(i,1)
      ansy1 = u*ansy1 + (3.0d0*c(4,i)*t+2.0d0*c(3,i))*t + c(2,i)
      ansy2 = t*ansy2 + (3.0d0*c(i,4)*u+2.0d0*c(i,3))*u + c(i,2)
      ansy11 = u*ansy11 + 6.0d0*c(4,i)*t + 2.0d0*c(3,i)
      ansy22 = t*ansy22 + 6.0d0*c(i,4)*u + 2.0d0*c(i,3)
   end do
   ansy12 = 3.0d0*t*t*((3.0d0*c(4,4)*u+2.0d0*c(4,3))*u+c(4,2))&
   &+ 2.0d0*t*((3.0d0*c(3,4)*u+2.0d0*c(3,3))*u+c(3,2))&
   &+ (3.0d0*c(2,4)*u+2.0d0*c(2,3))*u + c(2,2)
   ansy1 = ansy1 / (x1u-x1l)
   ansy2 = ansy2 / (x2u-x2l)
   ansy11 = ansy11 / ((x1u-x1l)*(x1u-x1l))
   ansy22 = ansy22 / ((x2u-x2l)*(x2u-x2l))
   ansy12 = ansy12 / ((x1u-x1l)*(x2u-x2l))
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine bcucof  --  bicubic interpolation coefficients  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Determines the coefficient matrix needed for bicubic interpolation
!> of a function, gradients and cross derivatives.
!>
!> Reference: W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P.
!> Flannery, Numerical Recipes (Fortran), 2nd Ed., Cambridge University
!> Press, 1992, Section 3.6.
!> @param[in] y   function values at the four corners of the grid cell
!> @param[in] y1  derivatives along the first direction at the corners
!> @param[in] y2  derivatives along the second direction at the corners
!> @param[in] y12 cross derivatives at the corners
!> @param[in] d1  width of the cell along the first direction
!> @param[in] d2  width of the cell along the second direction
!> @param[out] c  bicubic coefficients c(i,j) of \f$t^{i-1} u^{j-1}\f$,
!>                with t and u the reduced coordinates in the cell
!> @ingroup utils
subroutine bcucof (y,y1,y2,y12,d1,d2,c)
   implicit none
   integer i,j,k
   real*8 xx,d1,d2,d1d2
   real*8 y(4),y12(4)
   real*8 y1(4),y2(4)
   real*8 x(16),cl(16)
   real*8 c(4,4)
   real*8 wt(16,16)
   save wt
   data wt / 1.0d0, 0.0d0,-3.0d0, 2.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &-3.0d0, 0.0d0, 9.0d0,-6.0d0, 2.0d0, 0.0d0,-6.0d0, 4.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &3.0d0, 0.0d0,-9.0d0, 6.0d0,-2.0d0, 0.0d0, 6.0d0,-4.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0, 9.0d0,-6.0d0, 0.0d0, 0.0d0,-6.0d0, 4.0d0,&
   &0.0d0, 0.0d0, 3.0d0,-2.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0,-9.0d0, 6.0d0, 0.0d0, 0.0d0, 6.0d0,-4.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0,-3.0d0, 2.0d0,&
   &-2.0d0, 0.0d0, 6.0d0,-4.0d0, 1.0d0, 0.0d0,-3.0d0, 2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &-1.0d0, 0.0d0, 3.0d0,-2.0d0, 1.0d0, 0.0d0,-3.0d0, 2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0,-3.0d0, 2.0d0, 0.0d0, 0.0d0, 3.0d0,-2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 3.0d0,-2.0d0,&
   &0.0d0, 0.0d0,-6.0d0, 4.0d0, 0.0d0, 0.0d0, 3.0d0,-2.0d0,&
   &0.0d0, 1.0d0,-2.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0,-3.0d0, 6.0d0,-3.0d0, 0.0d0, 2.0d0,-4.0d0, 2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 3.0d0,-6.0d0, 3.0d0, 0.0d0,-2.0d0, 4.0d0,-2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0,-3.0d0, 3.0d0, 0.0d0, 0.0d0, 2.0d0,-2.0d0,&
   &0.0d0, 0.0d0,-1.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0, 3.0d0,-3.0d0, 0.0d0, 0.0d0,-2.0d0, 2.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0,-2.0d0, 1.0d0,&
   &0.0d0,-2.0d0, 4.0d0,-2.0d0, 0.0d0, 1.0d0,-2.0d0, 1.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0,-1.0d0, 2.0d0,-1.0d0, 0.0d0, 1.0d0,-2.0d0, 1.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,&
   &0.0d0, 0.0d0, 1.0d0,-1.0d0, 0.0d0, 0.0d0,-1.0d0, 1.0d0,&
   &0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,-1.0d0, 1.0d0,&
   &0.0d0, 0.0d0, 2.0d0,-2.0d0, 0.0d0, 0.0d0,-1.0d0, 1.0d0 /
!
!
!     pack a temporary vector of corner values
!
   d1d2 = d1 * d2
   do i = 1, 4
      x(i) = y(i)
      x(i+4) = y1(i) * d1
      x(i+8) = y2(i) * d2
      x(i+12) = y12(i) * d1d2
   end do
!
!     matrix multiply by the stored weight table
!
   do i = 1, 16
      xx = 0.0d0
      do k = 1, 16
         xx = xx + wt(i,k)*x(k)
      end do
      cl(i) = xx
   end do
!
!     unpack the result into the coefficient table
!
   j = 0
   do i = 1, 4
      do k = 1, 4
         j = j + 1
         c(i,k) = cl(j)
      end do
   end do
   return
end
