!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine cspline  --  periodic interpolating cube spline  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file cspline.f90
!> @brief Interpolating cubic splines: periodic splines and their cyclic
!> tridiagonal solver, natural-end splines and their evaluation.
!
!> @brief Computes the coefficients of a periodic interpolating cubic spline.
!>
!> The spline on \f$ [x_i, x_{i+1}] \f$ is \f$ f_i + b_i t + c_i t^2 + d_i t^3 \f$
!> with \f$ t = x - x_i \f$. A warning is printed if fn(0) and fn(n) differ by
!> more than 1.0e-6; both are then replaced by their average. On failure of
!> the cyclic tridiagonal solver (cytsy), returns without computing b and d.
!>
!> Reference: G. Engeln-Mullges and F. Uhlig, Numerical Algorithms with
!> Fortran, Springer Verlag, 1996, Section 10.1.2 (routine isplpe).
!> @param[in] n number of intervals (nodes 0 to n)
!> @param[in] xn abscissas of the nodes, xn(0:n)
!> @param[in,out] fn values at the nodes, fn(0:n); fn(0) and fn(n) are set
!>                   to their average
!> @param[out] b linear coefficients, b(0:n)
!> @param[out] c quadratic coefficients, c(0:n)
!> @param[out] d cubic coefficients, d(0:n-1)
!> @param[out] h work array, interval lengths, h(0:n)
!> @param[out] du work array, off-diagonal of the system
!> @param[out] dm work array, diagonal of the system
!> @param[out] rc work array, last column of the factorization
!> @param[out] rs work array, right hand side
!> @ingroup utils
subroutine cspline (n,xn,fn,b,c,d,h,du,dm,rc,rs)
   use iounit
   implicit none
   integer i,n,iflag
   real*8 eps,average
   real*8 temp1,temp2
   real*8 xn(0:*)
   real*8 fn(0:*)
   real*8 b(0:*)
   real*8 c(0:*)
   real*8 d(0:*)
   real*8 h(0:*)
   real*8 du(0:*)
   real*8 dm(0:*)
   real*8 rc(0:*)
   real*8 rs(0:*)
!
!
!     check the periodicity of fn, and for subsequent call
!
   eps = 0.000001d0
   if (abs(fn(n)-fn(0)) .gt. eps) then
      write (iout,10)  fn(0),fn(n)
10    format (' CSPLINE  --  Warning, Non-Periodic Input',&
      &' Values',2f12.5)
   end if
   average = 0.5d0 * (fn(0) + fn(n))
   fn(0) = average
   fn(n) = average
!
!     get auxiliary variables and matrix elements on first call
!
   do i = 0, n-1
      h(i) = xn(i+1) - xn(i)
   end do
   h(n) = h(0)
   do i = 1, n-1
      du(i) = h(i)
   end do
   du(n) = h(0)
   do i = 1, n
      dm(i) = 2.0d0 * (h(i-1)+h(i))
   end do
!
!     compute the right hand side
!
   temp1 = (fn(1)-fn(0)) / h(0)
   do i = 1, n-1, 1
      temp2 = (fn(i+1)-fn(i)) / h(i)
      rs(i)  = 3.0d0 * (temp2-temp1)
      temp1 = temp2
   end do
   rs(n) = 3.0d0 * ((fn(1)-fn(0))/h(0)-temp1)
!
!     solve the linear system with factorization
!
   call cytsy (n,dm,du,rc,rs,c,iflag)
   if (iflag .ne. 1)  return
!
!     compute remaining spline coefficients
!
   c(0) = c(n)
   do i = 0, n-1
      b(i) = (fn(i+1)-fn(i))/h(i) - h(i)/3.0d0*(c(i+1)+2.0d0*c(i))
      d(i) = (c(i+1)-c(i)) / (3.0d0*h(i))
   end do
   b(n) = (fn(1)-fn(n))/h(n) - h(n)/3.0d0*(c(1)+2.0d0*c(n))
   return
end
!
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine cytsy  --  solve cyclic tridiagonal system  ##
!     ##                                                         ##
!     #############################################################
!
!
!> @brief Solves a system of linear equations for a cyclically tridiagonal,
!> symmetric, positive definite matrix.
!>
!> Reference: G. Engeln-Mullges and F. Uhlig, Numerical Algorithms with
!> Fortran, Springer Verlag, 1996, Section 4.11.2.
!> @param[in] n dimension of the system (at least 3)
!> @param[in,out] dm diagonal, dm(1:n); overwritten by the factorization
!> @param[in,out] du off-diagonal, du(1:n) with du(n) the corner element;
!>                   overwritten by the factorization
!> @param[out] cr last column of the factorization
!> @param[in,out] rs right hand side, rs(1:n); overwritten
!> @param[out] x solution, x(1:n)
!> @param[out] iflag 1 on success, 0 if the matrix is numerically singular,
!>                   -1 if not positive definite, -2 if n is less than 3
!> @ingroup utils
subroutine cytsy (n,dm,du,cr,rs,x,iflag)
   implicit none
   integer n,iflag
   real*8 dm(0:*)
   real*8 du(0:*)
   real*8 cr(0:*)
   real*8 rs(0:*)
   real*8 x(0:*)
!
!
!     factorization of the input matrix
!
   iflag = -2
   if (n .lt. 3)  return
   call cytsyp (n,dm,du,cr,iflag)
!
!     update and back substitute as necessary
!
   if (iflag .eq. 1)  call cytsys (n,dm,du,cr,rs,x)
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine cytsyp  --  tridiagonal Cholesky factorization  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Finds the Cholesky factors of a cyclically tridiagonal, symmetric,
!> positive definite matrix given by two vectors.
!>
!> Reference: G. Engeln-Mullges and F. Uhlig, Numerical Algorithms with
!> Fortran, Springer Verlag, 1996, Section 4.11.2.
!> @param[in] n dimension of the matrix (at least 3)
!> @param[in,out] dm diagonal on input, factor diagonal on output
!> @param[in,out] du off-diagonal on input (du(n) the corner element),
!>                   factor off-diagonal on output
!> @param[out] cr last column of the factorization
!> @param[out] iflag 1 on success, 0 if the matrix is numerically singular,
!>                   -1 if not positive definite, -2 if n is less than 3
!> @ingroup utils
subroutine cytsyp (n,dm,du,cr,iflag)
   implicit none
   integer i,n,iflag
   real*8 eps,row,d
   real*8 temp1,temp2
   real*8 dm(0:*)
   real*8 du(0:*)
   real*8 cr(0:*)
!
!
!     set error bound and test for condition n greater than 2
!
   eps = 0.00000001d0
   iflag = -2
   if (n .lt. 3)  return
!
!     checking to see if matrix is positive definite
!
   row = abs(dm(1)) + abs(du(1)) + abs(du(n))
   if (row .eq. 0.0d0) then
      iflag = 0
      return
   end if
   d = 1.0d0 / row
   if (dm(1) .lt. 0.0d0) then
      iflag = -1
      return
   else if (abs(dm(1))*d .le. eps) then
      iflag = 0
      return
   end if
!
!     factoring a while checking for a positive definite and strong
!     nonsingular matrix a
!
   temp1 = du(1)
   du(1) = du(1) / dm(1)
   cr(1) = du(n) / dm(1)
   do i = 2, n-1
      row = abs(dm(i)) + abs(du(i)) + abs(temp1)
      if (row .eq. 0.0d0) then
         iflag = 0
         return
      end if
      d = 1.0d0 / row
      dm(i) = dm(i) - temp1*du(i-1)
      if (dm(i) .lt. 0.0d0) then
         iflag = -1
         return
      else if (abs(dm(i))*d .le. eps) then
         iflag = 0
         return
      end if
      if (i .lt. (n-1)) then
         cr(i) = -temp1 * cr(i-1) / dm(i)
         temp1 = du(i)
         du(i) = du(i) / dm(i)
      else
         temp2 = du(i)
         du(i) = (du(i) - temp1*cr(i-1)) / dm(i)
      end if
   end do
   row = abs(du(n)) + abs(dm(n)) + abs(temp2)
   if (row .eq. 0.0d0) then
      iflag = 0
      return
   end if
   d = 1.0d0 / row
   dm(n) = dm(n) - dm(n-1)*du(n-1)*du(n-1)
   temp1 = 0.0d0
   do i = 1, n-2
      temp1 = temp1 + dm(i)*cr(i)*cr(i)
   end do
   dm(n) = dm(n) - temp1
   if (dm(n) .lt. 0) then
      iflag = -1
      return
   else if (abs(dm(n))*d .le. eps) then
      iflag = 0
      return
   end if
   iflag = 1
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine cytsys  --  tridiagonal solution from factors  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Solves a cyclically tridiagonal linear system given the Cholesky
!> factors computed by cytsyp.
!>
!> Reference: G. Engeln-Mullges and F. Uhlig, Numerical Algorithms with
!> Fortran, Springer Verlag, 1996, Section 4.11.2.
!> @param[in] n dimension of the system
!> @param[in] dm factor diagonal
!> @param[in] du factor off-diagonal
!> @param[in] cr last column of the factorization
!> @param[in,out] rs right hand side; overwritten by the updated values
!> @param[out] x solution, x(1:n)
!> @ingroup utils
subroutine cytsys (n,dm,du,cr,rs,x)
   implicit none
   integer i,n
   real*8 sum,temp
   real*8 dm(0:*)
   real*8 du(0:*)
   real*8 cr(0:*)
   real*8 rs(0:*)
   real*8 x(0:*)
!
!
!     updating phase
!
   temp = rs(1)
   rs(1) = temp / dm(1)
   sum = cr(1) * temp
   do i = 2, n-1
      temp = rs(i) - du(i-1)*temp
      rs(i) = temp / dm(i)
      if (i .ne. (n-1))  sum = sum + cr(i)*temp
   end do
   temp = rs(n) - du(n-1)*temp
   temp = temp - sum
   rs(n) = temp / dm(n)
!
!     back substitution phase
!
   x(n) = rs(n)
   x(n-1) = rs(n-1) - du(n-1)*x(n)
   do i = n-2, 1, -1
      x(i) = rs(i) - du(i)*x(i+1) - cr(i)*x(n)
   end do
   return
end

!-----------------------------------------------------------------------

!> @brief Computes the coefficients of a (non-periodic) interpolating cubic
!> spline, adapted from netlib fmm/spline.f.
!>
!> The spline on \f$ [x_i, x_{i+1}] \f$ is \f$ y_i + b_i t + c_i t^2 + d_i t^3 \f$
!> with \f$ t = x - x_i \f$; the end conditions match the third derivatives
!> to divided differences. Evaluate it with seval.
!> @param[in] n number of knots (at least 2)
!> @param[in] x abscissas of the knots, strictly increasing
!> @param[in] y ordinates of the knots
!> @param[out] b linear coefficients
!> @param[out] c quadratic coefficients
!> @param[out] d cubic coefficients
!> @ingroup utils
subroutine cubic_spline (n, x, y, b, c, d)
   integer n
   real*8 x(n), y(n), b(n), c(n), d(n)
!     (adapted from https://www.netlib.org/fmm/spline.f)
!  the coefficients b(i), c(i), and d(i), i=1,2,...,n are computed
!  for a cubic interpolating spline
!
!    s(x) = y(i) + b(i)*(x-x(i)) + c(i)*(x-x(i))**2 + d(i)*(x-x(i))**3
!
!    for  x(i) .le. x .le. x(i+1)
!
!  input..
!
!    n = the number of data points or knots (n.ge.2)
!    x = the abscissas of the knots in strictly increasing order
!    y = the ordinates of the knots
!
!  output..
!
!    b, c, d  = arrays of spline coefficients as defined above.
!
!  using  p  to denote differentiation,
!
!    y(i) = s(x(i))
!    b(i) = sp(x(i))
!    c(i) = spp(x(i))/2
!    d(i) = sppp(x(i))/6  (derivative from the right)
!
!  the accompanying function subprogram  seval  can be used
!  to evaluate the spline.
!
!
   integer nm1, ib, i
   real*8 t
!
   nm1 = n-1
   if ( n .lt. 2 ) return
   if ( n .lt. 3 ) then
      b(1) = (y(2)-y(1))/(x(2)-x(1))
      c(1) = 0.
      d(1) = 0.
      b(2) = b(1)
      c(2) = 0.
      d(2) = 0.
      return
   endif
!
!  set up tridiagonal system
!
!  b = diagonal, d = offdiagonal, c = right hand side.
!
   d(1) = x(2) - x(1)
   c(2) = (y(2) - y(1))/d(1)
   do i = 2, nm1
      d(i) = x(i+1) - x(i)
      b(i) = 2.*(d(i-1) + d(i))
      c(i+1) = (y(i+1) - y(i))/d(i)
      c(i) = c(i+1) - c(i)
   enddo
!
!  end conditions.  third derivatives at  x(1)  and  x(n)
!  obtained from divided differences
!
   b(1) = -d(1)
   b(n) = -d(n-1)
   c(1) = 0.
   c(n) = 0.
   if ( n /= 3 ) then
      c(1) = c(3)/(x(4)-x(2)) - c(2)/(x(3)-x(1))
      c(n) = c(n-1)/(x(n)-x(n-2)) - c(n-2)/(x(n-1)-x(n-3))
      c(1) = c(1)*d(1)**2/(x(4)-x(1))
      c(n) = -c(n)*d(n-1)**2/(x(n)-x(n-3))
   endif
!
!  forward elimination
!
   do i = 2, n
      t = d(i-1)/b(i-1)
      b(i) = b(i) - t*d(i-1)
      c(i) = c(i) - t*c(i-1)
   enddo
!
!  back substitution
!
   c(n) = c(n)/b(n)
   do ib = 1, nm1
      i = n-ib
      c(i) = (c(i) - d(i)*c(i+1))/b(i)
   enddo
!
!  c(i) is now the sigma(i) of the text
!
!  compute polynomial coefficients
!
   b(n) = (y(n) - y(nm1))/d(nm1) + d(nm1)*(c(nm1) + 2.*c(n))
   do i = 1, nm1
      b(i) = (y(i+1) - y(i))/d(i) - d(i)*(c(i+1) + 2.*c(i))
      d(i) = (c(i+1) - c(i))/d(i)
      c(i) = 3.*c(i)
   enddo
   c(n) = 3.*c(n)
   d(n) = d(n-1)

end subroutine cubic_spline

!> @brief Evaluates the cubic spline computed by cubic_spline at one point,
!> adapted from netlib fmm/seval.f.
!>
!> The interval found by the previous call is kept (saved variable) and a
!> binary search is done only when u is outside of it; below x(1) the
!> first interval is used, at or above x(n) the last knot.
!> @param[in] n number of knots
!> @param[in] u abscissa where the spline is evaluated
!> @param[in] x abscissas of the knots
!> @param[in] y ordinates of the knots
!> @param[in] b linear coefficients
!> @param[in] c quadratic coefficients
!> @param[in] d cubic coefficients
!> @return value of the spline at u
!> @ingroup utils
function seval(n, u, x, y, b, c, d)
   integer n
   real*8 seval
   real*8  u, x(n), y(n), b(n), c(n), d(n)
!     (adapted from https://www.netlib.org/fmm/seval.f)
!
!  this subroutine evaluates the cubic spline function
!
!    seval = y(i) + b(i)*(u-x(i)) + c(i)*(u-x(i))**2 + d(i)*(u-x(i))**3
!
!    where  x(i) .lt. u .lt. x(i+1), using horner's rule
!
!  if  u .lt. x(1) then  i = 1  is used.
!  if  u .ge. x(n) then  i = n  is used.
!
!  input..
!
!    n = the number of data points
!    u = the abscissa at which the spline is to be evaluated
!    x,y = the arrays of data abscissas and ordinates
!    b,c,d = arrays of spline coefficients computed by spline
!
!  if  u  is not in the same interval as the previous call, then a
!  binary search is performed to determine the proper interval.
!
   integer j, k
   real*8 dx
   logical found
   integer, save :: i=1
   if ( i .ge. n ) i = 1
   found = u >= x(i) .and. u<=x(i+1)

   if ( .not. found ) then
      ! binary search
      i = 1
      j = n+1
      do
         k = (i+j)/2
         if ( u .lt. x(k) ) j = k
         if ( u .ge. x(k) ) i = k
         if ( j <= i+1 ) exit
      enddo
   endif
!
!  evaluate spline
!
   dx = u - x(i)
   seval = y(i) + dx*(b(i) + dx*(c(i) + dx*d(i)))
   return
end

