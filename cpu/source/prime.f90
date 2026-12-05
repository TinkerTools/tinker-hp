!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine prime  --  prime factorization of an integer  ##
!     ##                                                          ##
!     ##############################################################
!
!> @file prime.f90
!> @brief Prime factor decomposition of an integer.
!
!> @brief Computes the prime factor decomposition of an integer.
!>
!> Factors are stored in increasing order, with repetition.
!> @param[in] n integer to factorize (n greater than or equal to 1)
!> @param[out] d prime factors
!> @param[out] i number of prime factors plus one
!> @ingroup utils
subroutine prime(n,d,i)
   implicit none
   integer n,i,div,next,rest
   integer d(*)
   i = 1
   div = 2
   next = 3
   rest = n
   do while (rest.ne.1)
      do while (mod(rest,div).eq.0)
         d(i) = div
         i = i + 1
         rest = rest / div
      end do
      div = next
      next = next + 2
   end do
   return
end

