!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  function maxwell  --  Maxwell-Boltzmann distribution value  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file maxwell.f90
!> @brief Random speed drawn from a Maxwell-Boltzmann distribution.
!
!> @brief Returns a speed in Angstrom/ps randomly selected from a 3-D
!> Maxwell-Boltzmann distribution for the specified particle mass and
!> system temperature.
!>
!> Each Cartesian component is erfinv(rho)/beta, with rho a uniform random
!> number and \f$ \beta = \sqrt{m/(2 k_B T)} \f$.
!>
!> Reference: P. W. Atkins, "Physical Chemistry, 4th Edition", W. H.
!> Freeman, New York, 1990; see section 24.2 for general discussion.
!> @param[in] mass particle mass (g/mol)
!> @param[in] temper temperature (K)
!> @return speed of the particle (Angstrom/ps)
!> @ingroup dynamics
function maxwell (mass,temper)
   use units
   implicit none
   real*8 maxwell
   real*8 mass,temper
   real*8 rho,beta
   real*8 random,erfinv
   real*8 xspeed,yspeed
   real*8 zspeed
   external erfinv
!
!
!     set normalization factor for cumulative velocity distribution
!
   beta = sqrt(mass / (2.0d0*boltzmann*temper))
!
!     pick a randomly distributed velocity along each of three axes
!
   rho = random ()
   xspeed = erfinv(rho) / beta
   rho = random ()
   yspeed = erfinv(rho) / beta
   rho = random ()
   zspeed = erfinv(rho) / beta
!
!     set the final value of the particle speed in 3-dimensions
!
   maxwell = sqrt(xspeed**2 + yspeed**2 + zspeed**2)
   return
end
