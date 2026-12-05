!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  module mdstuf1  --  control of molecular dynamics trajectory  ##
!     ##                                                               ##
!     ###################################################################
!
!> @file MOD_mdstuf1.f90
!> @brief Energies, temperature, pressure and tensors of the current MD step.
!
!> @brief Energies, temperature, pressure, kinetic energy and stress tensors and
!> gradient array of the current molecular dynamics step, shared by the
!> integrators.
!> @ingroup dynamics
module mdstuf1
   implicit none
   real*8 :: etot !<holds the system total energy at current timestep
   real*8 :: epot !<holds the system potential energy at current timestep
   real*8 :: eksum !<holds the system kinetic energy at current timestep
   real*8 :: ealt !<energy of the parts integrated with inner time steps (mts integrators)
   real*8 :: ealt2 !<energy of the fastest part (respa1 integrators)
   real*8 :: eml !<unused
   real*8 :: ealtml !<unused
   real*8 :: temp !<current temperature
   real*8 :: pres !<current pressure
   real*8 :: ekin(3,3) !<kinetic energy tensor
   real*8 :: stress(3,3) !<stress tensor
   real*8 :: viralt(3,3) !<virial of the inner time step parts, averaged over the inner steps (mts)
   real*8 :: viralt2(3,3)!<virial of the fastest part, averaged over its steps (respa1 integrators)
   real*8,allocatable::derivs(:,:) !<stores forces computed by gradient routines
   save
end module mdstuf1
