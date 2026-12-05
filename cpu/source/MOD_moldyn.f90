!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  module moldyn  --  velocity and acceleration on MD trajectory  ##
!     ##                                                                 ##
!     #####################################################################
!
!> @file MOD_moldyn.f90
!> @brief Velocities, accelerations and time steps of molecular dynamics.
!
!> @brief Velocities, accelerations and time steps of the molecular dynamics
!> integrators, including the inner time steps of the multi-timestep schemes.
!> @ingroup dynamics
module moldyn
   implicit none
   real*8, allocatable, target :: v(:,:) !<current velocity of each atom along the x,y,z-axes
   real*8, allocatable, target :: a(:,:) !<current acceleration of each atom along x,y,z-axes
   real*8, allocatable :: aalt(:,:) !< acceleration from the forces integrated with the inner time
                                    !< step
                                     !< (fast or intermediate part, mts integrators)
   real*8, allocatable :: aalt2(:,:) !<acceleration from the fastest forces (respa1 integrators)
   real*8 :: dt !<time step of the trajectory (ps)
   real*8 :: dshort !<short range (bonded) forces time step (ps) for the respa and respa1
                   !< integrators; respa_ratios replaces it by the number of such steps
   real*8 :: dinter !<intermediate range forces time step (ps) for the respa1 integrators;
                   !< respa_ratios replaces it by the number of such steps
   integer :: nalt !<number of inner time steps per outer step: short range for respa,
                  !< intermediate for respa1

   integer :: nalt2 !<number of short range time steps per intermediate step (respa1)
   save
end
