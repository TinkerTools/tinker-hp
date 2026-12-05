!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module virial  --  components of internal virial tensor  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file MOD_virial.f90
!> @brief Internal virial tensor and pressure options.
!
!> @brief Internal virial tensor, energy derivative with respect to the volume
!> and the options of the pressure computation.
!> @ingroup dynamics
module virial
   implicit none
   real*8 :: dedv !<derivative of energy with respect to volume
   real*8, target :: vir(3,3) !<total internal virial Cartesian tensor components
   real*8 :: virsave(3,3) !<stored internal virial Cartesian tensor components
   logical :: virnum !<compute dE/dV by finite differences of the energy
                     !< (keyword VIRNUM) instead of from the virial
   logical :: kin_instant !<instantaneous kinetic energy in the pressure (false with
                          !< keyword KIN_PRES_AVG; only read in commented-out code)
   save
end
