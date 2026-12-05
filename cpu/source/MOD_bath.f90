!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ####################################################################
!     ##                                                                ##
!     ##  module bath  --  temperature and pressure control parameters  ##
!     ##                                                                ##
!     ####################################################################
!
!
!
!> @file MOD_bath.f90
!> @brief Temperature and pressure control parameters.
!
!> @brief Thermostat and barostat choices and parameters, including the
!> extended variables of the Langevin piston barostat.
!> @ingroup dynamics
module bath
   implicit none
   integer ::  voltrial !<mean number of steps between Monte Carlo moves
   real*8 :: kelvin !<target value for the system temperature (K)
   real*8 :: atmsph !<target value for the system pressure (atm)
   real*8 :: tautemp !<time constant for Berendsen thermostat (psec)
   real*8 :: taupres !<time constant for Berendsen barostat (psec)
   real*8 :: compress !<isothermal compressibility of medium (atm-1)
   real*8 :: collide !<collision frequency for Andersen thermostat
   real*8 :: volmove !<maximum volume move for Monte Carlo barostat (Ang**3)
   real*8 :: gammapiston !<friction for the Langevin Piston barostat
   real*8 :: masspiston !<mass of the piston for the Langevin Piston barostat
   real*8 :: extvolold !<last value of the Volume as an extended variable for the Langevin Piston barostat
   real*8 :: temppiston !<temperature of the piston extended variable (Langevin barostat)
   real*8 :: extvol !<Volume as an extended variable for the Langevin Piston barostat
   integer :: npiston !<number of degrees of freedom of the Langevin Piston barostat
   real*8 :: vpiston(6) !<velocities of the degrees of freedom of the Langevin Piston barostat (1/ps)
   real*8 :: gpiston(3,3,6) !<generators of the degrees of freedom of the Langevin Piston barostat: the box deforms at the rate sum_k vpiston(k) gpiston(:,:,k)
   logical :: isothermal !<logical flag governing use of temperature control
   logical :: isobaric !<logical flag governing use of pressure control
   logical :: use_piston !<logical flag governing use of Langevin Piston barostat
   logical :: isobaric_save=.FALSE. !<logical flag governing use of Langevin Piston barostat with QTB 
   logical :: use_piston_save=.FALSE. !<logical flag governing monitoring of stat about Langevin piston
   logical :: piston_restart=.FALSE. !<Langevin piston state read from the restart file (readdyn)
   character*9 :: volscale !<choice of scaling method for Monte Carlo barostat
   character*9 :: prestyp !<pressure control type (ISOTROPIC, SEMIISO or ANISO)
   character*11 :: barostat !<choice of pressure control method to be used
   character*11 :: thermostat !<choice of temperature control method to be used
   save
end
