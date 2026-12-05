!
!          ###    ##    ##    ###
!         #       # #  # #    #  ##
!        #        #  ##  #    #    #
!         ###     #      #    #    #
!           #     #      #    #    #
!          #      #      #    #  ##
!       ###       #      #    ###
!
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  msmd.f  --  parameters, energy components                  ##
!     ##                  and derivatives                            ##
!     ##                                                             ##
!     #################################################################
!
!> @file MOD_msmd.f90
!> @brief Parameters, energy and forces of steered molecular dynamics (SMD).
!
!> @brief Steered molecular dynamics: SMD atoms and their center of mass,
!> constant velocity or constant force pulling parameters, output control and
!> forces on the SMD center of mass.
!> @ingroup freeenergy
module msmd
   implicit none
   logical :: use_smdk2 !<use a second (transverse) k constant
   logical :: use_atfol !<print specific information about SMD atoms
   integer :: SMDoutputFreq !<frequency (in time steps) at which the SMD data are printed
   integer :: ismdout !<unit of the smd output file (default = 3)
   integer :: ismdsave !<unit of the smd save file (default = 40)
   integer :: ncsmd !<number of SMD atoms assigned to the center of mass of SMD
   integer :: atfol !<atom to use with use_atfol during the simulation
   integer :: tpass !<number of calls to esmd1 (used with SMDoutputFreq)
   integer :: ismd !<temporary SMD atom number during the distribution over the processes
   integer :: nsmdloc !<number of allocated SMD atoms per processors
   integer :: smdprocprint !<decides which process sends the information to the master
   integer :: naltsmd !<unused (SMDdt is no longer rescaled for the multi-timestep integrators)
   integer, pointer :: nsmdglob(:) !<global number of each SMD atom
   integer, pointer :: tabatfol(:) !<index of atoms specified with atfol
   integer, pointer :: tcsmd(:) !<index of each atom assigned to the SMD COM
   real*8 :: SMDk  !<elastic constant (kcal/mol/Angstrom^2)
   real*8 :: SMDk2 !<transverse elastic constant (in Kcal/mol/A^2)
   real*8 :: SMDvel !<velocity of the SMD center of mass (constant velocity SMD)
   real*8 :: SMDfor !<force on the SMD center of mass (constant force SMD)
   real*8 :: xdir !<x direction of the center of mass
   real*8 :: ydir !<y direction of the center of mass
   real*8 :: zdir !<z direction of the center of mass
   real*8 :: xcom !<x coordinate of the initial SMD COM
   real*8 :: ycom !<y coordinate of the initial SMD COM
   real*8 :: zcom !<z coordinate of the initial SMD COM
   real*8 :: cur_xcom !<x coordinate of the SMD COM at timestep t
   real*8 :: cur_ycom !<y coordinate of the SMD COM at timestep t
   real*8 :: cur_zcom !<z coordinate of the SMD COM at timestep t
   real*8 :: mtotcom !<initial total mass of the center of mass
   real*8 :: curmtotcom !<current total mass of the center of mass during calculations
   real*8 :: tsmd !<time used in the force calculations (ps)
   real*8 :: SMDdt !<time step incrementation during the force calculations
   real*8 :: com_dedx !<x force contribution on the SMD COM at timestep t
   real*8 :: com_dedy !<y force contribution on the SMD COM at timestep t
   real*8 :: com_dedz !<z force contribution on the SMD COM at timestep t
   real*8 :: stock_dedx !<storage of the x force contribution on the SMD COM at timestep t
   real*8 :: stock_dedy !<storage of the y force contribution on the SMD COM at timestep t
   real*8 :: stock_dedz !<storage of the z force contribution on the SMD COM at timestep t
   real*8 :: stock_ensmd !<storage of the SMD energy contribution on the SMD COM at timestep t
   real*8, pointer :: dedx(:) !<1D table of x force contribution
   real*8, pointer :: dedy(:) !<1D table of y force contribution
   real*8, pointer :: dedz(:) !<1D table of z force contribution
   save
end
