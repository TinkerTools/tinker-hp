!
!     ###################################################################
!     ##                                                               ##
!     ##  module plumed                                                ##
!     ##                                                               ##
!     ###################################################################
!
#include "tinker_macro.h"
module plumed
   implicit none
   integer  :: ncount = 0
   logical:: lplumed=.false.
   real(r_p) energyUnits
   real(r_p) lengthUnits
   real(r_p) timeUnits
   character(len=100):: pl_input
   character(len=100):: pl_output

   integer  ,allocatable:: pl_glob(:)
   real(r_p),allocatable:: pl_pos(:,:),pl_force(:,:),pl_mass(:)
   real(r_p) :: pl_virial(3,3), pl_epot
   ! set to 1 by PLUMED (setStopFlag) when an action such as COMMITTOR
   ! asks for the end of the run
   integer, target :: pl_stop = 0
   ! pl_stop is registered with PLUMED (from plumed_init to plumed_finalize)
   logical :: pl_stop_registered = .false.
   ! step at which all the ranks agreed to stop (plumed_check_stop), 0 before
   integer :: pl_stop_step = 0

   interface
      module subroutine plumed_init(dt)
         real(r_p),intent(in):: dt
      end subroutine
      module subroutine plumed_finalize()
      end subroutine
      ! collective over MPI_COMM_WORLD while pl_stop is registered and no
      ! stop was agreed yet: sets pl_stop_step to istep on every rank when
      ! PLUMED asked any of them to stop
      module subroutine plumed_check_stop(istep)
         integer, intent(in) :: istep
      end subroutine
      module subroutine eplumed(energy,derivs)
         implicit none
         real(r_p) ,intent(in)   :: energy
         real(r_p) ,intent(inout):: derivs(:,:)
      end subroutine
   end interface

end
