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
!
!     "maxwell" returns a speed in Angstroms/picosecond randomly
!     selected from a 3-D Maxwell-Boltzmann distribution for the
!     specified particle mass and system temperature
!
!     literature reference:
!
!     P. W. Atkins, "Physical Chemistry, 4th Edition", W. H. Freeman,
!     New York, 1990; see section 24.2 for general discussion
!
!
#include "tinker_macro.h"
function maxwell (mass,temper)
   use erf_mod
   use random_mod
   use units
   use tinheader ,only: ti_p,prec_eps
   implicit none
   real(r_p) maxwell
   real(r_p) mass
   real(r_p) temper
   real(t_p) rho
   real(r_p) beta
   real(r_p) xspeed,yspeed
   real(r_p) zspeed
!     real(t_p) random  !!!work on pgi compiler
!
!     set normalization factor for cumulative velocity distribution
!
   beta = sqrt(mass / (2.0_ti_p*boltzmann*temper))
!
!     pick a randomly distributed velocity along each of three axes
!
   rho = random ()
   if (rho.eq.1.0_ti_p) rho=rho-prec_eps  !Correct if equals to one
   xspeed = real(erfinv(rho),r_p) / beta
   rho = random ()
   if (rho.eq.1.0_ti_p) rho=rho-prec_eps
   yspeed = real(erfinv(rho),r_p) / beta
   rho = random ()
   if (rho.eq.1.0_ti_p) rho=rho-prec_eps
   zspeed = real(erfinv(rho),r_p) / beta
!
!     set the final value of the particle speed in 3-dimensions
!
   maxwell = sqrt(xspeed**2 + yspeed**2 + zspeed**2)
   return
end
!
!     Device version of maxwell up define
!
#ifdef _OPENACC
!
!     speeds of all the atoms (by global atom) from the stream shared by
!     the processes, so that a start without restart does not depend on
!     the domain decomposition
!
subroutine maxwell_shared (mass,temper,count,max_result,stream_)
   use atoms,only:n
   use erf_mod
   use openacc, only: acc_async_noval
   use tinheader ,only: prec1_eps,ti_p
   use random_mod
   use units
   implicit none
   integer i,j,queue
   integer  ,intent(in ):: count
   real(r_p),intent(in ):: mass(n)
   real(r_p),intent(in ):: temper
   real(r_p),intent(out):: max_result(count)
   ! OpenACC queue of the kernels and of the generator, default async
   integer  ,intent(in ),optional:: stream_
   real(r_p) beta
   real(r_p) xspeed,yspeed,zspeed
   ! uniform numbers of this call (the Langevin noise Rn is not scratch)
   real(t_p),allocatable :: uniforms(:,:)
!     real(t_p) random  !!!work on pgi compiler

   allocate(uniforms(3,max(count,1)))
!$acc enter data create(uniforms) async
!
!     pick a randomly distributed velocity along each of three axes
!
!$acc data present(uniforms,mass,max_result) async
!
   queue = acc_async_noval
   if (present(stream_)) queue = stream_
!$acc wait
   call uniform_shared(uniforms,3*count,queue)
   ! Make correction in Rn if 1.0 value appears.
   ! log(0) cannot be computed in erfinv
   ! -- Tend to happen with hugh sample
!$acc parallel loop collapse(2) async(queue)
   do i = 1, count
      do j = 1,3
         if (uniforms(j,i).eq.1.0_ti_p)&
            &uniforms(j,i) = uniforms(j,i) - 2*prec1_eps
      end do
   end do
!$acc parallel loop async(queue)
   do i = 1, count
!
!        set normalization factor for cumulative velocity distribution
!
      beta   = sqrt(mass(i) / (2.0_re_p*boltzmann*temper))
      xspeed = real(erfinv(uniforms(1,i)),r_p) / beta
      yspeed = real(erfinv(uniforms(2,i)),r_p) / beta
      zspeed = real(erfinv(uniforms(3,i)),r_p) / beta
!
!        set the final value of the particle speed in 3-dimensions
!
      max_result(i) =  sqrt(xspeed**2 + yspeed**2 + zspeed**2)
   end do
!
!$acc end data

!$acc exit data delete(uniforms) async
!$acc wait
   deallocate(uniforms)

end
#endif
