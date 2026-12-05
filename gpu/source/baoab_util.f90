#include "tinker_macro.h"
submodule(utilbaoab) baoabutil
   use atomsMirror,only: n, reCast_position, x, y, z
   use atmtyp    , only: mass
   use bath      , only: extvol, extvolold, gammapiston, kelvin, masspiston, &
                   npiston, temppiston, vpiston
   use domdec    , only: glob, nloc, nproc, rank
   use inform    , only: deb_Path
   use langevin  , only: Rn, gamma, nose, nose_mass, noses, use_noselangevin, &
                   use_noselangevin_massive
   use moldyn    , only: v
   use mpi       , only: MPI_ALLREDUCE, MPI_BCAST, MPI_IN_PLACE, MPI_RPREC, MPI_SUM
   use parallel  , only: get_domain_comm
   use qtb       , only: qtbrandom, qtb_thermostat
   use random_mod, only: normal, normal_shared, shared_noise_started, &
      &start_shared_noise
   use mdevice   , only: main_work
   use tinMemory , only: prmem_request
   use units     , only: boltzmann, convert, gasconst, prescon
   use usage     , only: is_used=>use
   implicit none
   real(r_p) :: a1=0.0,a2=0.0
   real(r_p) :: acc_nose, an

contains

   module subroutine apply_b_piston(dt,pres,stress)
      implicit none
      real(r_p), intent(in) :: dt,pres,stress(3,3)
      if (deb_Path) print*, '  apply_b_piston'

      call piston_kick(dt,pres,stress)

   end subroutine apply_b_piston

   module subroutine apply_o_piston(dt)
      implicit none
      real(r_p), intent(in) :: dt
      real(r_p) :: a1piston,a2piston
      integer :: ierr,k
      if (deb_Path) print*, '  apply_o_piston'

      if (rank.eq.0) then
         a1piston = exp(-gammapiston*dt)
         a2piston = sqrt((1.d0-a1piston**2)*&
            &boltzmann*kelvin/masspiston)
         do k = 1, npiston
            vpiston(k) = a1piston*vpiston(k) + a2piston*normal()
         end do
      end if
      if(nproc>1) then
         call MPI_BCAST(vpiston,npiston,MPI_RPREC,0,get_domain_comm(),ierr)
      endif
      temppiston = masspiston*sum(vpiston(1:npiston)**2)&
         &/(npiston*boltzmann)

   end subroutine apply_o_piston

   module subroutine apply_a_piston(dt,istep,A_full)
      implicit none
      real(r_p),intent(in):: dt
      integer  ,intent(in):: istep
      logical  ,intent(in):: A_full
      integer   i,iglob
      real(r_p) mpos(3,3),mdrift(3,3),mvel(3,3)
      real(r_p) p11,p12,p13,p21,p22,p23,p31,p32,p33
      real(r_p) d11,d12,d13,d21,d22,d23,d31,d32,d33
      real(r_p) w11,w12,w13,w21,w22,w23,w31,w32,w33
      real(r_p) xi,yi,zi,vx,vy,vz
      if (deb_Path) print*, '  apply_a_piston'
!
!     positions to M r + D v (M r without A_full, the drift being done in
!     the inner steps), velocities to M^-T v (piston_propagator)
!
      extvolold = extvol
      call piston_propagator(dt,mpos,mdrift,mvel)
      if (.not. A_full) mdrift = 0.0_re_p
      extvol = extvol*mpos(1,1)*mpos(2,2)*mpos(3,3)
      call deform_box(istep,mpos)

      p11=mpos(1,1);   p12=mpos(1,2);   p13=mpos(1,3)
      p21=mpos(2,1);   p22=mpos(2,2);   p23=mpos(2,3)
      p31=mpos(3,1);   p32=mpos(3,2);   p33=mpos(3,3)
      d11=mdrift(1,1); d12=mdrift(1,2); d13=mdrift(1,3)
      d21=mdrift(2,1); d22=mdrift(2,2); d23=mdrift(2,3)
      d31=mdrift(3,1); d32=mdrift(3,2); d33=mdrift(3,3)
      w11=mvel(1,1);   w12=mvel(1,2);   w13=mvel(1,3)
      w21=mvel(2,1);   w22=mvel(2,2);   w23=mvel(2,3)
      w31=mvel(3,1);   w32=mvel(3,2);   w33=mvel(3,3)

!$acc parallel loop async default(present)
      do i = 1, nloc
         iglob = glob(i)
         if (is_used(iglob)) then
            xi = x(iglob)
            yi = y(iglob)
            zi = z(iglob)
            vx = v(1,iglob)
            vy = v(2,iglob)
            vz = v(3,iglob)
            x(iglob) = p11*xi + p12*yi + p13*zi + d11*vx + d12*vy + d13*vz
            y(iglob) = p21*xi + p22*yi + p23*zi + d21*vx + d22*vy + d23*vz
            z(iglob) = p31*xi + p32*yi + p33*zi + d31*vx + d32*vy + d33*vz
            v(1,iglob) = w11*vx + w12*vy + w13*vz
            v(2,iglob) = w21*vx + w22*vy + w23*vz
            v(3,iglob) = w31*vx + w32*vy + w33*vz
         end if
      end do
      call reCast_position
   end subroutine apply_a_piston

   module subroutine set_langevin_thermostat_coeff(dta)
      real(r_p),intent(in):: dta
!
!     set coefficients for BAOAB integration
!
      a1 = exp(-gamma*dta)
      a2 = sqrt((1-a1**2)*boltzmann*kelvin)
   end subroutine

   module subroutine apply_langevin_thermostat(dt)
      implicit none
      real(r_p) ,intent(in):: dt
      integer i,j,iglob,ierr
      real(r_p) :: rnose,dt2
      real(r_p) :: kT,nkT

      if (a1.eq.0.0) then
         write(0,*) ' langevin thermostat coeff uninitialized'
         __TINKER_FATAL__
      end if

      kT = boltzmann*kelvin
      dt2= 0.5*dt

      if(qtb_thermostat) then
         call qtbrandom()
      elseif(use_noselangevin) then
         ! the thermostat variable nose lives on the host: a sum of m v**2
         ! over all the atoms (a reduction, then over the processes) and
         ! one random number, the same on every process, drive it; the
         ! device only scales the velocities by an
         an = exp(-nose*dt2)
         acc_nose = 0.0d0
!$acc parallel loop collapse(2) async default(present) &
!$acc         reduction(+:acc_nose)
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (is_used(iglob)) then
                  v(j,iglob) = an*v(j,iglob)
                  acc_nose = acc_nose + mass(iglob)*v(j,iglob)**2
               end if
            end do
         end do
!$acc wait
         if (nproc.gt.1) call MPI_ALLREDUCE(MPI_IN_PLACE,acc_nose,1,&
            &MPI_RPREC,MPI_SUM,get_domain_comm(),ierr)
         if (rank.eq.0) rnose=a2*normal()/sqrt(nose_mass)
         if (nproc.gt.1) call MPI_BCAST(rnose,1,MPI_RPREC,0,&
            &get_domain_comm(),ierr)
         nkT=3*n*kT
         acc_nose = dt2*(acc_nose - nkT)/nose_mass
         nose = a1*(nose + acc_nose) + rnose + acc_nose
         an = exp(-nose*dt2)
!$acc parallel loop collapse(2) async default(present)
         do i = 1, nloc
            do j = 1, 3
               iglob = glob(i)
               if (is_used(iglob)) then
                  v(j,iglob) = an*v(j,iglob)
               end if
            end do
         end do
      elseif(use_noselangevin_massive) then
         ! noise for all the atoms, indexed by the global atom: the same
         ! on any number of processes
         if (.not.shared_noise_started()) &
            &call start_shared_noise(get_domain_comm())
         call prmem_request(Rn,3,n+1,async=.false.)
!$acc wait
         call normal_shared(Rn,3*n,main_work%queue)
!$acc parallel loop collapse(2) async default(present)
         do i = 1, nloc; do j = 1, 3
               iglob = glob(i)
               if (is_used(iglob)) then
                  noses(j,iglob) = noses(j,iglob) + dt2/nose_mass&
                     &*(mass(iglob)*v(j,iglob)**2- kT)
                  v(j,iglob) = exp(-noses(j,iglob)*dt2)*v(j,iglob)
                  noses(j,iglob) = a1*noses(j,iglob)&
                     &+ a2*Rn(j,iglob)/sqrt(nose_mass)
                  v(j,iglob) = exp(-noses(j,iglob)*dt2)*v(j,iglob)
                  noses(j,iglob) = noses(j,iglob) + dt2/nose_mass&
                     &*(mass(iglob)*v(j,iglob)**2- kT)
               end if
            end do; end do

      else
         ! noise for all the atoms, indexed by the global atom: the same
         ! on any number of processes
         if (.not.shared_noise_started()) &
            &call start_shared_noise(get_domain_comm())
         call prmem_request(Rn,3,n+1,async=.false.)
!$acc wait
         call normal_shared(Rn,3*n,main_work%queue)

!$acc host_data use_device(glob,is_used,v,Rn,mass)
!$acc parallel loop collapse(2) async &
!$acc         deviceptr(glob,is_used,v,Rn,mass)
         do i = 1,nloc; do j = 1,3
               iglob = glob(i)
               if (is_used(iglob)) then
                  v(j,iglob) = a1*v(j,iglob) +&
                     &a2*real(Rn(j,iglob),r_p)/sqrt(mass(iglob))
               end if
            end do; end do
!$acc end host_data
      endif
   end subroutine

end submodule baoabutil
