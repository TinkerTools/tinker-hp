!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module utilbaoab  --  blocks of the BAOAB integrators    ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file MOD_utilbaoab.f90
!> @brief A, B and O blocks of the BAOAB Langevin integrators and of the Langevin piston.
!
!> @brief Building blocks of the BAOAB integrators: drift (A), Langevin
!> friction and noise (O), and the same for the Langevin piston barostat.
!> @ingroup dynamics
module utilbaoab
   implicit none

contains

!> @brief A block of the BAOAB integrator: drift of the positions of the
!> local active atoms with their velocities.
!>
!> With RATTLE, the positions are saved before the drift and constrained
!> after it (constrain_drift).
!> @param[in] dt time step (ps)
!> @ingroup dynamics
   subroutine apply_a_block(dt)
      use atoms
      use atmlst
      use inform
      use iounit
      use moldyn,only:v
      use usage
      use domdec
      use freeze
      implicit none
      real*8, intent(in) :: dt
      integer :: i,iglob
!
      if (deb_Path) write(iout,*), 'apply_a_block '
!

      if (use_rattle) then
         call save_atoms_pos
      endif

      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            x(iglob) = x(iglob) + v(1,iglob)*dt
            y(iglob) = y(iglob) + v(2,iglob)*dt
            z(iglob) = z(iglob) + v(3,iglob)*dt
         end if
      end do
!
      if (use_rattle) call constrain_drift(dt)
   end subroutine apply_a_block

!> @brief O block of the BAOAB integrator: exact integration of the
!> Ornstein-Uhlenbeck process (friction gamma and white noise at kelvin)
!> on the velocities of the local active atoms.
!>
!> With the QTB thermostat (qtb_thermostat), qtbrandom is called instead.
!> With RATTLE, the velocities are projected on the constraints before and
!> after (rattle2_novir, no constraint virial).
!> @param[in] dt time step (ps)
!> @ingroup dynamics
   subroutine apply_o_block(dt)
      use atoms
      use atmtyp
      use bath
      use inform
      use iounit
      use usage
      use domdec
      use freeze
      use moldyn, only:v
      use qtb, only:qtbrandom,qtb_thermostat
      use units
      use langevin, only: gamma
      implicit none
      real*8, intent(in) :: dt
      real*8 :: a1,a2,Rn
      integer :: i,j,iglob
      real*8 :: normal
!
      if (deb_Path) write(iout,*), 'apply_o_block '
!

      if (use_rattle) call rattle2_novir(dt)

      if(qtb_thermostat) then
         call qtbrandom()
      else
         a1 = exp(-gamma*dt)
         a2 = sqrt((1-a1**2)*boltzmann*kelvin)

         do i=1,nloc
            iglob = glob(i)
            if (use(iglob)) then
               do j=1,3
                  Rn=normal()
                  v(j,iglob) = a1*v(j,iglob) +&
                  &a2*Rn/sqrt(mass(iglob))
               enddo
            endif
         enddo
      endif
!
!     the friction keeps the velocities on the constraints, the noise is
!     projected onto them (no constraint virial: no force)
!
      if (use_rattle) call rattle2_novir(dt)
   end subroutine apply_o_block

!> @brief B block of the Langevin piston: kick of the piston velocities
!> (vpiston) by the difference between the internal stress and the
!> external pressure (atmsph), see piston_kick.
!> @param[in] dt time step (ps)
!> @param[in] pres current pressure (atm)
!> @param[in] stress current stress tensor (atm)
!> @ingroup dynamics
   subroutine apply_b_piston(dt,pres,stress)
      use inform
      use iounit
      implicit none
      real*8, intent(in) :: dt,pres,stress(3,3)
!
      if (deb_Path) write(iout,*), 'apply_b_piston '
!
      call piston_kick(dt,pres,stress)
   end subroutine apply_b_piston

!> @brief O block of the Langevin piston: exact Ornstein-Uhlenbeck update of
!> the piston velocities (friction gammapiston), and their temperature
!> temppiston (average over the npiston degrees of freedom).
!>
!> The random update is done on rank 0 and broadcast over COMM_TINKER
!> (collective when nproc is greater than 1).
!> @param[in] dt time step (ps)
!> @ingroup dynamics
   subroutine apply_o_piston(dt)
      use bath
      use inform
      use iounit
      use units
      use mpi
      use domdec
      implicit none
      real*8, intent(in) :: dt
      real*8 :: a1piston,a2piston
      integer :: ierr,k
      interface
!> @brief Interface of the external normal random number generator.
!> @return random number from the standard normal distribution
!> @ingroup utils
         function normal()
            real*8 normal
         end function normal
      end interface
!
      if (deb_Path) write(iout,*), 'apply_o_piston '
!

      if (rank.eq.0) then
         a1piston = exp(-gammapiston*dt)
         a2piston = sqrt((1.d0-a1piston**2)*&
         &boltzmann*kelvin/masspiston)
         do k = 1, npiston
            vpiston(k) = a1piston*vpiston(k) + a2piston*normal()
         end do
      end if
      if(nproc>1) then
         call MPI_BCAST(vpiston,npiston,MPI_REAL8,0,COMM_TINKER,ierr)
      endif
      temppiston = masspiston*sum(vpiston(1:npiston)**2)&
      &/(npiston*boltzmann)

   end subroutine apply_o_piston

!> @brief A block of the Langevin piston: deformation of the box, positions
!> and velocities by the piston, with the drift of the positions when
!> A_full.
!>
!> With the propagators of piston_propagator, the positions go to
!> \f$ M r + D v \f$ (\f$ M r \f$ without A_full) and the velocities to
!> \f$ M^{-T} v \f$; for an isotropic piston of velocity v,
!> \f$ M = e^{dt\,v} \f$ and \f$ D = \sinh(dt\,v)/v \f$. Updates extvol,
!> extvolold and the cell (deform_box); with RATTLE the positions are
!> constrained after the move (constrain_drift).
!> @param[in] dt time step (ps)
!> @param[in] istep step number passed to deform_box
!> @param[in] A_full also drift the positions with the velocities (otherwise
!>                   only scale them)
!> @ingroup dynamics
   subroutine apply_a_piston(dt,istep,A_full)
      use atoms
      use atmlst
      use inform
      use iounit
      use moldyn,only:v
      use usage
      use domdec
      use freeze
      use bath
      implicit none
      real*8, intent(in) :: dt
      integer, intent(in) :: istep
      logical, intent(in) :: A_full
      integer :: i,iglob
      real*8 :: mpos(3,3),mdrift(3,3),mvel(3,3),r(3)
!
      if (deb_Path) write(iout,*), 'apply_a_piston '
!

      if (use_rattle) then
         call save_atoms_pos
      endif

      extvolold = extvol
      call piston_propagator(dt,mpos,mdrift,mvel)
!
!     without A_full the drift is done elsewhere (inner RESPA steps)
!
      if (.not. A_full) mdrift = 0.d0
      extvol = extvol*mpos(1,1)*mpos(2,2)*mpos(3,3)
      call deform_box(istep,mpos)

      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            r = matmul(mpos,(/x(iglob),y(iglob),z(iglob)/))&
            &+ matmul(mdrift,v(:,iglob))
            x(iglob) = r(1)
            y(iglob) = r(2)
            z(iglob) = r(3)
            v(:,iglob) = matmul(mvel,v(:,iglob))
         end if
      end do
!
      if (use_rattle) call constrain_drift(dt)
   end subroutine apply_a_piston


!> @brief Constraints after a drift of the BAOAB integrators: positions
!> (with the velocity correction, rattle) then velocities (rattle2).
!>
!> The velocities before the drift satisfy the velocity constraints, so the
!> correction of rattle2 is the centripetal part of the constraint forces,
!> that the velocity correction after the next kick does not see: its virial
!> is kept in virdrift (for the pressure of the step) instead of vir, which
!> the next force evaluation resets.
!> @param[in] dt time step of the drift (ps)
!> @ingroup dynamics
   subroutine constrain_drift(dt)
      use freeze, only: virdrift
      use virial
      implicit none
      real*8, intent(in) :: dt
      real*8 :: virkeep(3,3)
!
      call rattle(dt)
      virkeep = vir
      call rattle2(dt)
      virdrift = vir - virkeep
      vir = virkeep
   end subroutine constrain_drift

end module utilbaoab
