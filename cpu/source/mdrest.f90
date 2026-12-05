!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine mdrest  --  stop system translation & rotation  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file mdrest.f90
!> @brief Removal of the center of mass translation and rotation.
!
!> @brief Finds and removes any translational or rotational kinetic
!> energy of the overall system center of mass.
!>
!> Acts only if dorest and every irest steps. The rotation is removed
!> only for nonperiodic systems. Atom groups are ignored: the whole
!> system is treated, as the 3 (periodic) or 6 degrees of freedom
!> subtracted from nfree by mdinit assume. Modifies the velocities v of
!> the atoms owned by the process (repart); collective over the MPI
!> processes of COMM_TINKER.
!> @param[in] istep index of the current time step
!> @ingroup dynamics
subroutine mdrest (istep)
   use atmtyp
   use atoms
   use bound
   use domdec
   use inform
   use iounit
   use mdstuf
   use moldyn
   use units
   use mpi
   implicit none
   integer i,j,k,istep,ierr
   real*8 weigh,eps
   real*8 totmass,etrans,erot
   real*8 xx,yy,zz,xy,xz,yz
   real*8 xtot,ytot,ztot
   real*8 xdel,ydel,zdel
   real*8 buf(7)
   real*8 vtot(3),mang(3),vang(3)
   real*8 tensor(3,3)
!
   if (deb_Path) write(iout,*), 'mdrest '
!
!
!  check steps between center of mass motion removal
!
   if (.not.dorest)  return
   if (mod(istep,irest) .ne. 0)  return
!
!     compute linear velocity of the system center of mass
!
   buf = 0.0d0
   do i = 1, n
      if (repart(i).ne.rank) cycle
      weigh = mass(i)
      buf(1) = buf(1) + weigh
      do j = 1, 3
         buf(j+1) = buf(j+1) + v(j,i)*weigh
      end do
   end do
   call MPI_ALLREDUCE(MPI_IN_PLACE,buf,4,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
   totmass = buf(1)
!
!     compute translational kinetic energy of overall system
!
   etrans = 0.0d0
   do j = 1, 3
      vtot(j) = buf(j+1) / totmass
      etrans = etrans + vtot(j)**2
   end do
   etrans = 0.5d0 * etrans * totmass / convert
!
!     find the center of mass coordinates of the overall system
!
   if (.not.use_bounds) then
      buf = 0.0d0
      do i = 1, n
         if (repart(i).ne.rank) cycle
         weigh = mass(i)
         buf(1) = buf(1) + x(i)*weigh
         buf(2) = buf(2) + y(i)*weigh
         buf(3) = buf(3) + z(i)*weigh
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,buf,3,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
      xtot = buf(1) / totmass
      ytot = buf(2) / totmass
      ztot = buf(3) / totmass
!
!     compute the angular momentum of the overall system
!
      do j = 1, 3
         mang(j) = 0.0d0
      end do
      do i = 1, n
         if (repart(i).ne.rank) cycle
         weigh = mass(i)
         mang(1) = mang(1) + (y(i)*v(3,i)-z(i)*v(2,i))*weigh
         mang(2) = mang(2) + (z(i)*v(1,i)-x(i)*v(3,i))*weigh
         mang(3) = mang(3) + (x(i)*v(2,i)-y(i)*v(1,i))*weigh
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,mang,3,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
      mang(1) = mang(1) - (ytot*vtot(3)-ztot*vtot(2))*totmass
      mang(2) = mang(2) - (ztot*vtot(1)-xtot*vtot(3))*totmass
      mang(3) = mang(3) - (xtot*vtot(2)-ytot*vtot(1))*totmass
!
!     calculate the moment of inertia tensor
!
      buf = 0.0d0
      do i = 1, n
         if (repart(i).ne.rank) cycle
         weigh = mass(i)
         xdel = x(i) - xtot
         ydel = y(i) - ytot
         zdel = z(i) - ztot
         buf(1) = buf(1) + xdel*xdel*weigh
         buf(2) = buf(2) + xdel*ydel*weigh
         buf(3) = buf(3) + xdel*zdel*weigh
         buf(4) = buf(4) + ydel*ydel*weigh
         buf(5) = buf(5) + ydel*zdel*weigh
         buf(6) = buf(6) + zdel*zdel*weigh
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,buf,6,MPI_REAL8,MPI_SUM,COMM_TINKER,ierr)
      xx = buf(1)
      xy = buf(2)
      xz = buf(3)
      yy = buf(4)
      yz = buf(5)
      zz = buf(6)
      tensor(1,1) = yy + zz
      tensor(2,1) = -xy
      tensor(3,1) = -xz
      tensor(1,2) = -xy
      tensor(2,2) = xx + zz
      tensor(3,2) = -yz
      tensor(1,3) = -xz
      tensor(2,3) = -yz
      tensor(3,3) = xx + yy
!
!     fix to avoid singularity for one- or two-body systems
!
      if (n .le. 2) then
         eps = 0.000001d0
         tensor(1,1) = tensor(1,1) + eps
         tensor(2,2) = tensor(2,2) + eps
         tensor(3,3) = tensor(3,3) + eps
      end if
!
!     diagonalize the moment of inertia tensor
!
      call invert (3,tensor)
!
!     compute angular velocity and rotational kinetic energy
!
      erot = 0.0d0
      do k = 1, 3
         vang(k) = 0.0d0
         do j = 1, 3
            vang(k) = vang(k) + tensor(k,j)*mang(j)
         end do
         erot = erot + vang(k)*mang(k)
      end do
      erot = 0.5d0 * erot / convert
   end if
!
!     eliminate any translation of the overall system
!
   do i = 1, n
      if (repart(i).ne.rank) cycle
      do j = 1, 3
         v(j,i) = v(j,i) - vtot(j)
      end do
   end do
!
!     print the translational velocity of the overall system
!
   if (debug.and.rank.eq.0) then
      write (iout,10)  (vtot(i),i=1,3),etrans
10    format (/,' System Linear Velocity :  ',3d12.2,&
             /,' Translational Kinetic Energy :',10x,f12.4,&
                ' Kcal/mole')
   end if
!
!     eliminate any rotation about the system center of mass
!
   if (.not.use_bounds) then
      do i = 1, n
         if (repart(i).ne.rank) cycle
         xdel = x(i) - xtot
         ydel = y(i) - ytot
         zdel = z(i) - ztot
         v(1,i) = v(1,i) - vang(2)*zdel + vang(3)*ydel
         v(2,i) = v(2,i) - vang(3)*xdel + vang(1)*zdel
         v(3,i) = v(3,i) - vang(1)*ydel + vang(2)*xdel
      end do
!
!     print the angular velocity of the overall system
!
      if (debug.and.rank.eq.0) then
         write (iout,20)  (vang(i),i=1,3),erot
20       format (' System Angular Velocity : ',3d12.2,&
                /,' Rotational Kinetic Energy :',13x,f12.4,&
                   ' Kcal/mole')
      end if
   end if
   return
end
