!
!
!     "rotpole" constructs the set of atomic multipoles in the global
!     frame by applying the correct rotation matrix for each site
!
!
#include "tinker_precision.h"
subroutine rotpolegpu
   use atmlst
   use domdec ,only: Bdecomp1d
   use mpole
   use potent ,only: use_pmecore
   use pme    ,only: GridDecomp1d
   use random_mod
   use mdevice, only: main_work
   implicit none
   integer i,iipole,iglob
   real(t_p) a(3,3)
   interface
      subroutine rot_mat_site(recBuild,nk,poleglobvec,queue_)
         logical,intent(in)::recBuild
         integer,intent(in)::nk
         integer,intent(in)::poleglobvec(nk)
         integer,intent(in)::queue_
      end subroutine
   end interface
!
!     rotate the atomic multipoles at each site in turn
!
   ! FIXME
   ! There is a bug here on device
   ! With 2 devices on dhfr2 withtout restart and respa1 integrator
   ! at 8 fs of timestep in double precision
   ! device 0 loses polerecglob adress when entering rot_mat_site
   ! when deleting second call the it is poleglob's adress which is
   ! lost at runtime

   call rot_mat_site(.false.,npolelocnl,poleglobnl,main_work%queue)
   if (use_pmecore) then
      call rot_mat_site(.false.,npolerecloc,polerecglob,main_work%queue)
   else if (.not.(Bdecomp1d.and.GridDecomp1d)) then
      call rot_mat_site(.true.,npolerecloc,polerecglob,main_work%queue)
   else if (host_rand_platform.and.nZ_Onlyloc.gt.0) then ! Follow Tinker-HP calls to random
      do i = 1,3*nZ_Onlyloc
         samplevec(i)=random()
      end do
   end if
end
!
!     "rot_mat_site" finds the rotation matrix that converts from
!     the local coordinate system to the global frame at a multipole site
!
!     "rotsite" computes the atomic multipoles at a specified site
!     in the global coordinate frame by applying a rotation matrix
!
subroutine rot_mat_site(recBuild,nk,poleglobvec,queue_)
   use atoms
   use domdec ,only: repart,rank
   use mdstate
   use mpole
   use random_mod
   implicit none
   logical,intent(in):: recBuild
   integer,intent(in):: nk
   integer,intent(in):: poleglobvec(nk)
   integer,intent(in):: queue_
   integer ii,iipole,iglob
   integer ix,iy,iz
   integer i,j,k,m
   integer ksave
   integer axetyp
   integer,save::kk
   logical,save::f_in=.true.
   real(t_p) r,dot,invr
   real(t_p) xi,yi,zi
   real(t_p) dx,dy,dz
   real(t_p) dx1,dy1,dz1
   real(t_p) dx2,dy2,dz2
   real(t_p) dx3,dy3,dz3
   real(t_p) rpole_i_iglob
   real(t_p) a(3,3)
   real(t_p) m2(3,3)
   real(t_p) r2(3,3)
!
!     get coordinates and frame definition for the multipole site
!
   if (f_in) then
!$acc enter data create(kk)
      f_in=.false.
   end if
   if (nZ_Onlyloc.gt.0) then
!$acc serial present(kk) async(queue_)
      kk = 0
!$acc end serial
#ifdef _OPENACC
      if (host_rand_platform.or.track_mds) then
         do ii = 1, 3*nZ_Onlyloc
            samplevec(ii) = random ()
         end do
!$acc    update device(samplevec(1:3*nZ_Onlyloc)) async(queue_)
      else
         ! the generator runs on the stream of queue_, which the consumer
         ! below also uses
         call randomgpu(samplevec(1),3*nZ_Onlyloc,queue_)
      end if
#endif
   end if

!$acc parallel loop private(a,m2,r2) present(kk) &
!$acc         present(poleglobvec,ipole,ipolaxe,x,y,z,rpole, &
!$acc   pole,xaxis,yaxis,zaxis) &
!$acc         async(queue_)
   do ii = 1, nk
      iipole = poleglobvec(ii)
      iglob  = ipole(iipole)
      axetyp = ipolaxe(iglob)
      if (recBuild.and.repart(iglob).eq.rank) cycle
      xi     = x(iglob)
      yi     = y(iglob)
      zi     = z(iglob)
      ix     = xaxis(iipole)
      iy     = yaxis(iipole)
      iz     = zaxis(iipole)
!
!     use the identity matrix as the default rotation matrix
!
      a(1,1) = 1.0_ti_p
      a(2,1) = 0.0_ti_p
      a(3,1) = 0.0_ti_p
      a(1,3) = 0.0_ti_p
      a(2,3) = 0.0_ti_p
      a(3,3) = 1.0_ti_p
!
!     Z-Only method rotation matrix elements for z-axis only
!
      if (axetyp.eq.Ax_Z_Only) then
         dx  = x(iz) - xi
         dy  = y(iz) - yi
         dz  = z(iz) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,3) = dx * invr
         a(2,3) = dy * invr
         a(3,3) = dz * invr
#ifdef _OPENACC
!$acc atomic capture
         ksave = kk
         kk    = kk + 1
!$acc end atomic
         dx  = samplevec(3*ksave+1)
         dy  = samplevec(3*ksave+2)
         dz  = samplevec(3*ksave+3)
#else
         dx  = random ()
         dy  = random ()
         dz  = random ()
#endif
         dot = dx*a(1,3) + dy*a(2,3) + dz*a(3,3)
         dx  = dx - dot*a(1,3)
         dy  = dy - dot*a(2,3)
         dz  = dz - dot*a(3,3)
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,1) = dx * invr
         a(2,1) = dy * invr
         a(3,1) = dz * invr
!
!     Z-then-X method rotation matrix elements for z- and x-axes
!
      else if (axetyp.eq.Ax_Z_Then_X) then
         dx  = x(iz) - xi
         dy  = y(iz) - yi
         dz  = z(iz) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,3) = dx * invr
         a(2,3) = dy * invr
         a(3,3) = dz * invr
         dx  = x(ix) - xi
         dy  = y(ix) - yi
         dz  = z(ix) - zi
         dot = dx*a(1,3) + dy*a(2,3) + dz*a(3,3)
         dx  = dx - dot*a(1,3)
         dy  = dy - dot*a(2,3)
         dz  = dz - dot*a(3,3)
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,1) = dx * invr
         a(2,1) = dy * invr
         a(3,1) = dz * invr
!
!     Bisector method rotation matrix elements for z- and x-axes
!
      else if (axetyp.eq.Ax_Bisector) then
         dx  = x(iz) - xi
         dy  = y(iz) - yi
         dz  = z(iz) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx1 = dx * invr
         dy1 = dy * invr
         dz1 = dz * invr
         dx  = x(ix) - xi
         dy  = y(ix) - yi
         dz  = z(ix) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx2 = dx * invr
         dy2 = dy * invr
         dz2 = dz * invr
         dx  = dx1 + dx2
         dy  = dy1 + dy2
         dz  = dz1 + dz2
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,3) = dx * invr
         a(2,3) = dy * invr
         a(3,3) = dz * invr
         dot = dx2*a(1,3) + dy2*a(2,3) + dz2*a(3,3)
         dx  = dx2 - dot*a(1,3)
         dy  = dy2 - dot*a(2,3)
         dz  = dz2 - dot*a(3,3)
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,1) = dx * invr
         a(2,1) = dy * invr
         a(3,1) = dz * invr
!
!     Z-Bisect method rotation matrix elements for z- and x-axes
!
      else if (axetyp.eq.Ax_Z_Bisect) then
         dx  = x(iz) - xi
         dy  = y(iz) - yi
         dz  = z(iz) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,3) = dx * invr
         a(2,3) = dy * invr
         a(3,3) = dz * invr
         dx  = x(ix) - xi
         dy  = y(ix) - yi
         dz  = z(ix) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx1 = dx * invr
         dy1 = dy * invr
         dz1 = dz * invr
         dx  = x(iy) - xi
         dy  = y(iy) - yi
         dz  = z(iy) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx2 = dx * invr
         dy2 = dy * invr
         dz2 = dz * invr
         dx  = dx1 + dx2
         dy  = dy1 + dy2
         dz  = dz1 + dz2
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx  = dx * invr
         dy  = dy * invr
         dz  = dz * invr
         dot = dx*a(1,3) + dy*a(2,3) + dz*a(3,3)
         dx  = dx - dot*a(1,3)
         dy  = dy - dot*a(2,3)
         dz  = dz - dot*a(3,3)
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,1) = dx * invr
         a(2,1) = dy * invr
         a(3,1) = dz * invr
!
!     3-Fold method rotation matrix elements for z- and x-axes
!
      else if (axetyp.eq.Ax_3_Fold) then
         dx  = x(iz) - xi
         dy  = y(iz) - yi
         dz  = z(iz) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx1 = dx * invr
         dy1 = dy * invr
         dz1 = dz * invr
         dx  = x(ix) - xi
         dy  = y(ix) - yi
         dz  = z(ix) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx2 = dx * invr
         dy2 = dy * invr
         dz2 = dz * invr
         dx  = x(iy) - xi
         dy  = y(iy) - yi
         dz  = z(iy) - zi
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         dx3 = dx * invr
         dy3 = dy * invr
         dz3 = dz * invr
         dx  = dx1 + dx2 + dx3
         dy  = dy1 + dy2 + dy3
         dz  = dz1 + dz2 + dz3
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,3) = dx * invr
         a(2,3) = dy * invr
         a(3,3) = dz * invr
         dot = dx2*a(1,3) + dy2*a(2,3) + dz2*a(3,3)
         dx  = dx2 - dot*a(1,3)
         dy  = dy2 - dot*a(2,3)
         dz  = dz2 - dot*a(3,3)
         r   = sqrt(dx*dx + dy*dy + dz*dz)
         invr= 1.0_ti_p/r
         a(1,1) = dx * invr
         a(2,1) = dy * invr
         a(3,1) = dz * invr
      end if
!
!     finally, find rotation matrix elements for the y-axis
!
      a(1,2) = a(3,1)*a(2,3) - a(2,1)*a(3,3)
      a(2,2) = a(1,1)*a(3,3) - a(3,1)*a(1,3)
      a(3,2) = a(2,1)*a(1,3) - a(1,1)*a(2,3)
!
!
!     "rotsite"
!
!     monopoles have the same value in any coordinate frame
!
!
      rpole(1,iglob) = pole(1,iglob)
!
!     rotate the dipoles to the global coordinate frame
!
!$acc    loop seq
      do i = 2, 4
         rpole_i_iglob = 0.0_ti_p
!$acc       loop seq
         do j = 2, 4
            rpole_i_iglob = rpole_i_iglob+pole(j,iglob)*a(i-1,j-1)
         end do
         rpole(i,iglob) = rpole_i_iglob
      end do
!
!     rotate the quadrupoles to the global coordinate frame
!
      k = 5
!$acc    loop seq collapse(2)
      do i = 1, 3
         do j = 1, 3
            m2(i,j) = pole(k,iglob)
            r2(i,j) = 0.0_ti_p
            k = k + 1
         end do
      end do
!$acc    loop seq collapse(2)
      do i = 1, 3
         do j = 1, 3
            if (j .lt. i) then
               r2(i,j) = r2(j,i)
            else
               do k = 1, 3
                  do m = 1, 3
                     r2(i,j) = r2(i,j) + a(i,k)*a(j,m)*m2(k,m)
                  end do
               end do
            end if
         end do
      end do
      k = 5
!$acc    loop seq collapse(2)
      do i = 1, 3
         do j = 1, 3
            rpole(k,iglob) = r2(i,j)
            k = k + 1
         end do
      end do
   end do

end subroutine
