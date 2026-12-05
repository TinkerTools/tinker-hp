!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine dcflux  --  charge flux gradient chain rule  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file dcflux.f90
!> @brief Gradient chain rule terms of the geometry-dependent charge flux.
!
!> @brief Gradient chain rule terms due to the charge flux coupling with
!> bond stretching and angle bending, from the electrostatic potential at
!> each atomic site.
!>
!> Loops over the local bonds and angles (bndglob, angleglob) with the
!> charge flux parameters bflx, aflx and abflx; all arrays are indexed by
!> local atom number (loc), over the nbloc local and neighboring atoms.
!>
!> Reference: C. Liu, J.-P. Piquemal and P. Ren, "Implementation of
!> Geometry-Dependent Charge Flux into the Polarizable AMOEBA+ Potential",
!> J. Phys. Chem. Lett. 11, 419-426 (2020).
!> @param[in] pot electrostatic potential at each local atomic site
!> @param[out] dcfx x component of the charge flux correction (zeroed first)
!> @param[out] dcfy y component of the charge flux correction (zeroed first)
!> @param[out] dcfz z component of the charge flux correction (zeroed first)
!> @ingroup nonbonded
subroutine dcflux (pot,dcfx,dcfy,dcfz)
   use atmlst
   use sizes
   use angle
   use atoms
   use bond
   use bound
   use cflux
   use domdec
   use inform
   use iounit
   implicit none
   integer i,ia,ib,ic
   integer ialoc,ibloc,icloc
   integer iangle,ibond
   real*8 xa,ya,za
   real*8 xb,yb,zb
   real*8 xc,yc,zc
   real*8 xab,yab,zab
   real*8 xcb,ycb,zcb
   real*8 rab,rab2,rab3
   real*8 rcb,rcb2,rcb3
   real*8 dpot,dpota,dpotc
   real*8 ddqdx,ddqdy,ddqdz
   real*8 fx,fy,fz
   real*8 fxa1,fya1,fza1
   real*8 fxb1,fyb1,fzb1
   real*8 fxc1,fyc1,fzc1
   real*8 fxa2,fya2,fza2
   real*8 fxb2,fyb2,fzb2
   real*8 fxc2,fyc2,fzc2
   real*8 pb,pb1,pb2
   real*8 pa1,pa2
   real*8 eps,dot
   real*8 term,fterm
   real*8 termxa,termxc
   real*8 termya,termyc
   real*8 termza,termzc
   real*8 pot(*)
   real*8 dcfx(*)
   real*8 dcfy(*)
   real*8 dcfz(*)
!
!
   if (deb_Path) write(iout,*), 'dcflux '
!
!
!     zero out the charge flux correction forces
!
   do i = 1, nbloc
      dcfx(i) = 0.0d0
      dcfy(i) = 0.0d0
      dcfz(i) = 0.0d0
   end do
!
!     set tolerance for minimum distance and angle values
!
   eps = 0.0001d0
!
!     calculate the charge flux forces due to bond stretches
!
   do ibond = 1, nbondloc
      i = bndglob(ibond)
      ia = ibnd(1,i)
      ialoc = loc(ia)
      ib = ibnd(2,i)
      ibloc = loc(ib)
      pb = bflx(i)
      xa = x(ia)
      ya = y(ia)
      za = z(ia)
      xb = x(ib)
      yb = y(ib)
      zb = z(ib)
      xab = xa - xb
      yab = ya - yb
      zab = za - zb
      if (use_polymer)  call image (xab,yab,zab)
      rab2 = max(xab*xab+yab*yab+zab*zab,eps)
      pb = pb / sqrt(rab2)
      dpot = pot(ibloc) - pot(ialoc)
      ddqdx = pb * (xa-xb)
      ddqdy = pb * (ya-yb)
      ddqdz = pb * (za-zb)
      fx = dpot * ddqdx
      fy = dpot * ddqdy
      fz = dpot * ddqdz
      dcfx(ialoc) = dcfx(ialoc) + fx
      dcfy(ialoc) = dcfy(ialoc) + fy
      dcfz(ialoc) = dcfz(ialoc) + fz
      dcfx(ibloc) = dcfx(ibloc) - fx
      dcfy(ibloc) = dcfy(ibloc) - fy
      dcfz(ibloc) = dcfz(ibloc) - fz
   end do
!
!     calculate the charge flux forces due to angle bends
!
   do iangle = 1, nangleloc
      i = angleglob(iangle)
      ia = iang(1,i)
      ialoc = loc(ia)
      ib = iang(2,i)
      ibloc = loc(ib)
      ic = iang(3,i)
      icloc = loc(ic)
      pa1 = aflx(1,i)
      pa2 = aflx(2,i)
      pb1 = abflx(1,i)
      pb2 = abflx(2,i)
      xa = x(ia)
      ya = y(ia)
      za = z(ia)
      xb = x(ib)
      yb = y(ib)
      zb = z(ib)
      xc = x(ic)
      yc = y(ic)
      zc = z(ic)
      xab = xa - xb
      yab = ya - yb
      zab = za - zb
      xcb = xc - xb
      ycb = yc - yb
      zcb = zc - zb
      if (use_polymer) then
         call image (xab,yab,zab)
         call image (xcb,ycb,zcb)
      end if
      rab2 = max(xab*xab+yab*yab+zab*zab,eps)
      rcb2 = max(xcb*xcb+ycb*ycb+zcb*zcb,eps)
      rab  = sqrt(rab2)
      rab3 = rab2 * rab
      rcb  = sqrt(rcb2)
      rcb3 = rcb2 * rcb
!
!     get terms corresponding to asymmetric bond stretches
!
      dpota = pot(ialoc) - pot(ibloc)
      dpotc = pot(icloc) - pot(ibloc)
      pb1 = dpota * pb1
      pb2 = dpotc * pb2
      fxa1 = pb2 * xab/rab
      fya1 = pb2 * yab/rab
      fza1 = pb2 * zab/rab
      fxc1 = pb1 * xcb/rcb
      fyc1 = pb1 * ycb/rcb
      fzc1 = pb1 * zcb/rcb
      fxb1 = -fxa1 - fxc1
      fyb1 = -fya1 - fyc1
      fzb1 = -fza1 - fzc1
!
!     get terms corresponding to bond angle bending
!
      dot = xab*xcb + yab*ycb + zab*zcb
      term = -rab*rcb / max(sqrt(rab2*rcb2-dot*dot),eps)
      fterm = term * (dpota*pa1+dpotc*pa2)
      termxa = xcb/(rab*rcb) - xab*dot/(rab3*rcb)
      termya = ycb/(rab*rcb) - yab*dot/(rab3*rcb)
      termza = zcb/(rab*rcb) - zab*dot/(rab3*rcb)
      termxc = xab/(rab*rcb) - xcb*dot/(rab*rcb3)
      termyc = yab/(rab*rcb) - ycb*dot/(rab*rcb3)
      termzc = zab/(rab*rcb) - zcb*dot/(rab*rcb3)
      fxa2 = fterm * termxa
      fya2 = fterm * termya
      fza2 = fterm * termza
      fxc2 = fterm * termxc
      fyc2 = fterm * termyc
      fzc2 = fterm * termzc
      fxb2 = -fxa2 - fxc2
      fyb2 = -fya2 - fyc2
      fzb2 = -fza2 - fzc2
      dcfx(ialoc) = dcfx(ialoc) + fxa1 + fxa2
      dcfy(ialoc) = dcfy(ialoc) + fya1 + fya2
      dcfz(ialoc) = dcfz(ialoc) + fza1 + fza2
      dcfx(ibloc) = dcfx(ibloc) + fxb1 + fxb2
      dcfy(ibloc) = dcfy(ibloc) + fyb1 + fyb2
      dcfz(ibloc) = dcfz(ibloc) + fzb1 + fzb2
      dcfx(icloc) = dcfx(icloc) + fxc1 + fxc2
      dcfy(icloc) = dcfy(icloc) + fyc1 + fyc2
      dcfz(icloc) = dcfz(icloc) + fzc1 + fzc2
   end do
   return
end
