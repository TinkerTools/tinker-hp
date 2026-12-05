!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine estrbnd  --  stretch-bend cross term energy  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file estrbnd.f90
!> @brief Stretch-bend cross term energy.
!
!> @brief Stretch-bend potential energy of the local stretch-bend terms, in eba.
!>
!> \f$ E = k_{sb} (k_1 \Delta r_1 + k_2 \Delta r_2) \Delta\theta \f$ with
!> \f$k_{sb}\f$ = stbnunit, \f$\Delta\theta\f$ in degrees, scaled by the group factor
!> when groups are used.
!> @ingroup bonded
subroutine estrbnd
   use angle
   use angpot
   use atmlst
   use atoms
   use bond
   use bound
   use energi
   use group
   use inform
   use iounit
   use math
   use strbnd
   use usage
   implicit none
   integer i,j,k,istrbnd,istrbndloc
   integer ia,ib,ic
   real*8 e,dr1,dr2,dt
   real*8 angle1
   real*8 force1,force2
   real*8 dot,cosine
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xab,yab,zab
   real*8 xcb,ycb,zcb
   real*8 rab,rab2
   real*8 rcb,rcb2
   real*8 fgrp
   logical proceed
!
   if (deb_Path) write(iout,*), 'estrbnd '
!
!
!     zero out the stretch-bend cross term energy
!
   eba = 0.0d0
!
!     calculate the stretch-bend energy term
!
   do istrbndloc = 1, nstrbndloc
      istrbnd = strbndglob(istrbndloc)
      i = isb(1,istrbnd)
      ia = iang(1,i)
      ib = iang(2,i)
      ic = iang(3,i)
      force1 = sbk(1,istrbnd)
      force2 = sbk(2,istrbnd)
!
!     decide whether to compute the current interaction
!
      if (use_group)  call groups (fgrp,ia,ib,ic,0,0,0)
      proceed = (use(ia) .or. use(ib) .or. use(ic))
!
!     get the coordinates of the atoms in the angle
!
      if (proceed) then
         xia = x(ia)
         yia = y(ia)
         zia = z(ia)
         xib = x(ib)
         yib = y(ib)
         zib = z(ib)
         xic = x(ic)
         yic = y(ic)
         zic = z(ic)
!
!     compute the value of the bond angle
!
         xab = xia - xib
         yab = yia - yib
         zab = zia - zib
         xcb = xic - xib
         ycb = yic - yib
         zcb = zic - zib
         if (use_polymer) then
            call image (xab,yab,zab)
            call image (xcb,ycb,zcb)
         end if
         rab2 = xab*xab + yab*yab + zab*zab
         rcb2 = xcb*xcb + ycb*ycb + zcb*zcb
         if (rab2.ne.0.0d0 .and. rcb2.ne.0.0d0) then
            rab = sqrt(rab2)
            rcb = sqrt(rcb2)
            dot = xab*xcb + yab*ycb + zab*zcb
            cosine = dot / (rab*rcb)
            cosine = min(1.0d0,max(-1.0d0,cosine))
            angle1 = radian * acos(cosine)
            dt = angle1 - anat(i)
!
!     get the stretch-bend interaction energy
!
            j = isb(2,istrbnd)
            k = isb(3,istrbnd)
            dr1 = rab - bl(j)
            dr2 = rcb - bl(k)
            e = stbnunit * (force1*dr1+force2*dr2) * dt
!
!     scale the interaction based on its group membership
!
            if (use_group)  e = e * fgrp
!
!     increment the total stretch-bend energy
!
            eba = eba + e
         end if
      end if
   end do
   return
end
