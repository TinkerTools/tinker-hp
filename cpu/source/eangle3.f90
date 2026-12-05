!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine eangle3  --  angle bending energy & analysis  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file eangle3.f90
!> @brief Angle bending energy and analysis.
!
!> @brief Angle bending potential energy (ea), number of interactions (nea)
!> and energy partitioned among the atoms (aea, all on the central atom).
!>
!> Harmonic bends use \f$E = \mathrm{angunit}\, k\, \Delta\theta^2 (1 + c\Delta\theta
!> + q\Delta\theta^2 + p\Delta\theta^3 + s\Delta\theta^4)\f$ (cang, qang, pang, sang,
!> angles in degrees); IN-PLANE angles use the same form with the angle projected
!> into the plane of the trigonal center; LINEAR bends use
!> \f$E \propto k(1+\cos\theta)\f$, FOURIER bends \f$E \propto k(1+\cos(n\theta-\theta_0))\f$;
!> ANGLEPS is the Partridge-Schwenke water bend (polynomial times a Gaussian
!> of the bond length deviations). Loop over the local angles (angleglob),
!> scaled by the group weights if use_group.
!> @ingroup bonded
subroutine eangle3
   use action
   use analyz
   use angle
   use angpot
   use atmlst
   use atmtyp
   use atoms
   use bound
   use domdec
   use energi
   use group
   use inform
   use iounit
   use math
   use usage
   implicit none
   integer i,ia,ib,ic,id,iangle,j
   integer ibloc
   real*8 e,ideal,force
   real*8 fold,factor
   real*8 dot,cosine
   real*8 angle1
   real*8 dt,dt2,dt3,dt4
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xid,yid,zid
   real*8 xab,yab,zab
   real*8 xcb,ycb,zcb
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xcd,ycd,zcd
   real*8 xip,yip,zip
   real*8 xap,yap,zap
   real*8 xcp,ycp,zcp
   real*8 rab2,rcb2
   real*8 rap2,rcp2
   real*8 xt,yt,zt
   real*8 rt2,delta
   real*8 fgrp
   logical proceed
   logical header,huge
   character*9 label
   real*8 fmat(15,3)
   real*8 r_e,drab,drcb,x1,x2,x3
   real*8 gaussterm,term
!
   if (deb_Path) write(iout,*), 'eangle3 '
!
!
!
!     zero out the angle bending energy and partitioning terms
!
   nea = 0
   ea = 0.0d0
   aea = 0.0d0
   header = .true.
!
!     calculate the bond angle bending energy term
!
   do iangle = 1, nangleloc
      i =  angleglob(iangle)
      ia = iang(1,i)
      ib = iang(2,i)
      ibloc = loc(ib)
      ic = iang(3,i)
      id = iang(4,i)
      ideal = anat(i)
      force = ak(i)
!
!     decide whether to compute the current interaction
!
      if (angtyp(i) .eq. 'IN-PLANE') then
         if (use_group)  call groups (fgrp,ia,ib,ic,id,0,0)
         proceed = (use(ia) .or. use(ib) .or.&
         &use(ic) .or. use(id))
      else
         if (use_group)  call groups (fgrp,ia,ib,ic,0,0,0)
         proceed = (use(ia) .or. use(ib) .or. use(ic))
      end if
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
!     compute the bond angle bending energy
!
         if (angtyp(i) .ne. 'IN-PLANE') then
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
               dot = xab*xcb + yab*ycb + zab*zcb
               cosine = dot / sqrt(rab2*rcb2)
               cosine = min(1.0d0,max(-1.0d0,cosine))
               angle1 = radian * acos(cosine)
               if (angtyp(i) .eq. 'HARMONIC') then
                  dt = angle1 - ideal
                  dt2 = dt * dt
                  dt3 = dt2 * dt
                  dt4 = dt2 * dt2
                  e = angunit * force * dt2&
                  &* (1.0d0+cang*dt+qang*dt2+pang*dt3+sang*dt4)
               else if (angtyp(i) .eq. 'LINEAR') then
                  factor = 2.0d0 * angunit * radian**2
                  e = factor * force * (1.0d0+cosine)
               else if (angtyp(i) .eq. 'FOURIER') then
                  fold = afld(i)
                  factor = 2.0d0 * angunit * (radian/fold)**2
                  cosine = cos((fold*angle1-ideal)/radian)
                  e = factor * force * (1.0d0+cosine)
               elseif (angtyp(i) .eq. 'ANGLEPS') then
                  r_e = afld(i)
                  x3 = cosine - cos(ideal/radian)
                  drab = sqrt(rab2) -  r_e
                  drcb = sqrt(rcb2) -  r_e
                  gaussterm = exp(-ak(i)*(drab**2+drcb**2))
                  x1 = drab/r_e
                  x2 = drcb/r_e
                  fmat(1,1)=1d0
                  fmat(1,2)=1d0
                  fmat(1,3)=1d0
                  do j=2,15
                     fmat(j,1)=fmat(j-1,1)*x1
                     fmat(j,2)=fmat(j-1,2)*x2
                     fmat(j,3)=fmat(j-1,3)*x3
                  enddo
                  e=0.d0
                  do j=2,245
                     term=fmat(idx_ps(j,1),1)*fmat(idx_ps(j,2),2)&
                     &+fmat(idx_ps(j,2),1)*fmat(idx_ps(j,1),2)
                     e=e+c5z_ps(j)*term*fmat(idx_ps(j,3),3)
                  enddo
                  e =  e*gaussterm !+ c5z_ps(1)
               end if
!
!     scale the interaction based on its group membership
!
               if (use_group)  e = e * fgrp
!
!     increment the total bond angle bending energy
!
               nea = nea + 1
               ea = ea + e
               aea(ibloc) = aea(ibloc) + e
!
!     print a message if the energy of this interaction is large
!
               huge = (e .gt. 5.0d0)
               if (debug .or. (verbose.and.huge)) then
                  if (header) then
                     header = .false.
                     write (iout,10)
10                   format (/,' Individual Angle Bending',&
                     &' Interactions :',&
                     &//,' Type',18x,'Atom Names',18x,&
                     &'Ideal',4x,'Actual',6x,'Energy',/)
                  end if
                  label = 'Angle    '
                  if (angtyp(i) .eq. 'LINEAR') then
                     label = 'Angle-Lin'
                  else if (angtyp(i) .eq. 'FOURIER') then
                     label = 'Angle-Cos'
                     ideal = (ideal+180.0d0) / fold
                     if (angle1-ideal .gt. 180.0d0/fold)&
                     &ideal = ideal + 360.0d0/fold
                  end if
                  write (iout,20)  label,ia,name(ia),ib,name(ib),&
                  &ic,name(ic),ideal,angle1,e
20                format (1x,a9,1x,i7,'-',a3,i7,'-',a3,i7,&
                  &'-',a3,2x,2f10.4,f12.4)
               end if
            end if
!
!     compute the projected in-plane angle bend energy
!
         else
            xid = x(id)
            yid = y(id)
            zid = z(id)
            xad = xia - xid
            yad = yia - yid
            zad = zia - zid
            xbd = xib - xid
            ybd = yib - yid
            zbd = zib - zid
            xcd = xic - xid
            ycd = yic - yid
            zcd = zic - zid
            if (use_polymer) then
               call image (xad,yad,zad)
               call image (xbd,ybd,zbd)
               call image (xcd,ycd,zcd)
            end if
            xt = yad*zcd - zad*ycd
            yt = zad*xcd - xad*zcd
            zt = xad*ycd - yad*xcd
            rt2 = xt*xt + yt*yt + zt*zt
            delta = -(xt*xbd + yt*ybd + zt*zbd) / rt2
            xip = xib + xt*delta
            yip = yib + yt*delta
            zip = zib + zt*delta
            xap = xia - xip
            yap = yia - yip
            zap = zia - zip
            xcp = xic - xip
            ycp = yic - yip
            zcp = zic - zip
            if (use_polymer) then
               call image (xap,yap,zap)
               call image (xcp,ycp,zcp)
            end if
            rap2 = xap*xap + yap*yap + zap*zap
            rcp2 = xcp*xcp + ycp*ycp + zcp*zcp
            if (rap2.ne.0.0d0 .and. rcp2.ne.0.0d0) then
               dot = xap*xcp + yap*ycp + zap*zcp
               cosine = dot / sqrt(rap2*rcp2)
               cosine = min(1.0d0,max(-1.0d0,cosine))
               angle1 = radian * acos(cosine)
               dt = angle1 - ideal
               dt2 = dt * dt
               dt3 = dt2 * dt
               dt4 = dt2 * dt2
               e = angunit * force * dt2&
               &* (1.0d0+cang*dt+qang*dt2+pang*dt3+sang*dt4)
!
!     scale the interaction based on its group membership
!
               if (use_group)  e = e * fgrp
!
!     increment the total bond angle bending energy
!
               nea = nea + 1
               ea = ea + e
               aea(ibloc) = aea(ibloc) + e
!
!     print a message if the energy of this interaction is large
!
               huge = (e .gt. 5.0d0)
               if (debug .or. (verbose.and.huge)) then
                  if (header) then
                     header = .false.
                     write (iout,30)
30                   format (/,' Individual Angle Bending',&
                     &' Interactions :',&
                     &//,' Type',18x,'Atom Names',18x,&
                     &'Ideal',4x,'Actual',6x,'Energy',/)
                  end if
                  write (iout,40)  ia,name(ia),ib,name(ib),ic,&
                  &name(ic),ideal,angle1,e
40                format (' Angle-IP',2x,i7,'-',a3,i7,'-',a3,i7,&
                  &'-',a3,2x,2f10.4,f12.4)
               end if
            end if
         end if
      end if
   end do
   return
end
