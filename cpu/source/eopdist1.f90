!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine eopdist1  --  out-of-plane dist energy & derivs  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file eopdist1.f90
!> @brief Out-of-plane distance energy and first derivatives.
!
!> @brief Out-of-plane distance energy at trigonal centers (eopd), gradient
!> (deopd) and virial (vir).
!>
!> \f$E = \mathrm{opdunit}\, k\, d^2 (1 + c d + q d^2 + p d^3 + s d^4)\f$
!> (copd, qopd, popd, sopd), with \f$d\f$ the height (Angstrom) of the central
!> atom above the plane of its three neighbors; loop over the local out-of-plane
!> distances, scaled by the group weights if use_group.
!> @ingroup bonded
subroutine eopdist1
   use angpot
   use atmlst
   use atoms
   use bound
   use deriv
   use domdec
   use energi
   use group
   use inform
   use iounit
   use opdist
   use usage
   use virial
   implicit none
   integer i,ia,ib,ic,id,iopdist
   integer ialoc,ibloc,icloc,idloc
   real*8 e,force
   real*8 dot,deddt
   real*8 dt,dt2,dt3,dt4
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xid,yid,zid
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xcd,ycd,zcd
   real*8 xt,yt,zt
   real*8 rt2,drt2
   real*8 xtd,ytd,ztd
   real*8 dedxia,dedyia,dedzia
   real*8 dedxib,dedyib,dedzib
   real*8 dedxic,dedyic,dedzic
   real*8 dedxid,dedyid,dedzid
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 fgrp
   logical proceed
!
   if (deb_Path) write(iout,*), 'eopdist1 '
!
!
!     zero out out-of-plane energy and first derivatives
!
   eopd = 0.0d0
!
!     calculate the out-of-plane distance energy and derivatives
!
   do iopdist = 1, nopdistloc
      i = opdistglob(iopdist)
      ia = iopd(1,i)
      ib = iopd(2,i)
      ic = iopd(3,i)
      id = iopd(4,i)
      ialoc = loc(ia)
      ibloc = loc(ib)
      icloc = loc(ic)
      idloc = loc(id)
      force = opdk(i)
!
!     decide whether to compute the current interaction
!
      if (use_group)  call groups (fgrp,ia,ib,ic,id,0,0)
      proceed = (use(ia) .or. use(ib) .or.&
      &use(ic) .or. use(id))
!
!     get the coordinates of the defining atoms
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
         xid = x(id)
         yid = y(id)
         zid = z(id)
!
!     compute the out-of-plane distance for central atom
!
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
         xt = ybd*zcd - zbd*ycd
         yt = zbd*xcd - xbd*zcd
         zt = xbd*ycd - ybd*xcd
         rt2 = xt*xt + yt*yt + zt*zt
         dot = xt*xad + yt*yad + zt*zad
         drt2 = dot / rt2
         dt2 = dot * drt2
         dt = sqrt(dt2)
         dt3 = dt2 * dt
         dt4 = dt2 * dt2
!
!     find the out-of-plane energy and master chain rule terms
!
         e = opdunit * force * dt2&
         &* (1.0d0+copd*dt+qopd*dt2+popd*dt3+sopd*dt4)
         deddt = opdunit * force * drt2&
         &* (2.0d0 + 3.0d0*copd*dt + 4.0d0*qopd*dt2&
         &+ 5.0d0*popd*dt3 + 6.0d0*sopd*dt4)
!
!     scale the interaction based on its group membership
!
         if (use_group) then
            e = e * fgrp
            deddt = deddt * fgrp
         end if
!
!     chain rule terms for first derivative components
!
         xtd = xad - xt*drt2
         ytd = yad - yt*drt2
         ztd = zad - zt*drt2
!
!     compute derivative components for this interaction
!
         dedxia = deddt * xt
         dedyia = deddt * yt
         dedzia = deddt * zt
         dedxib = deddt * (ycd*ztd-zcd*ytd)
         dedyib = deddt * (zcd*xtd-xcd*ztd)
         dedzib = deddt * (xcd*ytd-ycd*xtd)
         dedxic = deddt * (zbd*ytd-ybd*ztd)
         dedyic = deddt * (xbd*ztd-zbd*xtd)
         dedzic = deddt * (ybd*xtd-xbd*ytd)
!
!     get some derivative components by difference
!
         dedxid = -dedxia - dedxib - dedxic
         dedyid = -dedyia - dedyib - dedyic
         dedzid = -dedzia - dedzib - dedzic
!
!     increment the out-of-plane distance energy and gradient
!
         eopd = eopd + e
         deopd(1,ialoc) = deopd(1,ialoc) + dedxia
         deopd(2,ialoc) = deopd(2,ialoc) + dedyia
         deopd(3,ialoc) = deopd(3,ialoc) + dedzia
!
         deopd(1,ibloc) = deopd(1,ibloc) + dedxib
         deopd(2,ibloc) = deopd(2,ibloc) + dedyib
         deopd(3,ibloc) = deopd(3,ibloc) + dedzib
!
         deopd(1,icloc) = deopd(1,icloc) + dedxic
         deopd(2,icloc) = deopd(2,icloc) + dedyic
         deopd(3,icloc) = deopd(3,icloc) + dedzic
!
         deopd(1,idloc) = deopd(1,idloc) + dedxid
         deopd(2,idloc) = deopd(2,idloc) + dedyid
         deopd(3,idloc) = deopd(3,idloc) + dedzid
!
!     increment the internal virial tensor components
!
         vxx = xad*dedxia + xbd*dedxib + xcd*dedxic
         vyx = yad*dedxia + ybd*dedxib + ycd*dedxic
         vzx = zad*dedxia + zbd*dedxib + zcd*dedxic
         vyy = yad*dedyia + ybd*dedyib + ycd*dedyic
         vzy = zad*dedyia + zbd*dedyib + zcd*dedyic
         vzz = zad*dedzia + zbd*dedzib + zcd*dedzic
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vyx
         vir(3,1) = vir(3,1) + vzx
         vir(1,2) = vir(1,2) + vyx
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vzy
         vir(1,3) = vir(1,3) + vzx
         vir(2,3) = vir(2,3) + vzy
         vir(3,3) = vir(3,3) + vzz
      end if
   end do
   return
end
