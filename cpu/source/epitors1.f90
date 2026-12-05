!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine epitors1  --  pi-orbit torsion energy & derivs  ##
!     ##                                                             ##
!     #################################################################
!
!> @file epitors1.f90
!> @brief Pi-orbital torsion energy and first derivatives.
!
!> @brief Pi-orbital torsion energy (ept), gradient (dept) and virial (vir).
!>
!> \f$E = \mathrm{ptorunit}\, V_2 (1 - \cos 2\phi)\f$ (V2 = kpit), with
!> \f$\phi\f$ the torsion about the central double bond measured between the
!> p-orbital directions defined by the six atoms; loop over the local pi-orbital
!> torsions, scaled by the group weights if use_group.
!> @ingroup bonded
subroutine epitors1
   use atmlst
   use atoms
   use bound
   use deriv
   use domdec
   use energi
   use group
   use inform
   use iounit
   use pitors
   use torpot
   use usage
   use virial
   implicit none
   integer i,ia,ib,ic
   integer id,ie,ig
   integer ialoc,ibloc,icloc,idloc,ieloc,igloc
   integer ipitors
   real*8 e,dedphi
   real*8 xt,yt,zt,rt2
   real*8 xu,yu,zu,ru2
   real*8 xtu,ytu,ztu
   real*8 rdc,rtru
   real*8 v2,c2,s2
   real*8 phi2,dphi2
   real*8 sine,cosine
   real*8 sine2,cosine2
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xid,yid,zid
   real*8 xie,yie,zie
   real*8 xig,yig,zig
   real*8 xip,yip,zip
   real*8 xiq,yiq,ziq
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xec,yec,zec
   real*8 xgc,ygc,zgc
   real*8 xcp,ycp,zcp
   real*8 xdc,ydc,zdc
   real*8 xqd,yqd,zqd
   real*8 xdp,ydp,zdp
   real*8 xqc,yqc,zqc
   real*8 dedxt,dedyt,dedzt
   real*8 dedxu,dedyu,dedzu
   real*8 dedxia,dedyia,dedzia
   real*8 dedxib,dedyib,dedzib
   real*8 dedxic,dedyic,dedzic
   real*8 dedxid,dedyid,dedzid
   real*8 dedxie,dedyie,dedzie
   real*8 dedxig,dedyig,dedzig
   real*8 dedxip,dedyip,dedzip
   real*8 dedxiq,dedyiq,dedziq
   real*8 vxterm,vyterm,vzterm
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 fgrp
   logical proceed
!
   if (deb_Path) write(iout,*), 'epitors1 '
!
!
!     zero out the pi-orbital torsion energy and first derivatives
!
   ept = 0.0d0
!
!     calculate the pi-orbital torsion angle energy term
!
   do ipitors = 1, npitorsloc
      i = pitorsglob(ipitors)
      ia = ipit(1,i)
      ib = ipit(2,i)
      ic = ipit(3,i)
      id = ipit(4,i)
      ie = ipit(5,i)
      ig = ipit(6,i)
      ialoc = loc(ia)
      ibloc = loc(ib)
      icloc = loc(ic)
      idloc = loc(id)
      ieloc = loc(ie)
      igloc = loc(ig)
!
!     decide whether to compute the current interaction
!
      if (use_group)  call groups (fgrp,ia,ib,ic,id,ie,ig)
      proceed = (use(ia) .or. use(ib) .or. use(ic) .or.&
      &use(id) .or. use(ie) .or. use(ig))
!
!     compute the value of the pi-orbital torsion angle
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
         xie = x(ie)
         yie = y(ie)
         zie = z(ie)
         xig = x(ig)
         yig = y(ig)
         zig = z(ig)
         xad = xia - xid
         yad = yia - yid
         zad = zia - zid
         xbd = xib - xid
         ybd = yib - yid
         zbd = zib - zid
         xec = xie - xic
         yec = yie - yic
         zec = zie - zic
         xgc = xig - xic
         ygc = yig - yic
         zgc = zig - zic
         if (use_polymer) then
            call image (xad,yad,zad)
            call image (xbd,ybd,zbd)
            call image (xec,yec,zec)
            call image (xgc,ygc,zgc)
         end if
         xip = yad*zbd - ybd*zad + xic
         yip = zad*xbd - zbd*xad + yic
         zip = xad*ybd - xbd*yad + zic
         xiq = yec*zgc - ygc*zec + xid
         yiq = zec*xgc - zgc*xec + yid
         ziq = xec*ygc - xgc*yec + zid
         xcp = xic - xip
         ycp = yic - yip
         zcp = zic - zip
         xdc = xid - xic
         ydc = yid - yic
         zdc = zid - zic
         xqd = xiq - xid
         yqd = yiq - yid
         zqd = ziq - zid
         if (use_polymer) then
            call image (xcp,ycp,zcp)
            call image (xdc,ydc,zdc)
            call image (xqd,yqd,zqd)
         end if
         xt = ycp*zdc - ydc*zcp
         yt = zcp*xdc - zdc*xcp
         zt = xcp*ydc - xdc*ycp
         xu = ydc*zqd - yqd*zdc
         yu = zdc*xqd - zqd*xdc
         zu = xdc*yqd - xqd*ydc
         xtu = yt*zu - yu*zt
         ytu = zt*xu - zu*xt
         ztu = xt*yu - xu*yt
         rt2 = xt*xt + yt*yt + zt*zt
         ru2 = xu*xu + yu*yu + zu*zu
         rtru = sqrt(rt2 * ru2)
         if (rtru .ne. 0.0d0) then
            rdc = sqrt(xdc*xdc + ydc*ydc + zdc*zdc)
            cosine = (xt*xu + yt*yu + zt*zu) / rtru
            sine = (xdc*xtu + ydc*ytu + zdc*ztu) / (rdc*rtru)
!
!     set the pi-orbital torsion parameters for this angle
!
            v2 = kpit(i)
            c2 = -1.0d0
            s2 = 0.0d0
!
!     compute the multiple angle trigonometry and the phase terms
!
            cosine2 = cosine*cosine - sine*sine
            sine2 = 2.0d0 * cosine * sine
            phi2 = 1.0d0 + (cosine2*c2 + sine2*s2)
            dphi2 = 2.0d0 * (cosine2*s2 - sine2*c2)
!
!     calculate pi-orbital torsion energy and master chain rule term
!
            e = ptorunit * v2 * phi2
            dedphi = ptorunit * v2 * dphi2
!
!     scale the interaction based on its group membership
!
            if (use_group) then
               e = e * fgrp
               dedphi = dedphi * fgrp
            end if
!
!     chain rule terms for first derivative components
!
            xdp = xid - xip
            ydp = yid - yip
            zdp = zid - zip
            xqc = xiq - xic
            yqc = yiq - yic
            zqc = ziq - zic
            dedxt = dedphi * (yt*zdc - ydc*zt) / (rt2*rdc)
            dedyt = dedphi * (zt*xdc - zdc*xt) / (rt2*rdc)
            dedzt = dedphi * (xt*ydc - xdc*yt) / (rt2*rdc)
            dedxu = -dedphi * (yu*zdc - ydc*zu) / (ru2*rdc)
            dedyu = -dedphi * (zu*xdc - zdc*xu) / (ru2*rdc)
            dedzu = -dedphi * (xu*ydc - xdc*yu) / (ru2*rdc)
!
!     compute first derivative components for pi-orbital angle
!
            dedxip = zdc*dedyt - ydc*dedzt
            dedyip = xdc*dedzt - zdc*dedxt
            dedzip = ydc*dedxt - xdc*dedyt
            dedxic = ydp*dedzt - zdp*dedyt + zqd*dedyu - yqd*dedzu
            dedyic = zdp*dedxt - xdp*dedzt + xqd*dedzu - zqd*dedxu
            dedzic = xdp*dedyt - ydp*dedxt + yqd*dedxu - xqd*dedyu
            dedxid = zcp*dedyt - ycp*dedzt + yqc*dedzu - zqc*dedyu
            dedyid = xcp*dedzt - zcp*dedxt + zqc*dedxu - xqc*dedzu
            dedzid = ycp*dedxt - xcp*dedyt + xqc*dedyu - yqc*dedxu
            dedxiq = zdc*dedyu - ydc*dedzu
            dedyiq = xdc*dedzu - zdc*dedxu
            dedziq = ydc*dedxu - xdc*dedyu
!
!     compute first derivative components for individual atoms
!
            dedxia = ybd*dedzip - zbd*dedyip
            dedyia = zbd*dedxip - xbd*dedzip
            dedzia = xbd*dedyip - ybd*dedxip
            dedxib = zad*dedyip - yad*dedzip
            dedyib = xad*dedzip - zad*dedxip
            dedzib = yad*dedxip - xad*dedyip
            dedxie = ygc*dedziq - zgc*dedyiq
            dedyie = zgc*dedxiq - xgc*dedziq
            dedzie = xgc*dedyiq - ygc*dedxiq
            dedxig = zec*dedyiq - yec*dedziq
            dedyig = xec*dedziq - zec*dedxiq
            dedzig = yec*dedxiq - xec*dedyiq
            dedxic = dedxic + dedxip - dedxie - dedxig
            dedyic = dedyic + dedyip - dedyie - dedyig
            dedzic = dedzic + dedzip - dedzie - dedzig
            dedxid = dedxid + dedxiq - dedxia - dedxib
            dedyid = dedyid + dedyiq - dedyia - dedyib
            dedzid = dedzid + dedziq - dedzia - dedzib
!
!     increment the total pi-orbital torsion energy and gradient
!
            ept = ept + e
            dept(1,icloc) = dept(1,icloc) + dedxic
            dept(2,icloc) = dept(2,icloc) + dedyic
            dept(3,icloc) = dept(3,icloc) + dedzic
!
            dept(1,ialoc) = dept(1,ialoc) + dedxia
            dept(2,ialoc) = dept(2,ialoc) + dedyia
            dept(3,ialoc) = dept(3,ialoc) + dedzia
!
            dept(1,ibloc) = dept(1,ibloc) + dedxib
            dept(2,ibloc) = dept(2,ibloc) + dedyib
            dept(3,ibloc) = dept(3,ibloc) + dedzib
!
            dept(1,idloc) = dept(1,idloc) + dedxid
            dept(2,idloc) = dept(2,idloc) + dedyid
            dept(3,idloc) = dept(3,idloc) + dedzid
!
            dept(1,ieloc) = dept(1,ieloc) + dedxie
            dept(2,ieloc) = dept(2,ieloc) + dedyie
            dept(3,ieloc) = dept(3,ieloc) + dedzie
!
            dept(1,igloc) = dept(1,igloc) + dedxig
            dept(2,igloc) = dept(2,igloc) + dedyig
            dept(3,igloc) = dept(3,igloc) + dedzig
!
!     increment the internal virial tensor components
!
            vxterm = dedxid + dedxia + dedxib
            vyterm = dedyid + dedyia + dedyib
            vzterm = dedzid + dedzia + dedzib
            vxx = xdc*vxterm + xcp*dedxip - xqd*dedxiq
            vyx = ydc*vxterm + ycp*dedxip - yqd*dedxiq
            vzx = zdc*vxterm + zcp*dedxip - zqd*dedxiq
            vyy = ydc*vyterm + ycp*dedyip - yqd*dedyiq
            vzy = zdc*vyterm + zcp*dedyip - zqd*dedyiq
            vzz = zdc*vzterm + zcp*dedzip - zqd*dedziq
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
      end if
   end do
   return
end
