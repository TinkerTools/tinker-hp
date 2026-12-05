!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  torque  --  convert multipole torques into atomic forces    ##
!     ##  (direct space, reciprocal space and group versions)         ##
!     ##                                                              ##
!     ##################################################################
!
!> @file torque.f90
!> @brief Conversion of single site torques into forces on the frame-defining atoms.
!
!> @brief Converts the torque on a multipole site into forces on the atoms
!> that define its local frame, and adds them to a gradient indexed by the
!> local (loc) numbering.
!>
!> Handles the Z-Only, Z-then-X, Bisector, Z-Bisect and 3-Fold frames;
!> nothing is done for the None frame or when the site or its z-axis atom
!> is not held by the process. A missing x or y frame atom is replaced by
!> the site itself. Frame vectors are imaged when use_polymer is set.
!> @param[in] i index of the multipole site
!> @param[in] trq torque on the site
!> @param[out] frcx force contribution on the x-axis defining atom
!> @param[out] frcy force contribution on the y-axis defining atom
!> @param[out] frcz force contribution on the z-axis defining atom
!> @param[in,out] de gradient to which the contributions are added,
!>                   (3,nbloc), local numbering
!> @ingroup nonbonded
subroutine torque (i,trq,frcx,frcy,frcz,de)
   use atoms
   use bound
   use deriv
   use domdec
   use mpole
   implicit none
   integer i,j
   integer ia,ib,ic,id
   integer ialoc,ibloc,icloc,idloc
   real*8 du,dv,dw,dot
   real*8 du3(3),dv3(3),dw3(3)
   real*8 usiz,vsiz,wsiz
   real*8 psiz,rsiz,ssiz
   real*8 t1siz,t2siz
   real*8 uvsiz,uwsiz,vwsiz
   real*8 ursiz,ussiz
   real*8 vssiz,wssiz
   real*8 delsiz,dphiddel
   real*8 uvcos,uwcos,vwcos
   real*8 urcos,uscos
   real*8 vscos,wscos
   real*8 rwcos,wpcos
   real*8 upcos,vpcos
   real*8 rucos,rvcos
   real*8 ut1cos,ut2cos
   real*8 uvsin,uwsin,vwsin
   real*8 ursin,ussin
   real*8 vssin,wssin
   real*8 rwsin,wpsin
   real*8 upsin,vpsin
   real*8 rusin,rvsin
   real*8 ut1sin,ut2sin
   real*8 dphidu,dphidv,dphidw
   real*8 dphidr,dphids
   real*8 trq(3),frcx(3)
   real*8 frcy(3),frcz(3)
   real*8 u(3),v(3),w(3)
   real*8 p(3),r(3),s(3)
   real*8 t1(3),t2(3)
   real*8 uv(3),uw(3),vw(3)
   real*8 ur(3),us(3)
   real*8 vs(3),ws(3)
   real*8 del(3),eps(3)
   real*8 gz(3),gx(3),gy(3)
   real*8 de(3,*)
   character*8 axetyp
!
!     zero out force components on local frame-defining atoms
!
   do j = 1, 3
      frcz(j) = 0.0d0
      frcx(j) = 0.0d0
      frcy(j) = 0.0d0
   end do
!
!     get the local frame type and the frame-defining atoms
!
   ib = ipole(i)
   if (ib.le.0) return
   ibloc = loc(ib)
   if (ibloc.le.0) return

   ia = zaxis(i)
   if (ia.le.0) return
   ialoc = loc(ia)
   if (ialoc.le.0) return
   ic = xaxis(i)
   if (ic.le.0) ic = ib
   icloc = loc(ic)
   if (icloc.le.0) icloc = ibloc
   id = yaxis(i)
   if (id.le.0) id = ib
   idloc = loc(id)
   if (idloc.le.0) idloc = ibloc
   axetyp = polaxe(i)
   if (axetyp .eq. 'None')  return
!
!     construct the three rotation axes for the local frame
!
   u(1) = x(ia) - x(ib)
   u(2) = y(ia) - y(ib)
   u(3) = z(ia) - z(ib)
   if (use_polymer) call image(u(1),u(2),u(3))
   usiz = sqrt(u(1)*u(1) + u(2)*u(2) + u(3)*u(3))
   if (axetyp .ne. 'Z-Only') then
      v(1) = x(ic) - x(ib)
      v(2) = y(ic) - y(ib)
      v(3) = z(ic) - z(ib)
      if (use_polymer) call image(v(1),v(2),v(3))
      vsiz = sqrt(v(1)*v(1) + v(2)*v(2) + v(3)*v(3))
   else
      v(1) = 1.0d0
      v(2) = 0.0d0
      v(3) = 0.0d0
      vsiz = 1.0d0
      dot = u(1) / usiz
      if (abs(dot) .gt. 0.866d0) then
         v(1) = 0.0d0
         v(2) = 1.0d0
      end if
   end if
   if (axetyp.eq.'Z-Bisect' .or. axetyp.eq.'3-Fold') then
      w(1) = x(id) - x(ib)
      w(2) = y(id) - y(ib)
      w(3) = z(id) - z(ib)
      if (use_polymer) call image(w(1),w(2),w(3))
   else
      w(1) = u(2)*v(3) - u(3)*v(2)
      w(2) = u(3)*v(1) - u(1)*v(3)
      w(3) = u(1)*v(2) - u(2)*v(1)
   end if
   wsiz = sqrt(w(1)*w(1) + w(2)*w(2) + w(3)*w(3))
   do j = 1, 3
      u(j) = u(j) / usiz
      v(j) = v(j) / vsiz
      w(j) = w(j) / wsiz
   end do
!
!     build some additional axes needed for the Z-Bisect method
!
   if (axetyp .eq. 'Z-Bisect') then
      r(1) = v(1) + w(1)
      r(2) = v(2) + w(2)
      r(3) = v(3) + w(3)
      rsiz = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
      s(1) = u(2)*r(3) - u(3)*r(2)
      s(2) = u(3)*r(1) - u(1)*r(3)
      s(3) = u(1)*r(2) - u(2)*r(1)
      ssiz = sqrt(s(1)*s(1) + s(2)*s(2) + s(3)*s(3))
      do j = 1, 3
         r(j) = r(j) / rsiz
         s(j) = s(j) / ssiz
      end do
   end if
!
!     find the perpendicular and angle for each pair of axes
!
   uv(1) = v(2)*u(3) - v(3)*u(2)
   uv(2) = v(3)*u(1) - v(1)*u(3)
   uv(3) = v(1)*u(2) - v(2)*u(1)
   uvsiz = sqrt(uv(1)*uv(1) + uv(2)*uv(2) + uv(3)*uv(3))
   uw(1) = w(2)*u(3) - w(3)*u(2)
   uw(2) = w(3)*u(1) - w(1)*u(3)
   uw(3) = w(1)*u(2) - w(2)*u(1)
   uwsiz = sqrt(uw(1)*uw(1) + uw(2)*uw(2) + uw(3)*uw(3))
   vw(1) = w(2)*v(3) - w(3)*v(2)
   vw(2) = w(3)*v(1) - w(1)*v(3)
   vw(3) = w(1)*v(2) - w(2)*v(1)
   vwsiz = sqrt(vw(1)*vw(1) + vw(2)*vw(2) + vw(3)*vw(3))
   do j = 1, 3
      uv(j) = uv(j) / uvsiz
      uw(j) = uw(j) / uwsiz
      vw(j) = vw(j) / vwsiz
   end do
   if (axetyp .eq. 'Z-Bisect') then
      ur(1) = r(2)*u(3) - r(3)*u(2)
      ur(2) = r(3)*u(1) - r(1)*u(3)
      ur(3) = r(1)*u(2) - r(2)*u(1)
      ursiz = sqrt(ur(1)*ur(1) + ur(2)*ur(2) + ur(3)*ur(3))
      us(1) = s(2)*u(3) - s(3)*u(2)
      us(2) = s(3)*u(1) - s(1)*u(3)
      us(3) = s(1)*u(2) - s(2)*u(1)
      ussiz = sqrt(us(1)*us(1) + us(2)*us(2) + us(3)*us(3))
      vs(1) = s(2)*v(3) - s(3)*v(2)
      vs(2) = s(3)*v(1) - s(1)*v(3)
      vs(3) = s(1)*v(2) - s(2)*v(1)
      vssiz = sqrt(vs(1)*vs(1) + vs(2)*vs(2) + vs(3)*vs(3))
      ws(1) = s(2)*w(3) - s(3)*w(2)
      ws(2) = s(3)*w(1) - s(1)*w(3)
      ws(3) = s(1)*w(2) - s(2)*w(1)
      wssiz = sqrt(ws(1)*ws(1) + ws(2)*ws(2) + ws(3)*ws(3))
      do j = 1, 3
         ur(j) = ur(j) / ursiz
         us(j) = us(j) / ussiz
         vs(j) = vs(j) / vssiz
         ws(j) = ws(j) / wssiz
      end do
   end if
!
!     get sine and cosine of angles between the rotation axes
!
   uvcos = u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
   uvsin = sqrt(1.0d0 - uvcos*uvcos)
   uwcos = u(1)*w(1) + u(2)*w(2) + u(3)*w(3)
   uwsin = sqrt(1.0d0 - uwcos*uwcos)
   vwcos = v(1)*w(1) + v(2)*w(2) + v(3)*w(3)
   vwsin = sqrt(1.0d0 - vwcos*vwcos)
   if (axetyp .eq. 'Z-Bisect') then
      urcos = u(1)*r(1) + u(2)*r(2) + u(3)*r(3)
      ursin = sqrt(1.0d0 - urcos*urcos)
      uscos = u(1)*s(1) + u(2)*s(2) + u(3)*s(3)
      ussin = sqrt(1.0d0 - uscos*uscos)
      vscos = v(1)*s(1) + v(2)*s(2) + v(3)*s(3)
      vssin = sqrt(1.0d0 - vscos*vscos)
      wscos = w(1)*s(1) + w(2)*s(2) + w(3)*s(3)
      wssin = sqrt(1.0d0 - wscos*wscos)
   end if
!
!     compute the projection of v and w onto the ru-plane
!
   if (axetyp .eq. 'Z-Bisect') then
      do j = 1, 3
         t1(j) = v(j) - s(j)*vscos
         t2(j) = w(j) - s(j)*wscos
      end do
      t1siz = sqrt(t1(1)*t1(1)+t1(2)*t1(2)+t1(3)*t1(3))
      t2siz = sqrt(t2(1)*t2(1)+t2(2)*t2(2)+t2(3)*t2(3))
      do j = 1, 3
         t1(j) = t1(j) / t1siz
         t2(j) = t2(j) / t2siz
      end do
      ut1cos = u(1)*t1(1) + u(2)*t1(2) + u(3)*t1(3)
      ut1sin = sqrt(1.0d0 - ut1cos*ut1cos)
      ut2cos = u(1)*t2(1) + u(2)*t2(2) + u(3)*t2(3)
      ut2sin = sqrt(1.0d0 - ut2cos*ut2cos)
   end if
!
!     negative of dot product of torque with unit vectors gives
!     result of infinitesimal rotation along these vectors
!
   dphidu = -trq(1)*u(1) - trq(2)*u(2) - trq(3)*u(3)
   dphidv = -trq(1)*v(1) - trq(2)*v(2) - trq(3)*v(3)
   dphidw = -trq(1)*w(1) - trq(2)*w(2) - trq(3)*w(3)
   if (axetyp .eq. 'Z-Bisect') then
      dphidr = -trq(1)*r(1) - trq(2)*r(2) - trq(3)*r(3)
      dphids = -trq(1)*s(1) - trq(2)*s(2) - trq(3)*s(3)
   end if
!
!     force distribution for the Z-Only local coordinate method
!
   if (axetyp .eq. 'Z-Only') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,ibloc) = de(j,ibloc) - du
         frcz(j) = frcz(j) + du
      end do
!
!     force distribution for the Z-then-X local coordinate method
!
   else if (axetyp .eq. 'Z-then-X') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin)
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Bisector local coordinate method
!
   else if (axetyp .eq. 'Bisector') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + 0.5d0*uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin) + 0.5d0*vw(j)*dphidw/vsiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Z-Bisect local coordinate method
!
   else if (axetyp .eq. 'Z-Bisect') then
      call torquezbis (u,v,w,usiz,vsiz,wsiz,trq,gz,gx,gy)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + gz(j)
         de(j,icloc) = de(j,icloc) + gx(j)
         de(j,idloc) = de(j,idloc) + gy(j)
         de(j,ibloc) = de(j,ibloc) - gz(j) - gx(j) - gy(j)
         frcz(j) = frcz(j) + gz(j)
         frcx(j) = frcx(j) + gx(j)
         frcy(j) = frcy(j) + gy(j)
      end do
!
!     force distribution for the 3-Fold local coordinate method
!
   else if (axetyp .eq. '3-Fold') then
      call torque3fold (trq,u,v,w,usiz,vsiz,wsiz,du3,dv3,dw3)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + du3(j)
         de(j,icloc) = de(j,icloc) + dv3(j)
         de(j,idloc) = de(j,idloc) + dw3(j)
         de(j,ibloc) = de(j,ibloc) - du3(j) - dv3(j) - dw3(j)
         frcz(j) = frcz(j) + du3(j)
         frcx(j) = frcx(j) + dv3(j)
         frcy(j) = frcy(j) + dw3(j)
      end do
   end if
   return
end
!
!> @brief Converts the torque on a multipole site into forces on the atoms
!> that define its local frame, reciprocal space version.
!>
!> Same as torque, with the gradient indexed by the reciprocal space
!> numbering (locrec, up to nlocrec2); frame atoms outside this range are
!> replaced by the site itself, and nothing is done if the site or its
!> z-axis atom is outside it.
!> @param[in] i index of the multipole site
!> @param[in] trq torque on the site
!> @param[out] frcx force contribution on the x-axis defining atom
!> @param[out] frcy force contribution on the y-axis defining atom
!> @param[out] frcz force contribution on the z-axis defining atom
!> @param[in,out] de gradient to which the contributions are added,
!>                   reciprocal space numbering
!> @param[out] vtrq virial of these contributions, symmetrized: the sum over
!>                  the atoms that receive them of (r_k - r_site) dE/dr_k
!>                  (no contribution for those put on the site itself)
!> @ingroup nonbonded
subroutine torque_rec (i,trq,frcx,frcy,frcz,de,vtrq)
   use atoms
   use bound
   use deriv
   use domdec
   use mpole
   implicit none
   integer i,j,k
   integer ia,ib,ic,id
   integer ialoc,ibloc,icloc,idloc
   real*8 du,dv,dw,dot
   real*8 du3(3),dv3(3),dw3(3)
   real*8 usiz,vsiz,wsiz
   real*8 psiz,rsiz,ssiz
   real*8 t1siz,t2siz
   real*8 uvsiz,uwsiz,vwsiz
   real*8 ursiz,ussiz
   real*8 vssiz,wssiz
   real*8 delsiz,dphiddel
   real*8 uvcos,uwcos,vwcos
   real*8 urcos,uscos
   real*8 vscos,wscos
   real*8 rwcos,wpcos
   real*8 upcos,vpcos
   real*8 rucos,rvcos
   real*8 ut1cos,ut2cos
   real*8 uvsin,uwsin,vwsin
   real*8 ursin,ussin
   real*8 vssin,wssin
   real*8 rwsin,wpsin
   real*8 upsin,vpsin
   real*8 rusin,rvsin
   real*8 ut1sin,ut2sin
   real*8 dphidu,dphidv,dphidw
   real*8 dphidr,dphids
   real*8 trq(3),frcx(3)
   real*8 frcy(3),frcz(3)
   real*8 u(3),v(3),w(3)
   real*8 p(3),r(3),s(3)
   real*8 t1(3),t2(3)
   real*8 uv(3),uw(3),vw(3)
   real*8 ur(3),us(3)
   real*8 vs(3),ws(3)
   real*8 del(3),eps(3)
   real*8 gz(3),gx(3),gy(3)
   real*8 de(3,*)
   real*8 vtrq(3,3),lever(3,3)
   character*8 axetyp
!
!
!     zero out force components on local frame-defining atoms
!
   do j = 1, 3
      frcz(j) = 0.0d0
      frcx(j) = 0.0d0
      frcy(j) = 0.0d0
   end do
   vtrq = 0.0d0
!
!     get the local frame type and the frame-defining atoms
!
   ib = ipole(i)
   if (ib.le.0) return
   ibloc = locrec(ib)
   if (ibloc.le.0) return
   if (ibloc.gt.nlocrec2) return

   ia = zaxis(i)
   if (ia.le.0) return
   ialoc = locrec(ia)
   if (ialoc.le.0) return
   if (ialoc.gt.nlocrec2) return

   ic = xaxis(i)
   if (ic.le.0) ic = ib
   icloc = locrec(ic)
   if (icloc.le.0) icloc = ibloc
   if (icloc.gt.nlocrec2) icloc = ibloc

   id = yaxis(i)
   if (id.le.0) id = ib
   idloc = locrec(id)
   if (idloc.le.0) idloc = ibloc
   if (idloc.gt.nlocrec2) idloc = ibloc

   axetyp = polaxe(i)
   if (axetyp .eq. 'None')  return
!
!     construct the three rotation axes for the local frame
!
   u(1) = x(ia) - x(ib)
   u(2) = y(ia) - y(ib)
   u(3) = z(ia) - z(ib)
   if (use_polymer) call image(u(1),u(2),u(3))
   usiz = sqrt(u(1)*u(1) + u(2)*u(2) + u(3)*u(3))
   if (axetyp .ne. 'Z-Only') then
      v(1) = x(ic) - x(ib)
      v(2) = y(ic) - y(ib)
      v(3) = z(ic) - z(ib)
      if (use_polymer) call image(v(1),v(2),v(3))
      vsiz = sqrt(v(1)*v(1) + v(2)*v(2) + v(3)*v(3))
   else
      v(1) = 1.0d0
      v(2) = 0.0d0
      v(3) = 0.0d0
      vsiz = 1.0d0
      dot = u(1) / usiz
      if (abs(dot) .gt. 0.866d0) then
         v(1) = 0.0d0
         v(2) = 1.0d0
      end if
   end if
   if (axetyp.eq.'Z-Bisect' .or. axetyp.eq.'3-Fold') then
      w(1) = x(id) - x(ib)
      w(2) = y(id) - y(ib)
      w(3) = z(id) - z(ib)
      if (use_polymer) call image(w(1),w(2),w(3))
   else
      w(1) = u(2)*v(3) - u(3)*v(2)
      w(2) = u(3)*v(1) - u(1)*v(3)
      w(3) = u(1)*v(2) - u(2)*v(1)
   end if
   wsiz = sqrt(w(1)*w(1) + w(2)*w(2) + w(3)*w(3))
   do j = 1, 3
      u(j) = u(j) / usiz
      v(j) = v(j) / vsiz
      w(j) = w(j) / wsiz
   end do
!
!     build some additional axes needed for the Z-Bisect method
!
   if (axetyp .eq. 'Z-Bisect') then
      r(1) = v(1) + w(1)
      r(2) = v(2) + w(2)
      r(3) = v(3) + w(3)
      rsiz = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
      s(1) = u(2)*r(3) - u(3)*r(2)
      s(2) = u(3)*r(1) - u(1)*r(3)
      s(3) = u(1)*r(2) - u(2)*r(1)
      ssiz = sqrt(s(1)*s(1) + s(2)*s(2) + s(3)*s(3))
      do j = 1, 3
         r(j) = r(j) / rsiz
         s(j) = s(j) / ssiz
      end do
   end if
!
!     find the perpendicular and angle for each pair of axes
!
   uv(1) = v(2)*u(3) - v(3)*u(2)
   uv(2) = v(3)*u(1) - v(1)*u(3)
   uv(3) = v(1)*u(2) - v(2)*u(1)
   uvsiz = sqrt(uv(1)*uv(1) + uv(2)*uv(2) + uv(3)*uv(3))
   uw(1) = w(2)*u(3) - w(3)*u(2)
   uw(2) = w(3)*u(1) - w(1)*u(3)
   uw(3) = w(1)*u(2) - w(2)*u(1)
   uwsiz = sqrt(uw(1)*uw(1) + uw(2)*uw(2) + uw(3)*uw(3))
   vw(1) = w(2)*v(3) - w(3)*v(2)
   vw(2) = w(3)*v(1) - w(1)*v(3)
   vw(3) = w(1)*v(2) - w(2)*v(1)
   vwsiz = sqrt(vw(1)*vw(1) + vw(2)*vw(2) + vw(3)*vw(3))
   do j = 1, 3
      uv(j) = uv(j) / uvsiz
      uw(j) = uw(j) / uwsiz
      vw(j) = vw(j) / vwsiz
   end do
   if (axetyp .eq. 'Z-Bisect') then
      ur(1) = r(2)*u(3) - r(3)*u(2)
      ur(2) = r(3)*u(1) - r(1)*u(3)
      ur(3) = r(1)*u(2) - r(2)*u(1)
      ursiz = sqrt(ur(1)*ur(1) + ur(2)*ur(2) + ur(3)*ur(3))
      us(1) = s(2)*u(3) - s(3)*u(2)
      us(2) = s(3)*u(1) - s(1)*u(3)
      us(3) = s(1)*u(2) - s(2)*u(1)
      ussiz = sqrt(us(1)*us(1) + us(2)*us(2) + us(3)*us(3))
      vs(1) = s(2)*v(3) - s(3)*v(2)
      vs(2) = s(3)*v(1) - s(1)*v(3)
      vs(3) = s(1)*v(2) - s(2)*v(1)
      vssiz = sqrt(vs(1)*vs(1) + vs(2)*vs(2) + vs(3)*vs(3))
      ws(1) = s(2)*w(3) - s(3)*w(2)
      ws(2) = s(3)*w(1) - s(1)*w(3)
      ws(3) = s(1)*w(2) - s(2)*w(1)
      wssiz = sqrt(ws(1)*ws(1) + ws(2)*ws(2) + ws(3)*ws(3))
      do j = 1, 3
         ur(j) = ur(j) / ursiz
         us(j) = us(j) / ussiz
         vs(j) = vs(j) / vssiz
         ws(j) = ws(j) / wssiz
      end do
   end if
!
!     get sine and cosine of angles between the rotation axes
!
   uvcos = u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
   uvsin = sqrt(1.0d0 - uvcos*uvcos)
   uwcos = u(1)*w(1) + u(2)*w(2) + u(3)*w(3)
   uwsin = sqrt(1.0d0 - uwcos*uwcos)
   vwcos = v(1)*w(1) + v(2)*w(2) + v(3)*w(3)
   vwsin = sqrt(1.0d0 - vwcos*vwcos)
   if (axetyp .eq. 'Z-Bisect') then
      urcos = u(1)*r(1) + u(2)*r(2) + u(3)*r(3)
      ursin = sqrt(1.0d0 - urcos*urcos)
      uscos = u(1)*s(1) + u(2)*s(2) + u(3)*s(3)
      ussin = sqrt(1.0d0 - uscos*uscos)
      vscos = v(1)*s(1) + v(2)*s(2) + v(3)*s(3)
      vssin = sqrt(1.0d0 - vscos*vscos)
      wscos = w(1)*s(1) + w(2)*s(2) + w(3)*s(3)
      wssin = sqrt(1.0d0 - wscos*wscos)
   end if
!
!     compute the projection of v and w onto the ru-plane
!
   if (axetyp .eq. 'Z-Bisect') then
      do j = 1, 3
         t1(j) = v(j) - s(j)*vscos
         t2(j) = w(j) - s(j)*wscos
      end do
      t1siz = sqrt(t1(1)*t1(1)+t1(2)*t1(2)+t1(3)*t1(3))
      t2siz = sqrt(t2(1)*t2(1)+t2(2)*t2(2)+t2(3)*t2(3))
      do j = 1, 3
         t1(j) = t1(j) / t1siz
         t2(j) = t2(j) / t2siz
      end do
      ut1cos = u(1)*t1(1) + u(2)*t1(2) + u(3)*t1(3)
      ut1sin = sqrt(1.0d0 - ut1cos*ut1cos)
      ut2cos = u(1)*t2(1) + u(2)*t2(2) + u(3)*t2(3)
      ut2sin = sqrt(1.0d0 - ut2cos*ut2cos)
   end if
!
!     negative of dot product of torque with unit vectors gives
!     result of infinitesimal rotation along these vectors
!
   dphidu = -trq(1)*u(1) - trq(2)*u(2) - trq(3)*u(3)
   dphidv = -trq(1)*v(1) - trq(2)*v(2) - trq(3)*v(3)
   dphidw = -trq(1)*w(1) - trq(2)*w(2) - trq(3)*w(3)
   if (axetyp .eq. 'Z-Bisect') then
      dphidr = -trq(1)*r(1) - trq(2)*r(2) - trq(3)*r(3)
      dphids = -trq(1)*s(1) - trq(2)*s(2) - trq(3)*s(3)
   end if
!
!     force distribution for the Z-Only local coordinate method
!
   if (axetyp .eq. 'Z-Only') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,ibloc) = de(j,ibloc) - du
         frcz(j) = frcz(j) + du
      end do
!
!     force distribution for the Z-then-X local coordinate method
!
   else if (axetyp .eq. 'Z-then-X') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin)
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Bisector local coordinate method
!
   else if (axetyp .eq. 'Bisector') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + 0.5d0*uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin) + 0.5d0*vw(j)*dphidw/vsiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Z-Bisect local coordinate method
!
   else if (axetyp .eq. 'Z-Bisect') then
      call torquezbis (u,v,w,usiz,vsiz,wsiz,trq,gz,gx,gy)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + gz(j)
         de(j,icloc) = de(j,icloc) + gx(j)
         de(j,idloc) = de(j,idloc) + gy(j)
         de(j,ibloc) = de(j,ibloc) - gz(j) - gx(j) - gy(j)
         frcz(j) = frcz(j) + gz(j)
         frcx(j) = frcx(j) + gx(j)
         frcy(j) = frcy(j) + gy(j)
      end do
!
!     force distribution for the 3-Fold local coordinate method
!
   else if (axetyp .eq. '3-Fold') then
      call torque3fold (trq,u,v,w,usiz,vsiz,wsiz,du3,dv3,dw3)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + du3(j)
         de(j,icloc) = de(j,icloc) + dv3(j)
         de(j,idloc) = de(j,idloc) + dw3(j)
         de(j,ibloc) = de(j,ibloc) - du3(j) - dv3(j) - dw3(j)
         frcz(j) = frcz(j) + du3(j)
         frcx(j) = frcx(j) + dv3(j)
         frcy(j) = frcy(j) + dw3(j)
      end do
   end if
!
!     virial of the contributions, from the atoms that received them
!
   lever = 0.0d0
   lever(1,1) = x(ia) - x(ib)
   lever(2,1) = y(ia) - y(ib)
   lever(3,1) = z(ia) - z(ib)
   if (icloc .ne. ibloc) then
      lever(1,2) = x(ic) - x(ib)
      lever(2,2) = y(ic) - y(ib)
      lever(3,2) = z(ic) - z(ib)
   end if
   if (idloc .ne. ibloc) then
      lever(1,3) = x(id) - x(ib)
      lever(2,3) = y(id) - y(ib)
      lever(3,3) = z(id) - z(ib)
   end if
   if (use_polymer) then
      do k = 1, 3
         call image(lever(1,k),lever(2,k),lever(3,k))
      end do
   end if
   do k = 1, 3
      do j = 1, 3
         vtrq(j,k) = 0.5d0*(lever(j,1)*frcz(k) + lever(k,1)*frcz(j)&
         &+ lever(j,2)*frcx(k) + lever(k,2)*frcx(j)&
         &+ lever(j,3)*frcy(k) + lever(k,3)*frcy(j))
      end do
   end do
   return
end

!> @brief Converts the torque on a multipole site into forces on the atoms
!> that define its local frame, group version.
!>
!> Same as torque, with the gradient indexed by the local group numbering
!> (locgroup(loclocgroup(atom))), natgroup atoms.
!> @param[in] i index of the multipole site
!> @param[in] trq torque on the site
!> @param[out] frcx force contribution on the x-axis defining atom
!> @param[out] frcy force contribution on the y-axis defining atom
!> @param[out] frcz force contribution on the z-axis defining atom
!> @param[in,out] de gradient to which the contributions are added,
!>                   (3,natgroup), group numbering
!> @ingroup nonbonded
subroutine torque_group(i,trq,frcx,frcy,frcz,de)
   use atoms
   use bound
   use deriv
   use domdec
   use group
   use mpole
   implicit none
   integer i,j
   integer ia,ib,ic,id
   integer ialoc,ibloc,icloc,idloc
   real*8 du,dv,dw,dot
   real*8 du3(3),dv3(3),dw3(3)
   real*8 usiz,vsiz,wsiz
   real*8 psiz,rsiz,ssiz
   real*8 t1siz,t2siz
   real*8 uvsiz,uwsiz,vwsiz
   real*8 ursiz,ussiz
   real*8 vssiz,wssiz
   real*8 delsiz,dphiddel
   real*8 uvcos,uwcos,vwcos
   real*8 urcos,uscos
   real*8 vscos,wscos
   real*8 rwcos,wpcos
   real*8 upcos,vpcos
   real*8 rucos,rvcos
   real*8 ut1cos,ut2cos
   real*8 uvsin,uwsin,vwsin
   real*8 ursin,ussin
   real*8 vssin,wssin
   real*8 rwsin,wpsin
   real*8 upsin,vpsin
   real*8 rusin,rvsin
   real*8 ut1sin,ut2sin
   real*8 dphidu,dphidv,dphidw
   real*8 dphidr,dphids
   real*8 trq(3),frcx(3)
   real*8 frcy(3),frcz(3)
   real*8 u(3),v(3),w(3)
   real*8 p(3),r(3),s(3)
   real*8 t1(3),t2(3)
   real*8 uv(3),uw(3),vw(3)
   real*8 ur(3),us(3)
   real*8 vs(3),ws(3)
   real*8 del(3),eps(3)
   real*8 gz(3),gx(3),gy(3)
   real*8 de(3,natgroup)
   character*8 axetyp
!
!
!     zero out force components on local frame-defining atoms
!
   do j = 1, 3
      frcz(j) = 0.0d0
      frcx(j) = 0.0d0
      frcy(j) = 0.0d0
   end do
!
!     get the local frame type and the frame-defining atoms
!
   ib = ipole(i)
   if (ib.le.0) return
   ibloc = locgroup(loclocgroup(ib))
!
!     go from atom to local group frame
!
   ia = zaxis(i)
   if (ia.le.0) return
   ialoc = locgroup(loclocgroup(ia))
   if (ialoc.le.0) return
   ic = xaxis(i)
   if (ic.le.0) ic = ib
   icloc = locgroup(loclocgroup(ic))
   if (icloc.le.0) icloc = ibloc
   id = yaxis(i)
   if (id.le.0) id = ib
   idloc = locgroup(loclocgroup(id))
   if (idloc.le.0) idloc = ibloc
   axetyp = polaxe(i)
   if (axetyp .eq. 'None')  return
!
!     construct the three rotation axes for the local frame
!
   u(1) = x(ia) - x(ib)
   u(2) = y(ia) - y(ib)
   u(3) = z(ia) - z(ib)
   if (use_polymer) call image(u(1),u(2),u(3))
   usiz = sqrt(u(1)*u(1) + u(2)*u(2) + u(3)*u(3))
   if (axetyp .ne. 'Z-Only') then
      v(1) = x(ic) - x(ib)
      v(2) = y(ic) - y(ib)
      v(3) = z(ic) - z(ib)
      if (use_polymer) call image(v(1),v(2),v(3))
      vsiz = sqrt(v(1)*v(1) + v(2)*v(2) + v(3)*v(3))
   else
      v(1) = 1.0d0
      v(2) = 0.0d0
      v(3) = 0.0d0
      vsiz = 1.0d0
      dot = u(1) / usiz
      if (abs(dot) .gt. 0.866d0) then
         v(1) = 0.0d0
         v(2) = 1.0d0
      end if
   end if
   if (axetyp.eq.'Z-Bisect' .or. axetyp.eq.'3-Fold') then
      w(1) = x(id) - x(ib)
      w(2) = y(id) - y(ib)
      w(3) = z(id) - z(ib)
      if (use_polymer) call image(w(1),w(2),w(3))
   else
      w(1) = u(2)*v(3) - u(3)*v(2)
      w(2) = u(3)*v(1) - u(1)*v(3)
      w(3) = u(1)*v(2) - u(2)*v(1)
   end if
   wsiz = sqrt(w(1)*w(1) + w(2)*w(2) + w(3)*w(3))
   do j = 1, 3
      u(j) = u(j) / usiz
      v(j) = v(j) / vsiz
      w(j) = w(j) / wsiz
   end do
!
!     build some additional axes needed for the Z-Bisect method
!
   if (axetyp .eq. 'Z-Bisect') then
      r(1) = v(1) + w(1)
      r(2) = v(2) + w(2)
      r(3) = v(3) + w(3)
      rsiz = sqrt(r(1)*r(1) + r(2)*r(2) + r(3)*r(3))
      s(1) = u(2)*r(3) - u(3)*r(2)
      s(2) = u(3)*r(1) - u(1)*r(3)
      s(3) = u(1)*r(2) - u(2)*r(1)
      ssiz = sqrt(s(1)*s(1) + s(2)*s(2) + s(3)*s(3))
      do j = 1, 3
         r(j) = r(j) / rsiz
         s(j) = s(j) / ssiz
      end do
   end if
!
!     find the perpendicular and angle for each pair of axes
!
   uv(1) = v(2)*u(3) - v(3)*u(2)
   uv(2) = v(3)*u(1) - v(1)*u(3)
   uv(3) = v(1)*u(2) - v(2)*u(1)
   uvsiz = sqrt(uv(1)*uv(1) + uv(2)*uv(2) + uv(3)*uv(3))
   uw(1) = w(2)*u(3) - w(3)*u(2)
   uw(2) = w(3)*u(1) - w(1)*u(3)
   uw(3) = w(1)*u(2) - w(2)*u(1)
   uwsiz = sqrt(uw(1)*uw(1) + uw(2)*uw(2) + uw(3)*uw(3))
   vw(1) = w(2)*v(3) - w(3)*v(2)
   vw(2) = w(3)*v(1) - w(1)*v(3)
   vw(3) = w(1)*v(2) - w(2)*v(1)
   vwsiz = sqrt(vw(1)*vw(1) + vw(2)*vw(2) + vw(3)*vw(3))
   do j = 1, 3
      uv(j) = uv(j) / uvsiz
      uw(j) = uw(j) / uwsiz
      vw(j) = vw(j) / vwsiz
   end do
   if (axetyp .eq. 'Z-Bisect') then
      ur(1) = r(2)*u(3) - r(3)*u(2)
      ur(2) = r(3)*u(1) - r(1)*u(3)
      ur(3) = r(1)*u(2) - r(2)*u(1)
      ursiz = sqrt(ur(1)*ur(1) + ur(2)*ur(2) + ur(3)*ur(3))
      us(1) = s(2)*u(3) - s(3)*u(2)
      us(2) = s(3)*u(1) - s(1)*u(3)
      us(3) = s(1)*u(2) - s(2)*u(1)
      ussiz = sqrt(us(1)*us(1) + us(2)*us(2) + us(3)*us(3))
      vs(1) = s(2)*v(3) - s(3)*v(2)
      vs(2) = s(3)*v(1) - s(1)*v(3)
      vs(3) = s(1)*v(2) - s(2)*v(1)
      vssiz = sqrt(vs(1)*vs(1) + vs(2)*vs(2) + vs(3)*vs(3))
      ws(1) = s(2)*w(3) - s(3)*w(2)
      ws(2) = s(3)*w(1) - s(1)*w(3)
      ws(3) = s(1)*w(2) - s(2)*w(1)
      wssiz = sqrt(ws(1)*ws(1) + ws(2)*ws(2) + ws(3)*ws(3))
      do j = 1, 3
         ur(j) = ur(j) / ursiz
         us(j) = us(j) / ussiz
         vs(j) = vs(j) / vssiz
         ws(j) = ws(j) / wssiz
      end do
   end if
!
!     get sine and cosine of angles between the rotation axes
!
   uvcos = u(1)*v(1) + u(2)*v(2) + u(3)*v(3)
   uvsin = sqrt(1.0d0 - uvcos*uvcos)
   uwcos = u(1)*w(1) + u(2)*w(2) + u(3)*w(3)
   uwsin = sqrt(1.0d0 - uwcos*uwcos)
   vwcos = v(1)*w(1) + v(2)*w(2) + v(3)*w(3)
   vwsin = sqrt(1.0d0 - vwcos*vwcos)
   if (axetyp .eq. 'Z-Bisect') then
      urcos = u(1)*r(1) + u(2)*r(2) + u(3)*r(3)
      ursin = sqrt(1.0d0 - urcos*urcos)
      uscos = u(1)*s(1) + u(2)*s(2) + u(3)*s(3)
      ussin = sqrt(1.0d0 - uscos*uscos)
      vscos = v(1)*s(1) + v(2)*s(2) + v(3)*s(3)
      vssin = sqrt(1.0d0 - vscos*vscos)
      wscos = w(1)*s(1) + w(2)*s(2) + w(3)*s(3)
      wssin = sqrt(1.0d0 - wscos*wscos)
   end if
!
!     compute the projection of v and w onto the ru-plane
!
   if (axetyp .eq. 'Z-Bisect') then
      do j = 1, 3
         t1(j) = v(j) - s(j)*vscos
         t2(j) = w(j) - s(j)*wscos
      end do
      t1siz = sqrt(t1(1)*t1(1)+t1(2)*t1(2)+t1(3)*t1(3))
      t2siz = sqrt(t2(1)*t2(1)+t2(2)*t2(2)+t2(3)*t2(3))
      do j = 1, 3
         t1(j) = t1(j) / t1siz
         t2(j) = t2(j) / t2siz
      end do
      ut1cos = u(1)*t1(1) + u(2)*t1(2) + u(3)*t1(3)
      ut1sin = sqrt(1.0d0 - ut1cos*ut1cos)
      ut2cos = u(1)*t2(1) + u(2)*t2(2) + u(3)*t2(3)
      ut2sin = sqrt(1.0d0 - ut2cos*ut2cos)
   end if
!
!     negative of dot product of torque with unit vectors gives
!     result of infinitesimal rotation along these vectors
!
   dphidu = -trq(1)*u(1) - trq(2)*u(2) - trq(3)*u(3)
   dphidv = -trq(1)*v(1) - trq(2)*v(2) - trq(3)*v(3)
   dphidw = -trq(1)*w(1) - trq(2)*w(2) - trq(3)*w(3)
   if (axetyp .eq. 'Z-Bisect') then
      dphidr = -trq(1)*r(1) - trq(2)*r(2) - trq(3)*r(3)
      dphids = -trq(1)*s(1) - trq(2)*s(2) - trq(3)*s(3)
   end if
!
!     force distribution for the Z-Only local coordinate method
!
   if (axetyp .eq. 'Z-Only') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,ibloc) = de(j,ibloc) - du
         frcz(j) = frcz(j) + du
      end do
!
!     force distribution for the Z-then-X local coordinate method
!
   else if (axetyp .eq. 'Z-then-X') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin)
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Bisector local coordinate method
!
   else if (axetyp .eq. 'Bisector') then
      do j = 1, 3
         du = uv(j)*dphidv/(usiz*uvsin) + 0.5d0*uw(j)*dphidw/usiz
         dv = -uv(j)*dphidu/(vsiz*uvsin) + 0.5d0*vw(j)*dphidw/vsiz
         de(j,ialoc) = de(j,ialoc) + du
         de(j,icloc) = de(j,icloc) + dv
         de(j,ibloc) = de(j,ibloc) - du - dv
         frcz(j) = frcz(j) + du
         frcx(j) = frcx(j) + dv
      end do
!
!     force distribution for the Z-Bisect local coordinate method
!
   else if (axetyp .eq. 'Z-Bisect') then
      call torquezbis (u,v,w,usiz,vsiz,wsiz,trq,gz,gx,gy)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + gz(j)
         de(j,icloc) = de(j,icloc) + gx(j)
         de(j,idloc) = de(j,idloc) + gy(j)
         de(j,ibloc) = de(j,ibloc) - gz(j) - gx(j) - gy(j)
         frcz(j) = frcz(j) + gz(j)
         frcx(j) = frcx(j) + gx(j)
         frcy(j) = frcy(j) + gy(j)
      end do
!
!     force distribution for the 3-Fold local coordinate method
!
   else if (axetyp .eq. '3-Fold') then
      call torque3fold (trq,u,v,w,usiz,vsiz,wsiz,du3,dv3,dw3)
      do j = 1, 3
         de(j,ialoc) = de(j,ialoc) + du3(j)
         de(j,icloc) = de(j,icloc) + dv3(j)
         de(j,idloc) = de(j,idloc) + dw3(j)
         de(j,ibloc) = de(j,ibloc) - du3(j) - dv3(j) - dw3(j)
         frcz(j) = frcz(j) + du3(j)
         frcx(j) = frcx(j) + dv3(j)
         frcy(j) = frcy(j) + dw3(j)
      end do
   end if
   return
end
!
!> @brief Gradient on the frame-defining atoms of a Z-Bisect multipole site
!> from the torque on the site.
!>
!> The z axis is along the unit vector u to the z-axis atom, the x axis
!> along the bisector of the unit vectors v and w to the x- and y-axis
!> atoms, made orthogonal to z. For a rotation dw of the frame,
!> dw = z x dz + (y.dx) z and dE = -trq.dw, so dE = -(trq x z).dz
!> - (trq.z) y.dx, differentiated through u, v and w.
!> @param[in] u unit vector from the site to the z-axis atom
!> @param[in] v unit vector from the site to the x-axis atom
!> @param[in] w unit vector from the site to the y-axis atom
!> @param[in] usiz distance to the z-axis atom (Angstrom)
!> @param[in] vsiz distance to the x-axis atom (Angstrom)
!> @param[in] wsiz distance to the y-axis atom (Angstrom)
!> @param[in] trq torque on the site
!> @param[out] gz gradient on the z-axis atom
!> @param[out] gx gradient on the x-axis atom
!> @param[out] gy gradient on the y-axis atom
!> @ingroup nonbonded
subroutine torquezbis (u,v,w,usiz,vsiz,wsiz,trq,gz,gx,gy)
   implicit none
   real*8 u(3),v(3),w(3),usiz,vsiz,wsiz,trq(3)
   real*8 gz(3),gx(3),gy(3)
   real*8 q(3),rh(3),t(3),xh(3),yh(3),g1(3),h(3)
   real*8 qsiz,tsiz,rz,kap
!
   q = v + w
   qsiz = sqrt(sum(q*q))
   rh = q / qsiz
   rz = sum(rh*u)
   t = rh - rz*u
   tsiz = sqrt(sum(t*t))
   xh = t / tsiz
   yh(1) = u(2)*xh(3) - u(3)*xh(2)
   yh(2) = u(3)*xh(1) - u(1)*xh(3)
   yh(3) = u(1)*xh(2) - u(2)*xh(1)
   g1(1) = trq(2)*u(3) - trq(3)*u(2)
   g1(2) = trq(3)*u(1) - trq(1)*u(3)
   g1(3) = trq(1)*u(2) - trq(2)*u(1)
   kap = sum(trq*u) / tsiz
   g1 = g1 - kap*rz*yh
   gz = -(g1 - u*sum(u*g1)) / usiz
   h = (yh - rh*sum(rh*yh)) / qsiz
   gx = -kap * (h - v*sum(v*h)) / vsiz
   gy = -kap * (h - w*sum(w*h)) / wsiz
end subroutine torquezbis
!
!> @brief Gradient on the frame-defining atoms of a 3-Fold multipole site
!> from the torque on the site.
!>
!> The frame is the one of rotmat: z along p = u + v + w (the unit vectors
!> from the site to its three frame atoms), x along the component of the
!> vector to the x-axis atom orthogonal to z, y = z x x. A rotation dw of the
!> frame changes the energy by -trq.dw, with dw = z x dz + (y.dx) z, so the
!> force on a frame atom a is (dz/da)^T (trq x z) + (trq.z) (dx/da)^T y.
!> The gradient on the site itself is minus the sum of the three.
!> @param[in] trq torque on the site
!> @param[in] u unit vector from the site to the z-axis atom
!> @param[in] v unit vector from the site to the x-axis atom
!> @param[in] w unit vector from the site to the y-axis atom
!> @param[in] usiz distance to the z-axis atom (Angstrom)
!> @param[in] vsiz distance to the x-axis atom (Angstrom)
!> @param[in] wsiz distance to the y-axis atom (Angstrom)
!> @param[out] du gradient on the z-axis atom
!> @param[out] dv gradient on the x-axis atom
!> @param[out] dw gradient on the y-axis atom
!> @ingroup nonbonded
subroutine torque3fold (trq,u,v,w,usiz,vsiz,wsiz,du,dv,dw)
   implicit none
   integer j
   real*8 trq(3),u(3),v(3),w(3)
   real*8 usiz,vsiz,wsiz
   real*8 du(3),dv(3),dw(3)
   real*8 ez(3),ex(3),ey(3),t(3)
   real*8 psiz,vz,nsiz,tz,c
!
!     the local frame
!
   do j = 1, 3
      ez(j) = u(j) + v(j) + w(j)
   end do
   psiz = sqrt(ez(1)**2 + ez(2)**2 + ez(3)**2)
   ez = ez / psiz
   vz = vsiz * (v(1)*ez(1) + v(2)*ez(2) + v(3)*ez(3))
   do j = 1, 3
      ex(j) = vsiz*v(j) - vz*ez(j)
   end do
   nsiz = sqrt(ex(1)**2 + ex(2)**2 + ex(3)**2)
   ex = ex / nsiz
   ey(1) = ez(2)*ex(3) - ez(3)*ex(2)
   ey(2) = ez(3)*ex(1) - ez(1)*ex(3)
   ey(3) = ez(1)*ex(2) - ez(2)*ex(1)
!
!     t = trq x z for the motion of z, trq.z for the rotation around z
!
   t(1) = trq(2)*ez(3) - trq(3)*ez(2)
   t(2) = trq(3)*ez(1) - trq(1)*ez(3)
   t(3) = trq(1)*ez(2) - trq(2)*ez(1)
   tz = trq(1)*ez(1) + trq(2)*ez(2) + trq(3)*ez(3)
!
!     forces with y = t - tz (v.z)/|n| y, plus tz y/|n| on the x-axis atom
!
   do j = 1, 3
      ey(j) = t(j) - tz*vz/nsiz*ey(j)
   end do
   c = u(1)*ey(1) + u(2)*ey(2) + u(3)*ey(3)
   do j = 1, 3
      du(j) = -(ey(j) - c*u(j)) / (usiz*psiz)
   end do
   c = w(1)*ey(1) + w(2)*ey(2) + w(3)*ey(3)
   do j = 1, 3
      dw(j) = -(ey(j) - c*w(j)) / (wsiz*psiz)
   end do
   c = v(1)*ey(1) + v(2)*ey(2) + v(3)*ey(3)
   do j = 1, 3
      dv(j) = -(ey(j) - c*v(j)) / (vsiz*psiz)
   end do
!
!     the rotation around z through the x-axis atom (y = z x x)
!
   ey(1) = ez(2)*ex(3) - ez(3)*ex(2)
   ey(2) = ez(3)*ex(1) - ez(1)*ex(3)
   ey(3) = ez(1)*ex(2) - ez(2)*ex(1)
   do j = 1, 3
      dv(j) = dv(j) - tz*ey(j)/nsiz
   end do
   return
end
