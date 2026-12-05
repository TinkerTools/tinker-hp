!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine image  --  compute the minimum image distance   ##
!     ##                                                             ##
!     #################################################################
!
!
!     also contains imagefrac (minimum image in fractional coordinates)
!     and the conversions ctfvec and ftcvec between Cartesian and
!     fractional coordinates
!
!> @file image.f90
!> @brief Minimum image convention and Cartesian/fractional conversions.
!
!> @brief Converts the components of the pairwise distance between two
!> points in a periodic box to the components of the minimum image
!> distance.
!>
!> Orthogonal, monoclinic and triclinic lattices are folded with the cell
!> lengths (xcell, ycell, zcell) in fractional coordinates; for the
!> truncated octahedron the orthogonal box equations are used, then
!> extra tests remove the corner pieces.
!> @param[in,out] xr x component of the distance vector (Angstrom)
!> @param[in,out] yr y component of the distance vector (Angstrom)
!> @param[in,out] zr z component of the distance vector (Angstrom)
!> @ingroup utils
subroutine image (xr,yr,zr)
   use sizes
   use boxes
   use cell
   implicit none
   real*8 xr,yr,zr,cel
!
!
!     for orthogonal lattice, find the desired image directly
!
   if (orthogonal) then
      if (abs(xr) .gt. xcell2) then
         cel      = sign(xcell,xr)
         xr = xr - cel*floor(abs(xr)/xcell)
         if ((abs(xr)) .gt. xcell2)&
         &xr = xr-sign(xcell,xr)
      end if
      if (abs(yr) .gt. ycell2) then
         cel      = sign(ycell,yr)
         yr = yr - cel*floor(abs(yr)/ycell)
         if ((abs(yr)) .gt. ycell2)&
         &yr = yr-sign(ycell,yr)
      end if
      if (abs(zr) .gt. zcell2) then
         cel      = sign(zcell,zr)
         zr = zr - cel*floor(abs(zr)/zcell)
         if ((abs(zr)) .gt. zcell2)&
         &zr = zr-sign(zcell,zr)
      end if
!
   else if (monoclinic) then
      zr = zr / beta_sin
      xr = xr - zr*beta_cos
      if (abs(xr) .gt. xcell2) then
         cel      = sign(xcell,xr)
         xr = xr - cel*floor(abs(xr)/xcell)
         if ((abs(xr)) .gt. xcell2)&
         &xr = xr-sign(xcell,xr)
      end if
      if (abs(yr) .gt. ycell2) then
         cel      = sign(ycell,yr)
         yr = yr - cel*floor(abs(yr)/ycell)
         if ((abs(yr)) .gt. ycell2)&
         &yr = yr-sign(ycell,yr)
      end if
      if (abs(zr) .gt. zcell2) then
         cel      = sign(zcell,zr)
         zr = zr - cel*floor(abs(zr)/zcell)
         if ((abs(zr)) .gt. zcell2)&
         &zr = zr-sign(zcell,zr)
      end if
!      
!      do while (abs(xr) .gt. xcell2)
!         xr = xr - sign(xcell,xr)
!      end do
!      do while (abs(yr) .gt. ycell2)
!         yr = yr - sign(ycell,yr)
!      end do
!      do while (abs(zr) .gt. zcell2)
!         zr = zr - sign(zcell,zr)
!      end do
      xr = xr + zr*beta_cos
      zr = zr * beta_sin
!
!     for triclinic lattice, convert pairwise components to
!     fractional coordinates, find desired image and then
!     translate fractional coordinates back to Cartesian
!
   else if (triclinic) then
      zr = zr / gamma_term
      yr = (yr - zr*beta_term) / gamma_sin
      xr = xr - yr*gamma_cos - zr*beta_cos
      if (abs(xr) .gt. xcell2) then
         cel      = sign(xcell,xr)
         xr = xr - cel*floor(abs(xr)/xcell)
         if ((abs(xr)) .gt. xcell2)&
         &xr = xr-sign(xcell,xr)
      end if
      if (abs(yr) .gt. ycell2) then
         cel      = sign(ycell,yr)
         yr = yr - cel*floor(abs(yr)/ycell)
         if ((abs(yr)) .gt. ycell2)&
         &yr = yr-sign(ycell,yr)
      end if
      if (abs(zr) .gt. zcell2) then
         cel      = sign(zcell,zr)
         zr = zr - cel*floor(abs(zr)/zcell)
         if ((abs(zr)) .gt. zcell2)&
         &zr = zr-sign(zcell,zr)
      end if
!      do while (abs(xr) .gt. xcell2)
!         xr = xr - sign(xcell,xr)
!      end do
!      do while (abs(yr) .gt. ycell2)
!         yr = yr - sign(ycell,yr)
!      end do
!      do while (abs(zr) .gt. zcell2)
!         zr = zr - sign(zcell,zr)
!      end do
      xr = xr + yr*gamma_cos + zr*beta_cos
      yr = yr*gamma_sin + zr*beta_term
      zr = zr * gamma_term
!
!     for truncated octahedron, use orthogonal box equations,
!     then perform extra tests to remove corner pieces
!
   else if (octahedron) then
      do while (abs(xr) .gt. xbox2)
         xr = xr - sign(xbox,xr)
      end do
      do while (abs(yr) .gt. ybox2)
         yr = yr - sign(ybox,yr)
      end do
      do while (abs(zr) .gt. zbox2)
         zr = zr - sign(zbox,zr)
      end do
      if (abs(xr)+abs(yr)+abs(zr) .gt. box34) then
         xr = xr - sign(xbox2,xr)
         yr = yr - sign(ybox2,yr)
         zr = zr - sign(zbox2,zr)
      end if
   end if
   return
end
!
!> @brief Replaces a vector in scaled fractional coordinates by its
!> minimum image.
!>
!> The components, as produced by ctfvec, are folded with the cell
!> lengths xcell, ycell and zcell.
!> @param[in,out] ar first scaled fractional component (Angstrom)
!> @param[in,out] br second scaled fractional component (Angstrom)
!> @param[in,out] cr third scaled fractional component (Angstrom)
!> @ingroup utils
subroutine imagefrac(ar,br,cr)
use boxes
use cell
implicit none
real*8 ar,br,cr,cel
if (abs(ar) .gt. xcell2) then
   cel      = sign(xcell,ar)
   ar = ar - cel*floor(abs(ar)/xcell)
   if ((abs(ar)) .gt. xcell2)&
   &ar = ar-sign(xcell,ar)
end if
if (abs(br) .gt. ycell2) then
   cel      = sign(ycell,br)
   br = br - cel*floor(abs(br)/ycell)
   if ((abs(br)) .gt. ycell2)&
   &br = br-sign(ycell,br)
end if
if (abs(cr) .gt. zcell2) then
   cel      = sign(zcell,cr)
   cr = cr - cel*floor(abs(cr)/zcell)
   if ((abs(cr)) .gt. zcell2)&
   &cr = cr-sign(zcell,cr)
end if
return
end
!
!> @brief Converts a Cartesian vector to fractional coordinates scaled by
!> the box lengths.
!>
!> Uses the matrix ctfmat; each fractional component is multiplied by
!> xbox, ybox or zbox, so that it is in Angstrom.
!> @param[in] xr first Cartesian component (Angstrom)
!> @param[in] yr second Cartesian component (Angstrom)
!> @param[in] zr third Cartesian component (Angstrom)
!> @param[out] ar first fractional component, scaled by xbox (Angstrom)
!> @param[out] br second fractional component, scaled by ybox (Angstrom)
!> @param[out] cr third fractional component, scaled by zbox (Angstrom)
!> @ingroup utils
subroutine ctfvec(xr,yr,zr,ar,br,cr)
use boxes
implicit none
real*8 xr,yr,zr
real*8 ar,br,cr
ar = ctfmat(1,1)*xr + ctfmat(1,2)*yr + ctfmat(1,3)*zr
ar = xbox*ar
br = ctfmat(2,1)*xr + ctfmat(2,2)*yr + ctfmat(2,3)*zr
br = ybox*br
cr = ctfmat(3,1)*xr + ctfmat(3,2)*yr + ctfmat(3,3)*zr
cr = zbox*cr
return
end

!
!> @brief Converts a vector from scaled fractional coordinates back to
!> Cartesian coordinates (inverse of ctfvec).
!> @param[in] ar first fractional component, scaled by xbox (Angstrom)
!> @param[in] br second fractional component, scaled by ybox (Angstrom)
!> @param[in] cr third fractional component, scaled by zbox (Angstrom)
!> @param[out] xr first Cartesian component (Angstrom)
!> @param[out] yr second Cartesian component (Angstrom)
!> @param[out] zr third Cartesian component (Angstrom)
!> @ingroup utils
subroutine ftcvec(ar,br,cr,xr,yr,zr)
use boxes
implicit none
real*8 xr,yr,zr
real*8 ar,br,cr
real*8 artemp,brtemp,crtemp
artemp = ar/xbox
brtemp = br/ybox
crtemp = cr/zbox
xr = ftcmat(1,1)*artemp + ftcmat(2,1)*brtemp + ftcmat(3,1)*crtemp
yr = ftcmat(1,2)*artemp + ftcmat(2,2)*brtemp + ftcmat(3,2)*crtemp
zr = ftcmat(1,3)*artemp + ftcmat(2,3)*brtemp + ftcmat(3,3)*crtemp
return
end
