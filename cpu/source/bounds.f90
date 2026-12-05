!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine bounds  --  check periodic boundary conditions  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file bounds.f90
!> @brief Wrapping of the molecules back into the periodic box.
!
!> @brief Finds the center of mass of each molecule and translates any
!> stray molecules back into the periodic box.
!>
!> The molecules joined into a wrapping block (module wrapgroups: keyword
!> WRAP-TOGETHER, Colvars groups that need whole coordinates) are
!> translated together, from the center of mass of the block. Updates x,
!> y, z and pbcwrapindex.
!> @ingroup dynamics
subroutine bounds
   use sizes
   use atmtyp
   use atoms
   use boxes
   use inform
   use iounit
   use molcul
   use wrapgroups
   implicit none
   integer i
   integer nlist
   integer, allocatable :: list(:)
!
   if (deb_Path) write(iout,*), 'bounds '
!
!
   if (allocated(list)) deallocate(list)
   allocate (list(n))
!
   do i = 1, nmol
      call wrap_block_atoms(i,nlist,list)
      if (nlist.gt.0) call boundslist(nlist,list)
   end do
   deallocate (list)

   return
end
!
!> @brief Finds the center of mass of a list of atoms and translates them
!> together back into the periodic box.
!>
!> Updates the coordinates x, y, z of the atoms and counts the box shifts
!> applied in pbcwrapindex.
!> @param[in] nlist number of atoms in the list
!> @param[in] list  global indices of the atoms
!> @ingroup dynamics
subroutine boundslist(nlist,list)
   use sizes
   use atmtyp
   use atoms
   use boxes
   use inform
   use iounit
   implicit none
   integer j,k
   integer, intent(in):: nlist,list(nlist)
   real*8 weigh,weight
   real*8 xmid,ymid,zmid
   real*8 dx,dy,dz
   integer :: xshift,yshift,zshift
!
   if (deb_Path) write(iout,*), 'boundslist '
!
!
!
   xmid = 0.0d0
   ymid = 0.0d0
   zmid = 0.0d0
   weight = 0.0d0
   do j = 1, nlist
      k = list(j)
      weigh = mass(k)
      weight = weight + weigh
      xmid = xmid + x(k)*weigh
      ymid = ymid + y(k)*weigh
      zmid = zmid + z(k)*weigh
   end do
   xmid = xmid / weight
   ymid = ymid / weight
   zmid = zmid / weight

   call compute_wrap_shifts(xmid,ymid,zmid,dx,dy,dz&
   &,xshift,yshift,zshift)
!
!     translate coordinates via offset from center of mass
!
   do j = 1, nlist
      k = list(j)
      x(k) = x(k) + dx
      y(k) = y(k) + dy
      z(k) = z(k) + dz
      pbcwrapindex(1,k) = pbcwrapindex(1,k) + xshift
      pbcwrapindex(2,k) = pbcwrapindex(2,k) + yshift
      pbcwrapindex(3,k) = pbcwrapindex(3,k) + zshift
   end do
   return
end

!> @brief Computes the translation that brings a point (a center of mass)
!> back into the periodic box, and the number of box vectors applied.
!>
!> Handles orthogonal, monoclinic, triclinic and truncated octahedron
!> boxes (box centered at the origin). For the octahedron, the corner
!> correction changes dx, dy, dz but not the integer shifts.
!> @param[in]  xmid   x coordinate of the point (Angstrom)
!> @param[in]  ymid   y coordinate of the point (Angstrom)
!> @param[in]  zmid   z coordinate of the point (Angstrom)
!> @param[out] dx     translation along x (Angstrom)
!> @param[out] dy     translation along y (Angstrom)
!> @param[out] dz     translation along z (Angstrom)
!> @param[out] xshift number of box lengths removed along the first lattice direction
!> @param[out] yshift number of box lengths removed along the second lattice direction
!> @param[out] zshift number of box lengths removed along the third lattice direction
!> @ingroup dynamics
subroutine compute_wrap_shifts(xmid,ymid,zmid&
&,dx,dy,dz,xshift,yshift,zshift)
   use sizes
   use atmtyp
   use atoms
   use boxes
   implicit none
   real*8, intent(in):: xmid,ymid,zmid
   real*8, intent(out):: dx,dy,dz
   integer, intent(out):: xshift,yshift,zshift
   real*8 xcom,ycom,zcom
   real*8 xfrac,yfrac,zfrac
!
!     get fractional coordinates of center of mass
!
   if (orthogonal .or. octahedron) then
      zfrac = zmid
      yfrac = ymid
      xfrac = xmid
   else if (monoclinic) then
      zfrac = zmid / beta_sin
      yfrac = ymid
      xfrac = xmid - zfrac*beta_cos
   else if (triclinic) then
      zfrac = zmid / gamma_term
      yfrac = (ymid - zfrac*beta_term) / gamma_sin
      xfrac = xmid - yfrac*gamma_cos - zfrac*beta_cos
   end if
!
!     translate center of mass into the periodic box
!
   xshift = 0
   yshift = 0
   zshift = 0
   do while (xfrac .gt. xbox2)
      xfrac = xfrac - xbox
      xshift = xshift + 1
   end do
   do while (xfrac .lt. -xbox2)
      xfrac = xfrac + xbox
      xshift = xshift - 1
   end do
   do while (yfrac .gt. ybox2)
      yfrac = yfrac - ybox
      yshift = yshift + 1
   end do
   do while (yfrac .lt. -ybox2)
      yfrac = yfrac + ybox
      yshift = yshift - 1
   end do
   do while (zfrac .gt. zbox2)
      zfrac = zfrac - zbox
      zshift = zshift + 1
   end do
   do while (zfrac .lt. -zbox2)
      zfrac = zfrac + zbox
      zshift = zshift - 1
   end do
!
!     truncated octahedron needs to have corners removed
!
   if (octahedron) then
      if (abs(xfrac)+abs(yfrac)+abs(zfrac) .gt. box34) then
         xfrac = xfrac - sign(xbox2,xfrac)
         yfrac = yfrac - sign(ybox2,yfrac)
         zfrac = zfrac - sign(zbox2,zfrac)
      end if
   end if
!
!     convert translated fraction center of mass to Cartesian
!
   if (orthogonal .or. octahedron) then
      xcom = xfrac
      ycom = yfrac
      zcom = zfrac
   else if (monoclinic) then
      xcom = xfrac + zfrac*beta_cos
      ycom = yfrac
      zcom = zfrac * beta_sin
   else if (triclinic) then
      xcom = xfrac + yfrac*gamma_cos + zfrac*beta_cos
      ycom = yfrac*gamma_sin + zfrac*beta_term
      zcom = zfrac * gamma_term
   end if

   dx = xcom - xmid
   dy = ycom - ymid
   dz = zcom - zmid

end subroutine compute_wrap_shifts
!
!> @brief Translation of whole lattice vectors counted by bounds.
!>
!> Inverse of the shifts of compute_wrap_shifts: adding it to the wrapped
!> position of an atom gives its unwrapped position, in orthogonal,
!> monoclinic and triclinic boxes.
!> @param[in]  ishift numbers of a, b and c lattice vectors (pbcwrapindex of an atom)
!> @param[out] shift  translation (Angstrom)
!> @ingroup dynamics
subroutine wrap_index_shift(ishift,shift)
   use boxes
   implicit none
   integer, intent(in) :: ishift(3)
   real*8, intent(out) :: shift(3)
   real*8 xfrac,yfrac,zfrac
   xfrac = ishift(1)*xbox
   yfrac = ishift(2)*ybox
   zfrac = ishift(3)*zbox
   if (monoclinic) then
      shift(1) = xfrac + zfrac*beta_cos
      shift(2) = yfrac
      shift(3) = zfrac * beta_sin
   else if (triclinic) then
      shift(1) = xfrac + yfrac*gamma_cos + zfrac*beta_cos
      shift(2) = yfrac*gamma_sin + zfrac*beta_term
      shift(3) = zfrac * gamma_term
   else
      shift(1) = xfrac
      shift(2) = yfrac
      shift(3) = zfrac
   end if
end subroutine wrap_index_shift
