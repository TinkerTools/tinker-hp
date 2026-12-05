!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine chkpole  --  check multipoles at chiral sites  ##
!     ##                                                            ##
!     ################################################################
!
!> @file chkpole.f90
!> @brief Inversion of atomic multipoles at chiral sites.
!
!> @brief Inverts the atomic multipole moments as necessary at sites with
!> chiral local reference frame definitions.
!>
!> For the Z-then-X sites with a nonzero yaxis, the sign of the
!> parallelepiped volume at the chiral site is compared with the sign of
!> yaxis; when they disagree, yaxis changes sign and the multipole
!> components involving the y axis (pole 3, 6, 8, 10, 12) are inverted.
!> @param[in] init if true, loop over all npole sites; otherwise only over
!>                 the sites of poleglobnl whose atom is local (loc within
!>                 nbloc)
!> @ingroup params
subroutine chkpole(init)
   use sizes
   use atmlst
   use atoms
   use domdec
   use inform
   use iounit
   use mpole
   implicit none
   logical, intent(in) :: init
   integer k,ii,iipole,nloop
   integer ia,ib,ic,id
   integer iglob,i
   integer, allocatable :: globloop(:)
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xcd,ycd,zcd
   real*8 c1,c2,c3,vol
   logical check
   integer :: ierr
!
   if (deb_Path) write(iout,*), 'chkpole '
!
!
   if (init) then
      nloop = npole
      allocate(globloop(npole),stat=ierr)
      do ii = 1, npole
         globloop(ii) = ii
      end do
   else
      nloop = npolelocnl
      allocate(globloop(nlocnl),stat=ierr)
      globloop(:) = poleglobnl(:)
   end if

!
!     loop over multipole sites testing for chirality inversion
!
   do ii= 1, nloop
      iipole = globloop(ii)
      if (.not.init) then
        iglob = ipole(iipole)
        i = loc(iglob)
        if ((i.le.0).or.(i.gt.nbloc)) cycle
      end if
      check = .true.
      if (polaxe(iipole) .ne. 'Z-then-X')  check = .false.
      if (yaxis(iipole) .eq. 0)  check = .false.
      if (check) then
         k = yaxis(iipole)
         ia = ipole(iipole)
         ib = zaxis(iipole)
         ic = xaxis(iipole)
         id = abs(k)
!
!     compute the signed parallelpiped volume at chiral site
!
         xad = x(ia) - x(id)
         yad = y(ia) - y(id)
         zad = z(ia) - z(id)
         xbd = x(ib) - x(id)
         ybd = y(ib) - y(id)
         zbd = z(ib) - z(id)
         xcd = x(ic) - x(id)
         ycd = y(ic) - y(id)
         zcd = z(ic) - z(id)
         c1 = ybd*zcd - zbd*ycd
         c2 = ycd*zad - zcd*yad
         c3 = yad*zbd - zad*ybd
         vol = xad*c1 + xbd*c2 + xcd*c3
!
!     invert atomic multipole components involving the y-axis
!
         if (k.lt.0.and.vol.gt.0.0d0 .or.&
         &k.gt.0.and.vol.lt.0.0d0) then
            yaxis(iipole) = -k
            pole(3,iipole) = -pole(3,iipole)
            pole(6,iipole) = -pole(6,iipole)
            pole(8,iipole) = -pole(8,iipole)
            pole(10,iipole) = -pole(10,iipole)
            pole(12,iipole) = -pole(12,iipole)
         end if
      end if
   end do
   deallocate(globloop)
   return
end
