!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine eopdist3  --  out-of-plane distance & analysis  ##
!     ##                                                             ##
!     #################################################################
!
!> @file eopdist3.f90
!> @brief Out-of-plane distance energy and analysis.
!
!> @brief Out-of-plane distance energy at trigonal centers (eopd), number of
!> interactions (neopd) and energy partitioned among the atoms (aeopd, all on
!> the central atom).
!>
!> \f$E = \mathrm{opdunit}\, k\, d^2 (1 + c d + q d^2 + p d^3 + s d^4)\f$
!> (copd, qopd, popd, sopd), with \f$d\f$ the height (Angstrom) of the central
!> atom above the plane of its three neighbors; loop over the local out-of-plane
!> distances, scaled by the group weights if use_group.
!> @ingroup bonded
subroutine eopdist3
   use action
   use analyz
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
   use opdist
   use usage
   implicit none
   integer i,ia,ib,ic,id,iopdist
   integer ialoc
   real*8 e,force
   real*8 dt,dt2,dt3,dt4
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xid,yid,zid
   real*8 xad,yad,zad
   real*8 xbd,ybd,zbd
   real*8 xcd,ycd,zcd
   real*8 xt,yt,zt,rt2
   real*8 fgrp
   logical proceed
   logical header,huge
!
   if (deb_Path) write(iout,*), 'eopdist3 '
!
!
!     zero out the out-of-plane distance energy and partitioning
!
   neopd = 0
   eopd = 0.0d0
   aeopd = 0.0d0
   header = .true.
!
!     calculate the out-of-plane distance energy term
!
   do iopdist = 1, nopdistloc
      i = opdistglob(iopdist)
      ia = iopd(1,i)
      ialoc = loc(ia)
      ib = iopd(2,i)
      ic = iopd(3,i)
      id = iopd(4,i)
      force = opdk(i)
!
!     decide whether to compute the current interaction
!
      if (use_group)  call groups (fgrp,ia,ib,ic,id,0,0)
      proceed = (use(ia) .or. use(ib) .or.&
      &use(ic) .or. use(id))
!
!     get the coordinates of the central and peripheral atoms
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
         dt2 = (xt*xad + yt*yad + zt*zad)**2 / rt2
         dt = sqrt(dt2)
         dt3 = dt2 * dt
         dt4 = dt2 * dt2
!
!     find the out-of-plane distance energy
!
         e = opdunit * force * dt2&
         &* (1.0d0+copd*dt+qopd*dt2+popd*dt3+sopd*dt4)
!
!     scale the interaction based on its group membership
!
         if (use_group)  e = e * fgrp
!
!     increment the total out-of-plane distance energy
!
         neopd = neopd + 1
         eopd = eopd + e
         aeopd(ialoc) = aeopd(ialoc) + e
!
!     print a message if the energy of this interaction is large
!
         huge = (e .gt. 2.0d0)
         if (debug .or. (verbose.and.huge)) then
            if (header) then
               header = .false.
               write (iout,10)
10             format (/,' Individual Out-of-Plane Distance',&
               &' Interactions :',&
               &//,' Type',25x,'Atom Names',18x,'Distance',&
               &6x,'Energy',/)
            end if
            write (iout,20)  ia,name(ia),ib,name(ib),ic,&
            &name(ic),id,name(id),sqrt(dt2),e
20          format (' O-P-Dist',2x,(i7,'-',a3),f11.4,f12.4)
         end if
      end if
   end do
   return
end
