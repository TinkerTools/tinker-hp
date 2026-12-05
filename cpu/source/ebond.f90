!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###########################################################
!     ##                                                       ##
!     ##  subroutine ebond  --  bond stretch potential energy  ##
!     ##                                                       ##
!     ###########################################################
!
!> @file ebond.f90
!> @brief Bond stretching energy.
!
!> @brief Bond stretching energy, in eb (kcal/mol).
!>
!> HARMONIC: \f$E = \mathrm{bndunit}\, k\, \Delta r^2 (1 + c\Delta r + q\Delta r^2)\f$
!> (cbnd, qbnd), a Taylor expansion of the Morse potential through the fourth
!> power; MORSE: \f$E = (\mathrm{bndunit}\, k/\alpha^2) (1 - e^{-\alpha \Delta r})^2\f$
!> with \f$\alpha\f$ = ba; MORSE4: the Morse potential expanded to fourth order;
!> FLATBTM: \f$E = \mathrm{bndunit}\, k\, (\Delta r - \delta)^2\f$ beyond
!> \f$\Delta r > \delta\f$ = ba and zero below (compressed bonds included).
!> \f$\Delta r\f$ in Angstrom; loop over the local bonds, scaled by the group
!> weights if use_group.
!> @ingroup bonded
subroutine ebond
   use atmlst
   use atoms
   use bndpot
   use bond
   use bound
   use energi
   use group
   use inform
   use iounit
   use usage
   implicit none
   integer i,ia,ib,ibond
   real*8 e,ideal,force
   real*8 expterm,bde
   real*8 dt,dt2
   real*8 xab,yab,zab,rab
   real*8 fgrp
   logical proceed
!
   if (deb_Path) write(iout,*), 'ebond '
!
!
!     zero out the bond stretching energy
!
   eb = 0.0d0
!
!     calculate the bond stretching energy term
!
   do ibond = 1, nbondloc
      i = bndglob(ibond)
      ia = ibnd(1,i)
      ib = ibnd(2,i)
      ideal = bl(i)
      force = bk(i)
!
!     decide whether to compute the current interaction
!
      proceed = (use(ia) .or. use(ib))
      if (use_group) call groups(fgrp,ia,ib,0,0,0,0)
!
!     compute the value of the bond length deviation
!
      if (proceed) then
         xab = x(ia) - x(ib)
         yab = y(ia) - y(ib)
         zab = z(ia) - z(ib)
         if (use_polymer)  call image (xab,yab,zab)
         rab = sqrt(xab*xab + yab*yab + zab*zab)
         dt = rab - ideal
!
!     harmonic potential uses Taylor expansion of Morse potential
!     through the fourth power of the bond length deviation
!
         if (bndtyp(i) .eq. 'HARMONIC') then
            dt2 = dt * dt
            e = bndunit * force * dt2 * (1.0d0+cbnd*dt+qbnd*dt2)
!
!     Morse potential uses energy = BDE * (1 - e**(-alpha*dt))**2)
!     with the approximations alpha = sqrt(ForceConst/BDE) = -2
!     and BDE = Bond Dissociation Energy = ForceConst/alpha**2
!
         else if (bndtyp(i) .eq. 'MORSE') then
            expterm = exp(-ba(i)*dt)
            bde = bndunit * force / ba(i)**2
            e = bde * (1.0d0-expterm)**2
!
!     Morse potential expanded to 4th order
!
         else if (bndtyp(i) .eq. 'MORSE4') then
            dt2 = dt * dt
            e = bndunit * force * dt2 * (1.0d0-ba(i)*dt&
            &+ 7.d0/12.d0*ba(i)*ba(i)*dt2)
!
!     flat-bottom potential is harmonic beyond ideal + ba, zero below
!
         else if (bndtyp(i) .eq. 'FLATBTM') then
            dt = max(dt-ba(i), 0.0d0)
            e = bndunit * force * dt * dt
         end if
!
!     scale the interaction based on its group membership
!
         if (use_group)  e = e * fgrp
!
!     increment the total bond stretching energy
!
         eb = eb + e
      end if
   end do
   return
end
