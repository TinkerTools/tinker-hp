!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine dampewald  --  find Ewald damping coefficients  ##
!     ##                                                             ##
!     #################################################################
!
!> @file damping.f90
!> @brief Damping coefficients: Ewald real space, Thole, charge
!> penetration and Pauli repulsion.
!
!> @brief Finds the coefficients for the error function damping used for
!> the Ewald real space interactions.
!>
!> dmpe(1) is scale times erfc(aewald r)/r and dmpe(2i+1) scale times the
!> successive Ewald real space functions \f$ B_i(r) \f$, obtained by upward
!> recursion with aewald of module ewald.
!> @param[in] rorder highest odd order of the coefficients to compute
!> @param[in] r interatomic distance (Angstrom)
!> @param[in] r2 squared distance (Angstrom^2)
!> @param[in] scale scale factor applied to every coefficient
!> @param[out] dmpe damping coefficients dmpe(1:rorder), odd entries
!> @ingroup ewald
subroutine dampewald (rorder,r,r2,scale,dmpe)
   use ewald
   use math
   implicit none
   integer i,niter
   integer rorder
   real*8 r,r2,scale
   real*8 bfac,erfc
   real*8 aesq2,afac
   real*8 expterm,ra
   real*8 bn(0:5)
   real*8 dmpe(*)
   external erfc
!
!
!     initialize the Ewald damping factor coefficients
!
   do i = 1, rorder
      dmpe(i) = scale
   end do
!
!     compute the successive Ewald damping factors
!
   ra = aewald * r
   bn(0) = erfc(ra) / r
   dmpe(1) = scale * bn(0)
   expterm = exp(-ra*ra)
   aesq2 = 2.0d0 * aewald * aewald
   afac = 0.0d0
   if (aewald .gt. 0.0d0)  afac = 1.0d0 / (sqrtpi*aewald)
   niter = (rorder-1) / 2
   do i = 1, niter
      bfac = dble(2*i-1)
      afac = aesq2 * afac
      bn(i) = (bfac*bn(i-1)+afac*expterm) / r2
      dmpe(2*i+1) = scale * bn(i)
   end do
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine dampthole  --  find Thole damping coefficients  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Generates the coefficients of the original Thole damping
!> function for powers of the interatomic distance.
!>
!> Uses the damping \f$ a (r/(p_i p_k))^3 \f$ with p the pdamp values and
!> a the Thole value thlval of the pair of polarization types.
!>
!> Reference: B. T. Thole, "Molecular Polarizabilities Calculated with a
!> Modified Dipole Interaction", Chemical Physics 59, 341-350 (1981).
!> @param[in] i first polarizable site (index in the multipole list)
!> @param[in] k second polarizable site (index in the multipole list)
!> @param[in] rorder highest odd power of 1/r for which a factor is needed
!> @param[in] r interatomic distance (Angstrom)
!> @param[out] dmpik damping factors, dmpik(j) for the 1/r^j terms (odd j);
!>                   set to one when no damping applies
!> @ingroup polarization
subroutine dampthole (i,k,rorder,r,dmpik)
   use mpole
   use polar
   use polpot
   implicit none
   integer i,j,k,iglob,kglob
   integer it,kt
   integer rorder
   real*8 r,damp
   real*8 damp2
   real*8 damp3
   real*8 expdamp
   real*8 pgamma
   real*8 dmpik(*)
!
!
!     initialize the Thole damping factors to a value of one
!
   do j = 1, rorder
      dmpik(j) = 1.0d0
   end do
!
!     use the original Thole polarization model damping factors
!
   damp = pdamp(i) * pdamp(k)
   iglob = ipole(i)
   kglob = ipole(k)
   it = jpolar(iglob)
   kt = jpolar(kglob)
   pgamma = thlval(it,kt)
   if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
      damp = pgamma * (r/damp)**3
      if (damp .lt. 50.0d0) then
         expdamp = exp(-damp)
         dmpik(3) = 1.0d0 - expdamp
         dmpik(5) = 1.0d0 - expdamp*(1.0d0+damp)
         if (rorder .ge. 7) then
            damp2 = damp * damp
            dmpik(7) = 1.0d0 - expdamp*(1.0d0+damp+0.6d0*damp2)
            if (rorder .ge. 9) then
               damp3 = damp * damp2
               dmpik(9) = 1.0d0 - expdamp*(1.0d0+damp&
               &+(18.0d0/35.0d0)*damp2&
               &+(9.0d0/35.0d0)*damp3)
            end if
         end if
      end if
   end if
   return
end
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine damptholed  --  alternate Thole damping values  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Finds the coefficients for the original Thole damping function
!> used by AMOEBA or for the alternate direct polarization damping used by
!> AMOEBA+.
!>
!> With use_tholed, the damping is \f$ a (r/(p_i p_k))^{3/2} \f$ with the
!> thdval values (factors up to order 7); otherwise the original Thole
!> damping of dampthole.
!>
!> Reference: B. T. Thole, "Molecular Polarizabilities Calculated with a
!> Modified Dipole Interaction", Chemical Physics 59, 341-350 (1981).
!> @param[in] i first polarizable site (index in the multipole list)
!> @param[in] k second polarizable site (index in the multipole list)
!> @param[in] rorder highest odd power of 1/r for which a factor is needed
!> @param[in] r interatomic distance (Angstrom)
!> @param[out] dmpik damping factors, dmpik(j) for the 1/r^j terms (odd j);
!>                   set to one when no damping applies
!> @ingroup polarization
subroutine damptholed (i,k,rorder,r,dmpik)
   use mpole
   use polar
   use polpot
   implicit none
   integer i,j,k,iglob,kglob
   integer it,kt
   integer rorder
   real*8 r,damp
   real*8 damp2
   real*8 damp3
   real*8 expdamp
   real*8 pgamma
   real*8 dmpik(*)
!
!
!     initialize the Thole damping factors to a value of one
!
   do j = 1, rorder
      dmpik(j) = 1.0d0
   end do
!
!     use alternate Thole model for AMOEBA+ direct polarization
!
   damp = pdamp(i) * pdamp(k)
   iglob = ipole(i)
   kglob = ipole(k)
   if (use_tholed) then
      it = jpolar(iglob)
      kt = jpolar(kglob)
      pgamma = thdval(it,kt)
      if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
         damp = pgamma * (r/damp)**(1.5d0)
         if (damp .lt. 50.0d0) then
            expdamp = exp(-damp)
            dmpik(3) = 1.0d0 - expdamp
            dmpik(5) = 1.0d0 - expdamp*(1.0d0+0.5d0*damp)
            if (rorder .ge. 7) then
               damp2 = damp * damp
               dmpik(7) = 1.0d0 - expdamp*(1.0d0+0.65d0*damp&
               &+0.15d0*damp2)
            end if
         end if
      end if
!
!     use original Thole polarization model damping factors
!
   else
      it = jpolar(iglob)
      kt = jpolar(kglob)
      pgamma = thlval(it,kt)
      if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
         damp = pgamma * (r/damp)**3
         if (damp .lt. 50.0d0) then
            expdamp = exp(-damp)
            dmpik(3) = 1.0d0 - expdamp
            dmpik(5) = 1.0d0 - expdamp*(1.0d0+damp)
            if (rorder .ge. 7) then
               damp2 = damp * damp
               dmpik(7) = 1.0d0 - expdamp*(1.0d0+damp+0.6d0*damp2)
               if (rorder .ge. 9) then
                  damp3 = damp * damp2
                  dmpik(9) = 1.0d0 - expdamp*(1.0d0+damp&
                  &+(18.0d0/35.0d0)*damp2&
                  &+(9.0d0/35.0d0)*damp3)
               end if
            end if
         end if
      end if
   end if
   return
end
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine damppole  --  penetration damping coefficents  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "damppole" generates coefficients for the charge penetration
!     damping function for powers of the interatomic distance
!
!> @brief Generates the coefficients for the charge penetration damping
!> function for powers of the interatomic distance.
!>
!> Core-valence (dmpi, dmpk) and valence-valence (dmpik) factors of the
!> Gordon f1 or f2 model, selected by pentyp of module mplpot (GORDON1 or
!> GORDON2); nothing is set for other values.
!>
!> References: L. V. Slipchenko and M. S. Gordon, "Electrostatic Energy
!> in the Effective Fragment Potential Method: Theory and Application to
!> the Benzene Dimer", Journal of Computational Chemistry 28, 276-291
!> (2007) [Gordon f1 and f2 models].
!> J. A. Rackers, Q. Wang, C. Liu, J.-P. Piquemal, P. Ren and
!> J. W. Ponder, "An Optimized Charge Penetration Model for Use with the
!> AMOEBA Force Field", Physical Chemistry Chemical Physics 19, 276-291
!> (2017).
!> @param[in] r interatomic distance (Angstrom)
!> @param[in] rorder highest odd power of 1/r needed (9 or 11)
!> @param[in] alphai charge penetration exponent of site i (1/Angstrom)
!> @param[in] alphak charge penetration exponent of site k (1/Angstrom)
!> @param[out] dmpi core-valence damping factors of site i (odd entries)
!> @param[out] dmpk core-valence damping factors of site k (odd entries)
!> @param[out] dmpik valence-valence damping factors (odd entries)
!> @ingroup nonbonded
subroutine damppole (r,rorder,alphai,alphak,dmpi,dmpk,dmpik)
   use mplpot
   implicit none
   integer rorder
   real*8 termi,termk
   real*8 termi2,termk2
   real*8 alphai,alphak
   real*8 alphai2,alphak2
   real*8 r,eps,diff
   real*8 expi,expk
   real*8 dampi,dampk
   real*8 dampi2,dampi3
   real*8 dampi4,dampi5
   real*8 dampi6,dampi7
   real*8 dampi8
   real*8 dampk2,dampk3
   real*8 dampk4,dampk5
   real*8 dampk6
   real*8 dmpi(*)
   real*8 dmpk(*)
   real*8 dmpik(*)
!
!
!     compute tolerance and exponential damping factors
!
   eps = 0.001d0
   diff = abs(alphai-alphak)
   dampi = alphai * r
   dampk = alphak * r
   expi = exp(-dampi)
   expk = exp(-dampk)
!
!     core-valence charge penetration damping for Gordon f1
!
   if (pentyp .eq. 'GORDON1') then
      dampi2 = dampi * dampi
      dampi3 = dampi * dampi2
      dampi4 = dampi2 * dampi2
      dampi5 = dampi2 * dampi3
      dmpi(1) = 1.0d0 - (1.0d0 + 0.5d0*dampi)*expi
      dmpi(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2)*expi
      dmpi(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
      &+ dampi3/6.0d0)*expi
      dmpi(7) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
      &+ dampi3/6.0d0 + dampi4/30.0d0)*expi
      dmpi(9) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
      &+ dampi3/6.0d0 + 4.0d0*dampi4/105.0d0&
      &+ dampi5/210.0d0)*expi
      if (diff .lt. eps) then
         dmpk(1) = dmpi(1)
         dmpk(3) = dmpi(3)
         dmpk(5) = dmpi(5)
         dmpk(7) = dmpi(7)
         dmpk(9) = dmpi(9)
      else
         dampk2 = dampk * dampk
         dampk3 = dampk * dampk2
         dampk4 = dampk2 * dampk2
         dampk5 = dampk2 * dampk3
         dmpk(1) = 1.0d0 - (1.0d0 + 0.5d0*dampk)*expk
         dmpk(3) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2)*expk
         dmpk(5) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0)*expk
         dmpk(7) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0 + dampk4/30.0d0)*expk
         dmpk(9) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0 + 4.0d0*dampk4/105.0d0&
         &+ dampk5/210.0d0)*expk
      end if
!
!     valence-valence charge penetration damping for Gordon f1
!
      if (diff .lt. eps) then
         dampi6 = dampi3 * dampi3
         dampi7 = dampi3 * dampi4
         dmpik(1) = 1.0d0 - (1.0d0 + 11.0d0*dampi/16.0d0&
         &+ 3.0d0*dampi2/16.0d0&
         &+ dampi3/48.0d0)*expi
         dmpik(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ 7.0d0*dampi3/48.0d0&
         &+ dampi4/48.0d0)*expi
         dmpik(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/24.0d0&
         &+ dampi5/144.0d0)*expi
         dmpik(7) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/24.0d0&
         &+ dampi5/120.0d0 + dampi6/720.0d0)*expi
         dmpik(9) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/24.0d0&
         &+ dampi5/120.0d0 + dampi6/720.0d0&
         &+ dampi7/5040.0d0)*expi
         if (rorder .ge. 11) then
            dampi8 = dampi4 * dampi4
            dmpik(11) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
            &+ dampi3/6.0d0 + dampi4/24.0d0&
            &+ dampi5/120.0d0 + dampi6/720.0d0&
            &+ dampi7/5040.0d0 + dampi8/45360.0d0)*expi
         end if
      else
         alphai2 = alphai * alphai
         alphak2 = alphak * alphak
         termi = alphak2 / (alphak2-alphai2)
         termk = alphai2 / (alphai2-alphak2)
         termi2 = termi * termi
         termk2 = termk * termk
         dmpik(1) = 1.0d0 - termi2*(1.0d0 + 2.0d0*termk&
         &+ 0.5d0*dampi)*expi&
         &- termk2*(1.0d0 + 2.0d0*termi&
         &+ 0.5d0*dampk)*expk
         dmpik(3) = 1.0d0 - termi2*(1.0d0+dampi+0.5d0*dampi2)*expi&
         &- termk2*(1.0d0+dampk+0.5d0*dampk2)*expk&
         &- 2.0d0*termi2*termk*(1.0d0+dampi)*expi&
         &- 2.0d0*termk2*termi*(1.0d0+dampk)*expk
         dmpik(5) = 1.0d0 - termi2*(1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0)*expi&
         &- termk2*(1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0)*expk&
         &- 2.0d0*termi2*termk&
         &*(1.0d0 + dampi + dampi2/3.0d0)*expi&
         &- 2.0d0*termk2*termi&
         &*(1.0d0 + dampk + dampk2/3.0d0)*expk
         dmpik(7) = 1.0d0 - termi2*(1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/30.0d0)*expi&
         &- termk2*(1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0 + dampk4/30.0d0)*expk&
         &- 2.0d0*termi2*termk*(1.0d0 + dampi&
         &+ 2.0d0*dampi2/5.0d0 + dampi3/15.0d0)*expi&
         &- 2.0d0*termk2*termi*(1.0d0 + dampk&
         &+ 2.0d0*dampk2/5.0d0 + dampk3/15.0d0)*expk
         dmpik(9) = 1.0d0 - termi2*(1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + 4.0d0*dampi4/105.0d0&
         &+ dampi5/210.0d0)*expi&
         &- termk2*(1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0 + 4.0d0*dampk4/105.0d0&
         &+ dampk5/210.0d0)*expk&
         &- 2.0d0*termi2*termk*(1.0d0 + dampi&
         &+ 3.0d0*dampi2/7.0d0&
         &+ 2.0d0*dampi3/21.0d0&
         &+ dampi4/105.0d0)*expi&
         &- 2.0d0*termk2*termi*(1.0d0 + dampk&
         &+ 3.0d0*dampk2/7.0d0&
         &+ 2.0d0*dampk3/21.0d0&
         &+ dampk4/105.0d0)*expk
         if (rorder .ge. 11) then
            dampi6 = dampi3 * dampi3
            dampk6 = dampk3 * dampk3
            dmpik(11) = 1.0d0 - termi2*(1.0d0 + dampi&
            &+ 0.5d0*dampi2 + dampi3/6.0d0&
            &+ 5.0d0*dampi4/126.0d0&
            &+ 2.0d0*dampi5/315.0d0&
            &+ dampi6/1890.0d0)*expi&
            &- termk2*(1.0d0 + dampk&
            &+ 0.5d0*dampk2 + dampk3/6.0d0&
            &+ 5.0d0*dampk4/126.0d0&
            &+ 2.0d0*dampk5/315.0d0&
            &+ dampk6/1890.0d0)*expk&
            &- 2.0d0*termi2*termk*(1.0d0 + dampi&
            &+ 4.0d0*dampi2/9.0d0 + dampi3/9.0d0&
            &+ dampi4/63.0d0 + dampi5/945.0d0)*expi&
            &- 2.0d0*termk2*termi*(1.0d0 + dampk&
            &+ 4.0d0*dampk2/9.0d0 + dampk3/9.0d0&
            &+ dampk4/63.0d0 + dampk5/945.0d0)*expk
         end if
      end if
!
!     core-valence charge penetration damping for Gordon f2
!
   else if (pentyp .eq. 'GORDON2') then
      dampi2 = dampi * dampi
      dampi3 = dampi * dampi2
      dmpi(1) = 1.0d0 - expi
      dmpi(3) = 1.0d0 - (1.0d0 + dampi)*expi
      dmpi(5) = 1.0d0 - (1.0d0 + dampi + dampi2/3.0d0)*expi
      dmpi(7) = 1.0d0 - (1.0d0 + dampi + 0.4d0*dampi2&
      &+ dampi3/15.0d0)*expi
      if (diff .lt. eps) then
         dmpk(1) = dmpi(1)
         dmpk(3) = dmpi(3)
         dmpk(5) = dmpi(5)
         dmpk(7) = dmpi(7)
      else
         dampk2 = dampk * dampk
         dampk3 = dampk * dampk2
         dmpk(1) = 1.0d0 - expk
         dmpk(3) = 1.0d0 - (1.0d0 + dampk)*expk
         dmpk(5) = 1.0d0 - (1.0d0 + dampk + dampk2/3.0d0)*expk
         dmpk(7) = 1.0d0 - (1.0d0 + dampk + 0.4d0*dampk2&
         &+ dampk3/15.0d0)*expk
      end if
!
!     valence-valence charge penetration damping for Gordon f2
!
      dampi4 = dampi2 * dampi2
      dampi5 = dampi2 * dampi3
      if (diff .lt. eps) then
         dampi6 = dampi3 * dampi3
         dmpik(1) = 1.0d0 - (1.0d0 + 0.5d0*dampi)*expi
         dmpik(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2)*expi
         dmpik(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0)*expi
         dmpik(7) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/30.0d0)*expi
         dmpik(9) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + 4.0d0*dampi4/105.0d0&
         &+ dampi5/210.0d0)*expi
         if (rorder .ge. 11) then
            dmpik(11) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
            &+ dampi3/6.0d0 + 5.0d0*dampi4/126.0d0&
            &+ 2.0d0*dampi5/315.0d0&
            &+ dampi6/1890.0d0)*expi
         end if
      else
         dampk4 = dampk2 * dampk2
         dampk5 = dampk2 * dampk3
         alphai2 = alphai * alphai
         alphak2 = alphak * alphak
         termi = alphak2 / (alphak2-alphai2)
         termk = alphai2 / (alphai2-alphak2)
         dmpik(1) = 1.0d0 - termi*expi - termk*expk
         dmpik(3) = 1.0d0 - termi*(1.0d0 + dampi)*expi&
         &- termk*(1.0d0 + dampk)*expk
         dmpik(5) = 1.0d0 - termi*(1.0d0 + dampi + dampi2/3.0d0)*expi&
         &- termk*(1.0d0 + dampk + dampk2/3.0d0)*expk
         dmpik(7) = 1.0d0 - termi*(1.0d0 + dampi + 0.4d0*dampi2&
         &+ dampi3/15.0d0)*expi&
         &- termk*(1.0d0 + dampk + 0.4d0*dampk2&
         &+ dampk3/15.0d0)*expk
         dmpik(9) = 1.0d0 - termi*(1.0d0 + dampi + 3.0d0*dampi2/7.0d0&
         &+ 2.0d0*dampi3/21.0d0 + dampi4/105.0d0)*expi&
         &- termk*(1.0d0 + dampk + 3.0d0*dampk2/7.0d0&
         &+ 2.0d0*dampk3/21.0d0 + dampk4/105.0d0)*expk
         if (rorder .ge. 11) then
            dmpik(11) = 1.0d0 - termi*(1.0d0 + dampi&
            &+ 4.0d0*dampi2/9.0d0 + dampi3/9.0d0&
            &+ dampi4/63.0d0 + dampi5/945.0d0)*expi&
            &- termk*(1.0d0 + dampk&
            &+ 4.0d0*dampk2/9.0d0 + dampk3/9.0d0&
            &+ dampk4/63.0d0 + dampk5/945.0d0)*expk
         end if
      end if
   end if
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine dampdir  --  direct field damping coefficents  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Generates the coefficients for the direct field damping function
!> for powers of the interatomic distance.
!>
!> Core-valence charge penetration factors of orders 3, 5 and 7 for the
!> Gordon f1 or f2 model (pentyp of module mplpot).
!> @param[in] r interatomic distance (Angstrom)
!> @param[in] alphai damping exponent of site i (1/Angstrom)
!> @param[in] alphak damping exponent of site k (1/Angstrom)
!> @param[out] dmpi damping factors of site i, dmpi(3), dmpi(5), dmpi(7)
!> @param[out] dmpk damping factors of site k, dmpk(3), dmpk(5), dmpk(7)
!> @ingroup polarization
subroutine dampdir (r,alphai,alphak,dmpi,dmpk)
   use mplpot
   implicit none
   real*8 alphai,alphak
   real*8 r,eps,diff
   real*8 expi,expk
   real*8 dampi,dampk
   real*8 dampi2,dampk2
   real*8 dampi3,dampk3
   real*8 dampi4,dampk4
   real*8 dmpi(*)
   real*8 dmpk(*)
!
!
!     compute tolerance and exponential damping factors
!
   eps = 0.001d0
   diff = abs(alphai-alphak)
   dampi = alphai * r
   dampk = alphak * r
   expi = exp(-dampi)
   expk = exp(-dampk)
!
!     core-valence charge penetration damping for Gordon f1
!
   if (pentyp .eq. 'GORDON1') then
      dampi2 = dampi * dampi
      dampi3 = dampi * dampi2
      dampi4 = dampi2 * dampi2
      dmpi(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2)*expi
      dmpi(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
      &+ dampi3/6.0d0)*expi
      dmpi(7) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
      &+ dampi3/6.0d0 + dampi4/30.0d0)*expi
      if (diff .lt. eps) then
         dmpk(3) = dmpi(3)
         dmpk(5) = dmpi(5)
         dmpk(7) = dmpi(7)
      else
         dampk2 = dampk * dampk
         dampk3 = dampk * dampk2
         dampk4 = dampk2 * dampk2
         dmpk(3) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2)*expk
         dmpk(5) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0)*expk
         dmpk(7) = 1.0d0 - (1.0d0 + dampk + 0.5d0*dampk2&
         &+ dampk3/6.0d0 + dampk4/30.0d0)*expk
      end if
!
!     core-valence charge penetration damping for Gordon f2
!
   else if (pentyp .eq. 'GORDON2') then
      dampi2 = dampi * dampi
      dampi3 = dampi * dampi2
      dmpi(3) = 1.0d0 - (1.0d0 + dampi)*expi
      dmpi(5) = 1.0d0 - (1.0d0 + dampi + dampi2/3.0d0)*expi
      dmpi(7) = 1.0d0 - (1.0d0 + dampi + 0.4d0*dampi2&
      &+ dampi3/15.0d0)*expi
      if (diff .lt. eps) then
         dmpk(3) = dmpi(3)
         dmpk(5) = dmpi(5)
         dmpk(7) = dmpi(7)
      else
         dampk2 = dampk * dampk
         dampk3 = dampk * dampk2
         dmpk(3) = 1.0d0 - (1.0d0 + dampk)*expk
         dmpk(5) = 1.0d0 - (1.0d0 + dampk + dampk2/3.0d0)*expk
         dmpk(7) = 1.0d0 - (1.0d0 + dampk + 0.4d0*dampk2&
         &+ dampk3/15.0d0)*expk
      end if
   end if
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine dampmut  --  mutual field damping coefficents  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Generates the coefficients for the mutual field damping function
!> for powers of the interatomic distance.
!>
!> Valence-valence charge penetration factors of orders 3 and 5 for the
!> Gordon f1 or f2 model (pentyp of module mplpot).
!> @param[in] r interatomic distance (Angstrom)
!> @param[in] alphai damping exponent of site i (1/Angstrom)
!> @param[in] alphak damping exponent of site k (1/Angstrom)
!> @param[out] dmpik damping factors dmpik(3) and dmpik(5)
!> @ingroup polarization
subroutine dampmut (r,alphai,alphak,dmpik)
   use mplpot
   implicit none
   real*8 termi,termk
   real*8 termi2,termk2
   real*8 alphai,alphak
   real*8 alphai2,alphak2
   real*8 r,eps,diff
   real*8 expi,expk
   real*8 dampi,dampk
   real*8 dampi2,dampi3
   real*8 dampi4,dampi5
   real*8 dampk2,dampk3
   real*8 dmpik(*)
!
!
!     compute tolerance and exponential damping factors
!
   eps = 0.001d0
   diff = abs(alphai-alphak)
   dampi = alphai * r
   dampk = alphak * r
   expi = exp(-dampi)
   expk = exp(-dampk)
!
!     valence-valence charge penetration damping for Gordon f1
!
   if (pentyp .eq. 'GORDON1') then
      dampi2 = dampi * dampi
      dampi3 = dampi * dampi2
      if (diff .lt. eps) then
         dampi4 = dampi2 * dampi2
         dampi5 = dampi2 * dampi3
         dmpik(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ 7.0d0*dampi3/48.0d0&
         &+ dampi4/48.0d0)*expi
         dmpik(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0 + dampi4/24.0d0&
         &+ dampi5/144.0d0)*expi
      else
         dampk2 = dampk * dampk
         dampk3 = dampk * dampk2
         alphai2 = alphai * alphai
         alphak2 = alphak * alphak
         termi = alphak2 / (alphak2-alphai2)
         termk = alphai2 / (alphai2-alphak2)
         termi2 = termi * termi
         termk2 = termk * termk
         dmpik(3) = 1.0d0 - termi2*(1.0d0+dampi+0.5d0*dampi2)*expi&
         &- termk2*(1.0d0+dampk+0.5d0*dampk2)*expk&
         &- 2.0d0*termi2*termk*(1.0d0+dampi)*expi&
         &- 2.0d0*termk2*termi*(1.0d0+dampk)*expk
         dmpik(5) = 1.0d0 - termi2*(1.0d0+dampi+0.5d0*dampi2&
         &+dampi3/6.0d0)*expi&
         &- termk2*(1.0d0+dampk+0.5d0*dampk2&
         &+dampk3/6.00)*expk&
         &- 2.0d0*termi2*termk&
         &*(1.0+dampi+dampi2/3.0d0)*expi&
         &- 2.0d0*termk2*termi&
         &*(1.0+dampk+dampk2/3.0d0)*expk
      end if
!
!     valence-valence charge penetration damping for Gordon f2
!
   else if (pentyp .eq. 'GORDON2') then
      dampi2 = dampi * dampi
      if (diff .lt. eps) then
         dampi3 = dampi * dampi2
         dmpik(3) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2)*expi
         dmpik(5) = 1.0d0 - (1.0d0 + dampi + 0.5d0*dampi2&
         &+ dampi3/6.0d0)*expi
      else
         dampk2 = dampk * dampk
         alphai2 = alphai * alphai
         alphak2 = alphak * alphak
         termi = alphak2 / (alphak2-alphai2)
         termk = alphai2 / (alphai2-alphak2)
         dmpik(3) = 1.0d0 - termi*(1.0d0 + dampi)*expi&
         &- termk*(1.0d0 + dampk)*expk
         dmpik(5) = 1.0d0 - termi*(1.0d0 + dampi + dampi2/3.0d0)*expi&
         &- termk*(1.0d0 + dampk + dampk2/3.0d0)*expk
      end if
   end if
   return
end
!
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine damprep  --  find repulsion damping coefficents  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @brief Generates the coefficients for the Pauli repulsion damping
!> function for powers of the interatomic distance.
!>
!> Computes the overlap-like function S of the two sites and its
!> derivatives (equal or different exponents) and returns the
!> coefficients of \f$ S^2 \f$ and its derivatives.
!>
!> Reference: J. A. Rackers and J. W. Ponder, "Classical Pauli Repulsion:
!> An Anisotropic, Atomic Multipole Model", Journal of Chemical Physics
!> 150, 084104 (2019).
!> @param[in] r interatomic distance (Angstrom)
!> @param[in] r2 squared distance
!> @param[in] rr1 1/r
!> @param[in] rr3 1/r^3
!> @param[in] rr5 1/r^5
!> @param[in] rr7 1/r^7
!> @param[in] rr9 1/r^9
!> @param[in] rr11 1/r^11
!> @param[in] rorder highest odd order needed (7, 9 or 11)
!> @param[in] dmpi Pauli repulsion damping exponent of site i
!> @param[in] dmpk Pauli repulsion damping exponent of site k
!> @param[out] dmpik damping coefficients dmpik(1:rorder), odd entries
!> @ingroup nonbonded
subroutine damprep (r,r2,rr1,rr3,rr5,rr7,rr9,rr11,&
&rorder,dmpi,dmpk,dmpik)
   implicit none
   integer rorder
   real*8 r,r2,r3,r4
   real*8 r5,r6,r7,r8
   real*8 rr1,rr3,rr5
   real*8 rr7,rr9,rr11
   real*8 s,ds,d2s
   real*8 d3s,d4s,d5s
   real*8 dmpi,dmpk
   real*8 dmpi2,dmpk2
   real*8 dmpi22,dmpi23
   real*8 dmpi24,dmpi25
   real*8 dmpi26,dmpi27
   real*8 dmpk22,dmpk23
   real*8 dmpk24,dmpk25
   real*8 dmpk26
   real*8 eps,diff
   real*8 expi,expk
   real*8 dampi,dampk
   real*8 pre,term,tmp
   real*8 dmpik(*)
!
!     compute tolerance value for damping exponents
!
   eps = 0.001d0
   diff = abs(dmpi-dmpk)
!
!     treat the case where alpha damping exponents are equal
!
   if (diff .lt. eps) then
      r3 = r2 * r
      r4 = r3 * r
      r5 = r4 * r
      r6 = r5 * r
      dmpi2 = 0.5d0 * dmpi
      dampi = dmpi2 * r
      expi = exp(-dampi)
      dmpi22 = dmpi2 * dmpi2
      dmpi23 = dmpi22 * dmpi2
      dmpi24 = dmpi23 * dmpi2
      dmpi25 = dmpi24 * dmpi2
      pre = 2.0d0
      s = (r + dmpi2*r2 + dmpi22*r3/3.0d0) * expi
      ds = (dmpi22*r3 + dmpi23*r4) * expi / 3.0d0
      d2s = dmpi24 * expi * r5 / 9.0d0
      d3s = dmpi25 * expi * r6 / 45.0d0
      if (rorder .ge. 9) then
         r7 = r6 * r
         dmpi26 = dmpi25 * dmpi2
         d4s = (dmpi25*r6 + dmpi26*r7) * expi / 315.0d0
         if (rorder .ge. 11) then
            r8 = r7 * r
            dmpi27 = dmpi2 * dmpi26
            d5s = (dmpi25*r6 + dmpi26*r7 + dmpi27*r8/3.0d0)&
            &* expi / 945.0d0
         end if
      end if
!
!     treat the case where alpha damping exponents are close: the
!     unequal expressions need quadruple precision
!
   else if (diff .lt. 0.1d0) then
      call damprep_q (r,rorder,dmpi,dmpk,pre,s,ds,d2s,d3s,d4s,d5s)
!
!     treat the case where alpha damping exponents are unequal
!
   else
      r3 = r2 * r
      r4 = r3 * r
      dmpi2 = 0.5d0 * dmpi
      dmpk2 = 0.5d0 * dmpk
      dampi = dmpi2 * r
      dampk = dmpk2 * r
      expi = exp(-dampi)
      expk = exp(-dampk)
      dmpi22 = dmpi2 * dmpi2
      dmpi23 = dmpi22 * dmpi2
      dmpi24 = dmpi23 * dmpi2
      dmpk22 = dmpk2 * dmpk2
      dmpk23 = dmpk22 * dmpk2
      dmpk24 = dmpk23 * dmpk2
      term = dmpi22 - dmpk22
      pre = 128.0d0 * dmpi23 * dmpk23 / term**4
      tmp = 4.0d0 * dmpi2 * dmpk2 / term
      s = (dampi-tmp)*expk + (dampk+tmp)*expi
      ds = (dmpi2*dmpk2*r2 - 4.0d0*dmpi2*dmpk22*r/term&
      &- 4.0d0*dmpi2*dmpk2/term) * expk&
      &+ (dmpi2*dmpk2*r2 + 4.0d0*dmpi22*dmpk2*r/term&
      &+ 4.0d0*dmpi2*dmpk2/term) * expi
      d2s = (dmpi2*dmpk2*r2/3.0d0&
      &+ dmpi2*dmpk22*r3/3.0d0&
      &- (4.0d0/3.0d0)*dmpi2*dmpk23*r2/term&
      &- 4.0d0*dmpi2*dmpk22*r/term&
      &- 4.0d0*dmpi2*dmpk2/term) * expk&
      &+ (dmpi2*dmpk2*r2/3.0d0&
      &+ dmpi22*dmpk2*r3/3.0d0&
      &+ (4.0d0/3.0d0)*dmpi23*dmpk2*r2/term&
      &+ 4.0d0*dmpi22*dmpk2*r/term&
      &+ 4.0d0*dmpi2*dmpk2/term) * expi
      d3s = (dmpi2*dmpk23*r4/15.0d0&
      &+ dmpi2*dmpk22*r3/5.0d0&
      &+ dmpi2*dmpk2*r2/5.0d0&
      &- (4.0d0/15.0d0)*dmpi2*dmpk24*r3/term&
      &- (8.0d0/5.0d0)*dmpi2*dmpk23*r2/term&
      &- 4.0d0*dmpi2*dmpk22*r/term&
      &- 4.0d0/term*dmpi2*dmpk2) * expk&
      &+ (dmpi23*dmpk2*r4/15.0d0&
      &+ dmpi22*dmpk2*r3/5.0d0&
      &+ dmpi2*dmpk2*r2/5.0d0&
      &+ (4.0d0/15.0d0)*dmpi24*dmpk2*r3/term&
      &+ (8.0d0/5.0d0)*dmpi23*dmpk2*r2/term&
      &+ 4.0d0*dmpi22*dmpk2*r/term&
      &+ 4.0d0/term*dmpi2*dmpk2) * expi
      if (rorder .ge. 9) then
         r5 = r4 * r
         dmpi25 = dmpi24 * dmpi2
         dmpk25 = dmpk24 * dmpk2
         d4s = (dmpi2*dmpk24*r5/105.0d0&
         &+ (2.0d0/35.0d0)*dmpi2*dmpk23*r4&
         &+ dmpi2*dmpk22*r3/7.0d0&
         &+ dmpi2*dmpk2*r2/7.0d0&
         &- (4.0d0/105.0d0)*dmpi2*dmpk25*r4/term&
         &- (8.0d0/21.0d0)*dmpi2*dmpk24*r3/term&
         &- (12.0d0/7.0d0)*dmpi2*dmpk23*r2/term&
         &- 4.0d0*dmpi2*dmpk22*r/term&
         &- 4.0d0*dmpi2*dmpk2/term) * expk&
         &+ (dmpi24*dmpk2*r5/105.0d0&
         &+ (2.0d0/35.0d0)*dmpi23*dmpk2*r4&
         &+ dmpi22*dmpk2*r3/7.0d0&
         &+ dmpi2*dmpk2*r2/7.0d0&
         &+ (4.0d0/105.0d0)*dmpi25*dmpk2*r4/term&
         &+ (8.0d0/21.0d0)*dmpi24*dmpk2*r3/term&
         &+ (12.0d0/7.0d0)*dmpi23*dmpk2*r2/term&
         &+ 4.0d0*dmpi22*dmpk2*r/term&
         &+ 4.0d0*dmpi2*dmpk2/term) * expi
         if (rorder .ge. 11) then
            r6 = r5 * r
            dmpi26 = dmpi25 * dmpi2
            dmpk26 = dmpk25 * dmpk2
            d5s = (dmpi2*dmpk25*r6/945.0d0&
            &+ (2.0d0/189.0d0)*dmpi2*dmpk24*r5&
            &+ dmpi2*dmpk23*r4/21.0d0&
            &+ dmpi2*dmpk22*r3/9.0d0&
            &+ dmpi2*dmpk2*r2/9.0d0&
            &- (4.0d0/945.0d0)*dmpi2*dmpk26*r5/term&
            &- (4.0d0/63.0d0)*dmpi2*dmpk25*r4/term&
            &- (4.0d0/9.0d0)*dmpi2*dmpk24*r3/term&
            &- (16.0d0/9.0d0)*dmpi2*dmpk23*r2/term&
            &- 4.0d0*dmpi2*dmpk22*r/term&
            &- 4.0d0*dmpi2*dmpk2/term) * expk&
            &+ (dmpi25*dmpk2*r6/945.0d0&
            &+ (2.0d0/189.0d0)*dmpi24*dmpk2*r5&
            &+ dmpi23*dmpk2*r4/21.0d0&
            &+ dmpi22*dmpk2*r3/9.0d0&
            &+ dmpi2*dmpk2*r2/9.0d0&
            &+ (4.0d0/945.0d0)*dmpi26*dmpk2*r5/term&
            &+ (4.0d0/63.0d0)*dmpi25*dmpk2*r4/term&
            &+ (4.0d0/9.0d0)*dmpi24*dmpk2*r3/term&
            &+ (16.0d0/9.0d0)*dmpi23*dmpk2*r2/term&
            &+ 4.0d0*dmpi22*dmpk2*r/term&
            &+ 4.0d0*dmpi2*dmpk2/term) * expi
         end if
      end if
   end if
!
!     convert partial derivatives into full derivatives
!
   s = s * rr1
   ds = ds * rr3
   d2s = d2s * rr5
   d3s = d3s * rr7
   dmpik(1) = 0.5d0 * pre * s * s
   dmpik(3) = pre * s * ds
   dmpik(5) = pre * (s*d2s + ds*ds)
   dmpik(7) = pre * (s*d3s + 3.0d0*ds*d2s)
   if (rorder .ge. 9) then
      d4s = d4s * rr9
      dmpik(9) = pre * (s*d4s + 4.0d0*ds*d3s + 3.0d0*d2s*d2s)
      if (rorder .ge. 11) then
         d5s = d5s * rr11
         dmpik(11) = pre * (s*d5s + 5.0d0*ds*d4s + 10.0d0*d2s*d3s)
      end if
   end if
   return
end
!
!     "damprep_q" evaluates the overlap terms of damprep for unequal but
!     close damping exponents in quadruple precision: the expressions
!     divide by powers of the difference of their squares, and lose most
!     of the digits of double precision when the exponents differ by a
!     few thousandths
!
subroutine damprep_q (rd,rorder,dmpid,dmpkd,pred,sd,dsd,d2sd,d3sd,d4sd,d5sd)
   implicit none
   integer, parameter :: qp = selected_real_kind(30)
   integer rorder
   real*8 rd,dmpid,dmpkd,pred,sd,dsd,d2sd,d3sd,d4sd,d5sd
   real(qp) r,r2,r3,r4,r5,r6
   real(qp) s,ds,d2s,d3s,d4s,d5s
   real(qp) dmpi,dmpk,dmpi2,dmpk2
   real(qp) dmpi22,dmpi23,dmpi24,dmpi25,dmpi26
   real(qp) dmpk22,dmpk23,dmpk24,dmpk25,dmpk26
   real(qp) expi,expk,dampi,dampk,pre,term,tmp
!
   r = rd
   r2 = r * r
   dmpi = dmpid
   dmpk = dmpkd
   d4s = 0.0_qp
   d5s = 0.0_qp
      r3 = r2 * r
      r4 = r3 * r
      dmpi2 = 0.5_qp * dmpi
      dmpk2 = 0.5_qp * dmpk
      dampi = dmpi2 * r
      dampk = dmpk2 * r
      expi = exp(-dampi)
      expk = exp(-dampk)
      dmpi22 = dmpi2 * dmpi2
      dmpi23 = dmpi22 * dmpi2
      dmpi24 = dmpi23 * dmpi2
      dmpk22 = dmpk2 * dmpk2
      dmpk23 = dmpk22 * dmpk2
      dmpk24 = dmpk23 * dmpk2
      term = dmpi22 - dmpk22
      pre = 128.0_qp * dmpi23 * dmpk23 / term**4
      tmp = 4.0_qp * dmpi2 * dmpk2 / term
      s = (dampi-tmp)*expk + (dampk+tmp)*expi
      ds = (dmpi2*dmpk2*r2 - 4.0_qp*dmpi2*dmpk22*r/term&
      &- 4.0_qp*dmpi2*dmpk2/term) * expk&
      &+ (dmpi2*dmpk2*r2 + 4.0_qp*dmpi22*dmpk2*r/term&
      &+ 4.0_qp*dmpi2*dmpk2/term) * expi
      d2s = (dmpi2*dmpk2*r2/3.0_qp&
      &+ dmpi2*dmpk22*r3/3.0_qp&
      &- (4.0_qp/3.0_qp)*dmpi2*dmpk23*r2/term&
      &- 4.0_qp*dmpi2*dmpk22*r/term&
      &- 4.0_qp*dmpi2*dmpk2/term) * expk&
      &+ (dmpi2*dmpk2*r2/3.0_qp&
      &+ dmpi22*dmpk2*r3/3.0_qp&
      &+ (4.0_qp/3.0_qp)*dmpi23*dmpk2*r2/term&
      &+ 4.0_qp*dmpi22*dmpk2*r/term&
      &+ 4.0_qp*dmpi2*dmpk2/term) * expi
      d3s = (dmpi2*dmpk23*r4/15.0_qp&
      &+ dmpi2*dmpk22*r3/5.0_qp&
      &+ dmpi2*dmpk2*r2/5.0_qp&
      &- (4.0_qp/15.0_qp)*dmpi2*dmpk24*r3/term&
      &- (8.0_qp/5.0_qp)*dmpi2*dmpk23*r2/term&
      &- 4.0_qp*dmpi2*dmpk22*r/term&
      &- 4.0_qp/term*dmpi2*dmpk2) * expk&
      &+ (dmpi23*dmpk2*r4/15.0_qp&
      &+ dmpi22*dmpk2*r3/5.0_qp&
      &+ dmpi2*dmpk2*r2/5.0_qp&
      &+ (4.0_qp/15.0_qp)*dmpi24*dmpk2*r3/term&
      &+ (8.0_qp/5.0_qp)*dmpi23*dmpk2*r2/term&
      &+ 4.0_qp*dmpi22*dmpk2*r/term&
      &+ 4.0_qp/term*dmpi2*dmpk2) * expi
      if (rorder .ge. 9) then
         r5 = r4 * r
         dmpi25 = dmpi24 * dmpi2
         dmpk25 = dmpk24 * dmpk2
         d4s = (dmpi2*dmpk24*r5/105.0_qp&
         &+ (2.0_qp/35.0_qp)*dmpi2*dmpk23*r4&
         &+ dmpi2*dmpk22*r3/7.0_qp&
         &+ dmpi2*dmpk2*r2/7.0_qp&
         &- (4.0_qp/105.0_qp)*dmpi2*dmpk25*r4/term&
         &- (8.0_qp/21.0_qp)*dmpi2*dmpk24*r3/term&
         &- (12.0_qp/7.0_qp)*dmpi2*dmpk23*r2/term&
         &- 4.0_qp*dmpi2*dmpk22*r/term&
         &- 4.0_qp*dmpi2*dmpk2/term) * expk&
         &+ (dmpi24*dmpk2*r5/105.0_qp&
         &+ (2.0_qp/35.0_qp)*dmpi23*dmpk2*r4&
         &+ dmpi22*dmpk2*r3/7.0_qp&
         &+ dmpi2*dmpk2*r2/7.0_qp&
         &+ (4.0_qp/105.0_qp)*dmpi25*dmpk2*r4/term&
         &+ (8.0_qp/21.0_qp)*dmpi24*dmpk2*r3/term&
         &+ (12.0_qp/7.0_qp)*dmpi23*dmpk2*r2/term&
         &+ 4.0_qp*dmpi22*dmpk2*r/term&
         &+ 4.0_qp*dmpi2*dmpk2/term) * expi
         if (rorder .ge. 11) then
            r6 = r5 * r
            dmpi26 = dmpi25 * dmpi2
            dmpk26 = dmpk25 * dmpk2
            d5s = (dmpi2*dmpk25*r6/945.0_qp&
            &+ (2.0_qp/189.0_qp)*dmpi2*dmpk24*r5&
            &+ dmpi2*dmpk23*r4/21.0_qp&
            &+ dmpi2*dmpk22*r3/9.0_qp&
            &+ dmpi2*dmpk2*r2/9.0_qp&
            &- (4.0_qp/945.0_qp)*dmpi2*dmpk26*r5/term&
            &- (4.0_qp/63.0_qp)*dmpi2*dmpk25*r4/term&
            &- (4.0_qp/9.0_qp)*dmpi2*dmpk24*r3/term&
            &- (16.0_qp/9.0_qp)*dmpi2*dmpk23*r2/term&
            &- 4.0_qp*dmpi2*dmpk22*r/term&
            &- 4.0_qp*dmpi2*dmpk2/term) * expk&
            &+ (dmpi25*dmpk2*r6/945.0_qp&
            &+ (2.0_qp/189.0_qp)*dmpi24*dmpk2*r5&
            &+ dmpi23*dmpk2*r4/21.0_qp&
            &+ dmpi22*dmpk2*r3/9.0_qp&
            &+ dmpi2*dmpk2*r2/9.0_qp&
            &+ (4.0_qp/945.0_qp)*dmpi26*dmpk2*r5/term&
            &+ (4.0_qp/63.0_qp)*dmpi25*dmpk2*r4/term&
            &+ (4.0_qp/9.0_qp)*dmpi24*dmpk2*r3/term&
            &+ (16.0_qp/9.0_qp)*dmpi23*dmpk2*r2/term&
            &+ 4.0_qp*dmpi22*dmpk2*r/term&
            &+ 4.0_qp*dmpi2*dmpk2/term) * expi
         end if
      end if
   pred = pre
   sd = s
   dsd = ds
   d2sd = d2s
   d3sd = d3s
   d4sd = d4s
   d5sd = d5s
end subroutine damprep_q
!
