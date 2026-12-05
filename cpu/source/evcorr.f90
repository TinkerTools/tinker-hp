!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine evcorr  --  long range vdw energy correction  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file evcorr.f90
!> @brief Long range van der Waals and dispersion corrections to the energy and virial.
!
!> @brief Long range van der Waals correction to the energy, via numerical integration.
!>
!> Integrates the pair energy (Lennard-Jones, buffered 14-7, or \f$-C_6/r^6\f$ for
!> mode 'DISP'), times one minus the switching taper below off, from the taper start
!> cut (or off, if the taper starts beyond it) to 100 Angstrom over all pairs of vdw
!> types (dispersion: atom classes) counted in the system (nvt, ivt, jvt), with the
!> lambda decoupling or annihilation of the mutated atoms, and divides by the box
!> volume. The type counts and the integrals of each pair of types come
!> from evcorr_table, so a call only redoes the lambda weights and the volume. Only
!> rank 0 computes it; the other processes and nonperiodic systems get zero.
!>
!> Reference: M. P. Allen and D. J. Tildesley, "Computer Simulation of Liquids, 2nd
!> Ed.", Oxford University Press, 2017, Section 2.8.
!> @param[in] mode switching function to use ('VDW' or 'DISP', see switch)
!> @param[out] elrc long range energy correction (kcal/mol)
!> @ingroup nonbonded
subroutine evcorr (mode,elrc)
   use bound
   use boxes
   use domdec
   use inform
   use iounit
   use math
   use mutant
   use vdw
   use vdwpot
   implicit none
   integer i,k,ip
   real*8 elrc
   real*8 fi,fk,fim,fkm,fik
   real*8 vlam1
   character*11 mode
!
   if (deb_Path) write(iout,*), 'evcorr '
!
!
!
!     zero out the long range van der Waals correction
!
   elrc = 0.0d0
!
!     only the master computes the vdw correction
!
   if (rank.ne.0) return
!
!     only applicable if periodic boundaries are in use
!
   if (.not. use_bounds)  return
!
!     set the coefficients for the switching function, and the type
!     counts and pair integrals
!
   call switch (mode)
   call evcorr_table (mode)
   vlam1 = 1.0d0 - vlambda
!
!     find the correction energy via double loop search
!
   ip = 0
   do i = 1, nvt
      fi = 4.0d0 * pi * dble(jvt(i))
      fim = 4.0d0 * pi * dble(vcorrmvt(i))
      do k = i, nvt
         ip = ip + 1
         fk = dble(jvt(k))
         fkm = dble(vcorrmvt(k))
!
!     set decoupling or annihilation for intraligand interactions
!
         if (vcouple .eq. 0) then
            fik = fi*fk - vlam1*(fim*(fk-fkm)+(fi-fim)*fkm)
         else
            fik = vlambda*fi*fk + vlam1*(fi-fim)*(fk-fkm)
         end if
         if (k .eq. i)  fik = 0.5d0 * fik
         elrc = elrc + fik*vcorretot(ip)
      end do
   end do
   elrc = elrc / volbox
   return
end
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine evcorr1  --  long range vdw energy & virial  ##
!     ##                                                          ##
!     ##############################################################
!
!
!
!> @brief Long range van der Waals correction to the energy and virial, via numerical
!> integration.
!>
!> Same as evcorr, with the integrals of the derivative of the pair energy for the
!> virial. Only rank 0 computes it; the other processes and nonperiodic systems get
!> zero.
!>
!> Reference: M. P. Allen and D. J. Tildesley, "Computer Simulation of Liquids, 2nd
!> Ed.", Oxford University Press, 2017, Section 2.8.
!> @param[in] mode switching function to use ('VDW' or 'DISP', see switch)
!> @param[out] elrc long range energy correction (kcal/mol)
!> @param[out] vlrc long range correction to each diagonal virial component (kcal/mol)
!> @ingroup nonbonded
subroutine evcorr1 (mode,elrc,vlrc)
   use bound
   use boxes
   use deriv, only: delambdav
   use domdec
   use inform
   use iounit
   use math
   use mutant
   use potent, only: use_lambdadyn
   use vdw
   use vdwpot
   implicit none
   integer i,k,ip
   real*8 elrc,vlrc,dlrc
   real*8 fi,fk,fim,fkm,fik,dfik
   real*8 vlam1
   character*11 mode
!
   if (deb_Path) write(iout,*), 'evcorr1 '
!
!
!     zero out the long range van der Waals corrections
!
   elrc = 0.0d0
   vlrc = 0.0d0
   dlrc = 0.0d0
!
!     only the master computes the vdw correction
!
   if (rank.ne.0) return
!
!     only applicable if periodic boundaries are in use
!
   if (.not. use_bounds)  return
!
!     set the coefficients for the switching function, and the type
!     counts and pair integrals
!
   call switch (mode)
   call evcorr_table (mode)
   vlam1 = 1.0d0 - vlambda
!
!     find the van der Waals energy via double loop search
!
   ip = 0
   do i = 1, nvt
      fi = 4.0d0 * pi * dble(jvt(i))
      fim = 4.0d0 * pi * dble(vcorrmvt(i))
      do k = i, nvt
         ip = ip + 1
         fk = dble(jvt(k))
         fkm = dble(vcorrmvt(k))
!
!     set decoupling or annihilation for intraligand interactions
!
         if (vcouple .eq. 0) then
            fik = fi*fk - vlam1*(fim*(fk-fkm)+(fi-fim)*fkm)
            dfik = fim*(fk-fkm) + (fi-fim)*fkm
         else
            fik = vlambda*fi*fk + vlam1*(fi-fim)*(fk-fkm)
            dfik = fi*fk - (fi-fim)*(fk-fkm)
         end if
         if (k .eq. i) then
            fik = 0.5d0 * fik
            dfik = 0.5d0 * dfik
         end if
         elrc = elrc + fik*vcorretot(ip)
         vlrc = vlrc + fik*vcorrvtot(ip)
         dlrc = dlrc + dfik*vcorretot(ip)
      end do
   end do
   elrc = elrc / volbox
   vlrc = vlrc / (3.0d0*volbox)
!
!     the correction is linear in vlambda: its derivative for lambda
!     dynamics (delambdav is summed over the processes on the master)
!
   if (use_lambdadyn)  delambdav = delambdav + dlrc/volbox
   return
end
!
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine evcorr_table  --  long range correction tables  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @brief Type counts and pair integrals of the long range van der Waals correction.
!>
!> Counts the vdw types of the atoms (for mode 'DISP' their classes, with the C6 of
!> dspsix) and their frequencies (nvt, ivt, jvt) and the mutated atoms of each type
!> (vcorrmvt), and integrates for each pair of types i<=k (by rows) the pair energy
!> and its derivative, times one minus the switching taper below off, times r**2 and
!> r**3 from min(cut,off) to 100 Angstrom (vcorretot, vcorrvtot). They depend on
!> neither the box nor lambda, so they are only redone when vcorrok is false (reset
!> by kvdw and when the mutated atoms change) or when the switching mode, cut or off
!> differ from those of the tables. Called by evcorr and
!> evcorr1 on rank 0 after switch(mode).
!> @param[in] mode switching function in use ('VDW' or 'DISP', see switch)
!> @ingroup nonbonded
subroutine evcorr_table (mode)
   use atmtyp
   use atoms
   use kdsp
   use mutant
   use potent
   use shunt
   use vdw
   use vdwpot
   implicit none
   integer i,j,k,it,kt,ip
   integer nstep,ndelta
   real*8 etot,vtot
   real*8 range,rdelta,rstart
   real*8 e,de,eps
   real*8 offset
   real*8 taper,dtaper
   real*8 rv,rv2,rv6,rv7
   real*8 r,r2,r3
   real*8 r6,r7
   real*8 cik,p6,p12
   real*8 rho,tau,tau7
   real*8 dtau,gtau
   character*11 mode
!
   if (vcorrok .and. mode.eq.vcorrmode .and. cut.eq.vcorrcut&
   &.and. off.eq.vcorroff)  return
!
!     set number of steps and range for numerical integration; the
!     pairs are complete up to the cutoff when the taper starts at or
!     beyond it (TRUNCATE), so integrate from min(cut,off)
!
   nstep = 2
   range = 100.0d0
   rstart = min(cut,off)
   ndelta = int(dble(nstep)*(range-rstart))
   rdelta = (range-rstart) / dble(ndelta)
   offset = rstart - 0.5d0*rdelta
!
!     perform dynamic allocation of some arrays
!
   if (allocated(vcorrmvt)) then
      if (size(vcorrmvt).ne.n) deallocate (vcorrmvt)
   end if
   if (.not.allocated(vcorrmvt)) allocate (vcorrmvt(n))
!
!     count the number of vdw types (dispersion: atom classes) and
!     their frequencies
!
   nvt = 0
   do i = 1, n
      if (mode(1:4) .eq. 'DISP') then
         it = class(i)
      else
         it = jvdw(i)
      end if
      do k = 1, nvt
         if (ivt(k) .eq. it) then
            jvt(k) = jvt(k) + 1
            if (mut(i))  vcorrmvt(k) = vcorrmvt(k) + 1
            goto 10
         end if
      end do
      nvt = nvt + 1
      ivt(nvt) = it
      jvt(nvt) = 1
      vcorrmvt(nvt) = 0
      if (mut(i))  vcorrmvt(nvt) = 1
10    continue
   end do
   if (allocated(vcorretot)) deallocate (vcorretot)
   if (allocated(vcorrvtot)) deallocate (vcorrvtot)
   allocate (vcorretot(nvt*(nvt+1)/2))
   allocate (vcorrvtot(nvt*(nvt+1)/2))
!
!     integrate the pair energy and its derivative of each pair of types
!
   ip = 0
   do i = 1, nvt
      it = ivt(i)
      do k = i, nvt
         kt = ivt(k)
         ip = ip + 1
         if (mode(1:4) .eq. 'DISP') then
            cik = dspsix(it) * dspsix(kt)
         else
            rv = radmin(kt,it)
            eps = epsilon(kt,it)
            rv2 = rv * rv
            rv6 = rv2 * rv2 * rv2
            rv7 = rv6 * rv
         end if
         etot = 0.0d0
         vtot = 0.0d0
         do j = 1, ndelta
            r = offset + dble(j)*rdelta
            r2 = r * r
            r3 = r2 * r
            r6 = r3 * r3
            r7 = r6 * r
            e = 0.0d0
            de = 0.0d0
            if (mode(1:4) .eq. 'DISP') then
               e = -cik / r6
               de = 6.0d0 * cik / r7
            else if (vdwtyp .eq. 'LENNARD-JONES') then
               p6 = rv6 / r6
               p12 = p6 * p6
               e = eps * (p12 - 2.0d0*p6)
               de = eps * (p12-p6) * (-12.0d0/r)
            else if (vdwtyp .eq. 'BUFFERED-14-7') then
               rho = r7 + ghal*rv7
               tau = (dhal+1.0d0) / (r+dhal*rv)
               tau7 = tau**7
               dtau = tau / (dhal+1.0d0)
               gtau = eps*tau7*r6*(ghal+1.0d0)*(rv7/rho)**2
               e = eps * rv7 * tau7 * ((ghal+1.0d0)*rv7/rho-2.0d0)
               de = -7.0d0 * (dtau*e+gtau)
            end if
            if (r .lt. off) then
               call taper5 (r,taper,dtaper)
               de = de*(1.0d0-taper) - e*dtaper
               e = e*(1.0d0-taper)
            end if
            etot = etot + e*rdelta*r2
            vtot = vtot + de*rdelta*r3
         end do
         vcorretot(ip) = etot
         vcorrvtot(ip) = vtot
      end do
   end do
   vcorrok = .true.
   vcorrmode = mode
   vcorrcut = cut
   vcorroff = off
   return
end
