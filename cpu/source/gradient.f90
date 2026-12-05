!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine gradient  --  find energy & gradient components  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file gradient.f90
!> @brief Total potential energy and gradient, summed over the terms in use.
!
!> @brief Calls the routines computing the potential energy and its first
!> derivatives with respect to the Cartesian coordinates, and sums them.
!>
!> Zeroes the energy components (eb, ea, ...), the gradients of the terms
!> in use (only the rows isub(1:nsub) when gradsub), the lambda
!> derivatives and the virial, then calls the QM/MM hook, the charge
!> flux, the bonded, van der Waals, electrostatic, polarization, charge
!> transfer and miscellaneous terms. The total energy is stored in esum
!> and the total gradient in desum (debond for the bonded terms) and
!> added to derivs. Colvars and PLUMED biases are applied last when in
!> use. The energy is the local contribution of this process: the terms
!> are summed over the processes by the caller (reduceen). Stops if the energy is
!> NaN.
!> @param[out] energy total potential energy of this process (kcal/mol)
!> @param[in,out] derivs gradient (kcal/mol/Angstrom) of the nbloc atoms,
!>                       incremented with the total gradient
!> @ingroup optimization
subroutine gradient (energy,derivs)
   use sizes
   use deriv
   use domdec
   use energi
   use inter
   use inform
   use iounit
   use mutant
   use potent
   use qmmm, only: use_qmmm_hook
   use timestat
   use vdwpot
   use virial
   use mpi
#ifdef PLUMED
   use atoms
   use atmtyp
   use boxes
   use plumed
#endif
#ifdef COLVARS
   use colvars
#endif
   implicit none
#ifdef PLUMED
   integer iglob,iloc
   real*8 pl_box(3,3)
#endif
   real*8 energy
   real*8 derivs(3,nbloc)
   real*8 time0,time1
   integer i,k
   logical isnan
   time0 = mpi_wtime()
!
   if (deb_Path) write(iout,*), 'gradient '
!
!
!
!     zero out each of the potential energy components
!
   eb = 0.0d0
   ea = 0.0d0
   eba = 0.0d0
   eub = 0.0d0
   eaa = 0.0d0
   eopb = 0.0d0
   eopd = 0.0d0
   eid = 0.0d0
   eit = 0.0d0
   et = 0.0d0
   ept = 0.0d0
   eat = 0.0d0
   ebt = 0.0d0
   ett = 0.0d0
   ev = 0.0d0
   er = 0d0
   edsp = 0d0
   ect = 0d0
   ec = 0.0d0
   em = 0.0d0
   ep = 0.0d0
   eg = 0.0d0
   ensmd = 0.0d0
   ex = 0.0d0
!
!     zero out the first derivative components of the terms in use;
!     the others are neither written nor summed
!
   if (gradsub) then
      call clear_rows
   else
      if (use_bond) deb = 0d0
      if (use_angle) dea = 0d0
      if (use_strbnd) deba = 0d0
      if (use_urey) deub = 0d0
      if (use_angang) deaa = 0d0
      if (use_opbend) deopb = 0d0
      if (use_opdist) deopd = 0d0
      if (use_improp) deid = 0d0
      if (use_imptor) deit = 0d0
      if (use_tors) det = 0d0
      if (use_pitors) dept = 0d0
      if (use_angtor) deat = 0d0
      if (use_strtor) debt = 0d0
      if (use_tortor) dett = 0d0
      if (use_vdw) dev = 0d0
      if (use_repuls) der = 0d0
      if (use_disp) dedsp = 0d0
      if (use_chgtrn) dect = 0d0
      if (use_charge) dec = 0d0
      if (use_mpole) dem = 0d0
      if (use_polar) dep = 0d0
      if (use_geom) deg = 0d0
      if (use_smd_velconst.or.use_smd_forconst) desmd = 0d0
      if (use_extra) dex = 0d0
   end if
   delambdae = 0d0
   delambdav = 0d0
   delambda = 0d0
!
!     zero out the virial and the intermolecular energy
!
   vir = 0d0
!      virsave = 0d0
   einter = 0.0d0
   time1 = mpi_wtime()
   timecleargrad = timecleargrad + time1-time0
!
!     QM and QM-MM part of a QM/MM run, before the MM polarization that
!     uses the field of the QM region
!
   if (use_qmmm_hook) call qmmm_hook(.true.)
!
!     alter partial charges and multipoles for charge flux
!
   if (use_chgflx)  call alterchg
!
!     call the local geometry energy and gradient routines
!
   time0 = mpi_wtime()
   if (use_bond)  call ebond1
   if (use_strbnd)  call estrbnd1
   if (use_urey)  call eurey1
   if (use_angang)  call eangang1
   if (use_opbend)  call eopbend1
   if (use_opdist)  call eopdist1
   if (use_improp)  call eimprop1
   if (use_imptor)  call eimptor1
   if (use_tors)  call etors1
   if (use_pitors)  call epitors1
   if (use_strtor)  call estrtor1
   if (use_angtor)  call eangtor1
   if (use_tortor)  call etortor1
   if (use_angle)  call eangle1
   time1 = mpi_wtime()
   timebonded = timebonded + time1-time0
!
!     call the van der Waals energy and gradient routines
!
   time0 = mpi_wtime()
   if (use_vdw) then
      if (vdwtyp .eq. 'LENNARD-JONES')  call elj1
      if (vdwtyp .eq. 'BUFFERED-14-7')  call ehal1
   end if
   if (use_repuls)  call erepel1
   if (use_disp)  call edisp1
   time1 = mpi_wtime()
   timevdw = timevdw + time1-time0
!
!     call the electrostatic energy and gradient routines
!
   time0 = mpi_wtime()
   if (use_charge) call echarge1
   if (use_mpole)  call empole1
   time1 = mpi_wtime()
   timeelec = timeelec + time1-time0
   time0 = mpi_wtime()
   if (use_polar)  call epolar1
   time1 = mpi_wtime()
   timepolar = timepolar + time1-time0

   if (use_chgtrn)  call echgtrn1
!
!     call any miscellaneous energy and gradient routines
!
   if (use_geom)  call egeom1
   if (use_extra)  call extra1
   if (use_qmmm_hook) call qmmm_hook_add(.true.)
!
   if (use_smd_velconst .or. use_smd_forconst) call esmd1
!
!     sum up to get the total energy and first derivatives
!
   time0 = mpi_wtime()
   esum = eit + eopd + eopb + eaa + eub + eba + ea + eb + em + ep&
   &+ ec + ev + er + edsp + ect +et + ept + eat + ebt + ett&
   &+ eg + ex + eid + ensmd
   energy = esum
!
   call sumgrad (desum,debond)
!
   if (gradsub) then
      do k = 1, nsub
         i = isub(k)
         derivs(:,i) = derivs(:,i) + desum(:,i)
      end do
   else
      derivs(:,1:nbloc) = derivs(:,1:nbloc) + desum(:,1:nbloc)
   end if
!
!     check for an illegal value for the total energy
!
   if (isnan(esum)) then
      write (iout,10)
10    format (/,' GRADIENT  --  Illegal Value for the Total',&
      &' Potential Energy')
      call fatal
   end if
#ifdef COLVARS
   if (use_colvars) then
      call prepare_colvars
!
!       only the master does colvars computations
!
      if (rank.eq.0) call compute_colvars_tinker()
      energy = esum
      call distrib_colvars(derivs)
   end if
#endif

#ifdef PLUMED
   if (lplumed) then
      pl_force = 0.0d0
      pl_virial = 0.d0 ! replace with actual virial
      pl_epot = energy

      ncount = ncount + 1
      do iloc = 1, nloc
         iglob = glob(iloc)
         pl_glob(iloc) = glob(iloc) - 1
         pl_pos(1,iloc) = x(iglob)
         pl_pos(2,iloc) = y(iglob)
         pl_pos(3,iloc) = z(iglob)
         pl_mass( iloc) = mass(iglob)
      enddo
!
! local number of atoms and their global indices
      call plumed_f_gcmd("setAtomsNlocal"//char(0),nloc)
      call plumed_f_gcmd("setAtomsGatindex"//char(0),pl_glob)
!
! local counter of the step (could be replaces)
      call plumed_f_gcmd("setStep"//char(0),ncount)
!
! local masses, positions and forces
      call plumed_f_gcmd("setMasses"//char(0),pl_mass)
      call plumed_f_gcmd("setPositions"//char(0),pl_pos)
      call plumed_f_gcmd("setForces"//char(0),pl_force)
!
! cell vectors: PLUMED reads a C (row-major) array whose row i is lattice
! vector i, which is the row lvec(i,:) here, so pass the transpose
      pl_box = transpose(lvec)
      call plumed_f_gcmd("setBox"//char(0),pl_box)
!
! virial should be both input and out
! unclear if the PLUMED virial is correct
      call plumed_f_gcmd("setVirial"//char(0),pl_virial)
!
! potential energy as collective variable
      call plumed_f_gcmd("setEnergy"//char(0),pl_epot)
!
! actual calculation
      call plumed_f_gcmd("calc"//char(0),0)
      vir(1,1) = vir(1,1) + pl_virial(1,1)
      vir(2,1) = vir(2,1) + pl_virial(1,2)
      vir(3,1) = vir(3,1) + pl_virial(1,3)
      vir(1,2) = vir(1,2) + pl_virial(2,1)
      vir(2,2) = vir(2,2) + pl_virial(2,2)
      vir(3,2) = vir(3,2) + pl_virial(2,3)
      vir(1,3) = vir(1,3) + pl_virial(3,1)
      vir(2,3) = vir(2,3) + pl_virial(3,2)
      vir(3,3) = vir(3,3) + pl_virial(3,3)
!
! unpdate local derivatives
! pl_force is in kcal/mol/A; no conversion should be needed
      derivs(:,1:nloc) = derivs(:,1:nloc) - pl_force(:,1:nloc)
   endif
#endif
   time1 = mpi_wtime()
   timecleargrad = timecleargrad + time1-time0
   return
end
!
!> @brief Adds the gradients of the terms in use into the total gradient,
!> and those of the bonded terms into the bonded gradient.
!>
!> The sum follows the order of the whole sum (adding the zero gradients
!> of the other terms would leave the result unchanged); with gradsub
!> only the rows isub(1:nsub) are summed.
!> @param[out] desum total gradient (kcal/mol/Angstrom), local atoms
!> @param[out] debond gradient of the bonded terms (kcal/mol/Angstrom)
!> @ingroup optimization
subroutine sumgrad (desum,debond)
   use deriv, only: deaa,deba,dea,deb,dec,dem,deopb,deopd,deid,dep,&
   &dev,der,dedsp,dect,deub,deit,det,dept,deat,debt,dett,deg,dex,desmd
   use deriv, only: gradsub,nsub,isub
   use domdec, only: nbloc
   use potent
   implicit none
   real*8 desum(3,*),debond(3,*)
   real*8 s,b
   integer i,j,ii,nrow
!
   nrow = nbloc
   if (gradsub)  nrow = nsub
   do ii = 1, nrow
      i = ii
      if (gradsub)  i = isub(ii)
      do j = 1, 3
         s = 0d0
         if (use_angang) s = s + deaa(j,i)
         if (use_strbnd) s = s + deba(j,i)
         if (use_angle) s = s + dea(j,i)
         if (use_bond) s = s + deb(j,i)
         if (use_charge) s = s + dec(j,i)
         if (use_mpole) s = s + dem(j,i)
         if (use_opbend) s = s + deopb(j,i)
         if (use_opdist) s = s + deopd(j,i)
         if (use_improp) s = s + deid(j,i)
         if (use_polar) s = s + dep(j,i)
         if (use_vdw) s = s + dev(j,i)
         if (use_repuls) s = s + der(j,i)
         if (use_disp) s = s + dedsp(j,i)
         if (use_chgtrn) s = s + dect(j,i)
         if (use_urey) s = s + deub(j,i)
         if (use_imptor) s = s + deit(j,i)
         if (use_tors) s = s + det(j,i)
         if (use_pitors) s = s + dept(j,i)
         if (use_angtor) s = s + deat(j,i)
         if (use_strtor) s = s + debt(j,i)
         if (use_tortor) s = s + dett(j,i)
         if (use_geom) s = s + deg(j,i)
         if (use_extra) s = s + dex(j,i)
         if (use_smd_velconst.or.use_smd_forconst) s = s + desmd(j,i)
         desum(j,i) = s
         b = 0d0
         if (use_angang) b = b + deaa(j,i)
         if (use_strbnd) b = b + deba(j,i)
         if (use_angle) b = b + dea(j,i)
         if (use_bond) b = b + deb(j,i)
         if (use_opbend) b = b + deopb(j,i)
         if (use_opdist) b = b + deopd(j,i)
         if (use_improp) b = b + deid(j,i)
         if (use_urey) b = b + deub(j,i)
         if (use_imptor) b = b + deit(j,i)
         if (use_tors) b = b + det(j,i)
         if (use_pitors) b = b + dept(j,i)
         if (use_angtor) b = b + deat(j,i)
         if (use_strtor) b = b + debt(j,i)
         if (use_tortor) b = b + dett(j,i)
         if (use_geom) b = b + deg(j,i)
         debond(j,i) = b
      end do
   end do
end
!
!> @brief Zeroes the derivatives of the terms in use on the rows
!> isub(1:nsub) only.
!>
!> In the fast RESPA steps the bonded terms of a process only act on its
!> atoms and on the bonded halo.
!> @ingroup optimization
subroutine clear_rows
   use deriv
   use potent
   implicit none
   if (use_bond) call clr(deb)
   if (use_angle) call clr(dea)
   if (use_strbnd) call clr(deba)
   if (use_urey) call clr(deub)
   if (use_angang) call clr(deaa)
   if (use_opbend) call clr(deopb)
   if (use_opdist) call clr(deopd)
   if (use_improp) call clr(deid)
   if (use_imptor) call clr(deit)
   if (use_tors) call clr(det)
   if (use_pitors) call clr(dept)
   if (use_angtor) call clr(deat)
   if (use_strtor) call clr(debt)
   if (use_tortor) call clr(dett)
   if (use_vdw) call clr(dev)
   if (use_repuls) call clr(der)
   if (use_disp) call clr(dedsp)
   if (use_chgtrn) call clr(dect)
   if (use_charge) call clr(dec)
   if (use_mpole) call clr(dem)
   if (use_polar) call clr(dep)
   if (use_geom) call clr(deg)
   if (use_smd_velconst.or.use_smd_forconst) call clr(desmd)
   if (use_extra) call clr(dex)
contains
   !> @brief Zeroes the rows isub(1:nsub) of one gradient array.
   !> @param[in,out] d gradient array of one term (kcal/mol/Angstrom)
   !> @ingroup optimization
   subroutine clr(d)
   real*8 d(3,*)
   integer k
   do k = 1, nsub
      d(1,isub(k)) = 0d0
      d(2,isub(k)) = 0d0
      d(3,isub(k)) = 0d0
   end do
   end subroutine
end
