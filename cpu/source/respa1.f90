!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine respa1  --  r-RESPA1 molecular dynamics step  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file respa1.f90
!> @brief Three-level r-RESPA1 multiple time step integrator (bonded / short range
!> nonbonded / long range nonbonded split).
!
!> @brief Performs a single multiple time step molecular dynamics step using the
!> reversible reference system propagation algorithm (r-RESPA) via a Verlet
!> core with the potential split into fast-, intermediate- and slow-evolving
!> portions.
!>
!> The outer time step dt is split into dinter intermediate steps
!> (respaint1, short range nonbonded terms), each split in turn into fast
!> steps of length dt/dinter/dshort (respafast1, valence terms). The slow
!> part (gradslow1) is the long range nonbonded part.
!>
!> Literature references:
!>
!> D. D. Humphreys, R. A. Friesner and B. J. Berne, "A Multiple-
!> Time-Step Molecular Dynamics Algorithm for Macromolecules",
!> Journal of Physical Chemistry, 98, 6885-6892 (1994)
!>
!> X. Qian and T. Schlick, "Efficient Multiple-Time-Step Integrators
!> with Distance-Based Force Splitting for Particle-Mesh-Ewald
!> Molecular Dynamics Simulations", Journal of Chemical Physics,
!> 115, 4019-4029 (2001)
!>
!> Ruhong Zhou, Edward Harder, Huafeng Xu and B. J. Berne,
!> "Efficient multiple time step method for use with Ewald and
!> particle mesh Ewald for large biomolecular systems",
!> J. Chem. Phys. 115, 2348-2358 (2001)
!> @param[in] istep index of the time step
!> @ingroup dynamics
subroutine respa1(istep)
   use atmtyp
   use atoms
   use cutoff
   use deriv
   use domdec
   use freeze
   use inform
   use iounit
   use mdstuf
   use moldyn
   use timestat
   use units
   use usage
   use virial
   use mpi
   implicit none
   integer i,j,iglob
   integer istep
   real*8 dt_2
   real*8 dta,dta_2,dta2
   real*8 epot,etot
   real*8 eksum
   real*8 temp,pres
   real*8 ealt
   real*8 ekin(3,3)
   real*8 stress(3,3)
   real*8 viralt(3,3)
   real*8 time0,time1
   real*8, allocatable :: derivs(:,:)
   time0 = mpi_wtime()
!
   if (deb_Path) write(iout,*), 'respa1 '
!
!     set some time values for the dynamics integration
!
   dt_2 = 0.5d0 * dt
   dta = dt / dinter
   dta_2 = 0.5d0 * dta
!
   dta2 = dta / dshort
!
!     store the current atom positions, then find half-step
!     velocities via velocity Verlet recursion
!
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         do j = 1, 3
            v(j,iglob) = v(j,iglob) + a(j,iglob)*dt_2
         end do
      end if
   end do
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
!     find intermediate-evolving velocities and positions via velocity Verlet recursion
!
   call respaint1(ealt,viralt,dta,dta2)
!
!     Reassign the particules that have changed of domain
!
!     -> reciprocal space
!
   time0 = mpi_wtime()
   call reassignpme(.false.)
   time1 = mpi_wtime()
   timereneig = timereneig + time1 - time0
!
!     communicate positions
!
   time0 = mpi_wtime()
   call commposrec
   time1 = mpi_wtime()
   timecommpos = timecommpos + time1 - time0
!
   time0 = mpi_wtime()
   call reinitnl(istep)
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
   time0 = mpi_wtime()
   call mechanic_up_para_respa1(istep,2)
   time1 = mpi_wtime()
   timeparam = timeparam + time1 - time0

   time0 = mpi_wtime()
   call allocsteprespa(.false.)
   time1 = mpi_wtime()
   timeinte = timeinte + time1 - time0
!
!     rebuild the neighbor lists
!
   time0 = mpi_wtime()
   if (use_list) call nblist(istep)
   time1 = mpi_wtime()
   timenl = timenl + time1 - time0
!
   time0 = mpi_wtime()
   allocate (derivs(3,nbloc))
   derivs = 0d0
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
!     get the slow-evolving potential energy and atomic forces
!
   time0 = mpi_wtime()
   call gradslow1 (epot,derivs)
   time1 = mpi_wtime()
   timegrad = timegrad + time1 - time0
!
!     communicate some forces
!
   time0 = mpi_wtime()
   call commforcesrespa1(derivs,2)
   time1 = mpi_wtime()
   timecommforces = timecommforces + time1-time0
!
!     MPI : get total energy
!
   time0 = mpi_wtime()
   call reduceen(epot)
   time1 = mpi_wtime()
   timered = timered + time1 - time0
!
!     Debug print information
!
   if(deb_Energy) call info_energy(rank)
   if(deb_Force)  call info_forces(cNBond)
   if(deb_Atom)   call info_minmax_pva
!
!     make half-step temperature and pressure corrections
!
   time0 = mpi_wtime()
   call temper2 (temp)
   time1 = mpi_wtime()
   timetp = timetp + time1-time0
!
!     use Newton's second law to get the slow accelerations;
!     find full-step velocities using velocity Verlet recursion
!
   time0 = mpi_wtime()
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         do j = 1, 3
            a(j,iglob) = -convert * derivs(j,i) / mass(iglob)
            v(j,iglob) = v(j,iglob) + a(j,iglob)*dt_2
         end do
      end if
   end do
!
!     find the constraint-corrected full-step velocities
!
   if (use_rattle)  call rattle2 (dt)
!
!     total potential and virial from sum of fast and slow parts
!
   epot = epot + ealt
   do i = 1, 3
      do j = 1, 3
         vir(j,i) = vir(j,i) + viralt(j,i)
      end do
   end do
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
!     make full-step temperature and pressure corrections
!
   time0 = mpi_wtime()
   call temper (eksum,ekin,temp)
   call pressure (dt,ekin,pres,stress,istep)
!
!     Monte Carlo barostat, with the full (fast + intermediate + slow)
!     potential energy of the current positions, as compared by pmonte
!     to energy()
!
   call pressure2 (epot,temp)
   time1 = mpi_wtime()
   timetp = timetp + time1-time0
!
!     total energy is sum of kinetic and potential energies
!
   time0 = mpi_wtime()
   etot = eksum + epot
!
!     compute statistics and save trajectory for this step
!
   call mdstat (istep,etot,epot,eksum,temp,pres)
   call mdsave (istep,epot,derivs)
   call mdrest (istep)
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
!     perform deallocation of some local arrays
!
   deallocate (derivs)
   return
end
!
!
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine gradfast1  --  fast energy & gradient components  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @brief Calculates the potential energy and first derivatives for the
!> fast-evolving local valence potential energy terms.
!>
!> The nonbonded terms, the neighbor lists, Colvars, PLUMED and the SMD
!> bias (applied with the slow forces only) are switched off around the
!> call to gradient. When the bonded halo is used (and the
!> process is not a reciprocal-space-only process), only the rows of the
!> process and its bonded halo are computed (gradsub).
!> @param[out] energy potential energy of the fast terms (kcal/mol)
!> @param[out] derivs gradient of the fast terms (kcal/mol/Angstrom)
!> @ingroup dynamics
subroutine gradfast1(energy,derivs)
   use cutoff
   use deriv, only: gradsub
   use domdec, only: rank,ndir
   use inform
   use iounit
   use potent
#ifdef COLVARS
   use colvars
#endif
#ifdef PLUMED
   use plumed
#endif
   implicit none
   real*8 energy
   real*8 derivs(3,*)
   logical save_vdw,save_charge
   logical save_mpole,save_polar
   logical save_repuls,save_disp,save_chgtrn
   logical save_list
   logical save_smdvel,save_smdfor
   logical bonded_halo_used
#ifdef COLVARS
   logical save_colvars
#endif
#ifdef PLUMED
   logical save_plumed
#endif
!
   if (deb_Path) write(iout,*), 'gradfast1 '
!
!     save the original state of slow-evolving potentials
!
   save_vdw = use_vdw
   save_charge = use_charge
   save_mpole = use_mpole
   save_polar = use_polar
   save_repuls = use_repuls
   save_disp = use_disp
   save_chgtrn = use_chgtrn
   save_list = use_list
   save_smdvel = use_smd_velconst
   save_smdfor = use_smd_forconst
#ifdef COLVARS
   save_colvars = use_colvars
#endif
#ifdef PLUMED
   save_plumed = lplumed
#endif
!
!     turn off slow-evolving nonbonded potential energy terms
!
   use_vdw = .false.
   use_charge = .false.
   use_mpole = .false.
   use_polar = .false.
   use_repuls = .false.
   use_disp = .false.
   use_chgtrn = .false.
   use_list = .false.
   use_smd_velconst = .false.
   use_smd_forconst = .false.
#ifdef COLVARS
   use_colvars = .false.
#endif
#ifdef PLUMED
   lplumed = .false.
#endif
!
!     get energy and gradient for fast-evolving potential terms, on the
!     atoms of the process and its bonded halo when the fast exchanges
!     are restricted to it
!
   gradsub = bonded_halo_used() .and.&
   &.not.(use_pmecore .and. rank.gt.ndir-1)
   if (gradsub)  call grad_sub_rows
   call gradient (energy,derivs)
   gradsub = .false.
!
!     restore the original state of slow-evolving potentials
!
   use_vdw = save_vdw
   use_charge = save_charge
   use_mpole = save_mpole
   use_polar = save_polar
   use_repuls = save_repuls
   use_disp = save_disp
   use_chgtrn = save_chgtrn
   use_list = save_list
   use_smd_velconst = save_smdvel
   use_smd_forconst = save_smdfor
#ifdef COLVARS
   use_colvars = save_colvars
#endif
#ifdef PLUMED
   lplumed = save_plumed
#endif
   return
end
!
!     ##########################################################################
!     ##                                                                      ##
!     ##  subroutine gradint1  --  intermediate energy & gradient components  ##
!     ##                                                                      ##
!     ##########################################################################
!
!
!> @brief Calculates the potential energy and first derivatives for the
!> intermediate-evolving potential energy terms (short range real space
!> nonbonded interactions).
!>
!> The valence terms, the reciprocal space and self terms, Colvars, PLUMED
!> and the SMD bias are switched off, the short range real space flags are switched
!> on and the polarization solver settings are replaced by their short
!> range values (polalgshort, tcg*short) around the call to gradient.
!> The polarization gradient (dep) and energy (ep) are then saved in desave
!> and esave, to be subtracted by gradslow1.
!> @param[out] energy potential energy of the intermediate terms (kcal/mol)
!> @param[out] derivs gradient of the intermediate terms (kcal/mol/Angstrom)
!> @ingroup dynamics
subroutine gradint1 (energy,derivs)
   use cutoff
   use deriv
   use energi
   use inform
   use iounit
   use polpot
   use potent
#ifdef COLVARS
   use colvars
#endif
#ifdef PLUMED
   use plumed
#endif
   implicit none
   real*8 energy
   real*8 derivs(3,*)
   real*8 save_tcgomega
   logical save_bond,save_angle
   logical save_strbnd,save_urey
   logical save_angang,save_opbend
   logical save_opdist,save_improp
   logical save_imptor,save_tors
   logical save_pitors,save_strtor
   logical save_angtor
   logical save_tortor,save_geom
   logical save_extra
   logical save_smdvel,save_smdfor
   logical save_mrec,save_disprec
   logical save_prec,save_crec
   integer save_polalg,save_tcgorder
   logical save_tcgprec,save_tcgguess,save_tcgpeek
#ifdef COLVARS
   logical save_colvars
#endif
#ifdef PLUMED
   logical save_plumed
#endif
!
   if (deb_Path) write(iout,*), 'gradint1 '
!
!
!     save the original state of fast-evolving potentials
!
   save_bond = use_bond
   save_angle = use_angle
   save_strbnd = use_strbnd
   save_urey = use_urey
   save_angang = use_angang
   save_opbend = use_opbend
   save_opdist = use_opdist
   save_improp = use_improp
   save_imptor = use_imptor
   save_tors = use_tors
   save_pitors = use_pitors
   save_strtor = use_strtor
   save_angtor = use_angtor
   save_tortor = use_tortor
   save_geom = use_geom
   save_extra = use_extra
   save_smdvel = use_smd_velconst
   save_smdfor = use_smd_forconst
   save_crec = use_crec
   save_mrec = use_mrec
   save_prec = use_prec
   save_disprec = use_disprec
   save_polalg = polalg
   save_tcgorder = tcgorder
   save_tcgprec = tcgprec
   save_tcgguess = tcgguess
   save_tcgpeek = tcgpeek
   save_tcgomega = tcgomega
#ifdef COLVARS
   save_colvars = use_colvars
#endif
#ifdef PLUMED
   save_plumed = lplumed
#endif
!
!     turn off fast-evolving valence potential energy terms
!
   use_bond = .false.
   use_angle = .false.
   use_strbnd = .false.
   use_urey = .false.
   use_angang = .false.
   use_opbend = .false.
   use_opdist = .false.
   use_improp = .false.
   use_imptor = .false.
   use_tors = .false.
   use_pitors = .false.
   use_strtor = .false.
   use_angtor = .false.
   use_tortor = .false.
   use_geom = .false.
   use_extra = .false.
   use_smd_velconst = .false.
   use_smd_forconst = .false.
   use_crec = .false.
   use_mrec = .false.
   use_prec = .false.
   use_disprec = .false.
   use_cself = .false.
   use_mself = .false.
   use_pself = .false.
   use_dispself = .false.
   use_cshortreal = .true.
   use_mpoleshortreal = .true.
   use_vdwshort = .true.
   use_polarshortreal = .true.
   use_repulsshort = .true.
   use_dispshort = .true.
   use_dispshortreal = .true.
   use_chgtrnshort = .true.
   polalg = polalgshort
   tcgorder = tcgordershort
   tcgprec = tcgprecshort
   tcgguess = tcgguessshort
   tcgpeek = tcgpeekshort
   tcgomega = tcgomegashort
#ifdef COLVARS
   use_colvars = .false.
#endif
#ifdef PLUMED
   lplumed = .false.
#endif
!
!     get energy and gradient for slow-evolving potential terms
!
   call gradient (energy,derivs)
!
!     restore the original state of fast-evolving potentials
!
   use_bond = save_bond
   use_angle = save_angle
   use_strbnd = save_strbnd
   use_urey = save_urey
   use_angang = save_angang
   use_opbend = save_opbend
   use_opdist = save_opdist
   use_improp = save_improp
   use_imptor = save_imptor
   use_tors = save_tors
   use_pitors = save_pitors
   use_strtor = save_strtor
   use_angtor = save_angtor
   use_tortor = save_tortor
   use_geom = save_geom
   use_extra = save_extra
   use_smd_velconst = save_smdvel
   use_smd_forconst = save_smdfor
   use_crec = save_crec
   use_mrec = save_mrec
   use_prec = save_prec
   use_disprec = save_disprec
   use_cself = .true.
   use_mself = .true.
   use_pself = .true.
   use_dispself = .true.
   use_cshortreal = .false.
   use_mpoleshortreal = .false.
   use_vdwshort = .false.
   use_polarshortreal = .false.
   use_repulsshort = .false.
   use_dispshort = .false.
   use_dispshortreal = .false.
   use_chgtrnshort = .false.
   polalg = save_polalg
   tcgorder = save_tcgorder
   tcgprec = save_tcgprec
   tcgguess = save_tcgguess
   tcgpeek = save_tcgpeek
   tcgomega = save_tcgomega
#ifdef COLVARS
   use_colvars = save_colvars
#endif
#ifdef PLUMED
   lplumed = save_plumed
#endif
!
!
!     also save the values of the short range real space forces
!     (gradient only zeroes dep when polarization is used)
!
   if (use_polar) then
      desave = dep
   else
      desave = 0d0
   end if
   esave = ep
   return
end
!
!
!     ###################################################################
!     ##                                                               ##
!     ##  subroutine gradslow1  --  slow energy & gradient components  ##
!     ##                                                               ##
!     ###################################################################
!
!
!> @brief Calculates the potential energy and first derivatives for the
!> slow-evolving nonbonded potential energy terms (long range part).
!>
!> The valence terms are switched off and the long range flags switched on
!> around the call to gradient. The short range polarization energy,
!> gradient and virial saved during the intermediate steps (esave, desave,
!> virsave/dinter) are then subtracted, and the saved values reset to zero.
!> @param[out] energy potential energy of the slow terms (kcal/mol)
!> @param[out] derivs gradient of the slow terms (kcal/mol/Angstrom)
!> @ingroup dynamics
subroutine gradslow1 (energy,derivs)
   use cutoff
   use deriv
   use domdec
   use energi
   use inform
   use iounit
   use moldyn
   use potent
   use virial
   implicit none
   real*8 energy
   real*8 derivs(3,*)
   logical save_bond,save_angle
   logical save_strbnd,save_urey
   logical save_angang,save_opbend
   logical save_opdist,save_improp
   logical save_imptor,save_tors
   logical save_pitors,save_strtor
   logical save_angtor
   logical save_tortor,save_geom
   logical save_extra
!
   if (deb_Path) write(iout,*), 'gradslow1 '
!
!     save the original state of fast-evolving potentials
!
   save_bond = use_bond
   save_angle = use_angle
   save_strbnd = use_strbnd
   save_urey = use_urey
   save_angang = use_angang
   save_opbend = use_opbend
   save_opdist = use_opdist
   save_improp = use_improp
   save_imptor = use_imptor
   save_tors = use_tors
   save_pitors = use_pitors
   save_strtor = use_strtor
   save_angtor = use_angtor
   save_tortor = use_tortor
   save_geom = use_geom
   save_extra = use_extra
!
!     turn off fast-evolving valence potential energy terms
!
   use_bond = .false.
   use_angle = .false.
   use_strbnd = .false.
   use_urey = .false.
   use_angang = .false.
   use_opbend = .false.
   use_opdist = .false.
   use_improp = .false.
   use_imptor = .false.
   use_tors = .false.
   use_pitors = .false.
   use_strtor = .false.
   use_angtor = .false.
   use_tortor = .false.
   use_geom = .false.
   use_extra = .false.
   use_vdwlong = .true.
   use_clong = .true.
   use_mpolelong = .true.
   use_repulslong = .true.
   use_displong = .true.
   use_chgtrnlong = .true.

!
!     get energy and gradient for slow-evolving potential terms
!
   call gradient (energy,derivs)
!
!     restore the original state of fast-evolving potentials
!
   use_bond = save_bond
   use_angle = save_angle
   use_strbnd = save_strbnd
   use_urey = save_urey
   use_angang = save_angang
   use_opbend = save_opbend
   use_opdist = save_opdist
   use_improp = save_improp
   use_imptor = save_imptor
   use_tors = save_tors
   use_pitors = save_pitors
   use_strtor = save_strtor
   use_angtor = save_angtor
   use_tortor = save_tortor
   use_geom = save_geom
   use_extra = save_extra
   use_vdwlong = .false.
   use_clong = .false.
   use_mpolelong = .false.
   use_repulslong = .false.
   use_displong = .false.
   use_chgtrnlong = .false.
!
!     substract the previously stored short range energy and forces
!
   esum = esum - esave
   energy = energy - esave
   desum = desum - desave
   derivs(:,1:nloc) = derivs(:,1:nloc) - desave(:,1:nloc)
   vir = vir - virsave/dinter
   esave = 0d0
   virsave = 0d0
   desave = 0d0


   return
end
!
!> @brief Finds the intermediate-evolving velocities and positions via nalt
!> velocity Verlet steps on the intermediate potential.
!>
!> Each intermediate step does the fast steps (respafast1), computes the
!> intermediate forces with gradint1 and communicates them, then updates
!> the velocities. The energy and averaged virial of the fast and
!> intermediate terms are summed over the processes once at the end
!> (reducefast).
!> @param[out] ealt fast plus intermediate potential energy of the last
!>                  intermediate step, summed over the processes (kcal/mol)
!> @param[out] viralt fast plus intermediate virial averaged over the
!>                    intermediate steps, summed over the processes
!> @param[in] dta intermediate time step (ps)
!> @param[in] dta2 fast time step (ps)
!> @ingroup dynamics
subroutine respaint1(ealt,viralt,dta,dta2)
   use atmtyp
   use atoms
   use cutoff
   use deriv
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use potent
   use timestat
   use units
   use usage
   use virial
   use mpi
   implicit none
   integer i,j,k,iglob
   real*8 dta,dta_2,dta2
   real*8 ealt,ealt2
   real*8 time0,time1
   real*8, allocatable :: derivs(:,:)
   real*8 viralt(3,3),viralt2(3,3)
   time0 = mpi_wtime()
   dta_2 = 0.5d0 * dta
!
   if (deb_Path) write(iout,*), 'respaint1 '
!
!
!     initialize virial from fast-evolving potential energy terms
!
   do i = 1, 3
      do j = 1, 3
         viralt(j,i) = 0.0d0
      end do
   end do
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0

   do k = 1, nalt
      time0 = mpi_wtime()
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               v(j,iglob) = v(j,iglob) + aalt(j,iglob)*dta_2
            end do
         end if
      end do
      time1 = mpi_wtime()
      timeinte = timeinte + time1-time0
!
!     find fast-evolving velocities and positions via velocity Verlet recursion
!
      call respafast1(ealt2,viralt2,dta2)
!
      time0 = mpi_wtime()
      call mechanic_up_para_respa1(-1,1)
      time1 = mpi_wtime()
      timeparam = timeparam + time1 - time0
!
      time0 = mpi_wtime()
      allocate (derivs(3,nbloc))
      derivs = 0d0

      if (allocated(desave)) deallocate (desave)
      allocate (desave(3,nbloc))
      time1 = mpi_wtime()
      timeinte = timeinte + time1 - time0
!
!     get the fast-evolving potential energy and atomic forces
!
      time0 = mpi_wtime()
      call gradint1(ealt,derivs)
      time1 = mpi_wtime()
      timegrad = timegrad + time1 - time0
!
!      communicate forces
!
      time0 = mpi_wtime()
      call commforcesrespa1(derivs,1)
      time1 = mpi_wtime()
      timecommforces = timecommforces + time1-time0
!
!     Debug print information
!
      if(deb_Energy) call info_energy(rank)
      if(deb_Force ) call info_forces(cSNBond)
      if(deb_Atom  ) call info_minmax_pva
!
!     use Newton's second law to get fast-evolving accelerations;
!     update fast-evolving velocities using the Verlet recursion
!
      time0 = mpi_wtime()
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               aalt(j,iglob) = -convert *&
               &derivs(j,i) / mass(iglob)
               v(j,iglob) = v(j,iglob) + aalt(j,iglob)*dta_2
            end do
         end if
      end do
      deallocate (derivs)
      if (use_rattle)  call rattle2_inner (dta)
!
!     increment average virial from fast-evolving potential terms
!
      ealt = ealt + ealt2
      do i = 1, 3
         do j = 1, 3
            viralt(j,i) = viralt(j,i) + (viralt2(j,i) +&
            &vir(j,i))/dinter
         end do
      end do
      time1 = mpi_wtime()
      timeinte = timeinte + time1-time0
      if (use_lambdadyn.and.k.ne.nalt) then
         delambdaesave = 0d0
         delambdavsave = 0d0
      end if
   end do
!
!     MPI : sum the fast and intermediate energy and virial over the
!     processes, once
!
   time0 = mpi_wtime()
   call reducefast(ealt,viralt)
   time1 = mpi_wtime()
   timered = timered + time1 - time0
   return
end
!
!> @brief Finds the fast-evolving velocities and positions via nalt2
!> velocity Verlet steps on the fast (valence) potential.
!>
!> Each step moves the atoms (with RATTLE if constraints are used),
!> reassigns and communicates the real space atoms, computes the fast
!> forces with gradfast1 and communicates them, then updates the velocities.
!> @param[out] ealt local fast potential energy of the last fast step (kcal/mol)
!> @param[out] viralt local fast virial averaged over the fast steps
!> @param[in] dta fast time step (ps)
!> @ingroup dynamics
subroutine respafast1(ealt,viralt,dta)
   use atmtyp
   use atoms
   use cutoff
   use deriv
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use timestat
   use units
   use usage
   use virial
   use mpi
   implicit none
   integer i,j,k,iglob
   real*8 dta,dta_2
   real*8 ealt
   real*8 time0,time1
   real*8, allocatable :: derivs(:,:)
   real*8 viralt(3,3)
   time0 = mpi_wtime()
   dta_2 = 0.5d0 * dta
!
   if (deb_Path) write(iout,*), 'respafast1 '
!
!
!     initialize virial from fast-evolving potential energy terms
!
   do i = 1, 3
      do j = 1, 3
         viralt(j,i) = 0.0d0
      end do
   end do
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0

   do k = 1, nalt2
      time0 = mpi_wtime()
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               v(j,iglob) = v(j,iglob) + aalt2(j,iglob)*dta_2
            end do
            xold(iglob) = x(iglob)
            yold(iglob) = y(iglob)
            zold(iglob) = z(iglob)
            x(iglob) = x(iglob) + v(1,iglob)*dta
            y(iglob) = y(iglob) + v(2,iglob)*dta
            z(iglob) = z(iglob) + v(3,iglob)*dta
         end if
      end do
      if (use_rattle)  call rattle (dta)
      time1 = mpi_wtime()
      timeinte = timeinte + time1-time0
!
!       Reassign the particules that have changed of domain
!
!       -> real space
!
      time0 = mpi_wtime()
      call reassignrespa(k,nalt2)
      time1 = mpi_wtime()
      timereneig = timereneig + time1 - time0
!
!       communicate positions
!
      time0 = mpi_wtime()
      call commposrespa(k.ne.nalt2)
      time1 = mpi_wtime()
      timecommpos = timecommpos + time1 - time0
!
      time0 = mpi_wtime()
      allocate (derivs(3,nbloc))
      derivs = 0d0
      time1 = mpi_wtime()
      timeinte = timeinte + time1-time0
!
      time0 = mpi_wtime()
      if (k.eq.nalt2) call mechanic_up_para_respa1(-1,0)
      time1 = mpi_wtime()
      timeparam = timeparam + time1 - time0
      time0 = mpi_wtime()
      if (k.eq.nalt2) call allocsteprespa(.true.)
      time1 = mpi_wtime()
      timeinte = timeinte + time1 - time0
!
!     get the fast-evolving potential energy and atomic forces
!
      time0 = mpi_wtime()
      call gradfast1(ealt,derivs)
      time1 = mpi_wtime()
      timegrad = timegrad + time1 - time0
!
!       communicate forces
!
      time0 = mpi_wtime()
      call commforcesrespa1(derivs,0)
      time1 = mpi_wtime()
      timecommforces = timecommforces + time1-time0
!
!     Debug print information
!
      if(deb_Energy) call info_energy(rank)
      if(deb_Force)  call info_forces(cBond)
      if(deb_Atom)   call info_minmax_pva
!
!     use Newton's second law to get fast-evolving accelerations;
!     update fast-evolving velocities using the Verlet recursion
!
      time0 = mpi_wtime()
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            do j = 1, 3
               aalt2(j,iglob) = -convert *&
               &derivs(j,i) / mass(iglob)
               v(j,iglob) = v(j,iglob) + aalt2(j,iglob)*dta_2
            end do
         end if
      end do
      deallocate (derivs)
      if (use_rattle)  call rattle2_inner (dta)
!
!     increment average virial from fast-evolving potential terms
!
      do i = 1, 3
         do j = 1, 3
            viralt(j,i) = viralt(j,i) + vir(j,i)/dshort
         end do
      end do
      time1 = mpi_wtime()
      timeinte = timeinte + time1 - time0
   end do
   return
end
