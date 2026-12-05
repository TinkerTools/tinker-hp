!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  subroutine baoab  --  baoab Langevin molecular dynamics step  ##
!     ##                                                                  ##
!     ######################################################################
!
!
!     "baoab" performs a single molecular dynamics time step
!     via the respa-baoab recursion formula
!
!     literature references:
!
!     Efficient molecular dynamics using geodesic integration
!     and solvent-solute splitting B. Leimkuhler and C. Matthews,
!     Proceedings of the Royal Society A, 472: 20160138, 2016
!
!     D. D. Humphreys, R. A. Friesner and B. J. Berne, "A Multiple-
!     Time-Step Molecular Dynamics Algorithm for Macromolecules",
!     Journal of Physical Chemistry, 98, 6885-6892 (1994)
!
!     X. Qian and T. Schlick, "Efficient Multiple-Time-Step Integrators
!     with Distance-Based Force Splitting for Particle-Mesh-Ewald
!     Molecular Dynamics Simulations", Journal of Chemical Physics,
!     115, 4019-4029 (2001)
!
!
#include "tinker_macro.h"
subroutine baoabrespa (istep,dt)
   use atomsMirror, only: integrate_pos,integrate_vel,save_atoms_pos
   use bath, only: atmsph,use_piston
   use cutoff, only: use_list
   use domdec, only: nbloc,rank
   use deriv    , only:info_forces,cBond,cNBond,ftot_l,comm_forces&
      &,save_total_forces,restore_total_forces
   use energi, only: calc_e,info_energy,reduceen,reducefast
   use freeze, only: use_rattle
   use inform, only: abort,deb_Atom,deb_Energy,deb_Force,info_minmax_pva
   use mdstuf1, only: derivs,ealt,ekin,eksum,eml,epot,etot,pres,stress,temp,viralt
   use mdevice  , only: main_work
   use moldyn, only: a,aalt,dshort,nalt,stepfast
   use parallel, only: commpos, commposrec, commposrespa, reassign_respa
   use potent, only: use_ml_embedding,use_mlpot
   use tinMemory, only: prmem_requestm
   use utils    , only: set_to_zero1m
   use utilbaoab, only: apply_a_piston,apply_b_piston,apply_langevin_thermostat,&
      &apply_o_piston,set_langevin_thermostat_coeff
   use virial, only: use_virial,vir,zero_virial
   use spectra, only: compute_dipole,full_dipole,ir,save_dipole_respa
   use tinheader, only: re_p
   implicit none
   real(r_p), intent(in) :: dt
   integer, intent(in) :: istep
   integer i,j,k,iglob
   real(r_p) dt_x,factor
   real(r_p) dta,dta_2,dt_2
   real(r_p) part1,part2
   real(r_p), allocatable, save :: dip(:,:),dipind(:,:)
   real(8) time0,time1
   logical save_pred
!
!     set some time values for the dynamics integration
!
   dt_2  = 0.5_re_p * dt
   dta   = dt / dshort
   dta_2 = 0.5_re_p * dta

   if (istep.eq.1) then
      allocate(dip(3,nalt),dipind(3,nalt))
!$acc enter data create(dip,dipind)
      if (use_piston) pres = atmsph
      call set_langevin_thermostat_coeff(dta)
   end if
   if(use_ml_embedding) use_mlpot=.FALSE.
!
!     find quarter step velocities and half step positions via baoab recursion
!
   call integrate_vel( a,dt_2 )
!
   if (use_rattle) call rattle2(dt)
   if (use_rattle) call save_atoms_pos
   !initialize virial from fast-evolving potential energy terms
   if (use_virial) call zero_virial(viralt)

   if (use_piston) then
      call apply_a_piston(dt_2,-1,.false.)
      call apply_o_piston(dt)
      if (use_rattle) call rattle_drift(dt_2)
   end if
!
!     respa inner loop
!
   do stepfast = 1, nalt
!
!     find fast-evolving velocities and positions via BAOAB recursion
!
      call integrate_vel( aalt,dta_2 )
!
      if (use_rattle) call rattle2 (dta)
      if (use_rattle) call save_atoms_pos
!
      call integrate_pos( dta_2 )
!
      if (use_rattle) call rattle_drift(dta_2)

      call apply_langevin_thermostat(dta)
!
      if (use_rattle) call rattle2_novir(dta)
      if (use_rattle) call save_atoms_pos
!
      call integrate_pos( dta_2 )
!
      if (use_rattle) call rattle_drift(dta_2)
!
!       Reassign the particules that have changed of domain
!
!       -> real space
      call reassign_respa(stepfast,nalt)
!
!       communicate positions
!
      call commposrespa(stepfast.ne.nalt)
!
      if (.not.ftot_l) then
         call prmem_requestm(derivs,3,nbloc,async=.true.)
         call set_to_zero1m(derivs,3*nbloc,main_work%queue)
      end if
!
      call mechanicsteprespa(istep,.true.)
      call allocsteprespa(.true.)
!
!     get the fast-evolving potential energy and atomic forces
!
      call gradfast ( ealt,derivs )
!
!       communicate forces
!
      call comm_forces( derivs,cBond )
!
!     Debug print information
!
!     the debug dump prints the terms summed over the processes
      if (deb_Energy) call reduceen(ealt)
      if (deb_Energy)call info_energy(rank)
      if (deb_Force) call info_forces(cBond)
      if (deb_Atom)  call info_minmax_pva
!
!     use Newton's second law to get fast-evolving accelerations;
!     update fast-evolving velocities using the Verlet recursion
!
      call integrate_vel( derivs,aalt,dta_2 )
!
!     velocity correction after the half kick (time step of the full kick,
!     as the other integrators) and centripetal part of the constraint
!     virial from the last drift
      if (use_rattle) then
         call rattle2 (dta)
         call rattle_add_drift
      end if
!
!     increment average virial from fast-evolving potential terms
!
      if (use_virial) then
!$acc parallel loop collapse(2) async(main_work%queue) present(vir,viralt)
         do i = 1,3; do j = 1,3
               viralt(j,i) = viralt(j,i) + vir(j,i)/dshort
            end do; end do
      end if

      if (ir .and. stepfast<nalt) then
!          call rotpolegpu
         call compute_dipole(dip(:,stepfast)&
            &,dipind(:,stepfast),.FALSE.)
      end if
   end do
!
!     MPI : sum the energy and virial of the inner steps
!
   if (.not.deb_Energy.and.(calc_e.or.use_virial)) call reducefast(ealt,viralt)

   if (use_piston) then
      if (use_rattle)  call save_atoms_pos
      call apply_a_piston(dt_2,-1,.false.)
      if (use_rattle) call rattle_drift(dt_2)
   end if
!
!     Reassign the particules that have changed of domain: in real space
!     the last fast step did it and sent the positions to the whole halo;
!     only the Langevin piston has moved them since
!
!     -> real space
   if (use_piston) call reassign_respa(nalt,nalt)
!
!     -> reciprocal space
   call reassignpme(.false.)
!
!     communicate positions
!
   if (use_piston) call commposrespa(.false.)
   call commposrec
!
   call reinitnl(istep)
!
   call mechanicsteprespa(istep,.false.)

   call allocsteprespa(.false.)
!
!     rebuild the neighbor lists
!
   if (use_list) call nblist(istep)
!
   if (.not.ftot_l) then
      call prmem_requestm(derivs,3,nbloc,async=.true.)
      call set_to_zero1m(derivs,3*nbloc,main_work%queue)
   end if
!
!     get the slow-evolving potential energy and atomic forces
!
   call gradslow (epot,derivs)
!
!     if necessary, communicate some forces
!
   call comm_forces( derivs,cNBond )
!
!     MPI : get total energy
!
   if (calc_e.or.use_virial) call reduceen(epot)

   call grad_embd_slow(istep,eml,epot,derivs)
!
!     use Newton's second law to get the next accelerations;
!     find the full-step velocities using the BAOAB recursion
!
   call integrate_vel( derivs,a,dt_2 )
!
!     Debug print information
!
   if (deb_Energy) call info_energy(rank)
   if (deb_Force)  call info_forces(cNBond)
   if (deb_Atom)   call info_minmax_pva
   if (abort)   __TINKER_FATAL__
!
!     find the constraint-corrected full-step velocities; with the piston,
!     the last drift is its own, after the inner loop: its centripetal
!     constraint virial joins the slow one
!
   if (use_rattle) then
      call rattle2 (dt)
      if (use_piston) call rattle_add_drift
   end if
!
!     total potential and virial from sum of fast and slow parts
!
   if (calc_e.or.use_virial) then
!$acc serial async(main_work%queue) present(epot,ealt)
      epot = epot + ealt
!$acc end serial
   end if
   if (use_virial) then
!$acc serial async(main_work%queue) present(vir,viralt)
      do i = 1,3; do j = 1,3
            vir(j,i) = vir(j,i) + viralt(j,i)
         end do; end do
!$acc end serial
   end if
!
   call temper   (dt,eksum,ekin,temp)
   call pressure (dt,ekin,pres,stress,istep)
   call pressure2 (epot,temp)
   if(ir) then
      call compute_dipole(dip(:,nalt)&
         &,dipind(:,nalt),full_dipole)
!$acc update host(dip,dipind) async
!$acc wait
      call save_dipole_respa(dip,dipind)
   endif
!
!     total energy is sum of kinetic and potential energies
!
   if (calc_e) then
!$acc serial async present(etot,epot,eksum)
      etot = eksum + epot
!$acc end serial
   end if
!
!     kick the piston with the pressure of the step before the restart
!     file saves its state
!
   if (use_piston) then
!$acc update host(pres,stress) async
!$acc wait
      call apply_b_piston(dt,pres,stress)
   end if
!
!     compute statistics and save trajectory for this step
!
   call mdsave (istep,dt,epot)
   call mdrestgpu (istep)
   call mdstat (istep,dt,etot,epot,eksum,temp,pres)

   if (use_piston) call ddpme3dnpt(1.0_re_p,istep)

end
