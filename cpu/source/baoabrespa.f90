!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  subroutine baoabrespa  --  BAOAB-RESPA Langevin dynamics step   ##
!     ##                                                                  ##
!     ######################################################################
!
!> @file baoabrespa.f90
!> @brief BAOAB-RESPA Langevin integrator (bonded/non-bonded split), one time step.
!
!> @brief Performs a single molecular dynamics time step via the BAOAB-RESPA
!> recursion formula.
!>
!> The slow forces (gradslow, accelerations a) give the outer half kicks of
!> dt/2; in between, nalt inner BAOAB steps of dta = dt/nalt with the fast
!> forces (gradfast, accelerations aalt), the Langevin thermostat (O block)
!> acting in the inner steps. The fast energy ealt and the averaged fast
!> virial viralt are added to epot and vir. With a Langevin piston, the
!> volume moves at both ends of the inner loop, the lists of neighboring
!> processes are rebuilt for the new box every ineigup steps (ddpme3dnpt,
!> before the atoms are reassigned) and the piston is kicked by dt at the
!> end of the step. Collective over COMM_TINKER.
!>
!> References: B. Leimkuhler and C. Matthews, "Efficient molecular dynamics
!> using geodesic integration and solvent-solute splitting", Proc. R. Soc. A
!> 472, 20160138 (2016).
!> D. D. Humphreys, R. A. Friesner and B. J. Berne, "A Multiple-Time-Step
!> Molecular Dynamics Algorithm for Macromolecules", J. Phys. Chem. 98,
!> 6885-6892 (1994).
!> X. Qian and T. Schlick, "Efficient Multiple-Time-Step Integrators with
!> Distance-Based Force Splitting for Particle-Mesh-Ewald Molecular Dynamics
!> Simulations", J. Chem. Phys. 115, 4019-4029 (2001).
!> @param[in] istep index of the current time step
!> @ingroup dynamics
subroutine baoabrespa (istep)
   use atmtyp
   use atoms
   use bath
   use cutoff
   use domdec
   use deriv
   use energi
   use freeze
   use inform
   use iounit
   use mdstuf
   use moldyn
   use mpi
   use timestat
   use tortor
   use units
   use usage
   use virial
   use spectra
   use utilbaoab
   use mdstuf1
   implicit none
   integer, intent(in) :: istep
   integer i,iglob,stepfast
   real*8 dta,dta_2,dt_2
   real*8 time0,time1
   real*8 dip(3,nalt),dipind(3,nalt)
!
   if (deb_Path) write(iout,*), 'baoabrespa '
!

   if (istep.eq.1) then
      pres=atmsph
   end if
   time0 = mpi_wtime()
!
!     set some time values for the dynamics integration
!
   dt_2  = 0.5d0 * dt
   dta   = dt / dshort
   dta_2 = 0.5d0 * dta
!
!     find quarter step velocities and half step positions via baoab recursion
!
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         v(:,iglob) = v(:,iglob) + dt_2*a(:,iglob)
      end if
   end do
!
   if (use_rattle) call rattle2(dt_2)
!     initialize virial from fast-evolving potential energy terms
   viralt(:,:)=0.0d0

   if(use_piston) then
      call apply_a_piston(dt_2,-1,.FALSE.)
      call apply_o_piston(dt)
   endif
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
!
!     respa inner loop
!
   do stepfast = 1, nalt
!
!     find fast-evolving velocities and positions via BAOAB recursion
!
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            v(:,iglob) = v(:,iglob) + dta_2*aalt(:,iglob)
         end if
      end do
!
      if (use_rattle)  call rattle2 (dta_2)
!
      call apply_a_block(dta_2)
      call apply_o_block(dta)
      call apply_a_block(dta_2)
!
!       Reassign the particules that have changed of domain
!
!       -> real space
      call reassignrespa(stepfast,nalt)
!
!       communicate positions
!
      call commposrespa(stepfast.ne.nalt)
      !call commposrespa(.TRUE.)
!
      if(allocated(derivs)) deallocate(derivs)
      allocate(derivs(3,nbloc))
      derivs(:,:)=0.d0
!
      call mechanic_up_para_respa(istep,.true.)
      call allocsteprespa(.true.)
!
!     get the fast-evolving potential energy and atomic forces
!
      call gradfast (ealt,derivs)
!
!       communicate forces
!
      call commforcesrespa(derivs,.true.)
!
!     use Newton's second law to get fast-evolving accelerations;
!     update fast-evolving velocities using the Verlet recursion
!
      do i = 1, nloc
         iglob = glob(i)
         if (use(iglob)) then
            aalt(:,iglob) = -convert *&
            &derivs(:,i) / mass(iglob)
            v(:,iglob) = v(:,iglob) + aalt(:,iglob)*dta_2
         end if
      end do
      deallocate(derivs)
!
!     constraint-corrected velocities after the kick of dta_2, and the
!     centripetal part of the constraint virial from the last drift
!     (vir holds the contributions of this process)
!
      if (use_rattle) then
         call rattle2_inner (dta)
         if (rank.eq.0)  vir = vir + virdrift
      end if
!
!     Debug print information
!
      if (deb_Energy)call info_energy(rank)
      if (deb_Force) call info_forces(cBond)
      if (deb_Atom)  call info_minmax_pva
!
!     increment average virial from fast-evolving potential terms
      viralt(:,:)=viralt(:,:)+vir(:,:)/dshort

      if(ir .and. stepfast<nalt) then
         !call rotpole
         call compute_dipole(dip(:,stepfast)&
         &,dipind(:,stepfast),.FALSE.)
      endif
   end do
!
!     MPI : sum the fast energy and virial over the processes, once
!
   call reducefast(ealt,viralt)

   if(use_piston) call apply_a_piston(dt_2,-1,.FALSE.)
!
!     Reassign the particules that have changed of domain: in real space
!     the last fast step did it and sent the positions to the whole halo;
!     only the Langevin piston has moved them since. Every ineigup steps,
!     first rebuild the lists of neighboring processes for the new box
!     (apply_a_piston only scales the domains), as baoab does
!
!     -> real space
!
   time0 = mpi_wtime()
   if (use_piston) then
      call ddpme3dnpt(1.d0,istep)
      call reassignrespa(nalt,nalt)
   end if
!
!     -> reciprocal space
   call reassignpme(.false.)
!
!     communicate positions
!
   if (use_piston) call commposrespa(.false.)
   call commposrec
   time1 = mpi_wtime()
   timecommpos = timecommpos + time1 - time0
!
!
   time0 = mpi_wtime()
   call reinitnl(istep)
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
   time0 = mpi_wtime()
!
   call mechanic_up_para_respa(istep,.false.)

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
   if(allocated(derivs)) deallocate(derivs)
   allocate(derivs(3,nbloc))
   derivs = 0d0
   time1 = mpi_wtime()
   timeinte = timeinte + time1 - time0
!
!     get the slow-evolving potential energy and atomic forces
!
   time0 = mpi_wtime()
   call gradslow (epot,derivs)
   time1 = mpi_wtime()
   timegrad = timegrad + time1 - time0
!
!     communicate forces
!
   time0 = mpi_wtime()
   call commforcesrespa(derivs,.false.)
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
!     use Newton's second law to get the next accelerations;
!     find the full-step velocities using the BAOAB recursion
!
   time0 = mpi_wtime()
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         a(:,iglob) = -convert * derivs(:,i)/mass(iglob)
         v(:,iglob) = v(:,iglob) + dt_2*a(:,iglob)
      end if
   end do
!
!     find the constraint-corrected full-step velocities
!
   if (use_rattle)  call rattle2 (dt)
!
!     Debug print information
!
   if (deb_Energy) call info_energy(rank)
   if (deb_Force)  call info_forces(cNBond)
   if (deb_Atom)   call info_minmax_pva
!
!     total potential and virial from sum of fast and slow parts
!
   epot = epot + ealt
   vir = vir + viralt

   time1 = mpi_wtime()
   timeinte = timeinte + time1 - time0
!
   time0 = mpi_wtime()
   call temper (eksum,ekin,temp)
   call pressure (dt,ekin,pres,stress,istep)
   call pressure2 (epot,temp)
   if(ir) then
      call compute_dipole(dip(:,nalt)&
      &,dipind(:,nalt),full_dipole)
      call save_dipole_respa(dip,dipind)
   endif
   if(use_piston) then
      call apply_b_piston(dt,pres,stress)
   endif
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
   call mdsave (istep,epot,derivs)
   call mdrest (istep)
   call mdstat (istep,etot,epot,eksum,temp,pres)
   time1 = mpi_wtime()
   timeinte = timeinte + time1-time0
   return
end
