!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine mechanic  --  initialize molecular mechanics  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file mechanic.f90
!> @brief Setup of the force field and update of the local parameters after domain decomposition.
!
!> @brief Sets up needed parameters for the potential energy calculation
!> and reads in many of the user selectable options.
!>
!> Builds the connectivity, bonds, angles, torsions and rings, reads the
!> force field (unless driven from Python), assigns the atom types, the
!> molecules and groups, and the parameters of every potential term
!> (k* routines), the free energy mutations, the holonomic constraints and
!> the steered MD; stops if required parameters are missing.
!> @ingroup setup
subroutine mechanic
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
!
   if (deb_Path) write(iout,*), 'mechanic '
!
!
!     set the bonded connectivity lists and active atoms
!
   call attach
   call active
!
!     find bonds, angles, torsions, bitorsions and small rings
!
   call bonds
   call angles
   call torsions
   call bitors
   call rings
!
!     get the base force field from parameter file and keyfile
!
   call field
!
!     assign atom types, classes and other atomic information
!
   call katom
!
!     assign atoms to molecules and set the atom groups
!
   call molecule(.true.)
   call cluster
!
!     find any pisystem atoms, bonds and torsional angles
!
!      call orbital
!
!     assign electrostatic and dispersion Ewald sum parameters
!
   call kewald
!
!     assign bond, angle and cross term potential parameters
!
   call kbond
   call kangle
   call kstrbnd
   call kurey
   call kangang
!
!     assign out-of-plane deformation potential parameters
!
   call kopbend
   call kopdist
   call kimprop
   call kimptor
!
!     assign torsion and torsion cross term potential parameters
!
   call ktors
   call kpitors
   call kstrtor
   call kangtor
   call ktortor
!
!     assign van der Waals and electrostatic potential parameters
!
   call kcharge
   call kvdw
   call kmpole
   call kpolar

   call kchgtrn
   call kchgflx
!
!      if (use_polar) call initmpipme
!
!     assign repulsion and dispersion parameters
!
   call krepel
   call kdisp
!
!     assign restraint parameters
!
   call kgeom
!
!     set hybrid parameter values for free energy perturbation
!
   call mutate
!
!     set holonomic constrains
!
   call shakeup
!
!     SMD parametrization
!
   call ksmd(.true.)
!
!     no neighbour list for the terms that are off
!
   call term_lists
!
!     quit if essential parameter information is missing
!
   if (abort) then
      if (rank.eq.0) write (iout,10)
10    format (/,' MECHANIC  --  Some Required Potential Energy',&
      &' Parameters are Undefined')
      call fatal
   end if
   return
end
!
!> @brief Initializes the local (per process) lists of the potential terms
!> after the domain decomposition.
!>
!> Calls the *_update routines of the bonded terms and, with istep 0, of the
!> nonbonded terms, the Ewald domain decomposition setup (kewald_dd_init),
!> the polarization MPI setup (initmpipme), the restraints, the constraints
!> and the steered MD.
!> @ingroup parallel
subroutine mechanic_init_para
   use inform
   use iounit
   use potent
   implicit none
!
   if (deb_Path) write(iout,*), 'mechanic_init_para '
!
!
   call bonds_update
   call angles_update
   call torsions_update
   call bitors_update

   call kewald_dd_init

   if (use_strbnd) call kstrbnd_update
   if (use_urey)   call kurey_update
   if (use_angang)  call kangang_update

   if (use_opbend)  call kopbend_update
   if (use_opdist) call kopdist_update
   if (use_improp) call kimprop_update
   if (use_imptor) call kimptor_update

   if (use_pitors) call kpitors_update
   if (use_strtor) call kstrtor_update
   if (use_angtor) call kangtor_update
   if (use_tortor) call ktortor_update

   if (use_charge) call kcharge_update(0)
   if (use_vdw)    call kvdw_update(0)
   if (use_mpole .or. use_repuls) call kmpole_update(0)
   if (use_polar)  call kpolar_update(0)

   if (use_chgtrn) call kchgtrn_update(0)

   if (use_polar)  call initmpipme

   if (use_disp)   call kdisp_update(0)

   if (use_geom)   call kgeom_update

   call shakeup_update

   if (use_smd_velconst .or. use_smd_forconst) call ksmd(.false.)
!
   return
end
!
!> @brief Updates the local (per process) lists of the potential terms after
!> the atoms moved between the domains.
!>
!> Same as mechanic_init_para without kewald_dd_init; the nonbonded update
!> routines receive istep, which decides whether their neighbor list part
!> is redone.
!> @param[in] istep index of the current time step (-1 outside of dynamics)
!> @ingroup parallel
subroutine mechanic_up_para(istep)
   use inform
   use iounit
   use potent
   implicit none
   integer istep
!
   if (deb_Path) write(iout,*), 'mechanic_up_para '
!
!
   call bonds_update
   call angles_update
   call torsions_update
   call bitors_update

!      call molecule_update

   if (use_strbnd) call kstrbnd_update
   if (use_urey)   call kurey_update
   if (use_angang)  call kangang_update

   if (use_opbend)  call kopbend_update
   if (use_opdist) call kopdist_update
   if (use_improp) call kimprop_update
   if (use_imptor) call kimptor_update

   if (use_pitors) call kpitors_update
   if (use_strtor) call kstrtor_update
   if (use_angtor) call kangtor_update
   if (use_tortor) call ktortor_update

   if (use_charge) call kcharge_update(istep)
   if (use_vdw)    call kvdw_update(istep)
   if (use_mpole .or. use_repuls) call kmpole_update(istep)
   if (use_polar)  call kpolar_update(istep)

   if (use_chgtrn) call kchgtrn_update(istep)

   if (use_polar)  call initmpipme

   if (use_disp)   call kdisp_update(istep)

   if (use_geom)   call kgeom_update

   call shakeup_update

   if (use_smd_velconst .or. use_smd_forconst) call ksmd(.false.)
!
   return
end

!
!> @brief Updates the local (per process) lists of the potential terms between
!> two steps of the RESPA integrator.
!>
!> The fast part updates the bonded terms and restraints; the slow part the
!> nonbonded terms, the polarization MPI setup, the steered MD (applied with
!> the slow forces) and the constraints.
!> @param[in] istep index of the current time step
!> @param[in] fast update the terms of the fast (bonded) part if true,
!>                 of the slow (nonbonded) part otherwise
!> @ingroup parallel
subroutine mechanic_up_para_respa(istep,fast)
   use inform
   use iounit
   use potent
   implicit none
   logical fast
   integer istep
!
   if (deb_Path) write(iout,*), 'mechanic_up_para_respa '
!
!
   if (fast) then
      call bonds_update
      call angles_update
      call torsions_update
      call bitors_update
      if (use_strbnd) call kstrbnd_update
      if (use_urey) call kurey_update
      if (use_angang) call kangang_update
      if (use_opbend)  call kopbend_update
      if (use_opdist)  call kopdist_update
      if (use_improp)  call kimprop_update
      if (use_imptor)  call kimptor_update
      if (use_pitors)  call kpitors_update
      if (use_strtor)  call kstrtor_update
      if (use_angtor)  call kangtor_update
      if (use_tortor)  call ktortor_update
      if (use_geom)  call kgeom_update
   else
      if (use_charge) call kcharge_update(istep)
      if (use_mpole .or. use_repuls) call kmpole_update(istep)
      if (use_polar) call kpolar_update(istep)
      if (use_vdw) call kvdw_update(istep)
      if (use_disp) call kdisp_update(istep)
      if (use_chgtrn) call kchgtrn_update(istep)
      if (use_polar) call initmpipme
!
!     steered MD, applied with the slow forces only (gradslow)
!
      if (use_smd_velconst .or. use_smd_forconst) call ksmd(.false.)
!
!     set holonomic constrains
!
      call shakeup_update
   end if
   return
end
!
!> @brief Updates the local (per process) lists of the potential terms between
!> two steps of the RESPA1 integrator.
!>
!> rule 0 updates the fast (bonded) terms and restraints; rule 1
!> the intermediate part (charges, multipoles, polarization, vdW, charge
!> transfer); rule 2 the slow part (the same plus dispersion, the
!> polarization MPI setup unless istep is -1, steered MD and the
!> constraints). Any
!> other rule only prints an error message.
!> @param[in] istep index of the current time step (-1 outside of dynamics)
!> @param[in] rule 0, 1 or 2 for the short, intermediate or long time step
!> @ingroup parallel
subroutine mechanic_up_para_respa1(istep,rule)
   use domdec
   use inform
   use iounit
   use potent
   implicit none
   integer istep,rule
1000 format(' illegal rule in mechanicsteprespa1.')
!
   if (deb_Path) write(iout,*), 'mechanic_up_para_respa1 '
!
!
!     rule = 0: fast part of the forces
!     rule = 1: intermediate part of the forces
!     rule = 2: slow part of the forces
!
!      call molecule(.false.)
   if (rule.eq.0) then
      call bonds_update
      call angles_update
      call torsions_update
      call bitors_update
      if (use_strbnd) call kstrbnd_update
      if (use_urey) call kurey_update
      if (use_angang) call kangang_update
      if (use_opbend)  call kopbend_update
      if (use_opdist)  call kopdist_update
      if (use_improp)  call kimprop_update
      if (use_imptor)  call kimptor_update
      if (use_pitors)  call kpitors_update
      if (use_strtor)  call kstrtor_update
      if (use_angtor)  call kangtor_update
      if (use_tortor)  call ktortor_update
      if (use_geom)  call kgeom_update
   else if (rule.eq.1) then
      if (use_charge) call kcharge_update(istep)
      if (use_mpole .or. use_repuls) call kmpole_update(istep)
      if (use_polar) call kpolar_update(istep)
      if (use_vdw) call kvdw_update(istep)
      if (use_chgtrn) call kchgtrn_update(istep)
   else if (rule.eq.2) then
      if (use_charge) call kcharge_update(istep)
      if (use_mpole .or. use_repuls) call kmpole_update(istep)
      if (use_polar) call kpolar_update(istep)
      if (use_vdw) call kvdw_update(istep)
      if (use_disp) call kdisp_update(istep)
      if (use_chgtrn) call kchgtrn_update(istep)
      if ((istep.ne.-1).and.use_polar) call initmpipme
!
!     steered MD, applied with the slow forces only (gradslow)
!
      if (use_smd_velconst .or. use_smd_forconst) call ksmd(.false.)
!
!     set holonomic constrains
!
      call shakeup_update
   else
      if (rank.eq.0) write(iout,1000)
   end if
   return
end

!
