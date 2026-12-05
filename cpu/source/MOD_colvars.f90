!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module colvars  --  Colvars/Tinker-HP interface             ##
!     ##                                                              ##
!     ##################################################################
!
!> @file MOD_colvars.f90
!> @brief Interface between Tinker-HP and the Colvars library.
!
!> @brief Interface with Colvars: the C routines of the Colvars proxy
!> (colvarproxy_tinkerhp.cpp), the data exchanged with it and, in this
!> file, the routines the proxy calls to get data from Tinker-HP and give
!> back the bias energy and forces.
!> @ingroup freeenergy
module colvars
   use iso_c_binding
   use bath
   implicit none
   interface
      !> @brief Creates the Colvars proxy (C function allocate_colvars).
      !> @ingroup freeenergy
      subroutine allocate_colvars () bind&
      &( C, name = "allocate_colvars" )
      end subroutine allocate_colvars
      !> @brief Runs the Colvars computation of the current step (C function
      !> compute_colvars).
      !> @ingroup freeenergy
      subroutine compute_colvars_tinker () bind&
      &( C, name = "compute_colvars" )
      end subroutine compute_colvars_tinker
      !> @brief Runs the Colvars computation of the step zero, on the
      !> starting coordinates, before the first MD step (C function
      !> compute_colvars_step_zero).
      !> @ingroup freeenergy
      subroutine compute_colvars_step_zero_tinker () bind&
      &( C, name = "compute_colvars_step_zero" )
      end subroutine compute_colvars_step_zero_tinker
      !> @brief Deletes the Colvars proxy, triggering the Colvars post-run (C
      !> function delete_colvars).
      !> @ingroup freeenergy
      subroutine delete_colvars () bind&
      &( C, name = "delete_colvars" )
      end subroutine delete_colvars
   end interface
!
   logical :: use_colvars = .false. !< flag governing use of Colvars
   integer :: ncvatoms !<number of atoms involved in collective variables during simulation
   integer, allocatable :: cvatoms_ids(:) !<list of atoms involved in CVs during simulation
   real*8, allocatable :: cv_pos(:,:) !<coordinates of atoms involved in CVs
   real*8, allocatable :: decv(:,:) !<gradient of the Colvars bias on the atoms involved in CVs
   real*8, allocatable :: decv_tot(:,:) !<total gradient on the atoms involved in CVs
   real*8, target :: dt_sim !<time step in fs, as Colvars expects (set by dynamic)
   real*8, target :: temp_rand !<output of random generator for Colvars (unused)
   character*240, target :: colvarsinput !<Colvars input file name (filename.colvars)
   character*240, target :: colvarsoutput !<base name of the Colvars output files
   character*240, target :: colvarsrestart !<Colvars restart file name (filename.colvars.state)
   save
end

!
!> @brief Sets the list of the atoms involved in the collective variables.
!>
!> Called from the Colvars proxy (C name set_cvatoms_ids_). Stores the atoms
!> in cvatoms_ids (converted from 0-based to 1-based numbering), allocates
!> cv_pos, decv and decv_tot.
!> @param[in] ncvatoms_in number of atoms involved in the CVs
!> @param[in] cvatoms_ids_in 0-based indexes of these atoms
!> @ingroup freeenergy
subroutine set_cvatoms_ids(ncvatoms_in,cvatoms_ids_in)&
   &bind(c, name="set_cvatoms_ids_")
   use iso_c_binding
   use atoms
   use colvars
   use domdec
   use mpi
   implicit none
   integer(c_int) :: ncvatoms_in
   integer i
   integer(c_int), dimension(ncvatoms_in) :: cvatoms_ids_in
   ncvatoms = ncvatoms_in
   if (allocated(cvatoms_ids)) deallocate(cvatoms_ids)
   allocate (cvatoms_ids(ncvatoms))
   do i = 1, ncvatoms
      cvatoms_ids(i) = cvatoms_ids_in(i)+1
   end do
!      cvatoms_ids(1:ncvatoms) = cvatoms_ids_in(1:ncvatoms)
   allocate (cv_pos(3,ncvatoms))
   allocate (decv(3,ncvatoms),decv_tot(3,ncvatoms))
   cv_pos = 0d0
   decv = 0d0
   decv_tot = 0d0
!
   return
end subroutine

!
!> @brief Joins the molecules of a Colvars atom group into one wrapping
!> block (module wrapgroups), so that bounds never splits the group.
!>
!> Called from the Colvars proxy (C name set_wrap_group_) for the atom
!> groups that need whole coordinates.
!> @param[in] natoms_in number of atoms of the group
!> @param[in] ids_in    0-based indexes of these atoms
!> @return 1 when the group spans several molecules, 0 otherwise
!> @ingroup freeenergy
integer(c_int) function set_wrap_group(natoms_in,ids_in)&
   &bind(c, name="set_wrap_group_")
   use iso_c_binding
   use molcul, only: molcule
   use wrapgroups
   implicit none
   integer(c_int) :: natoms_in
   integer(c_int), dimension(natoms_in) :: ids_in
   integer list(natoms_in)
   set_wrap_group = 0
   if (natoms_in.lt.2) return
   list = ids_in + 1
   if (any(molcule(list).ne.molcule(list(1)))) set_wrap_group = 1
   call wrap_join(natoms_in,list)
end function

!
!> @brief Gives Colvars the main MPI communicator of Tinker-HP, the rank and the
!> number of processes in it.
!> @param[out] commcv COMM_TINKER
!> @param[out] rankcv rank of the process within COMM_TINKER
!> @param[out] nproccv number of processes within COMM_TINKER
!> @ingroup freeenergy
subroutine get_mpi(commcv,rankcv,nproccv)&
   &bind(c, name="get_mpi_")
   use domdec
   use iso_c_binding
   implicit none
   integer(c_int) :: commcv,rankcv,nproccv
   commcv = COMM_TINKER
   rankcv = rank
   nproccv = nproc
   return
end subroutine


!
!> @brief Gives Colvars the target temperature of the thermostat.
!> @param[out] res target temperature kelvin (K)
!> @ingroup freeenergy
subroutine get_sim_temp(res)&
   &bind(c, name="get_sim_temp_")
   use bath
   use iso_c_binding
   implicit none
   real(c_double) :: res
   res = kelvin
   return
end subroutine

!
!> @brief Gives Colvars the Boltzmann constant.
!> @param[out] res gas constant gasconst (kcal/mol/K)
!> @ingroup freeenergy
subroutine get_sim_boltzmann(res)&
   &bind(c, name="get_sim_boltzmann_")
   use units
   use iso_c_binding
   implicit none
   real(c_double) :: res
   res = gasconst
   return
end subroutine

!
!> @brief Gives Colvars the time step.
!> @param[out] res time step dt_sim (fs, the unit of Colvars)
!> @ingroup freeenergy
subroutine get_sim_dt(res)&
   &bind(c, name="get_sim_dt_")
   use colvars
   use iso_c_binding
   implicit none
   real(c_double) :: res
!
!     In colvars, the time step is in fs
!
   res = dt_sim
   return
end subroutine
!
!> @brief Gives Colvars a random number from the Tinker-HP generator.
!> @param[out] res random number from a normal distribution (function normal)
!> @ingroup freeenergy
subroutine rand_colvars(res)&
   &bind(c, name="rand_colvars_")
   use colvars
   use iso_c_binding
   implicit none
   real(c_double) :: res
   real*8 normal
   res = normal()
   return
end subroutine
!
!> @brief Gives Colvars the number of atoms in the system.
!> @param[out] system_size total number of atoms n
!> @ingroup freeenergy
subroutine get_system_size(system_size)&
   &bind(c, name="get_system_size_")
   use atoms
   use iso_c_binding
   implicit none
   integer(c_int) :: system_size
   system_size = n
end subroutine

!
!> @brief Gives Colvars the mass of an atom.
!> @param[in] atom_number global index of the atom
!> @param[out] atom_mass mass of the atom
!> @ingroup freeenergy
subroutine get_mass_atom(atom_number,atom_mass)&
   &bind(c, name="get_mass_atom_")
   use atmtyp
   use iso_c_binding
   implicit none
   integer(c_int) :: atom_number
   real(c_double) :: atom_mass
   atom_mass = mass(atom_number)
end subroutine

!
!> @brief Gives Colvars the position of a CV atom, gathered by prepare_colvars.
!> @param[in] atom_number index of the atom in the list of CV atoms
!> @param[out] xr x coordinate (Angstrom)
!> @param[out] yr y coordinate (Angstrom)
!> @param[out] zr z coordinate (Angstrom)
!> @ingroup freeenergy
subroutine get_pos_atom(atom_number,xr,yr,zr)&
   &bind(c, name="get_pos_atom_")
   use colvars
   use iso_c_binding
   implicit none
   integer(c_int) :: atom_number
   real(c_double) :: xr,yr,zr
   xr = cv_pos(1,atom_number)
   yr = cv_pos(2,atom_number)
   zr = cv_pos(3,atom_number)
end subroutine

!
!> @brief Gives Colvars the total force on a CV atom, gathered by prepare_colvars.
!> @param[in] atom_number index of the atom in the list of CV atoms
!> @param[out] fx x component of the force, minus decv_tot
!> @param[out] fy y component of the force
!> @param[out] fz z component of the force
!> @ingroup freeenergy
subroutine get_forces_tot(atom_number,fx,fy,fz)&
   &bind(c, name="get_forces_tot_")
   use atoms
   use colvars
   use deriv
   use iso_c_binding
   implicit none
   integer(c_int) :: atom_number
   real(c_double) :: fx,fy,fz
   fx = -decv_tot(1,atom_number)
   fy = -decv_tot(2,atom_number)
   fz = -decv_tot(3,atom_number)
end subroutine

!
!> @brief Gives Colvars the name of its input file, filename.colvars.
!> @param[out] input_name C pointer to the name colvarsinput
!> @param[out] len_name length of the name, 0 if the file does not exist
!> @ingroup freeenergy
subroutine get_input_filename(input_name,len_name)&
   &bind(c, name="get_input_filename_")
   use colvars
   use files
   use iso_c_binding
   implicit none
   type(c_ptr) :: input_name
   integer(c_int) :: len_name
   logical :: exist
   colvarsinput = filename(1:leng)//'.colvars'
   inquire (file=colvarsinput,exist=exist)
   if (exist) then
      input_name = c_loc(colvarsinput(1:1))
      len_name = leng+8
   else
      input_name = c_loc(colvarsinput(1:1))
      len_name = 0
   end if
end subroutine
!
!> @brief Gives Colvars the base name of its output files.
!>
!> The base name is the file name of the system, followed by _repsNNN (rank
!> of the local replica) with replicas.
!> @param[out] output_name C pointer to the name colvarsoutput
!> @param[out] len_name length of the name
!> @ingroup freeenergy
subroutine get_output_filename(output_name,len_name)&
   &bind(c, name="get_output_filename_")
   use colvars
   use files
   use replicas
   use iso_c_binding
   implicit none
   type(c_ptr) :: output_name
   integer(c_int) :: len_name
   integer :: lenadd
   character*3 numberreps
   if (use_reps) then
      write(numberreps, '(i3.3)') rank_reploc
      colvarsoutput =&
      &filename(1:leng)//'_reps'//numberreps
      lenadd = 8
   else
      colvarsoutput = filename(1:leng)
      lenadd = 0
   end if
   output_name = c_loc(colvarsoutput(1:1))
   len_name = leng+lenadd
end subroutine
!
!> @brief Gives Colvars the name of its restart file, filename.colvars.state.
!>
!> With replicas, _repsNNN (rank of the local replica) is inserted before
!> .colvars.state; the returned length covers only the base name and this
!> suffix.
!> @param[out] input_name C pointer to the name colvarsrestart
!> @param[out] len_name length of the name, 0 if the file does not exist
!> @ingroup freeenergy
subroutine get_restart_filename(input_name,len_name)&
   &bind(c, name="get_restart_filename_")
   use colvars
   use files
   use replicas
   use iso_c_binding
   implicit none
   character*3 numberreps
   logical :: exist
   integer :: lenadd
   type(c_ptr) :: input_name
   integer(c_int) :: len_name
   if (use_reps) then
      write(numberreps, '(i3.3)') rank_reploc
      colvarsrestart =&
      &filename(1:leng)//'_reps'//numberreps//'.colvars.state'
      lenadd = 8
   else
      colvarsrestart = filename(1:leng)//'.colvars.state'
      lenadd = 0
   end if
   inquire (file=colvarsrestart,exist=exist)
   if (exist) then
      input_name = c_loc(colvarsrestart(1:1))
      len_name = leng+lenadd
   else
      input_name = c_loc(colvarsrestart(1:1))
      len_name = 0
   end if
end subroutine

!
!> @brief Adds the bias energy of Colvars to the total potential energy esum.
!> @param[in] energy bias energy (kcal/mol)
!> @ingroup freeenergy
subroutine add_energy_tinker(energy)&
   &bind(c, name="add_energy_tinker_")
   use energi
   use iso_c_binding
   implicit none
   real(c_double) :: energy
   esum = esum + energy
end subroutine

!
!> @brief Stores the bias force of Colvars on a CV atom as a gradient in decv.
!> @param[in] iatom index of the atom in the list of CV atoms
!> @param[in] forces bias force on the atom (stored with the opposite sign)
!> @ingroup freeenergy
subroutine add_forces_tinker(iatom,forces)&
   &bind(c, name="add_forces_tinker_")
   use colvars
   use domdec
   use iso_c_binding
   implicit none
   real(c_double), dimension(3) :: forces
   integer(c_int) :: iatom
   decv(1,iatom) = -forces(1)
   decv(2,iatom) = -forces(2)
   decv(3,iatom) = -forces(3)
end subroutine

!
!> @brief Gives Colvars the lattice vectors of the periodic box.
!> @param[out] a first lattice vector, lvec(1,:)
!> @param[out] b second lattice vector, lvec(2,:)
!> @param[out] c third lattice vector, lvec(3,:)
!> @ingroup freeenergy
subroutine get_pbc(a,b,c)&
   &bind(c, name="get_pbc_")
   use boxes
   use iso_c_binding
   implicit none
   real(c_double), dimension(3) :: a,b,c
   a = lvec(1,:)
   b = lvec(2,:)
   c = lvec(3,:)
end subroutine

!
!> @brief Stops the run through fatal on a Colvars error.
!> @ingroup freeenergy
subroutine fatal_error()&
   &bind(c, name="fatal_error_")
   use iso_c_binding
   implicit none
   call fatal
end subroutine

!
!> @brief Sets use_colvars from the Colvars proxy.
!> @param[in] use_colvars_in use Colvars
!> @ingroup freeenergy
subroutine set_use_colvars(use_colvars_in)&
   &bind(c, name="set_use_colvars_")
   use colvars
   use iso_c_binding
   implicit none
   logical(c_bool) :: use_colvars_in
   use_colvars = use_colvars_in
end subroutine

!
!> @brief Gives Colvars the value of the alchemical parameter lambda.
!> @param[out] res value of lambda
!> @ingroup freeenergy
subroutine get_alch_lambda(res)&
   &bind(c, name="get_alch_lambda_")
   use mutant
   use iso_c_binding
   implicit none
   real(c_double) :: res
   res = lambda
end subroutine

!
!> @brief Sets the alchemical parameter lambda to the value given by Colvars.
!> @param[in] lambda_in new value of lambda
!> @ingroup freeenergy
subroutine set_alch_lambda(lambda_in)&
   &bind(c, name="set_alch_lambda_")
   use mutant
   use iso_c_binding
   implicit none
   real(c_double) :: lambda_in
   lambda = lambda_in
end subroutine

!
!> @brief Gives Colvars the derivative of the energy with respect to lambda.
!>
!> Computed as delambdae*dlambdaelambda + delambdav*dlambdavlambda and stored
!> in delambda; the terms are printed in verbose mode.
!> @param[out] res \f$ dE/d\lambda \f$
!> @ingroup freeenergy
subroutine get_delambda(res)&
   &bind(c, name="get_delambda_")
   use deriv
   use iounit
   use inform
   use iso_c_binding
   use mutant
   implicit none
   real(c_double) :: res
   if (verbose) then
      write(iout,5) lambda
5     format('get_delambda -- value of lambda: ',F15.3)
      write(iout,10) delambdae
10    format('value of delambdae: ',F15.3)
      write(iout,20) dlambdaelambda
20    format('value of dlambdaelambda: ',F15.3)
      write(iout,30) delambdav
30    format('value of delambdav: ',F15.3)
      write(iout,40) dlambdavlambda
40    format('value of dlambdavlambda: ',F15.3)
   end if
   delambda = delambdae * dlambdaelambda + delambdav * dlambdavlambda
   if (verbose) then
      write(iout,50) delambda
50    format('value of delambda: ',F15.3)
   end if
   res = delambda
end subroutine

!
!> @brief Gives Colvars the second derivative of the energy with respect to
!> lambda.
!>
!> Computed as d2edlambdae2*dlambdaelambda**2 + d2edlambdav2*dlambdavlambda**2
!> and stored in d2edlambda2; the terms are printed with deb_Path.
!> @param[out] res \f$ d^2E/d\lambda^2 \f$
!> @ingroup freeenergy
subroutine get_d2edlambda2(res)&
   &bind(c, name="get_d2edlambda2_")
   use iounit
   use deriv
   use inform
   use iso_c_binding
   use mutant
   implicit none
   real(c_double) :: res
   if (deb_Path) then
      write(iout,5) lambda
5     format('get_d2edlambda2 -- value of lambda: ',F15.3)
      write(iout,10) d2edlambdae2
10    format('value of d2edlambdae2: ',F15.3)
      write(iout,20) dlambdaelambda
20    format('value of dlambdaelambda: ',F15.3)
      write(iout,30) d2edlambdav2
30    format('value of d2edlambdav2: ',F15.3)
      write(iout,40) dlambdavlambda
40    format('value of dlambdavlambda: ',F15.3)
   end if
   d2edlambda2 = d2edlambdae2 * dlambdaelambda**2&
   &+ d2edlambdav2 * dlambdavlambda**2
   res = d2edlambda2
end subroutine

!
!> @brief Stores the force of Colvars on dE/dlambda in flambdabias.
!>
!> flambdabias is the energy derivative with respect to dE/dlambda, which is
!> minus the force on dE/dlambda.
!> @param[in] force force applied by Colvars on dE/dlambda
!> @ingroup freeenergy
subroutine apply_force_delambda(force)&
   &bind(c, name="apply_force_delambda_")
   use mutant
   use iso_c_binding
   implicit none
   real(c_double) :: force
!     flambdabias is the energy derivative with respect to dE/dlambda
!     which is equal to minus the force on dE/dlambda
   flambdabias = -force
end subroutine

!
!> @brief Gathers on the master process the positions and total forces of the
!> CV atoms needed by Colvars.
!>
!> Fills cv_pos and decv_tot (desum, plus the fast and intermediate forces
!> aalt and aalt2 with the RESPA integrators, plus the reciprocal space
!> gradients) and reduces them on rank 0 of COMM_TINKER (collective). With
!> lambda dynamics, also adds the saved parts of delambdae and delambdav and
!> reduces them on rank 0. Clears decv.
!> @ingroup freeenergy
subroutine prepare_colvars
   use atmtyp
   use atoms
   use boxes
   use colvars
   use deriv
   use domdec
   use inform
   use iounit
   use mdstuf
   use moldyn
   use mpi
   use potent
   use units
   implicit none
   integer i,iglob,iloc,ilocrec,ierr
   real*8 temp
!
   if (deb_Path) write(iout,*), 'prepare_colvars '
!
!
   decv =0d0
   decv_tot = 0d0
   cv_pos = 0d0

   do i = 1, ncvatoms
      iglob = cvatoms_ids(i)
      iloc = loc(iglob)
      if (repart(iglob).eq.rank) then
         cv_pos(1,i) = x(iglob)
         cv_pos(2,i) = y(iglob)
         cv_pos(3,i) = z(iglob)
      end if
      if ((iloc.gt.0).and.(iloc.le.nbloc)) then
         decv_tot(1,i) = desum(1,iloc)
         decv_tot(2,i) = desum(2,iloc)
         decv_tot(3,i) = desum(3,iloc)
!
!   for RESPA(1) integrators, also add fast/intermediate forces (through aalt array)
!
         if (mts .and. repart(iglob).eq.rank) then
            temp = -mass(iglob)/convert
            decv_tot(1,i) = decv_tot(1,i) +&
            &temp*(aalt(1,iglob)+aalt2(1,iglob))
            decv_tot(2,i) = decv_tot(2,i) +&
            &temp*(aalt(2,iglob)+aalt2(2,iglob))
            decv_tot(3,i) = decv_tot(3,i) +&
            &temp*(aalt(3,iglob)+aalt2(3,iglob))
         end if
      end if
!
!       also add reciprocal part of the forces (in a separate array for now)
!
      ilocrec = locrec(iglob)
      if ((ilocrec.gt.0).and.(ilocrec.le.nlocrec2)) then
         decv_tot(1,i) = decv_tot(1,i) + decrec(1,ilocrec) +&
         &demrec(1,ilocrec) + deprec(1,ilocrec) + dedsprec(1,ilocrec)
         decv_tot(2,i) = decv_tot(2,i) + decrec(2,ilocrec) +&
         &demrec(2,ilocrec) + deprec(2,ilocrec) + dedsprec(2,ilocrec)
         decv_tot(3,i) = decv_tot(3,i) + decrec(3,ilocrec) +&
         &demrec(3,ilocrec) + deprec(3,ilocrec) + dedsprec(3,ilocrec)
      end if
   end do
!
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,cv_pos,3*ncvatoms,MPI_REAL8,&
      &MPI_SUM,0,COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,decv_tot,3*ncvatoms,MPI_REAL8,&
      &MPI_SUM,0,COMM_TINKER,ierr)
   else
      call MPI_REDUCE(cv_pos,cv_pos,3*ncvatoms,MPI_REAL8,&
      &MPI_SUM,0,COMM_TINKER,ierr)
      call MPI_REDUCE(decv_tot,decv_tot,3*ncvatoms,MPI_REAL8,&
      &MPI_SUM,0,COMM_TINKER,ierr)
   end if
   if (use_lambdadyn) then
      delambdae = delambdae + delambdaesave
      delambdaesave = 0d0
      delambdav = delambdav + delambdavsave
      delambdavsave = 0d0
      if (rank.eq.0) then
         call MPI_REDUCE(MPI_IN_PLACE,delambdav,1,MPI_REAL8,MPI_SUM,&
         &0,COMM_TINKER,ierr)
         call MPI_REDUCE(MPI_IN_PLACE,delambdae,1,MPI_REAL8,MPI_SUM,&
         &0,COMM_TINKER,ierr)
      else
         call MPI_REDUCE(delambdav,delambdav,1,MPI_REAL8,MPI_SUM,&
         &0,COMM_TINKER,ierr)
         call MPI_REDUCE(delambdae,delambdae,1,MPI_REAL8,MPI_SUM,&
         &0,COMM_TINKER,ierr)
      end if
   end if
end subroutine
!
!> @brief Adds the Colvars bias forces to the gradient and the virial.
!>
!> Broadcasts decv from rank 0 (collective). With lambda dynamics, also
!> broadcasts lambda, updates the lambda dependent parameters (def_lambdadyn)
!> and, with OSRW, adds flambdabias times the derivative of the gradient with
!> respect to lambda. Then adds decv to the gradient of the local CV atoms and
!> their contribution to the virial vir.
!> @param[in,out] derivs gradient of the local atoms (kcal/mol/Angstrom)
!> @ingroup freeenergy
subroutine distrib_colvars(derivs)
   use atoms
   use colvars
   use deriv
   use domdec
   use inform
   use iounit
   use mpi
   use mutant
   use potent
   use virial
   implicit none
   real*8 derivs(3,*)
   real*8 vxx,vxy,vxz,vyy,vyz,vzz
   integer i,iglob,iloc,ierr
!
   if (deb_Path) write(iout,*), 'distrib_colvars '
!
!
   call MPI_BCAST(decv,3*ncvatoms,MPI_REAL8,0,COMM_TINKER,ierr)

   if (use_lambdadyn) then
      call MPI_BCAST(lambda,1,MPI_REAL8,0,COMM_TINKER,ierr)
      call def_lambdadyn(rank)
      if (use_osrw) then
         call MPI_BCAST(flambdabias,1,MPI_REAL8,0,COMM_TINKER,ierr)
         do i  = 1, nloc
            dxdelambda(:,i) = dxdelambdae(:,i)*dlambdaelambda +&
            &dxdelambdav(:,i)*dlambdavlambda
            derivs(:,i) = derivs(:,i) + flambdabias*dxdelambda(:,i)
         end do
      end if
   end if
!
   do i = 1, ncvatoms
      iglob = cvatoms_ids(i)
      if (repart(iglob).eq.rank) then
         iloc = loc(iglob)
         derivs(1,iloc) = derivs(1,iloc) + decv(1,i)
         derivs(2,iloc) = derivs(2,iloc) + decv(2,i)
         derivs(3,iloc) = derivs(3,iloc) + decv(3,i)
!
!         add virial contribution from colvars
!
         vxx =  x(iglob)*decv(1,i)
         vxy =  y(iglob)*decv(1,i)
         vxz =  z(iglob)*decv(1,i)
         vyy =  y(iglob)*decv(2,i)
         vyz =  z(iglob)*decv(2,i)
         vzz =  z(iglob)*decv(3,i)
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vxy
         vir(3,1) = vir(3,1) + vxz
         vir(1,2) = vir(1,2) + vxy
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vyz
         vir(1,3) = vir(1,3) + vxz
         vir(2,3) = vir(2,3) + vyz
         vir(3,3) = vir(3,3) + vzz
      end if
   end do
   return
end subroutine
!
!> @brief Gives Colvars whether replicas are used.
!> @param[out] doreplica use_reps
!> @ingroup freeenergy
subroutine get_use_reps(doreplica)&
   &bind(c, name="get_use_reps_")
   use replicas
   use iso_c_binding
   implicit none
   logical(c_bool) :: doreplica
   doreplica = use_reps
end subroutine
!
!> @brief Gives Colvars the index of the local replica.
!> @param[out] index rank_reploc
!> @ingroup freeenergy
subroutine get_index_rep(index)&
   &bind(c, name="get_index_rep_")
   use replicas
   use iso_c_binding
   implicit none
   integer(c_int) :: index
   index = rank_reploc
end subroutine
!
!> @brief Gives Colvars the number of replicas.
!> @param[out] inter_num nreps
!> @ingroup freeenergy
subroutine get_num_rep(inter_num)&
   &bind(c, name="get_num_rep_")
   use replicas
   use iso_c_binding
   implicit none
   integer(c_int) :: inter_num
   inter_num = nreps
end subroutine
!
!> @brief Gives Colvars the MPI communicator between the roots of the replicas.
!> @param[out] intercomm COMM_ROOT2ROOT
!> @ingroup freeenergy
subroutine get_root2root(intercomm)&
   &bind(c, name="get_root2root_")
   use domdec
   use replicas
   use iso_c_binding
   implicit none
!     targeted integers, to make pgfortran and gfortran happy with their c_bindings
   integer(c_int) :: intercomm
   intercomm = COMM_ROOT2ROOT
   return
end subroutine
