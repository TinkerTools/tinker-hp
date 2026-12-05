//
//     Sorbonne University
//     Washington University in Saint Louis
//     University of Texas at Austin
//

/// @file colvarproxy_tinkerhp_interface.h
/// @brief C interface between the Colvars proxy of Tinker-HP and the
/// Fortran code.
///
/// The first three functions are implemented in colvarproxy_tinkerhp.cpp
/// and called from Fortran; the others are Fortran routines with C binding
/// implemented in MOD_colvars.f90 and called by the proxy. Atom numbers
/// are 1-based; lengths in Angstrom, energies in kcal/mol.

#ifndef COLVARPROXY_TINKERHP_INTERFACE_H
#define COLVARPROXY_TINKERHP_INTERFACE_H

#ifdef __cplusplus
extern "C" {
#endif

// C functions exposed by Colvars to Tinker

/// @brief Creates the Colvars proxy (callable from C or Fortran).
/// @return proxy pointer, also stored in the static global
/// unique_colvarproxy_object
/// @ingroup freeenergy
void *allocate_colvars();

/// @brief Called from Tinker: run the Colvars computation.
/// @ingroup freeenergy
void compute_colvars();

/// @brief Called from Tinker: run the Colvars computation of the step zero,
/// on the starting coordinates.
/// @ingroup freeenergy
void compute_colvars_step_zero();

/// @brief Called from Tinker: delete the Colvars proxy object, triggering
/// post-run.
/// @ingroup freeenergy
void delete_colvars();


// FORTRAN routines exposed by Tinker to Colvars
// implemented in MOD_colvars.f90

/// Get MPI communicator info from Tinker
void get_mpi_(int* communicator, int* rank, int* nproc);

/// Get the target temperature of the simulation (K)
void get_sim_temp_(double*);

/// Get the Boltzmann constant of Tinker-HP
void get_sim_boltzmann_(double*);

/// Get the time step of the simulation
void get_sim_dt_(double*);

/// Get a Gaussian pseudo-random number
void rand_colvars_(double*);

/// Number of atoms
void get_system_size_(int* size);

/// Send IDs of Colvars atoms to Tinker
void set_cvatoms_ids_(int* ncvatoms, int * cvatoms_ids);

/// Ask Tinker to wrap the molecules of these atoms together; returns 1
/// when they span several molecules, 0 otherwise
int set_wrap_group_(int* natoms, int * ids);

/// Get mass of given atom from Tinker
void get_mass_atom_(int* atom_number, double* mass);

/// Get position of given atom from Tinker
void get_pos_atom_(int* atom_number, double* xr, double* yr, double* zr);

/// Get total forces from Tinker
void get_forces_tot_(int* atom_number, double* fx, double* fy, double* fz);

/// Add Specified energy to Tinker
void add_energy_tinker_(double* energy);

/// Send given forces to Tinker on specified atoms
void add_forces_tinker_(int* index, double* force);

/// Get the filename of the Tinker input
void get_input_filename_(char** input_name, int* len_name);

/// Get the filename of the colvars output
void get_output_filename_(char** output_name, int* len_name);

/// Get the prefix of the colvars restart file if it exists (length 0 if not)
void get_restart_filename_(char** input_name, int* len_name);

/// Get the lattice vectors of the periodic box
void get_pbc_(double* a, double* b, double* c);

/// Handle fatal error
void fatal_error_(void);

/// Handle colvars flag
void set_use_colvars_(bool* use_colvars);

// Lambda-dynamics interface

/// Get value of alchemical lambda parameter from back-end
void get_alch_lambda_(double* lambda);

/// Set value of alchemical lambda parameter in back-end
void set_alch_lambda_(double* lambda);

/// Get (unbiased force field) energy derivative with respect to lambda
void get_delambda_(double* dE_dlambda);

/// Apply a scalar force on dE_dlambda (back-end distributes it onto atoms)
void apply_force_delambda_(double* force);

/// Get second derivative of the (unbiased force field) energy with respect to lambda
void get_d2edlambda2_(double* d2E_dlambda2);

/// get use of replicas
void get_use_reps_(bool* doreplica);

/// get index of local replica
void get_index_rep_(int* index);

/// get number of replicas
void get_num_rep_(int* inter_num);

/// get root2root communicator
//void get_root2root_(MPI_Comm* inter_comm);
void get_root2root_(int* inter_comm);

#ifdef __cplusplus
}
#endif

#endif
