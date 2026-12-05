/*
 *  tinkerhp.h  --  C interface of Tinker-HP (libtinkerhp.so)
 *
 *  The interface used by the Python package (python/tinkerhp), meant to be
 *  the same for the CPU code (this library) and the GPU code: a program or
 *  the Python package selects the platform by loading the library of that
 *  platform, and calls the same functions.
 *
 *  Core functions (every platform provides them) are documented first; the
 *  extensions after them are optional, a caller checks that the symbol
 *  exists before using one.
 *
 *  Conventions
 *
 *  - One system per process: the state of Tinker-HP is global. thp_load
 *    starts it and thp_finalize ends it; a process cannot load a second
 *    system.
 *  - MPI: every function marked "collective" is called by every process of
 *    the communicator (MPI_COMM_WORLD, or the one given to thp_set_comm),
 *    with the same arguments. The others are local.
 *  - Multiple replicas (CPU, REPLICAS keyword): thp_load splits the
 *    processes of the communicator into nreps replicas of consecutive
 *    ranks, each running its own system (same or different input files,
 *    settings and arguments). "Collective" then means the processes of the
 *    replica, the rank and the number of processes are those of the
 *    replica, and process 0 is its first one. But thp_load, thp_initialize
 *    and thp_finalize are called by all the replicas together and, with
 *    PLUMED or Colvars, so are the functions that compute forces (thp_step,
 *    the step_* extensions, thp_compute_gradient, ...), in the same
 *    sequence and with the same numbers of steps: PLUMED and Colvars
 *    exchange between the replicas there (multiple walkers, shared biases),
 *    and PLUMED stops all of them at the same step. The output files of
 *    replica i are named <name>_repsNNN (NNN = i on three digits), PLUMED
 *    adds .i to its own, and thp_initialize reads the restart file
 *    <name>_repsNNN.dyn if there is one.
 *  - Status: functions returning int return 0 on success, a positive code
 *    when the operation is refused (bad argument, wrong phase); the state is
 *    then unchanged and thp_last_error gives the reason. Errors detected
 *    deeper in Tinker-HP (an inconsistent keyfile, a missing parameter) end
 *    the process, as in the native programs.
 *  - Phases: thp_load -> setup -> thp_initialize -> evaluations, dynamics,
 *    state changes -> thp_finalize. Each function says in which phase it
 *    can be used.
 *  - Strings are NUL terminated; names are case insensitive.
 *  - Arrays of atoms are double[n][3] (atom major, C order), for all the n
 *    atoms of the system in the order of the xyz file, whatever the number
 *    of processes. Atom numbers given to the interface start at 1, as in
 *    the xyz file.
 *  - Units: Angstrom, Angstrom/ps, kcal/mol, kcal/mol/Angstrom, amu, K,
 *    atm, degrees; time steps in fs (the extensions apply_* and step_*
 *    take ps).
 *  - Platforms: libtinkerhp.so (CPU) and libtinkerhp_gpu.so (GPU) export
 *    the same core functions. The GPU library runs one process
 *    (MPI_COMM_WORLD of size 1) and reads the system in thp_initialize:
 *    the setup functions called before it become keyfile lines, appended
 *    after those given to thp_load, and the masses, the box and the atoms
 *    are known after it; the box cannot change after it.
 *  - Unsupported operations: an extension a platform does not provide is
 *    not exported (its symbol is missing), so check it with dlsym before
 *    use. The GPU library does not export the QM/MM section or the
 *    pointers to the Fortran arrays (thp_ptr_*, CPU host memory). An
 *    exported function that a platform cannot run with the current system
 *    or settings returns 6.
 */
#ifndef TINKERHP_H
#define TINKERHP_H

#ifdef __cplusplus
extern "C" {
#endif

/* version of this interface: a new major version breaks compatibility */
#define TINKERHP_API_VERSION 1

/* ---------------------------------------------------------------------- */
/*  Library                                                               */
/* ---------------------------------------------------------------------- */

/* TINKERHP_API_VERSION of the library. Local, any phase. */
int  thp_api_version(void);

/* platform of the library ("cpu" or "gpu") into buf (len bytes). Local. */
int  thp_platform(char *buf, int len);

/* message of the last refused operation (empty if none). Local. */
void thp_last_error(char *buf, int len);

/* run in the communicator fcomm (a Fortran handle, MPI_Comm_c2f) instead of
   MPI_COMM_WORLD, before thp_load. MPI must be initialized by the caller.
   Local. */
int  thp_set_comm(int fcomm);

/* MPI_Finalize, only if Tinker-HP initialized MPI (thp_load without MPI
   initialized) and the system was finalized; for the exit of the program.
   Collective. */
void thp_finalize_mpi(void);

/* ---------------------------------------------------------------------- */
/*  Lifecycle                                                             */
/* ---------------------------------------------------------------------- */

/* start Tinker-HP (and MPI if needed) and read the system: coordinates
   (xyz), keywords (key) and force field (prm). keywords (may be NULL) holds
   more keyfile lines separated by '\n', read after those of the keyfile, so
   that they take precedence. Then sets up the communicators: with the
   REPLICAS keyword (the same number on every process) the replicas, 4 if
   the number of processes is not a multiple of it (Tinker-HP is then
   started: no other system can be loaded). Collective. */
int  thp_load(const char *xyz, const char *key, const char *prm,
              const char *keywords);

/* set up the system after the setup functions: periodic box, force field,
   domain decomposition, neighbour lists, integrator and initial velocities.
   Collective. */
int  thp_initialize(void);

/* end the run: final output, Colvars restart files. MPI is left to the
   caller (see thp_finalize_mpi). Collective. */
int  thp_finalize(void);

/* ---------------------------------------------------------------------- */
/*  System                                                                */
/* ---------------------------------------------------------------------- */

/* number of atoms (after thp_load), rank of the process and number of
   processes in the communicator of the run (of its replica with multiple
   replicas). Local. */
int  thp_get_n_atoms(void);
int  thp_get_rank(void);
int  thp_get_nproc(void);

/* masses (amu) of the n atoms. Local, after thp_load. */
int  thp_get_masses(int n, double *masses);

/* box lengths and angles: {a, b, c, alpha, beta, gamma}. Local. */
int  thp_get_box(double *box);

/* set the box. Before thp_initialize it replaces the box of the keyfile;
   after, the lengths may change (the atoms keep their positions and are
   redistributed over the processes), not the angles. Collective. */
int  thp_set_box(double a, double b, double c,
                 double alpha, double beta, double gamma);

/* ---------------------------------------------------------------------- */
/*  Setup (collective; they take precedence over the keyfile)            */
/* ---------------------------------------------------------------------- */
/* Before thp_initialize. The temperature, the pressure, the time steps, the
   thermostat (but QTB), the output and the polarization prediction may also
   change after (not with the QTB thermostat, whose noise is built for the
   initial settings). */

/* VERLET, BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA, BAOABRESPA1 */
int  thp_set_integrator(const char *name);
/* active integrator (after thp_initialize: the one used). Local. */
int  thp_get_integrator(char *buf, int len);
/* NVE, NVT, NPT */
int  thp_set_ensemble(const char *name);
/* NONE, BERENDSEN, BUSSI, ANDERSEN, QTB, ADQTB */
int  thp_set_thermostat(const char *name);
/* NONE, BERENDSEN, MONTECARLO, LANGEVIN */
int  thp_set_barostat(const char *name);
int  thp_set_temperature(double kelvin);
int  thp_set_pressure(double atm);
/* outer time step; the multiple time step integrators also take the short
   (RESPA) or the intermediate and short (RESPA1) time steps */
int  thp_set_timestep(double dt_fs);
int  thp_set_respa_timesteps(double dt_fs, double dts_fs);
int  thp_set_respa1_timesteps(double dt_fs, double dti_fs, double dts_fs);
/* vdw, charge, multipole, repulsion, dispersion, chargetransfer, ewald */
int  thp_set_cutoff(const char *interaction, double cutoff);
int  thp_set_ewald_grid(int nx, int ny, int nz);
/* trajectory format: DCD, ARCHIVE, NONE */
int  thp_set_io_type(const char *name);
/* intervals (steps) of the printed energies and of the saved frames,
   0 = never */
int  thp_set_output_frequency(int print_every, int write_every);
/* extrapolation of the induced dipoles from the previous MD steps (1 = on);
   off for minimizations or any sequence of unrelated positions. */
int  thp_set_polar_prediction(int enable);

/* ---------------------------------------------------------------------- */
/*  Evaluation, after thp_initialize                                      */
/* ---------------------------------------------------------------------- */

/* potential energy of the current positions. Collective. */
int  thp_compute_energy(double *epot);

/* potential energy and forces of the current positions; the forces are
   then given by thp_get_forces, the virial by thp_get_virial. istep is
   the step number the neighbour lists use to decide their update (0 =
   rebuild). Collective. */
int  thp_compute_gradient(int istep, double *epot);

/* potential energy of the last evaluation or MD step. Local. */
double thp_get_potential_energy(void);

/* virial (kcal/mol, 3x3) of the last thp_compute_gradient. Local. */
int  thp_get_virial(double *vir);

/* ---------------------------------------------------------------------- */
/*  State of the atoms                                                    */
/* ---------------------------------------------------------------------- */

/* positions, velocities and forces (of the last thp_compute_gradient, for
   the current positions) of all the atoms into buf[n][3]. root < 0 gives
   them to every process, else to process root only (the others' buf is
   left unchanged). Collective. Velocities after thp_initialize. */
int  thp_get_positions(int n, double *buf, int root);
int  thp_get_velocities(int n, double *buf, int root);
int  thp_get_forces(int n, double *buf, int root);

/* set the positions or velocities of all the atoms from buf[n][3] (those
   of process 0; buf is overwritten with them on the other processes).
   After thp_initialize the atoms may move by any distance: they are given
   to the processes of their domains, the neighbour lists are rebuilt and
   the next MD step starts from the forces of the new positions.
   Collective. Velocities after thp_initialize. */
int  thp_set_positions(int n, double *buf);
int  thp_set_velocities(int n, double *buf);

/* ---------------------------------------------------------------------- */
/*  Dynamics, after thp_initialize                                        */
/* ---------------------------------------------------------------------- */

/* nsteps MD steps of the active integrator, numbered first_step,
   first_step+1, ... (the step numbers drive the printed and saved output
   and the list updates), of dt_fs each (the outer time step for the
   multiple time step integrators). A changed dt_fs is checked as by
   thp_set_timestep (error 1) and keeps the inner RESPA time steps. Stops
   after the step at which PLUMED stops the run (COMMITTOR), and runs no
   step once it did. Collective. */
int  thp_step(int nsteps, int first_step, double dt_fs);

/* write the current frame as at step istep (saved if istep is a multiple
   of the write interval) to the trajectory of xyz (its name without the
   extension). Collective. */
int  thp_save(int istep, const char *xyz);

/* ---------------------------------------------------------------------- */
/*  Extensions (optional: check that the symbol exists)                   */
/* ---------------------------------------------------------------------- */

/* one step of a given integrator (dt in ps) */
void thp_step_verlet(int istep, double dt_ps);
void thp_step_beeman(int istep, double dt_ps);
void thp_step_respa(int istep, double dt_ps);
void thp_step_respa1(int istep, double dt_ps);
void thp_step_baoab(int istep, double dt_ps);
void thp_step_baoabrespa(int istep, double dt_ps);
void thp_step_baoabrespa1(int istep, double dt_ps);

/* operator splitting: positions (A), velocities (B) and Langevin
   friction and noise (O) over dt_ps; the forces come from
   thp_compute_gradient. With RATTLE constraints they keep them as the
   native BAOAB integrators do: A corrects positions and velocities, B and
   O the velocities. Collective. */
void thp_apply_a(double dt_ps);
void thp_apply_b(double dt_ps);
void thp_apply_o(double dt_ps);

/* RATTLE distance constraints (keywords RATTLE, RATTLE-DISTANCE), after
   thp_initialize: their number (0 without RATTLE), their atoms (int[n][2],
   numbered from 1) and lengths (Angstrom), and the number of degrees of
   freedom of the dynamics (3 per active atom, less the constraints and the
   removed center of mass motion; -1 before thp_initialize). Local.
   thp_initialize projects the starting positions and velocities onto the
   constraints. */
int  thp_get_n_constraints(void);
int  thp_get_constraints(int n, int *atoms, double *lengths);
int  thp_get_n_dof(void);

/* project the positions (from the current ones, velocities unchanged) or
   the velocities onto the constraints; nothing without RATTLE. After
   thp_initialize. Collective. */
int  thp_constrain_positions(void);
int  thp_constrain_velocities(void);

/* atom groups (keywords GROUP, GROUP-SELECT...): group of each atom
   (0 = none), group-group weights of the interactions */
void thp_init_groups(void);
int  thp_get_n_groups(void);
int  thp_set_atom_group(int atom, int group);
int  thp_set_group_list(int n, const int *groups);
int  thp_set_group_weight(int group_a, int group_b, double weight);
void thp_update_groups(void);

/* alchemical changes (keywords LIGAND, MUTATE, LAMBDA...) */
void thp_init_mutate(void);
int  thp_set_lambda(double lambda);
int  thp_set_lambda_components(double vlambda, double elambda, double tlambda);
int  thp_set_lambda_bounds(double bvlambda, double belambda);
void thp_set_softcore(double alpha, double exponent, double k, double t,
                      double s);
int  thp_set_vdw_annihilate(int annihilate);
int  thp_mutate_atom(int atom, int type0, int type1);
int  thp_set_ligand_atoms(int count, const int *atoms);
double thp_get_lambda(void);
double thp_get_vlambda(void);
double thp_get_elambda(void);
double thp_get_tlambda(void);
/* dE/dlambda, dE/delambda and dE/dvlambda of the last evaluation
   (thp_compute_gradient or MD step), summed over the processes; computed
   with the keyword LAMBDADYN (with or without Colvars). dE/dlambda uses
   the slopes of elambda and vlambda with respect to lambda (set by
   thp_set_lambda or by lambda dynamics). Collective. */
int  thp_get_lambda_derivatives(double *derivatives);

/* energy (*epot) and gradient (double[n][3], zero for the inactive atoms)
   of the current positions, however far they moved: the atoms are given
   to the processes of their domains and the lists rebuilt, with no
   extrapolation of the induced dipoles; the next MD step starts from the
   forces of the positions. After thp_initialize. Collective. */
int  thp_compute_energy_and_gradient(int n, double *epot, double *gradient);
/* energy (*epot) alone of the current positions, however far they moved:
   the redistribution of thp_compute_energy_and_gradient, where
   thp_compute_energy keeps the lists of the last step. After
   thp_initialize. Collective. */
int  thp_compute_fresh_energy(double *epot);

/* low storage BFGS minimization of the positions in Cartesian coordinates
   (keywords of the minimize program, no output file) down to an RMS
   gradient per atom grdmin (kcal/mol/Angstrom); max_iter < 0 keeps the
   keyword MAXITER. epot and grms: final energy and RMS gradient. The next
   MD step starts from the forces of the new positions. After
   thp_initialize. Collective. */
int  thp_minimize(double grdmin, int max_iter, double *epot, double *grms);

/* bonds (after thp_initialize): their number, their atoms (int[n][2],
   numbered from 1) and equilibrium lengths (Angstrom, 0 without bond
   stretching parameter). Local. */
int  thp_get_n_bonds(void);
int  thp_get_bonds(int n, int *atoms, double *lengths);

/* QM/MM (CPU), see python/tinkerhp/qmmm. thp_set_qm_atoms, before
   thp_initialize, gives the QM atoms (count, numbered from 1) no MM charge,
   multipole or polarizability; covalent (1) lets bonds cross the boundary
   of the QM region. thp_qmmm_check_terms (after thp_initialize) refuses
   the terms QM/MM does not support and, without covalent, QM regions that
   cut a molecule. Arrays of atoms are for all the n atoms; in e, Angstrom,
   and the potential and its derivatives up to the third in the order of
   Tinker's fphi (20 components). */
int  thp_set_qm_atoms(int count, const int *atoms, int covalent);
int  thp_qmmm_check_terms(void);
/* callback status = hook(n, dograd, &energy, gradient[n][3]) called on
   every process by the energy (dograd = 0) and gradient (dograd = 1) of
   Tinker-HP before their terms, with all the positions known to every
   process: the QM and QM-MM energy (kcal/mol) and gradient
   (kcal/mol/Angstrom, only needed with dograd), added to the extra term.
   NULL removes it. Local. */
void thp_set_qmmm_hook(int (*hook)(int, int, double *, double *));
/* smallest box length (Angstrom) the callback accepts: the Monte Carlo
   barostat rejects the trial boxes below it without evaluating them
   (0 = no limit). Local. */
void thp_qmmm_set_box_limit(double boxmin);
/* MM multipoles in the global frame (double[n][10]: q, mu, theta xx yy zz
   xy xz yz with theta = 1/2 (3rr - r^2)), polarizabilities (Angstrom^3),
   for the positions known to the process. Local. */
int  thp_get_mm_multipoles(int n, double *multipoles);
int  thp_get_polarizabilities(int n, double *alpha);
/* derivatives of the MM multipoles with respect to elambda, in the layout
   of thp_get_mm_multipoles: the unscaled moments of the mutated atoms,
   zero for the others and the QM atoms. Local. */
int  thp_get_mm_lambda_multipoles(int n, double *multipoles);
/* QM-MM part of dE/delambda (kcal/mol) of the current callback, the same
   on every process, added to the derivatives by the gradient. Within the
   hook. Local. */
void thp_qmmm_set_delambdae(double de);
/* van der Waals, charge, multipole and polarization energies of the last
   evaluation. Local. */
int  thp_get_energy_terms(double *terms);
/* electrostatic factor (kcal/mol Angstrom/e^2), Bohr (Angstrom), Hartree
   (kcal/mol); Ewald coefficient of the charges (1/Angstrom, 0 = none).
   Local. */
int  thp_get_coulomb_constants(double *constants);
double thp_get_ewald_coefficient(void);
/* gradient (double[n][3]) of the MM charges and multipoles in the external
   potential u (double[n][20], kcal/mol/e/Angstrom^k) of process 0, torques
   included. Within the hook. Collective. */
int  thp_qmmm_mm_gradient(int n, double *u, double *gradient);
/* induced dipoles (double[n][3] each, e Angstrom) in the permanent field
   plus the external field (double[n][3], e/Angstrom^2) of process 0, which
   stays in the later solves until thp_qmmm_clear_field. Within the hook.
   Collective. */
int  thp_qmmm_induce(int n, double *field, double *ud, double *up);
void thp_qmmm_clear_field(void);
/* copy of count doubles of process 0 on every process. Collective. */
void thp_broadcast_doubles(int count, double *buf);
/* periodic QM/MM: PME far field at the npt QM points (double[npt][3],
   Angstrom; hosts: the atoms, numbered from 1, holding them) of the MM
   charges and multipoles, of the MM dipoles dip (double[n][3]), and that of
   the QM multipoles (double[npt][10]) at the MM atoms, minus the bare
   Coulomb of the near sites times their weight wnear (double[n]) at their
   minimum images around center. u: double[npt][20], or double[n][20] for
   the potential at the MM atoms. The arguments of process 0 are used.
   Within the hook. Collective. */
int  thp_qmmm_far_potential(int npt, const int *hosts, double *pos, double *center,
                            int n, double *wnear, double *u);
int  thp_qmmm_far_dipole_potential(int npt, const int *hosts, double *pos,
                                   double *center, int n, double *wnear,
                                   double *dip, double *u);
int  thp_qmmm_far_mm_potential(int npt, const int *hosts, double *pos,
                               double *multipoles, double *center, int n,
                               double *wnear, double *u);

/* step at which PLUMED stopped the run (COMMITTOR reaching a basin), 0 if
   it did not or the library is built without PLUMED */
int  thp_plumed_stop_step(void);

/* multiple replicas (CPU): index of the replica of the process (from 0, 0
   without replicas) and number of replicas (1 without). Local, after
   thp_load. */
int  thp_get_replica(void);
int  thp_get_n_replicas(void);

/* addresses of the arrays of Tinker-HP (CPU, in memory of the host): x, y,
   z (n), velocities and accelerations (n x 3), masses (n), groups (n).
   With several processes each one only keeps its own atoms up to date. */
double *thp_ptr_x(void);
double *thp_ptr_y(void);
double *thp_ptr_z(void);
double *thp_ptr_v(void);
double *thp_ptr_a(void);
double *thp_ptr_mass(void);
int    *thp_ptr_groups(void);
/* atomic numbers (n) */
int    *thp_ptr_atomic(void);

#ifdef __cplusplus
}
#endif

#endif /* TINKERHP_H */
