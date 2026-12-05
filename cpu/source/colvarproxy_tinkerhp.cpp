//
//     Sorbonne University
//     Washington University in Saint Louis
//     University of Texas at Austin
//

/// @file colvarproxy_tinkerhp.cpp
/// @brief Colvars proxy of Tinker-HP: C entry points and implementation of
/// colvarproxy_tinkerhp.

#ifdef COLVARS
#include "colvarproxy_tinkerhp.h"
#include "colvarproxy_tinkerhp_interface.h"
#include <colvarscript.h>
#include <colvar.h>
#include <colvarcomp.h>
#include <colvarcomp_coordnums.h>
#include <mpi.h>

// This to avoid having to pass around proxy pointers
// This is unique to each MPI rank
static colvarproxy_tinkerhp* unique_colvarproxy_object;

// **********************************************
// The following three pure C functions are callable from Fortran
// technically they could live in a separate, tiny source file

/// @brief Creates the Colvars proxy and stores it in
/// unique_colvarproxy_object.
/// @return pointer to the proxy
/// @ingroup freeenergy
void *allocate_colvars()
{
    colvarproxy_tinkerhp *proxy = new colvarproxy_tinkerhp();
    unique_colvarproxy_object = proxy;
    return proxy;
}

/// @brief Runs the Colvars computation of the current step.
/// @ingroup freeenergy
void compute_colvars ()
{
  unique_colvarproxy_object->compute(true);
}

/// @brief Runs the Colvars computation of the step zero, on the starting
/// coordinates.
/// @ingroup freeenergy
void compute_colvars_step_zero ()
{
  unique_colvarproxy_object->compute(false);
}

/// @brief Deletes the Colvars proxy, triggering the Colvars post-run.
/// @ingroup freeenergy
void delete_colvars ()
{
  delete unique_colvarproxy_object;
  unique_colvarproxy_object = nullptr;
}


// **********************************************
// Implementation of colvarproxy_tinkerhp follows

colvarproxy_tinkerhp::colvarproxy_tinkerhp()
{
  init();
}

colvarproxy_tinkerhp::~colvarproxy_tinkerhp()
{
  // the proxy only exists on the master rank
  if (cvmodule) {
    // Finalize e.g. output from biases, and flush output streams
    post_run();
  }
  // ~colvarproxy deletes the colvarmodule instance
}

/// @brief Colvars initialization: system size, timestep, temperature,
/// Boltzmann constant, MPI info, configuration, output and restart files,
/// Colvars atom list sent to Tinker-HP and multi-replica communicator.
/// Sets use_colvars to false when there is no configuration file.
/// @ingroup freeenergy
void colvarproxy_tinkerhp::init() {
  // Initialize colvars.
  get_system_size_(&n);
  // timestep (fs), temperature and Boltzmann constant of the simulation:
  // the dt() and boltzmann() of colvarproxy_system are not virtual, they
  // return what is set here
  cvm::real dt;
  get_sim_dt_(&dt);
  set_integration_timestep(dt);
  cvm::real T;
  get_sim_temp_(&T);
  set_target_temperature(T);
  get_sim_boltzmann_(&boltzmann_);
  angstrom_value_ = 1.0;
  get_mpi_(&commcv,&rankcv,&nproccv);

  colvars_restart = false;
  // the input file must be "<input>.colvars"
  char* buff;
  int len_buff;
  get_input_filename_(&buff,&len_buff);
  if (len_buff>0) {
    bool use_colvars = true;
    set_use_colvars_(&use_colvars);
    config_file = std::string(buff,len_buff);
  // Output
    get_output_filename_(&buff,&len_buff);
    output_prefix_str = std::string(buff,len_buff);
  //
    get_restart_filename_(&buff,&len_buff);
    input_prefix_str = std::string(buff,len_buff);

//
  // initiate module: this object will be the communication proxy
    cvmodule = new colvarmodule (this);
    if (cvm::debug()) {
      cvmodule->log("Using TINKER-HP interface, version 1.0\n");
    }
    // multi-replica support, before the configuration: the biases read the
    // replica index and number there (metadynamics replicaID, OPES walkers)
    int inter_comm_temp;
    get_root2root_(&inter_comm_temp);
    inter_comm = MPI_Comm_f2c( (MPI_Fint) inter_comm_temp );
    set_replicas_mpi_communicator(inter_comm);
    cvmodule->read_config_file(config_file.c_str());
    cvmodule->setup_input();
    cvmodule->setup_output();

//    if (step != 0) {
//      cvmodule->log("Initializing step number to "+cvm::to_str(step)+".\n");
//      cvmodule->it = cvmodule->it_restart = step;
//    }
  
    if (cvm::debug()) {
      cvmodule->log("colvars_atoms = "+cvm::to_str (atoms_ids)+"\n");
      cvmodule->log("positions = "+cvm::to_str (atoms_positions)+"\n");
      cvmodule->log(cvm::line_marker);
    }

    int ncvatoms = atoms_ids.size();
    set_cvatoms_ids_(&ncvatoms, &atoms_ids[0]);
    set_wrap_groups();
//  
    if (cvm::debug())
      log("done initializing the colvars proxy object.\n");
  }
  else {
    bool use_colvars = false;
    set_use_colvars_(&use_colvars);
  }
} // End colvars initialization.

/// @brief Asks Tinker-HP to wrap together the molecules of each atom group
/// whose coordinates must stay whole, because its CVC uses more than the
/// minimum-image distances between its atoms:
/// - the groups centered or rotated to a reference (rmsd, eigenvector,
///   gyration, inertia, path CVs, explicit centerToReference or
///   rotateToReference), with their fitting group;
/// - the groups of the CVCs that Colvars marks as functions of centers of
///   mass (distance, distanceZ, distanceXY, distanceVec, distanceDir, angle,
///   dihedral, polarTheta, polarPhi);
/// - the groups of the CVCs that use centers or dipoles without that mark:
///   dipoleMagnitude, dipoleAngle and groupCoord;
/// - the groups of the orientation-based CVCs (orientation,
///   orientationAngle, orientationProj, tilt, spinAngle,
///   eulerPhi/Psi/Theta), which fit them internally.
/// The groups of pairwise CVCs (coordNum, selfCoordNum, hBond, distanceInv,
/// distancePairs) have their molecules wrapped one by one. WRAP-TOGETHER
/// joins the groups that are not detected: those of a coordNum reduced to
/// their center (group1CenterOnly, group2CenterOnly, options Colvars keeps
/// protected) and those of a CVC nested in a combination
/// (linearCombination, customColvar, neuralNetwork).
/// @ingroup freeenergy
void colvarproxy_tinkerhp::set_wrap_groups()
{
  for (colvar *cv : *(cvmodule->variables())) {
    for (auto const &comp : cv->get_cvcs()) {
      colvar::cvc *const cvc = comp.get();
      bool const is_whole_cvc =
        cvc->is_enabled(colvardeps::f_cvc_com_based) ||
        dynamic_cast<colvar::orientation *>(cvc) != nullptr ||
        dynamic_cast<colvar::dipole_magnitude *>(cvc) != nullptr ||
        dynamic_cast<colvar::dipole_angle *>(cvc) != nullptr ||
        dynamic_cast<colvar::groupcoordnum *>(cvc) != nullptr;
      for (cvm::atom_group *ag : cvc->atom_groups) {
        if (ag->b_dummy) continue;
        bool const is_fitted = ag->is_enabled(colvardeps::f_ag_center) ||
                               ag->is_enabled(colvardeps::f_ag_rotate);
        if (!is_fitted && !is_whole_cvc) continue;
        std::vector<int> ids(ag->ids());
        if (is_fitted && ag->fitting_group) {
          std::vector<int> const &fit_ids = ag->fitting_group->ids();
          ids.insert(ids.end(), fit_ids.begin(), fit_ids.end());
        }
        int nids = ids.size();
        if (set_wrap_group_(&nids, ids.data()))
          log("the molecules of atom group \"" + ag->key + "\" of colvar \"" +
              cv->name + "\" are wrapped together.\n");
      }
    }
  }
}

// **** ATOMS ****
/// @brief Requests an atom (1-based number) for Colvars and stores its mass.
/// @return slot index of the atom, or COLVARS_INPUT_ERROR
/// @ingroup freeenergy
int colvarproxy_tinkerhp::init_atom(int atom_number)
{
  // save time by checking first whether this atom has been requested before
  // (this is more common than a non-valid atom number)
  int aid = (atom_number-1);

//  if ( (atom_number < 0) || (atom_number > n) ) {
//    cvm::fatal_error ("Error: invalid atom number specified, "+
//                      cvm::to_str (atom_number+1)+"\n");
//  }

  for (size_t i = 0; i < atoms_ids.size(); i++) {
    if (atoms_ids[i] == aid) {
      // this atom id was already recorded
      atoms_refcount[i] += 1;
      return i;
    }
  }

  if (aid < 0) {
    return COLVARS_INPUT_ERROR;
  }

  int const index = add_atom_slot(aid);
  // masses
  double mass;
  get_mass_atom_(&atom_number,&mass);
  atoms_masses.back() = mass;
  updated_masses_= true;
  return index;
}

/// @brief Adds the bias energy (kcal/mol) to Tinker-HP and to bias_energy.
/// @ingroup freeenergy
void colvarproxy_tinkerhp::add_energy(cvm::real energy) {
  add_energy_tinker_(&energy);
  bias_energy += energy;
}

/// @brief Records whether the total atomic forces are requested.
/// @ingroup freeenergy
void colvarproxy_tinkerhp::request_total_force (bool yesno) {
  total_force_requested = yesno;
}

/// @brief Checks a 1-based atom number (lower bound only).
/// @return the 0-based index, or COLVARS_INPUT_ERROR
/// @ingroup freeenergy
int colvarproxy_tinkerhp::check_atom_id(int atom_number)
{
  int const aid = atom_number-1;

  if (cvm::debug())
    log("Adding atom "+cvm::to_str(atom_number)+
        " for collective variables calculation.\n");

  // TODO add upper boundary check?
  if ( (aid < 0) ) {
    cvmodule->error("Error: invalid atom number specified, "+
               cvm::to_str(atom_number)+"\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }

  return aid;
}

/// @brief Accepts only the "real" unit system (Angstrom, kcal/mol).
/// @ingroup freeenergy
int colvarproxy_tinkerhp::set_unit_system(std::string const &units_in, bool /*check_only*/)
{
  if (units_in != "real") {
    cvmodule->error("Error: Specified unit system \"" + units_in + "\" is unsupported in Tinker-HP. Supported units are \"real\" (A, kcal/mol).\n");
    return COLVARS_ERROR;
  }
  return COLVARS_OK;
}

/// @brief Colvars computation of one step on the master rank.
///
/// Advances the Colvars step counter for an MD step, sets the periodic box,
/// gets the positions and total forces of the Colvars atoms, calls the
/// Colvars module and sends the bias forces back to Tinker-HP.
/// @param[in] new_step an MD step (true) or the step zero on the starting
/// coordinates (false), which keeps the step and gives no total forces
/// @return bias energy (kcal/mol); 0 on the other ranks
/// @ingroup freeenergy
double colvarproxy_tinkerhp::compute(bool new_step)
{
// only the master does the calculation
   if (rankcv>0) {
     return 0.0;
   }

  // Colvars maintains its own time step count: the step zero, on the
  // starting coordinates, is the step of the state file (0 without one),
  // and each MD step advances it
  if (new_step) {
    cvmodule->it++;
  }

  // lattice vectors of the periodic box (Colvars applies the minimum image)
  cvm::rvector a, b, c;
  get_pbc_(&a[0], &b[0], &c[0]);
  boundaries_.set_boundaries(true, true, true, a, b, c);


  if (cvm::debug()) {
    cvmodule->log(std::string(cvm::line_marker)+
             "colvarproxy_tinker, step no. "+cvm::to_str(cvmodule->it)+"\n"+
             "Updating internal data.\n");
  }

  // zero the forces on the atoms, so that they can be accumulated by the colvars
  for (size_t i = 0; i < atoms_new_colvar_forces.size(); i++) {
    atoms_new_colvar_forces[i].reset();
  }

  // get the new positions
  for (size_t i = 0; i < atoms_ids.size(); i++) {
    cvm::rvector r1;
    int atom_number = i+1;
    get_pos_atom_(&atom_number,&r1[0],&r1[1],&r1[2]);
    atoms_positions[i] = r1;
  }

  bias_energy = 0.0;

  // fill the total forces array
  for (size_t i = 0;i <atoms_ids.size(); i++) {
    int atom_number = i+1;
    cvm::rvector forces;
    get_forces_tot_(&atom_number,&forces[0],&forces[1],&forces[2]);
    atoms_total_forces[i] = forces;
  }
  // Tinker-HP gives the total forces of the current step (total_forces_same_step),
  // none at the step zero
  if (new_step && total_force_requested) {
    set_total_forces_valid();
  }

  if (cvm::debug()) {
    cvmodule->log("atoms_ids = "+cvm::to_str(atoms_ids)+"\n");
    cvmodule->log("atoms_ncopies = "+cvm::to_str(atoms_refcount)+"\n");
    cvmodule->log("atoms_positions = "+cvm::to_str(atoms_positions)+"\n");
    cvmodule->log("atoms_new_colvar_forces = "+cvm::to_str(atoms_new_colvar_forces)+"\n");
    cvmodule->log("atoms_total_forces = "+cvm::to_str(atoms_total_forces)+"\n");
    cvmodule->log("CVM timestep: " + cvm::to_str(cvmodule->step_absolute())+"\n");
    cvmodule->log("CVM temperature:  " + cvm::to_str(target_temperature()) + "\n");
  }

  // call the collective variable module
  cvmodule->calc();

  if (cvm::debug()) {
    std::cout<<"dt "<<dt()<<std::endl;
    std::cout<<"bias "<<bias_energy<<std::endl;
  }

  // fill the forces array
  for (size_t i = 0;i <atoms_ids.size(); i++) {
    int atom_number = i+1;
    cvm::rvector forces;
    forces = atoms_new_colvar_forces[i];
    add_forces_tinker_(&atom_number,&forces[0]);
  }


  if (cvm::debug()) {
//    cvmodule->log("Value of first colvar: " + cvm::to_str((*cvmodule->variables())[0]->value()) + "\n");
    cvmodule->log("atoms_ids = "+cvm::to_str(atoms_ids)+"\n");
    cvmodule->log("atoms_ncopies = "+cvm::to_str(atoms_refcount)+"\n");
    cvmodule->log("atoms_positions = "+cvm::to_str(atoms_positions)+"\n");
    cvmodule->log("atoms_new_colvar_forces = "+cvm::to_str(atoms_new_colvar_forces)+"\n");
    cvmodule->log("atoms_total_forces = "+cvm::to_str(atoms_total_forces)+"\n");
  }

  return bias_energy;
}

#ifdef COLVARS_TCL

/// @brief Runs the Tcl force callback script.
/// @ingroup freeenergy
int colvarproxy_tinkerhp::run_force_callback()
{
  int res = colvarproxy::tcl_run_force_callback();
  if (res == COLVARS_NOT_IMPLEMENTED)
    cvmodule->log("Tcl scripts are not enabled in this build of the Colvars library / Tinker-HP.\n");
  if (res != COLVARS_OK)
    cvmodule->error("Error running Tcl forces script.\n");
  return res;
}

/// @brief Runs a Tcl scripted colvar.
/// @ingroup freeenergy
int colvarproxy_tinkerhp::run_colvar_callback(
                         std::string const &name,
                         std::vector<const colvarvalue *> const &cvc_values,
                         colvarvalue &value)
{
  int res = colvarproxy::tcl_run_colvar_callback(name, cvc_values, value);
  if (res == COLVARS_NOT_IMPLEMENTED)
    cvmodule->log("Tcl scripts are not enabled in this build of the Colvars library / Tinker-HP.\n");
  if (res != COLVARS_OK)
    cvmodule->error("Error running Tcl colvar script.\n");
  return res;
}

/// @brief Runs the gradient of a Tcl scripted colvar.
/// @ingroup freeenergy
int colvarproxy_tinkerhp::run_colvar_gradient_callback(
                         std::string const &name,
                         std::vector<const colvarvalue *> const &cvc_values,
                         std::vector<cvm::matrix2d<cvm::real> > &gradient)
{
  int res = colvarproxy::tcl_run_colvar_gradient_callback(name, cvc_values,
                                                       gradient);
  if (res == COLVARS_NOT_IMPLEMENTED)
    cvmodule->log("Tcl scripts are not enabled in this build of the Colvars library / Tinker-HP.\n");
  if (res != COLVARS_OK)
    cvmodule->error("Error running Tcl colvar gradient script.\n");
  return res;
}

#endif
#endif
