//
//     Sorbonne University
//     Washington University in Saint Louis
//     University of Texas at Austin
//

/// @file colvarproxy_tinkerhp.h
/// @brief Colvars proxy class of Tinker-HP.
///
/// Implementation of the colvarproxy class for Tinker-HP; it talks to the
/// Fortran code through the C functions declared in
/// colvarproxy_tinkerhp_interface.h.

#ifndef COLVARPROXY_TINKERHP_H
#define COLVARPROXY_TINKERHP_H


#include <mpi.h>
#include <colvarproxy.h>
#include <colvarproxy_system.h>
#include "colvarproxy_tinkerhp_interface.h"
#include <iostream>

/// @brief Communication between Colvars and Tinker-HP
/// (implementation of \link colvarproxy \endlink).
///
/// The object is created on the master rank only (dynamic.f90), which does
/// all the Colvars computations; units are "real" (Angstrom, kcal/mol).
/// @ingroup freeenergy
class colvarproxy_tinkerhp : public colvarproxy {
public:
  /// @brief Builds the proxy and initializes Colvars (see init()).
  colvarproxy_tinkerhp();
  /// @brief Runs the Colvars post-run step (outputs) if Colvars is active.
  ~colvarproxy_tinkerhp();

  /// @brief Performs the Colvars computation of the current step.
  /// @param[in] new_step an MD step (true) or the step zero on the starting
  /// coordinates (false)
  /// @return biasing energy (kcal/mol); 0 on ranks other than the master
  double compute(bool new_step);
  /// Print a message to the main log
  void log(std::string const &message) { std::cout << "colvars: " << message; }

  /// @brief Whether a bias or variable requested the total atomic forces.
  bool total_forces_enabled() const { return total_force_requested; };

private:
  std::string config_file;      ///< Colvars configuration file (input.colvars)

  bool total_force_requested;   ///< total forces requested by Colvars
  bool colvars_restart;         ///< set to false at init, otherwise unused
  double bias_energy;           ///< bias energy accumulated during compute()

  /// @brief Initializes Colvars: reads the timestep, temperature, Boltzmann
  /// constant, MPI info and file names from Tinker-HP, reads the
  /// configuration file and sends the Colvars atom list back; sets
  /// use_colvars to false if there is no configuration file.
  void init();
  /// @brief Sends Tinker-HP the atom groups whose molecules bounds must wrap
  /// together (see the definition).
  void set_wrap_groups();
  /// size of the system (number of atoms)
  int n;
  /// @brief Checks the unit system: only "real" (Angstrom, kcal/mol) is
  /// supported.
  /// @return COLVARS_OK, or COLVARS_ERROR for other units
  int set_unit_system(std::string const &units_in, bool check_only);

  /// \brief mpi communicator, associated rank and number of procs
  int commcv;   ///< Fortran MPI communicator of Tinker-HP (COMM_TINKER)
  int rankcv;   ///< rank in that communicator
  int nproccv;  ///< number of processes in that communicator

  MPI_Comm inter_comm;        // MPI comm with 1 root proc from each world
  //replicas_mpi_comm_t inter_comm;        // MPI comm with 1 root proc from each world
  int inter_me, inter_num;    // rank for the inter replica comm

  /// @brief Pseudo-random number with Gaussian distribution, from the
  /// Tinker-HP generator.
  cvm::real rand_gaussian(){
    double temp_rand;
    rand_colvars_(&temp_rand);
    return temp_rand;
    } 
  /// Pass restraint energy value for current timestep to MD engine
  void add_energy(cvm::real energy);

  /// @brief Records whether the total atomic forces are requested.
  void request_total_force (bool yesno);

  /// @brief Total forces given by Tinker-HP are those of the current step.
  bool total_forces_same_step() const
  {
      return true;
  }

  /// @brief Requests an atom for Colvars (numeric index, 1-based) and
  /// stores its mass.
  /// @return index of its slot in the Colvars atom arrays (shared when the
  /// atom was already requested), or COLVARS_INPUT_ERROR
  int init_atom(int atom_number);

  /// Check that this atom number is valid, but do not initialize the
  /// corresponding atom yet.
  /// @return the 0-based atom index, or COLVARS_INPUT_ERROR if negative
  int check_atom_id(int atom_number);

  /// Print a message to the main log and let the rest of the program handle the error
  /// In Tinker-HP we consider all errors as fatal
  inline void error(std::string const &message) { std::cout << "colvars: " << message << std::endl; fatal_error_(); }

  /// @brief Runs the Tcl force callback (only with COLVARS_TCL).
  virtual int run_force_callback();

  /// @brief Runs a Tcl scripted colvar (only with COLVARS_TCL).

  virtual int run_colvar_callback(std::string const &name,
                                  std::vector<const colvarvalue *> const &cvcs,
                                  colvarvalue &value);

  /// @brief Runs the gradient of a Tcl scripted colvar (only with
  /// COLVARS_TCL).

  virtual int run_colvar_gradient_callback(std::string const &name,
                                           std::vector<const colvarvalue *> const &cvc_values,
                                           std::vector<cvm::matrix2d<cvm::real> > &gradient);

  /// Get value of alchemical lambda parameter from back-end
  int get_alch_lambda(cvm::real* lambda) {
    // Call C/Fortran implementation
    get_alch_lambda_(lambda);
    return COLVARS_OK;
  }

  /// Set value of alchemical lambda parameter in back-end
  int send_alch_lambda() {
    // Call C/Fortran implementation
    set_alch_lambda_(&cached_alch_lambda);
    return COLVARS_OK;
  }

  /// Get energy derivative with respect to lambda
  int get_dE_dlambda(cvm::real* dE_dlambda) {
    // Call C/Fortran implementation
    get_delambda_(dE_dlambda);
    return COLVARS_OK;
  }

  /// Apply a force on the energy derivative with respect to lambda:
  /// not supported, the forces of a bias on alchFLambda would be lost
  int apply_force_dE_dlambda(cvm::real* /* force */) {
    return cvmodule->error("Error: biasing forces on the alchemical force (alchFLambda) "
                           "are not supported in Tinker-HP.\n", COLVARS_NOT_IMPLEMENTED);
  }

  /// Get second derivative of the energy with respect to lambda
  int get_d2E_dlambda2(cvm::real* d2E_dlambda2) {
    // Call C/Fortran implementation
    get_d2edlambda2_(d2E_dlambda2);
    return COLVARS_OK;
  }

};

#endif
