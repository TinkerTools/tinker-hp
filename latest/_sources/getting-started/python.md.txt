---
owner: Louis Lagardère
status: reviewed
---

# Python interface

{avail}`python`

The `tinkerhp` Python package runs Tinker-HP from a Python script, through
the C interface of its library: setting up a system, computing energies and
forces, running molecular dynamics or minimizations, and reading or changing
positions, velocities, the box and the alchemical state between steps. It is
the way to couple Tinker-HP with other codes (QM/MM, ASE, custom
integrators, analysis on the fly).

## Installation

The package lives in `python/`. It needs the shared library of Tinker-HP,
built with `--enable-python` ({doc}`install`), which produces
`cpu/lib/libtinkerhp.so`. Install the package in the Python environment that
will run Tinker-HP, in editable mode, from the top of the repository:

```sh
(cd cpu && ./configure --enable-python [options] && make)
pip install -e python            # numpy only
pip install -e "python[ase]"     # with the ASE calculator
```

The extra `[qmmm]` adds PySCF ({doc}`../methods/qmmm`). The editable install
leaves the package in the tree, so it still finds `cpu/lib/libtinkerhp.so`;
a plain `pip install` copies it elsewhere, and the library must then be given
by `$TINKERHP_CPU_LIB` or `lib_path`. Adding `python` to `PYTHONPATH`
works too.

`Simulation` looks for the library in its `lib_path` argument, then in
`$TINKERHP_CPU_LIB` (`$TINKERHP_GPU_LIB` for the GPU), then, for the CPU,
`$TINKERHP_LIB` and `cpu/lib/libtinkerhp.so`. With
`platform="gpu"`, the same calls run the GPU library
`libtinkerhp_gpu.so`, built by the GPU code with `TINKERHP_LINK_MODE=SHARED`
(presets `gpu-all-double-shared` and `gpu-all-fpa-shared`, which create
`build/<preset>/lib/libtinkerhp_gpu.so`). This library is not in the CPU
tree, so give its path with
`TINKERHP_GPU_LIB=/path/to/gpu/build/<preset>/lib/libtinkerhp_gpu.so` (or
`lib_path`).

The GPU library provides the whole interface except
`energy_terms()`, `compute_fresh_energy()`, `broadcast()`, the views of the
arrays of the library (the properties `positions`, `velocities`,
`accelerations`, `masses`, `atomic_numbers`, `group_list`, and `get_state()`,
which returns them) and all of QM/MM, which raise
`NotImplementedError` there. The copies `get_positions()`,
`get_velocities()`, `get_forces()` and `get_masses()` are available on both;
the accelerations cannot be read on the GPU; `plumed_stop_step` is always 0. The alchemical
changes, groups, splitting operators, `minimize()` and replicas are
available on both. The GPU library runs one MPI
process per replica (a single process without replicas), in
`MPI_COMM_WORLD`. With Deep-HP, configure by hand with
`-DTINKERHP_ENABLE_NN=ON -DTINKERHP_LINK_MODE=SHARED`, and run the script
with the Python of the `deep-hp` environment.

## A first script

```python
from tinkerhp import Simulation

with Simulation(xyz="water.xyz", key="water.key", prm="amoebabio18.prm",
                keywords={"vdw-cutoff": 9.0, "polar-eps": 1e-6}) as sim:
    sim.set_ensemble("NVT")
    sim.set_temperature(300.0)
    sim.set_integrator("BAOABRESPA")
    sim.set_timestep(2.0)            # fs
    sim.initialize()
    print(sim.compute_energy())      # kcal/mol
    sim.step(1000)                   # the MD loop runs in the library
```

`keywords` adds key file lines (a dict, a list of lines or a string), read
after those of the key file so that they take precedence. The script runs in
parallel with `mpirun -np N python script.py`: every process runs it, and
Tinker-HP distributes the atoms among them as in the native programs. There
is one `Simulation` per process (the state of Tinker-HP is global); the
`with` block calls `finalize()` at its end.

## Life cycle

1. **Create** `Simulation(xyz, key, prm, ...)`: reads the files and the
   keywords.
2. **Configure**, before `initialize()`: `set_ensemble()` (`NVE`, `NVT`,
   `NPT`), `set_integrator()`, `set_thermostat()`, `set_barostat()`,
   `set_temperature()`, `set_pressure()`, `set_timestep()` (outer, and the
   RESPA inner steps), `set_cutoff()`, `set_ewald_grid()`, `set_box()`,
   `set_io_type()` (`DCD`, `ARCHIVE` or `NONE`), `set_output_frequency()`.
   These settings take precedence over the key file.
3. **Initialize** with `initialize()`: box, force field, domain
   decomposition, neighbour lists, integrator and velocities (or the restart
   file).
4. **Run**: energies, forces, dynamics, minimization, changes of state.
5. **Finalize** with `finalize()`, which leaves MPI to the caller.

## Energies and forces

- `compute_energy()`: potential energy (kcal/mol);
- `compute_gradient()`: energy, and the forces then given by `get_forces()`
  and the virial by `get_virial()`;
- `compute_energy_and_gradient()`: energy and gradient (N, 3) in kcal/mol/Å,
  valid for any positions, on every process;
- `energy_terms()`: the non-bonded terms of the last evaluation (CPU
  only);
- `minimize(grdmin, maxiter)`: L-BFGS minimization of the positions.

## Positions, velocities and the box

`get_positions()`, `get_velocities()`, `get_forces()` and `get_masses()`
return new arrays of all the atoms (Å, Å/ps, kcal/mol/Å, amu) on every
process (`root=0` for process 0 only). `set_positions()` and
`set_velocities()` take (N, 3) arrays; after `initialize()` the atoms may
move by any distance: they are given again to the processes of their
domains, and the neighbour lists are rebuilt.

```python
pos = sim.get_positions()
sim.set_positions(pos + 0.01)
e = sim.compute_gradient()
f = sim.get_forces()
```

With constraints ({doc}`../methods/constraints`), `set_positions()` and
`set_velocities()` project what they get onto them (unless
`constrain=False`), `get_constraints()` lists them and `n_dof` gives the
degrees of freedom of the temperature. `get_box()` and `set_box()` read and
change the box (after `initialize()`, its lengths only).

On the CPU, the properties `positions` (a dictionary of the `x`, `y` and `z`
arrays), `velocities`, `accelerations` (Å/ps²), `masses`, `atomic_numbers`
and `group_list` are views of the arrays of the library, without copy: they
can be read and written in place, but with several processes each process
keeps only its own atoms up to date there. `get_state()` returns the
potential energy and these views (positions, velocities and accelerations by
default, and the groups with `get_groups=True`). The accelerations are
available only this way.

## Dynamics

`step(n)` runs `n` steps of the chosen integrator. The single steps are also
available (`step_verlet()`, `step_baoab()`, `step_respa()`, ...), and
`step_custom_baoab()` builds a BAOAB step from the splitting operators, for
custom integrators. `save_state()` writes the current frame;
`temperature()` and `potential_energy` give the state of the last step.

## Alchemical changes

The alchemical state of {doc}`../methods/free-energy` can be driven from
Python: `set_ligand_atoms()`, `set_lambda()` (the global $\lambda$ and the
path {eq}`alch-path`), `set_lambda_components()` ($\lambda_{\mathrm{vdw}}$,
$\lambda_{\mathrm{ele}}$, $\lambda_{\mathrm{tors}}$), `set_lambda_bounds()`,
`set_softcore_parameters()` and `set_vdw_annihilate()`. With the keyword
{kw}`LAMBDADYN`, every gradient also gives the derivatives of the energy
with respect to the lambdas, `get_lambda_derivatives()`, for thermodynamic
integration or lambda dynamics driven from Python.

## Groups, replicas and MPI

- **Groups** ({doc}`../potential/groups`): `set_atom_group()`,
  `set_group_list()`, `set_group_weight()`, then `update_clusters()`.
- **Replicas** {avail}`python-replicas`: `Simulation(..., replicas=n)`
  splits the processes into `n` replicas of consecutive ranks, each running
  its own system (its own files and settings, e.g. the temperatures of a
  replica exchange); `sim.replica` is the index of the replica of the
  process. All the replicas create, initialize and finalize together, and,
  with PLUMED or Colvars, call the force evaluations in the same sequence.
  The output files of replica `i` are named `<name>_repsNNN`. On the GPU,
  each replica is one process, and the index of the replica is known after
  `initialize()`, which reads the system there.
- **MPI**: `Simulation(..., comm=comm)` runs Tinker-HP in a given
  communicator (mpi4py, or a Fortran handle) instead of `MPI_COMM_WORLD`
  (CPU only: the GPU library accepts only `MPI_COMM_WORLD` or a copy of it).

## ASE

`tinkerhp.ase_calculator.TinkerHPCalculator(xyz, key, prm, ...)` is an ASE
calculator, so that ASE optimizers and dynamics can use Tinker-HP energies
and forces; `read_tinker_xyz()` reads a Tinker coordinate file into ASE
`Atoms`.

## Errors

Refused operations raise `tinkerhp.TinkerHPError` (a `ValueError`) with the
reason given by Tinker-HP: an unknown name, a bad value, a call in the wrong
phase (an evaluation before `initialize()`, the integrator after it), or an
incompatible combination detected by `initialize()`. Missing files raise
`FileNotFoundError`. Errors deeper in Tinker-HP (an inconsistent key file)
still end the process.

:::{dropdown} Implementation
- Python: `tinkerhp/simulation.py` (`Simulation`), `tinkerhp/_capi.py`
  (ctypes binding, platform selection), `tinkerhp/ase_calculator.py`.
- C interface: `include/tinkerhp.h` (core functions every platform provides,
  then optional extensions), implemented in `c_api.f90` and
  `c_api_setup.f90` (CPU), `MOD_c_api.f90` and `sm_c_api.f90` (GPU).
:::
