# tinkerhp Python package

Python interface to Tinker-HP through the C interface of its library,
declared in `cpu/include/tinkerhp.h` (`gpu/include/tinkerhp.h` for the GPU code).

```
tinkerhp/
  simulation.py      Simulation: setup, energies, forces, dynamics, groups, lambda
  _capi.py           ctypes binding of tinkerhp.h, platform selection
  ase_calculator.py  ASE calculator (TinkerHPCalculator) and Tinker xyz reader
```

## C interface and platforms

`tinkerhp.h` is meant to be the same for the CPU code (`libtinkerhp.so`)
and the GPU code (`libtinkerhp_gpu.so`): each library implements the same
`thp_*` functions (Fortran `bind(c)` routines) over its own arrays, and moves
the atoms by copy in one format (`double[n][3]`, all the atoms, Angstrom,
kcal/mol). `Simulation(..., platform="gpu")` loads the GPU library and makes
the same calls. Its core functions are those every platform provides; the
extensions (alchemical changes, groups, splitting operators, views of the
arrays) are optional: on a platform without them, the methods using them
raise `NotImplementedError`. Every function returns a status, and the reason
of a refusal is given by `thp_last_error()`; C and Fortran programs can use
the library the same way.

## Build the library

From `cpu`:

```
./configure --enable-python [--with-blaslib=...]
make
```

This builds `cpu/lib/libtinkerhp.so` and the native programs in `cpu/source`.
The GPU library comes from a `gpu-*-shared` CMake preset of the GPU code.
`Simulation` finds the library of its platform through its `lib_path`
argument, else the `TINKERHP_CPU_LIB` (`TINKERHP_GPU_LIB`) environment
variable, else (CPU) `TINKERHP_LIB`, else `cpu/lib/libtinkerhp.so`
(`libtinkerhp_gpu.so`) next to the package in the source tree.

## Install

From the top of the repository, in the Python environment that will run Tinker-HP:

```
pip install -e python            # numpy only
pip install -e "python[ase]"     # with the ASE calculator; [qmmm] adds pyscf
```

The editable install leaves the package in the tree, so it still finds
`cpu/lib/libtinkerhp.so`; a plain `pip install` copies it elsewhere, and the
library must then be given by `TINKERHP_CPU_LIB` or `lib_path`. Adding
`python` to `PYTHONPATH` also works.

## Use

```python
import sys; sys.path.insert(0, "/path/to/tinker-hp/python")
from tinkerhp import Simulation

sim = Simulation(xyz="watersmall.xyz", key="watersmall.key", prm="../params/water03.prm")
sim.set_ensemble("NVT"); sim.set_temperature(300.0); sim.set_timestep(1.0)
sim.initialize()
print(sim.compute_energy())      # kcal/mol
sim.step(100)
sim.finalize()
```

Run in parallel with `mpirun -np N python script.py`: every process runs the
same script.

`keywords` adds keyfile lines, read after those of the keyfile so that they
take precedence; a dict, a list of lines or a string:

```python
with Simulation(xyz="watersmall.xyz", key="watersmall.key", prm="../params/water03.prm",
                keywords={"vdw-cutoff": 9.0, "polar-eps": 1e-6, "verbose": True}) as sim:
    sim.set_timestep(1.0)
    sim.initialize()
    sim.step(1000)        # the loop runs in the library
```

One `Simulation` per process: the state of Tinker-HP is global. The `with`
block calls `finalize()` at its end.

### State of the system

`get_positions()`, `get_velocities()` and `get_forces()` return new (N, 3)
arrays of all the atoms (Å, Å/ps, kcal/mol/Å) on every process, whatever the
number of processes (`root=0` gives them to process 0 only; `out=` fills an
existing array). `get_forces()` and `get_virial()` give the forces and the
virial of the last `compute_gradient()`, `get_masses()` the masses. `set_positions()` and
`set_velocities()` take (N, 3) arrays (those of process 0 are used): after
`initialize()` the atoms may move by any distance, they are given again to the
processes of their domains, the neighbour lists are rebuilt and the next MD
step starts from the forces of the new positions.

```python
pos = sim.get_positions()
sim.set_positions(pos + 0.01)
e = sim.compute_gradient()
f = sim.get_forces()
```

The properties `positions`, `velocities`, `accelerations` and `masses` are
views of the Fortran arrays (CPU only): with several processes each one only
keeps its own atoms up to date there, so prefer the methods above.

`get_box()` and `set_box()` give and set the box: before `initialize()` it
replaces the box of the keyfile; after, its lengths may change (not its
angles). `set_cutoff()` works before `initialize()` and takes precedence over
the keyfile.

### Constraints (RATTLE)

With the keywords `rattle` (`rattle water`, `rattle bonds`...) or
`rattle-distance`, the MD steps keep the constraint lengths, as the native
integrators do (BAOAB included). After `initialize()`, `n_constraints` and
`get_constraints()` give them (atoms numbered from 1, lengths in Å) and
`n_dof` the degrees of freedom of the dynamics (3 per active atom, less the
constraints and the removed center of mass motion); `temperature()` is the
temperature of the velocities over them.

`set_positions()` and `set_velocities()` project what they get onto the
constraints (`constrain_positions()`, from the given positions, and
`constrain_velocities()`), unless `constrain=False`: unconstrained
positions would be pulled back by the next MD step with a velocity kick.
The operator splitting `apply_a()`, `apply_b()`, `apply_o()`
(`step_custom_baoab()`) keeps the constraints as the native BAOAB step
(the constrained BAOAB of Leimkuhler and Matthews): A corrects positions
and velocities, B and O the velocities. `initialize()` projects the
starting positions and velocities (as the native programs do; a no-op for
a state saved by a run with the same constraints). The pressure includes
the constraint virial with every integrator. The Andersen thermostat and
the Monte Carlo barostat (atomic scaling) are refused with constraints.

```python
sim = Simulation("water.xyz", "water.key", "water03.prm",
                 keywords={"rattle": "water"})
sim.set_ensemble("NVT"); sim.set_integrator("baoab"); sim.set_temperature(300)
sim.initialize()
atoms, lengths = sim.get_constraints()
sim.step(1000)
print(sim.n_dof, sim.temperature())
```

### Alchemical changes

The ligand (keywords `ligand`, `mutate`, or `set_ligand_atoms()`) is
scaled by `vlambda` (van der Waals, repulsion and dispersion, with soft
cores), `elambda` (charges, multipoles, polarizabilities, charge
penetration and charge flux; charge transfer pairs) and `tlambda` (torsions
across the `rotatable-bond`s). They come from the keyfile (`vdw-lambda`,
`ele-lambda`, `tors-lambda`), from `set_lambda_components()`, or follow
`lambda` (`set_lambda()`, or the keyword `lambdadyn`): `elambda` is 0 up to
`bound-ele-lambda`, `vlambda` reaches 1 at `bound-vdw-lambda` (0.5 both).

With the keyword `lambdadyn`, every gradient (`compute_gradient()` or MD
step) also gives dE/dlambda, dE/delambda and dE/dvlambda,
`get_lambda_derivatives()`, with or without Colvars: thermodynamic
integration, or lambda dynamics driven from Python. With a Colvars input
defining an `alchLambda` variable, Colvars moves lambda (lambda dynamics,
ABF on lambda...). At `elambda` = 0 exactly, dE/delambda lacks the terms
linear in the ligand parameters (they are computed from the scaled ones).
OSRW is not implemented.

### Machine learning potentials (Deep-HP, GPU)

The GPU library built with Deep-HP (CMake options `-DTINKERHP_ENABLE_NN=ON
-DTINKERHP_LINK_MODE=SHARED`) evaluates the FeNNol models of the keyfile
(`MLPOT ONLY`, `ML-MODEL`, `MLPOT-CUTOFF`) in every energy, gradient and step,
as the native programs. Its ML part runs in Python embedded in the library:
the script must run with the Python of the `deep-hp` environment of the GPU
repository, which holds JAX and FeNNol:

```
export TINKERHP_GPU_LIB=/path/to/gpu-build/lib/libtinkerhp_gpu.so
/path/to/tinker-hp-gpu/deep-hp/.venv/bin/python script.py   # platform="gpu"
```

Loaded by a Python of another version, the library is refused
(`ImportError`); in that environment numpy is the only other requirement of
this package.

### Errors

Refused operations raise `tinkerhp.TinkerHPError` (a `ValueError`) with the
reason given by Tinker-HP: an unknown name or a bad value, a call in the
wrong phase (an evaluation before `initialize()`, the integrator or the
ensemble after), a Langevin integrator in a NVE run, detected by
`initialize()`. Missing input files raise `FileNotFoundError`.
Errors deeper in Tinker-HP (inconsistent keyfile, ...) still end the process.

### MPI

`Simulation(..., comm=comm)` runs Tinker-HP in the communicator `comm` (an
mpi4py communicator or a Fortran handle) instead of `MPI_COMM_WORLD`, for
instance to run several systems in one MPI job; it must be given to the first
`Simulation` of the process. `finalize()` ends the run but leaves MPI to the
caller; if Tinker-HP initialized MPI, it is finalized at the exit of Python.

### Multiple replicas

`Simulation(..., replicas=n)` (or the `REPLICAS` keyword, CPU) splits the
processes into `n` replicas of consecutive ranks, each running its own
system: under `mpirun -np 4`, `replicas=2` gives ranks 0-1 to replica 0 and
ranks 2-3 to replica 1. `sim.replica` is the index of the replica of the
process and `sim.n_replicas` their number; `sim.rank`, `sim.n_procs` and the
`root` of `get_positions()` refer to the processes of the replica. The
replicas may read different files and take different settings (the
temperatures of a replica exchange, the starting lambdas):

```python
sim = Simulation(xyz="watersmall.xyz", key="watersmall.key", prm="../params/water03.prm",
                 replicas=2)
sim.set_ensemble("NVT"); sim.set_temperature([300.0, 320.0][sim.replica])
sim.set_timestep(1.0)
sim.initialize()
sim.step(1000)
sim.finalize()
```

All the replicas create the `Simulation`, call `initialize()` and
`finalize()` together and, with PLUMED or Colvars, call the methods that
compute forces (`step()`, `compute_gradient()`, ...) in the same sequence:
PLUMED (`@replicas:`, multiple walkers with `WALKERS_MPI`) and Colvars
(multiple walkers, shared ABF) exchange between the replicas there, and when
PLUMED stops a replica (`COMMITTOR`) all of them stop at the same step. The
output files of replica `i` are named `<name>_repsNNN` (`NNN` = `i` on three
digits), PLUMED adds `.i` to its own, and `initialize()` reads the restart
file `<name>_repsNNN.dyn` if there is one.
