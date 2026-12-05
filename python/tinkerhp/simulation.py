"""Simulation: a Tinker-HP system driven from Python through the C interface
of the library (tinkerhp.h), the same for the CPU and GPU codes."""
import atexit
import ctypes
import os
import warnings
from collections.abc import Mapping
from typing import Iterable, Optional, Union

import numpy as np

from ._capi import Library, TinkerHPError, find_library

__all__ = ["Simulation", "TinkerHPError", "find_library"]


class _TinkerHPCLib:
    """The CPU library loaded with its signatures (kept for scripts using it)."""

    def __init__(self, lib_path: Optional[str] = None, platform: str = "cpu"):
        self.library = Library(lib_path, platform)
        self._lib = self.library.lib


_LIBRARIES = {}


def _load(lib_path: Optional[str], platform: str) -> Library:
    """One Library per path; MPI is finalized at the exit of Python if
    Tinker-HP initialized it."""
    path = find_library(lib_path, platform)
    if path not in _LIBRARIES:
        library = Library(path, platform)
        atexit.register(library.lib.thp_finalize_mpi)
        _LIBRARIES[path] = library
    return _LIBRARIES[path]


def _keyword_lines(keywords) -> str:
    """Keyfile lines from a str, a list of lines or a {keyword: value} dict
    (True: the keyword alone, False/None: left out, lists: values joined)."""
    if keywords is None:
        return ""
    if isinstance(keywords, str):
        return keywords
    if isinstance(keywords, Mapping):
        lines = []
        for k, v in keywords.items():
            if v is None or v is False:
                continue
            if v is True:
                lines.append(str(k))
            elif isinstance(v, (list, tuple)):
                lines.append(" ".join([str(k), *map(str, v)]))
            else:
                lines.append(f"{k} {v}")
        return "\n".join(lines)
    return "\n".join(str(line) for line in keywords)


class Simulation:
    """A Tinker-HP system: setup, energies, forces, dynamics.

    xyz, key, prm: coordinates, keyfile and parameter file.
    keywords: more keyfile lines, as a string, a list of lines or a dict
        ({"vdw-cutoff": 9.0, "verbose": True}); they follow those of the
        keyfile and take precedence.
    platform: "cpu" or "gpu", the code that runs the system (its library
        is lib_path, $TINKERHP_<PLATFORM>_LIB, or cpu/lib in the tree).
    comm: the MPI communicator to run in (an mpi4py communicator, or a
        Fortran handle), MPI_COMM_WORLD by default.
    replicas: number of replicas (CPU), the REPLICAS keyword: the
        processes of comm are split into that many replicas of consecutive
        ranks, each running its own system (see replica).

    One Simulation per process (the state of Tinker-HP is global). MPI is
    finalized at the exit of Python if Tinker-HP initialized it, never by
    finalize(): the caller may go on with MPI (mpi4py finalizes it itself).
    A Simulation is a context manager: `with Simulation(...) as sim:` calls
    finalize() at the end of the block.

    With replicas, each process runs the system of its replica (its own
    files, settings and arguments may differ): rank, n_procs and the root
    of get_positions() refer to the processes of the replica. All the
    replicas create the Simulation, initialize() and finalize() together
    and, with PLUMED or Colvars, call the methods that compute forces
    (step(), compute_gradient(), ...) in the same sequence: PLUMED and
    Colvars exchange between them there. The output files of replica i
    are named <name>_repsNNN (NNN = i on three digits).
    """

    def __init__(
        self,
        xyz: str,
        key: str,
        prm: str,
        lib_path: Optional[str] = None,
        comm=None,
        platform: str = "cpu",
        keywords: Union[None, str, Iterable[str], Mapping] = None,
        replicas: Optional[int] = None,
    ):
        for name, path in (("xyz", xyz), ("key", key), ("prm", prm)):
            if not os.path.isfile(path):
                raise FileNotFoundError(f"{name} file not found: {path}")
        self._library = _load(lib_path, platform)
        self._driver = self._library.lib
        self.platform = platform
        if replicas is not None and not self._library.has("thp_get_n_replicas"):
            raise NotImplementedError(f"replicas are not available on the {platform} platform")
        if comm is not None:
            fcomm = comm.py2f() if hasattr(comm, "py2f") else int(comm)
            self._check(self._driver.thp_set_comm(fcomm), "comm")
        self._initialized = False
        self._finalized = False
        self._timestep_set = False
        self._dt_fs = 1.0  # outer time step used by step() (fs)
        self._xyz_filename = xyz
        self._ligand_atoms = None  # re-applied by initialize_mutate(), which resets them
        self._qm_atoms = None  # QM region of a QM/MM run (numbered from 1)
        self._qm_covalent = False  # whether bonds may cross its boundary
        self._qmmm_hook = None  # ctypes callback of set_qmmm_hook
        lines = _keyword_lines(keywords)
        if replicas is not None:
            # after the keywords, so that it takes precedence
            lines = "\n".join(filter(None, [lines, f"replicas {int(replicas)}"]))
        self._check(
            self._driver.thp_load(xyz.encode(), key.encode(), prm.encode(),
                                  lines.encode() if lines else None),
            "load")
        self._n_atoms = self._driver.thp_get_n_atoms()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if not self._finalized:
            self.finalize()
        return False

    def __repr__(self):
        state = "finalized" if self._finalized else "initialized" if self._initialized else "set up"
        return (f"<tinkerhp.Simulation {os.path.basename(self._xyz_filename)}: {self._n_atoms} atoms, "
                f"{self.platform}, {self.n_procs} process(es)"
                + (f", replica {self.replica} of {self.n_replicas}" if self.n_replicas > 1 else "")
                + f", {state}>")

    def _check(self, status: int, what: str):
        """Raise TinkerHPError with the message of the library if status != 0."""
        self._library.check(status, what)

    def _extension(self, name: str):
        if not self._library.has(name):
            raise NotImplementedError(f"{name[4:]} is not available on the {self.platform} platform")
        return getattr(self._driver, name)

    # --- Lifecycle ---------------------------------------------------------
    def set_timestep(self, dt_fs: float, dts_fs: float = None, dti_fs: float = None):
        """Outer time step (fs); dts_fs the short one of RESPA (and RESPA1),
        dti_fs the intermediate one of RESPA1."""
        if dti_fs is not None and dts_fs is not None:
            status = self._driver.thp_set_respa1_timesteps(dt_fs, dti_fs, dts_fs)
        elif dts_fs is not None:
            status = self._driver.thp_set_respa_timesteps(dt_fs, dts_fs)
        else:
            status = self._driver.thp_set_timestep(dt_fs)
        self._check(status, f"set_timestep({dt_fs} fs)")
        self._dt_fs = dt_fs
        self._timestep_set = True

    def initialize(self):
        """Set up the system: box, force field, domain decomposition, lists,
        integrator and velocities."""
        if not self._timestep_set:
            warnings.warn("no timestep given before initialize(): using 1.0 fs", stacklevel=2)
            self.set_timestep(1.0)
        self._check(self._driver.thp_initialize(), "initialize")
        self._initialized = True
        if self._qm_atoms is not None:
            self._setup_qm_region()

    def finalize(self):
        """End the run: final output and memory of Tinker-HP. MPI is left to
        the caller (finalized at the exit of Python if Tinker-HP started it)."""
        self._check(self._driver.thp_finalize(), "finalize")
        self._finalized = True

    # --- System ------------------------------------------------------------
    @property
    def n_atoms(self) -> int:
        return self._n_atoms

    @property
    def rank(self) -> int:
        """Rank of this process in the communicator of the run (of its
        replica with replicas)."""
        return self._driver.thp_get_rank()

    @property
    def n_procs(self) -> int:
        """Number of processes of the run (of the replica with replicas)."""
        return self._driver.thp_get_nproc()

    @property
    def replica(self) -> int:
        """Index of the replica of this process, from 0 (0 without replicas)."""
        if not self._library.has("thp_get_replica"):
            return 0
        return self._driver.thp_get_replica()

    @property
    def n_replicas(self) -> int:
        """Number of replicas of the run (1 without replicas)."""
        if not self._library.has("thp_get_n_replicas"):
            return 1
        return self._driver.thp_get_n_replicas()

    @property
    def integrator(self) -> str:
        """Name of the integrator Tinker-HP uses (after initialize())."""
        buf = ctypes.create_string_buffer(32)
        self._driver.thp_get_integrator(buf, len(buf))
        return buf.value.decode().strip().upper()

    def get_masses(self) -> np.ndarray:
        """Masses of all the atoms (N,), in amu, as a new array."""
        out = np.empty(self._n_atoms)
        self._check(self._driver.thp_get_masses(self._n_atoms, out.ctypes.data_as(ctypes.c_void_p)),
                    "get_masses")
        return out

    def get_box(self) -> tuple:
        """Box lengths (Angstrom) and angles (degrees): (a, b, c, alpha, beta, gamma)."""
        buf = np.zeros(6)
        self._check(self._driver.thp_get_box(buf.ctypes.data_as(ctypes.c_void_p)), "get_box")
        return tuple(float(v) for v in buf)

    @property
    def box(self) -> dict:
        """Periodic box: lengths (A), angles (degrees) and whether it is
        orthogonal."""
        b = self.get_box()
        lengths, angles = np.array(b[:3]), np.array(b[3:])
        return {"lengths": lengths, "angles": angles,
                "orthogonal": bool(np.all(np.abs(angles - 90.0) < 1e-10))}

    def set_box(self, x: float, y: float, z: float,
                alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0):
        """Set the box lengths (Angstrom) and angles (degrees).

        Before initialize() it replaces the box of the keyfile. After, the
        lengths may change (the positions are left as they are, the atoms are
        redistributed over the processes), the angles may not.
        """
        self._check(self._driver.thp_set_box(x, y, z, alpha, beta, gamma), "set_box")

    # --- Setup -------------------------------------------------------------
    def set_ensemble(self, ensemble: str):
        """NVE, NVT or NPT, before initialize()."""
        self._check(self._driver.thp_set_ensemble(ensemble.encode()), f"set_ensemble({ensemble!r})")

    def set_integrator(self, integrator: str):
        """VERLET, BEEMAN, RESPA, RESPA1, BAOAB, BAOABRESPA or BAOABRESPA1, before initialize()."""
        self._check(self._driver.thp_set_integrator(integrator.encode()),
                    f"set_integrator({integrator!r})")

    def set_thermostat(self, thermostat: str):
        """NONE, BERENDSEN, BUSSI, ANDERSEN, QTB or ADQTB."""
        self._check(self._driver.thp_set_thermostat(thermostat.encode()),
                    f"set_thermostat({thermostat!r})")

    def set_barostat(self, barostat: str):
        """NONE, BERENDSEN, BUSSI, MONTECARLO or LANGEVIN, before initialize()."""
        self._check(self._driver.thp_set_barostat(barostat.encode()), f"set_barostat({barostat!r})")

    def set_temperature(self, temp_kelvin: float):
        self._check(self._driver.thp_set_temperature(temp_kelvin), f"set_temperature({temp_kelvin})")

    def set_pressure(self, pres_atm: float):
        self._check(self._driver.thp_set_pressure(pres_atm), f"set_pressure({pres_atm})")

    def set_cutoff(self, interaction: str, value_angstrom: float):
        """Set a cutoff (Angstrom) before initialize(): vdw, charge, multipole,
        repulsion, dispersion, chargetransfer or ewald. It takes precedence
        over the keyfile, and the tapers and list buffers follow it."""
        self._check(self._driver.thp_set_cutoff(interaction.encode(), value_angstrom),
                    f"set_cutoff({interaction!r}, {value_angstrom})")

    def set_ewald_grid(self, nx: int, ny: int, nz: int):
        """PME grid dimensions, before initialize()."""
        self._check(self._driver.thp_set_ewald_grid(nx, ny, nz), f"set_ewald_grid({nx}, {ny}, {nz})")

    def set_io_type(self, io_type: str):
        """Trajectory format: DCD, ARCHIVE or NONE."""
        self._check(self._driver.thp_set_io_type(io_type.encode()), f"set_io_type({io_type!r})")

    def set_output_frequency(self, print_freq: int, write_freq: int):
        """Intervals (steps) of the printed energies and saved frames, 0 = never."""
        self._check(self._driver.thp_set_output_frequency(print_freq, write_freq),
                    f"set_output_frequency({print_freq}, {write_freq})")

    def set_polar_prediction(self, enable: bool = True):
        """Toggle induced dipole prediction (key "polar-predict"). Must be
        off for geometry optimization: the predictor assumes consecutive MD
        steps."""
        self._check(self._driver.thp_set_polar_prediction(1 if enable else 0),
                    f"set_polar_prediction({enable})")

    # --- Evaluation ----------------------------------------------------------
    def compute_energy(self) -> float:
        """Potential energy (kcal/mol) of the current positions."""
        e = ctypes.c_double()
        self._check(self._driver.thp_compute_energy(ctypes.byref(e)), "compute_energy")
        return e.value

    def compute_gradient(self, istep: int = 0) -> float:
        """Potential energy (kcal/mol) and forces (get_forces()) of the
        current positions. istep drives the list updates (0 = rebuild)."""
        e = ctypes.c_double()
        self._check(self._driver.thp_compute_gradient(istep, ctypes.byref(e)), "compute_gradient")
        return e.value

    def compute_energy_and_gradient(self):
        """Potential energy (kcal/mol) and gradient (N, 3) in kcal/mol/A of
        the current positions, on every process.

        Valid for any positions, e.g. those changed in place in
        sim.positions: the atoms are given to the processes of their domains
        from the positions of their owners, the lists are rebuilt and the
        induced dipoles solved without extrapolation. Inactive atoms get a
        zero gradient. The next MD step starts from the forces of the new
        positions.
        """
        f = self._extension("thp_compute_energy_and_gradient")
        grad = np.zeros((self._n_atoms, 3))
        e = ctypes.c_double()
        self._check(f(self._n_atoms, ctypes.byref(e), grad.ctypes.data_as(ctypes.c_void_p)),
                    "compute_energy_and_gradient")
        return e.value, grad

    def compute_fresh_energy(self) -> float:
        """Potential energy (kcal/mol) alone of the current positions, valid
        for any positions as compute_energy_and_gradient(), on every
        process (compute_energy() keeps the lists of the last step)."""
        e = ctypes.c_double()
        self._check(self._extension("thp_compute_fresh_energy")(ctypes.byref(e)),
                    "compute_fresh_energy")
        return e.value

    def minimize(self, grdmin: float = 0.01, maxiter: Optional[int] = None):
        """Minimize the energy with Tinker-HP's L-BFGS, updating the positions.

        grdmin is the RMS gradient per atom (kcal/mol/A) to reach; maxiter
        overrides the MAXITER keyword (default: keyword, else no limit).
        Other L-BFGS settings come from the keyfile. No file is written.
        Returns the final energy (kcal/mol) and RMS gradient per atom.
        """
        f = self._extension("thp_minimize")
        epot, grms = ctypes.c_double(), ctypes.c_double()
        self._check(f(grdmin, -1 if maxiter is None else maxiter, ctypes.byref(epot),
                      ctypes.byref(grms)), "minimize")
        return epot.value, grms.value

    def energy_terms(self) -> dict:
        """Nonbonded terms (kcal/mol) of the last evaluation: vdw, charge,
        mpole and polar."""
        t = np.zeros(4)
        self._check(self._extension("thp_get_energy_terms")(t.ctypes.data_as(ctypes.c_void_p)),
                    "energy_terms")
        return dict(zip(["vdw", "charge", "mpole", "polar"], t.tolist()))

    @property
    def potential_energy(self) -> float:
        """Potential energy (kcal/mol) of the last evaluation or MD step."""
        return self._driver.thp_get_potential_energy()

    def get_virial(self) -> np.ndarray:
        """Virial (3, 3), in kcal/mol, of the last compute_gradient()."""
        out = np.empty((3, 3))
        self._check(self._driver.thp_get_virial(out.ctypes.data_as(ctypes.c_void_p)), "get_virial")
        return out

    # --- State of all the atoms, whatever the number of processes ------------
    def _get_array(self, func, what: str, root: Optional[int], out: Optional[np.ndarray]):
        n = self._n_atoms
        if out is None:
            out = np.zeros((n, 3))
        elif out.shape != (n, 3) or out.dtype != np.float64 or not out.flags.c_contiguous:
            raise ValueError(f"{what}: out must be a C contiguous float64 array of shape ({n}, 3)")
        r = -1 if root is None else int(root)
        self._check(func(n, out.ctypes.data_as(ctypes.c_void_p), r), what)
        if root is not None and self.rank != root:
            return None
        return out

    def _set_array(self, func, values, what: str):
        n = self._n_atoms
        arr = np.array(values, dtype=np.float64, order="C")  # a copy: the library broadcasts into it
        if arr.shape != (n, 3):
            raise ValueError(f"{what}: expected an array of shape ({n}, 3), got {arr.shape}")
        self._check(func(n, arr.ctypes.data_as(ctypes.c_void_p)), what)

    def get_positions(self, root: Optional[int] = None, out: Optional[np.ndarray] = None):
        """Positions of all the atoms (N, 3), in Angstrom.

        With several MPI processes every process gets them, or only process
        root if given (the others get None). out: an array to fill instead
        of a new one.
        """
        return self._get_array(self._driver.thp_get_positions, "get_positions", root, out)

    def set_positions(self, positions, constrain: bool = True) -> None:
        """Set the positions of all the atoms (N, 3), in Angstrom.

        Those of process 0 are used by every process. After initialize(), the
        atoms are given again to the processes of their domains and the
        neighbour lists are rebuilt, so the atoms may move by any distance.
        With RATTLE constraints the positions are projected onto them (see
        constrain_positions) unless constrain is False: otherwise the next
        MD step pulls them back with a velocity kick.
        """
        self._set_array(self._driver.thp_set_positions, positions, "set_positions")
        if constrain and self._initialized and self.n_constraints:
            self.constrain_positions()

    def get_velocities(self, root: Optional[int] = None, out: Optional[np.ndarray] = None):
        """Velocities of all the atoms (N, 3), in Angstrom/ps."""
        return self._get_array(self._driver.thp_get_velocities, "get_velocities", root, out)

    def set_velocities(self, velocities, constrain: bool = True) -> None:
        """Set the velocities of all the atoms (N, 3), in Angstrom/ps (those of process 0).

        With RATTLE constraints they are projected onto them (see
        constrain_velocities) unless constrain is False.
        """
        self._set_array(self._driver.thp_set_velocities, velocities, "set_velocities")
        if constrain and self._initialized and self.n_constraints:
            self.constrain_velocities()

    # --- RATTLE constraints (extension) ---------------------------------------
    @property
    def n_constraints(self) -> int:
        """Number of RATTLE distance constraints (0 without RATTLE or on a
        platform without them), after initialize()."""
        if not self._library.has("thp_get_n_constraints"):
            return 0
        return self._driver.thp_get_n_constraints()

    def get_constraints(self):
        """The constraints: atoms (M, 2), numbered from 1 as in the xyz
        file, and lengths (M,) in Angstrom."""
        f = self._extension("thp_get_constraints")
        m = self.n_constraints
        atoms = np.zeros((m, 2), dtype=np.intc)
        lengths = np.zeros(m)
        self._check(f(m, atoms.ctypes.data_as(ctypes.c_void_p),
                      lengths.ctypes.data_as(ctypes.c_void_p)), "get_constraints")
        return atoms, lengths

    @property
    def n_dof(self) -> int:
        """Degrees of freedom of the dynamics: 3 per active atom, less the
        constraints and the removed center of mass motion (after initialize())."""
        return self._extension("thp_get_n_dof")()

    def constrain_positions(self):
        """Project the positions onto the constraints (SHAKE from the
        current positions); the velocities are left unchanged."""
        self._check(self._extension("thp_constrain_positions")(), "constrain_positions")

    def constrain_velocities(self):
        """Remove the velocity components along the constraints (RATTLE)."""
        self._check(self._extension("thp_constrain_velocities")(), "constrain_velocities")

    def temperature(self) -> float:
        """Instantaneous temperature (K) of the velocities, over the degrees
        of freedom of the dynamics (n_dof), as Tinker-HP computes it."""
        convert, gasconst = 418.4, 1.98720415e-3  # units.f90
        v = self.get_velocities()
        ekin = 0.5 * float(np.sum(self.get_masses()[:, None] * v * v)) / convert
        return 2.0 * ekin / (self.n_dof * gasconst)

    def get_forces(self, root: Optional[int] = None, out: Optional[np.ndarray] = None):
        """Forces (N, 3), in kcal/mol/Angstrom, of the last compute_gradient().

        Raises TinkerHPError if the atoms moved since (MD steps, set_positions).
        """
        return self._get_array(self._driver.thp_get_forces, "get_forces", root, out)

    # --- Dynamics ------------------------------------------------------------
    def step(self, n_steps: int, dt_fs: float = None, start_step: int = 1) -> int:
        """n_steps MD steps of the active integrator, numbered from
        start_step (they drive the printed and saved output).

        dt_fs defaults to the time step given to set_timestep(). Returns the
        number of steps run: fewer when PLUMED stops the run (COMMITTOR
        reaching a basin, see plumed_stop_step), and none once it did.
        """
        if dt_fs is None:
            dt_fs = self._dt_fs
        if self.plumed_stop_step:
            return 0
        self._check(self._driver.thp_step(n_steps, start_step, dt_fs), "step")
        stop = self.plumed_stop_step
        return stop - start_step + 1 if stop else n_steps

    @property
    def plumed_stop_step(self) -> int:
        """Step at which PLUMED stopped the run (COMMITTOR), 0 if it did not."""
        if not self._library.has("thp_plumed_stop_step"):
            return 0
        return self._driver.thp_plumed_stop_step()

    def save_state(self, istep: int = 0, filename: str = None):
        """Write the current frame (if istep is a multiple of the write
        interval) to the trajectory of filename (default: the xyz file)."""
        if filename is None:
            filename = self._xyz_filename
        self._check(self._driver.thp_save(istep, filename.encode()), "save_state")

    # --- Arrays of the library (CPU) ----------------------------------------
    # Views of the Fortran arrays, without copy: with several processes each
    # one only keeps its own atoms up to date there; get_positions() and the
    # other methods above give all the atoms on every process.
    def _view(self, name: str, shape, ctype=ctypes.c_double):
        p = self._extension(f"thp_ptr_{name}")()
        if not p:
            raise RuntimeError(f"the array {name} of Tinker-HP is not allocated")
        return np.ctypeslib.as_array(ctypes.cast(p, ctypes.POINTER(ctype)), shape=shape)

    @property
    def positions(self) -> dict:
        """x, y, z of the atoms: views of the arrays of Tinker-HP."""
        n = self._n_atoms
        return {"x": self._view("x", (n,)), "y": self._view("y", (n,)), "z": self._view("z", (n,))}

    @property
    def velocities(self) -> np.ndarray:
        """Velocities (N, 3): view of the array of Tinker-HP."""
        return self._view("v", (self._n_atoms, 3))

    @property
    def accelerations(self) -> np.ndarray:
        """Accelerations (N, 3), in Angstrom/ps^2: view of the array of Tinker-HP."""
        return self._view("a", (self._n_atoms, 3))

    @property
    def masses(self) -> np.ndarray:
        """Masses (N,), in amu: view of the array of Tinker-HP (get_masses() copies)."""
        return self._view("mass", (self._n_atoms,))

    @property
    def atomic_numbers(self) -> np.ndarray:
        """Atomic number of each atom (N,): view of the array of Tinker-HP."""
        return self._view("atomic", (self._n_atoms,), ctypes.c_int)

    @property
    def group_list(self) -> np.ndarray:
        """Group of each atom (N,): view of the array of Tinker-HP."""
        return self._view("groups", (self._n_atoms,), ctypes.c_int)

    def get_state(
        self,
        get_energy: bool = True,
        get_positions: bool = True,
        get_velocities: bool = True,
        get_accelerations: bool = True,
        get_groups: bool = False,
    ) -> dict:
        """Potential energy and views of the arrays of Tinker-HP (see positions)."""
        state = {}
        if get_energy:
            state["potential_energy"] = self.potential_energy
        if get_positions:
            state["positions"] = self.positions
        if get_velocities:
            state["velocities"] = self.velocities
        if get_accelerations:
            state["accelerations"] = self.accelerations
        if get_groups:
            state["groups"] = self.group_list
        return state

    # --- Single steps and operator splitting (extensions) ---------------------
    def _step_with(self, name: str, dt_ps: float, istep: int):
        self._extension(f"thp_step_{name}")(istep, dt_ps)

    def step_verlet(self, dt_ps: float, istep: int = 0):
        self._step_with("verlet", dt_ps, istep)

    def step_baoab(self, dt_ps: float, istep: int = 0):
        self._step_with("baoab", dt_ps, istep)

    def step_beeman(self, dt_ps: float, istep: int = 0):
        self._step_with("beeman", dt_ps, istep)

    def step_baoabrespa(self, dt_ps: float, istep: int = 0):
        self._step_with("baoabrespa", dt_ps, istep)

    def step_baoabrespa1(self, dt_ps: float, istep: int = 0):
        self._step_with("baoabrespa1", dt_ps, istep)

    def step_respa(self, dt_ps: float, istep: int = 0):
        self._step_with("respa", dt_ps, istep)

    def step_respa1(self, dt_ps: float, istep: int = 0):
        self._step_with("respa1", dt_ps, istep)

    def step_custom_baoab(self, dt_ps: float, istep: int = 0):
        """A BAOAB step (B-A-O-A-G-B) made of the splitting operators."""
        apply_a, apply_b, apply_o = (self._extension(f"thp_apply_{x}") for x in "abo")
        apply_b(0.5 * dt_ps)
        apply_a(0.5 * dt_ps)
        apply_o(dt_ps)
        apply_a(0.5 * dt_ps)
        self.compute_gradient(istep)
        apply_b(0.5 * dt_ps)

    # --- Alchemical changes (extension) ---------------------------------------
    def initialize_mutate(self):
        """Read the mutation keywords and allocate the alchemical arrays.

        Tinker-HP resets the list of mutated atoms here, so ligand atoms given
        before with set_ligand_atoms() are designated again.
        """
        self._extension("thp_init_mutate")()
        if self._ligand_atoms is not None:
            self.set_ligand_atoms(self._ligand_atoms)

    def set_lambda(self, lambda_val: float):
        """Set the lambda of the alchemical state [0, 1] and the component lambdas from it."""
        self._check(self._extension("thp_set_lambda")(lambda_val), f"set_lambda({lambda_val})")

    def set_lambda_components(self, vlambda: float, elambda: float, tlambda: float):
        """Set the vdW, electrostatic and torsion lambdas."""
        self._check(self._extension("thp_set_lambda_components")(vlambda, elambda, tlambda),
                    f"set_lambda_components({vlambda}, {elambda}, {tlambda})")

    def set_lambda_bounds(self, bvlambda: float, belambda: float):
        """Lambda intervals of the vdW (bvlambda) and electrostatic (belambda) changes."""
        self._check(self._extension("thp_set_lambda_bounds")(bvlambda, belambda),
                    f"set_lambda_bounds({bvlambda}, {belambda})")

    def set_softcore_parameters(self, alpha: float = 0.3, exp_val: float = 2.0, k_val: float = 6.0,
                                t_val: float = 1.0, s_val: float = 2.0):
        """Soft-core vdW parameters."""
        self._extension("thp_set_softcore")(alpha, exp_val, k_val, t_val, s_val)

    def set_vdw_annihilate(self, annihilate: bool = True):
        """vdW mode: True = annihilation (vcouple=1), False = decoupling (vcouple=0)."""
        self._check(self._extension("thp_set_vdw_annihilate")(1 if annihilate else 0),
                    f"set_vdw_annihilate({annihilate})")

    def mutate_atom(self, atom_id: int, type0: int, type1: int):
        """Mutate atom_id (from 1) between the atom types type0 and type1."""
        self._check(self._extension("thp_mutate_atom")(atom_id, type0, type1),
                    f"mutate_atom({atom_id}, {type0}, {type1})")

    def set_ligand_atoms(self, atom_ids):
        """Designate atoms (numbers from 1: list, range or array) as the ligand."""
        arr = np.ascontiguousarray(atom_ids, dtype=np.int32)
        self._ligand_atoms = arr.copy()
        self._check(self._extension("thp_set_ligand_atoms")(arr.shape[0], arr.ctypes.data_as(ctypes.c_void_p)),
                    f"set_ligand_atoms ({arr.shape[0]} atoms)")

    def get_lambda_derivatives(self) -> dict:
        """dE/dlambda, dE/delambda and dE/dvlambda (kcal/mol) of the last
        compute_gradient() or MD step, with the keyword LAMBDADYN (Colvars
        is not needed): {"lambda": ..., "elambda": ..., "vlambda": ...}.
        dE/dlambda uses the slopes of elambda and vlambda along lambda
        (set_lambda() or lambda dynamics)."""
        buf = np.zeros(3)
        self._check(self._extension("thp_get_lambda_derivatives")(buf.ctypes.data_as(ctypes.c_void_p)),
                    "get_lambda_derivatives")
        return {"lambda": float(buf[0]), "elambda": float(buf[1]), "vlambda": float(buf[2])}

    @property
    def lambda_val(self) -> float:
        return self._extension("thp_get_lambda")()

    @property
    def vlambda(self) -> float:
        return self._extension("thp_get_vlambda")()

    @property
    def elambda(self) -> float:
        return self._extension("thp_get_elambda")()

    @property
    def tlambda(self) -> float:
        return self._extension("thp_get_tlambda")()

    # --- QM/MM (extension, CPU) -------------------------------------------------
    def set_qm_atoms(self, atom_ids, covalent: bool = False):
        """Designate the QM region of a QM/MM run (atom numbers from 1).

        Before initialize(). The QM atoms get no MM charge, multipole or
        polarizability, and the interactions within the QM region are
        switched off through atom group 1 (weight 0), so atom groups cannot
        be used for anything else. The QM-MM van der Waals interactions, and
        the bonded terms with MM atoms, are kept.

        Without covalent, the QM region must be made of whole molecules
        (initialize() checks it). With covalent=True, bonds may cross its
        boundary: QMMM puts link atoms on them.
        """
        arr = np.ascontiguousarray(atom_ids, dtype=np.int32)
        self._check(self._extension("thp_set_qm_atoms")(arr.shape[0], arr.ctypes.data_as(ctypes.c_void_p),
                                                         int(bool(covalent))),
                    f"set_qm_atoms ({arr.shape[0]} atoms)")
        self._qm_atoms = np.unique(arr)
        self._qm_covalent = bool(covalent)

    def _setup_qm_region(self):
        self._check(self._extension("thp_qmmm_check_terms")(), "QM/MM energy terms")
        if self.n_groups > 0:
            raise TinkerHPError("QM/MM uses the atom groups: remove the GROUP keywords")
        groups = np.zeros(self._n_atoms, dtype=np.int32)
        groups[self._qm_atoms - 1] = 1
        self.set_group_list(groups)
        self.set_group_weight(1, 1, 0.0)
        self.update_clusters()

    @property
    def qm_atoms(self) -> Optional[np.ndarray]:
        """Atom numbers (from 1) of the QM region (None without QM/MM)."""
        return None if self._qm_atoms is None else self._qm_atoms.copy()

    @property
    def qm_covalent(self) -> bool:
        """Whether bonds may cross the boundary of the QM region (set_qm_atoms)."""
        return self._qm_covalent

    def bonds(self):
        """Bonds of the system: atom pairs (nbond, 2), numbered from 1, and
        their equilibrium lengths (nbond,) in A (0 without bond stretching
        parameter)."""
        nb = self._extension("thp_get_n_bonds")()
        ib = np.zeros((nb, 2), dtype=np.intc)
        r0 = np.zeros(nb)
        self._check(self._extension("thp_get_bonds")(nb, ib.ctypes.data_as(ctypes.c_void_p),
                                                      r0.ctypes.data_as(ctypes.c_void_p)), "bonds")
        return ib, r0

    def mm_multipoles(self) -> np.ndarray:
        """MM multipoles of each atom (N, 10) in the global frame, for the
        positions known to the process (all of them in the QM/MM callback):
        q, mu, theta (xx yy zz xy xz yz) in e A^n with theta = 1/2 (3rr -
        r^2), from the partial charges and the permanent multipoles; zero for
        the QM atoms."""
        m = np.zeros((self._n_atoms, 10))
        self._check(self._extension("thp_get_mm_multipoles")(self._n_atoms, m.ctypes.data_as(ctypes.c_void_p)),
                    "mm_multipoles")
        return m

    def mm_lambda_multipoles(self) -> np.ndarray:
        """Derivatives of mm_multipoles() with respect to elambda (N, 10):
        the moments of the mutated atoms before their scaling by elambda,
        in the global frame, for the positions known to the process; zero
        for the other atoms and for the QM atoms."""
        m = np.zeros((self._n_atoms, 10))
        self._check(self._extension("thp_get_mm_lambda_multipoles")(
            self._n_atoms, m.ctypes.data_as(ctypes.c_void_p)), "mm_lambda_multipoles")
        return m

    def set_qmmm_lambda_derivative(self, de: float):
        """QM-MM part of dE/delambda (kcal/mol) of the current QM/MM callback,
        the same on every process: the gradient adds it to the derivatives
        (get_lambda_derivatives, Colvars). Within the hook (set_qmmm_hook)."""
        self._extension("thp_qmmm_set_delambdae")(float(de))

    def polarizabilities(self) -> np.ndarray:
        """Polarizability of each atom (N,) in A^3; zero without polarization
        and for the QM atoms."""
        a = np.zeros(self._n_atoms)
        self._check(self._extension("thp_get_polarizabilities")(self._n_atoms,
                                                                 a.ctypes.data_as(ctypes.c_void_p)),
                    "polarizabilities")
        return a

    # signature of the QM/MM callback: status = f(n_atoms, dograd, &energy, gradient(3, n))
    QMMM_HOOK = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                 ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double))

    def set_qmmm_hook(self, hook):
        """Set (None: remove) the QM/MM callback that Tinker-HP's energy and
        gradient call on every process before their terms. hook(gradient)
        returns the QM and QM-MM energy (kcal/mol) and gradient (N, 3)
        (kcal/mol/A), identical on every process; they are added to the
        extra energy term. gradient is False when called by the energy
        alone (e.g. a Monte Carlo barostat move), which drops the gradient:
        hook may then return None for it. Its exceptions stop the run
        (Tinker-HP's fatal)."""
        f = self._extension("thp_set_qmmm_hook")
        if hook is None:
            self._qmmm_hook = None
            f(None)
            return

        def callback(natoms, dograd, e, g):
            try:
                energy, grad = hook(bool(dograd))
                e[0] = energy
                if grad is not None:
                    np.ctypeslib.as_array(g, shape=(natoms, 3))[:] = grad
                return 0
            except Exception:
                import traceback
                traceback.print_exc()
                return 1
        # keep the ctypes function alive as long as Tinker-HP holds it
        self._qmmm_hook = self.QMMM_HOOK(callback)
        f(ctypes.cast(self._qmmm_hook, ctypes.c_void_p))

    def set_qmmm_box_limit(self, length: float):
        """Smallest box length (A) the QM/MM callback accepts: the Monte Carlo
        barostat rejects the trial boxes below it without evaluating them
        (0: no limit)."""
        self._extension("thp_qmmm_set_box_limit")(float(length))

    def induce_dipoles(self, field: np.ndarray):
        """Induced dipoles (uind, uinp), each (N, 3) in e A, in the permanent
        field plus an external field (N, 3) in e/A^2 (the field divided by
        the electrostatic factor). Collective: the field of process 0 is
        used.

        The external field stays in all the later solves (energies,
        gradients) until clear_external_field(). Each solve starts from the
        previous dipoles. Valid within the QM/MM callback of energy and
        gradient (set_qmmm_hook), whose lists are those of the positions."""
        f = np.array(field, dtype=np.float64, order="C", copy=True)
        if f.shape != (self._n_atoms, 3):
            raise ValueError(f"field must have shape ({self._n_atoms}, 3), got {f.shape}")
        ud, up = np.zeros((self._n_atoms, 3)), np.zeros((self._n_atoms, 3))
        self._check(self._extension("thp_qmmm_induce")(
            self._n_atoms, f.ctypes.data_as(ctypes.c_void_p), ud.ctypes.data_as(ctypes.c_void_p),
            up.ctypes.data_as(ctypes.c_void_p)), "induce_dipoles")
        return ud, up

    def clear_external_field(self):
        """Remove the external field of induce_dipoles() from the induction."""
        self._extension("thp_qmmm_clear_field")()

    def coulomb_constants(self) -> dict:
        """Electrostatic factor of the force field (kcal/mol*A/e^2,
        electric/dielectric) and the Tinker-HP units: Bohr in A, Hartree in
        kcal/mol."""
        c = np.zeros(3)
        self._check(self._extension("thp_get_coulomb_constants")(c.ctypes.data_as(ctypes.c_void_p)),
                    "coulomb_constants")
        return {"coulomb": float(c[0]), "bohr": float(c[1]), "hartree": float(c[2])}

    @property
    def ewald_coefficient(self) -> float:
        """Ewald coefficient of the charges (1/A); 0 means no reciprocal space."""
        return self._extension("thp_get_ewald_coefficient")()

    def _near_args(self, center, near_weights):
        c = np.array(center, dtype=np.float64, order="C", copy=True)
        w = np.array(near_weights, dtype=np.float64, order="C", copy=True)
        if w.shape != (self._n_atoms,):
            raise ValueError(f"near_weights must have shape ({self._n_atoms},), got {w.shape}")
        return c, w

    def _qm_points(self, links):
        """Host atoms (numbered from 1) and positions (A) of the QM points:
        the QM atoms, then the link atoms (positions (L, 3), hosts (L,))."""
        ids = np.asarray(self._qm_atoms, dtype=np.int32)
        p = self.positions
        pos = np.column_stack([p["x"], p["y"], p["z"]])[ids - 1]
        if links is not None:
            ids = np.concatenate([ids, np.asarray(links[1], dtype=np.int32)])
            pos = np.vstack([pos, np.reshape(links[0], (-1, 3))])
        return (np.ascontiguousarray(ids, dtype=np.int32),
                np.array(pos, dtype=np.float64, order="C", copy=True))

    def qmmm_far_potential(self, center, near_weights, links=None) -> np.ndarray:
        """PME far field of the MM charges and multipoles at the QM atoms (collective).

        Returns (nqm, 20): the potential and its derivatives up to the third,
        in e/A^(n+1), of the MM sites through psi, the Ewald potential minus
        the bare Coulomb of the near sites times their weight near_weights
        (N,) (0 for the far ones), at their minimum image around center (A),
        in the order (1, x, y, z, xx, yy, zz, xy, xz, yz, xxx, yyy, zzz, xxy,
        xxz, xyy, yyz, xzz, yzz, xyz). links: link atoms (positions (L, 3)
        in A, QM atoms holding them (L,), numbered from 1), whose rows follow
        those of the QM atoms. center, near_weights and the positions of
        process 0 are used.
        """
        ids, pos = self._qm_points(links)
        c, w = self._near_args(center, near_weights)
        u = np.zeros((len(ids), 20))
        self._check(self._extension("thp_qmmm_far_potential")(
            len(ids), ids.ctypes.data_as(ctypes.c_void_p), pos.ctypes.data_as(ctypes.c_void_p),
            c.ctypes.data_as(ctypes.c_void_p), self._n_atoms, w.ctypes.data_as(ctypes.c_void_p),
            u.ctypes.data_as(ctypes.c_void_p)), "qmmm_far_potential")
        return u

    def qmmm_far_dipole_potential(self, dipoles: np.ndarray, center, near_weights,
                                  links=None) -> np.ndarray:
        """As qmmm_far_potential, with the MM dipoles (N, 3) in e A (e.g. the
        induced ones, those of process 0) as sources instead of the charges
        and permanent multipoles (collective)."""
        ids, pos = self._qm_points(links)
        d = np.array(dipoles, dtype=np.float64, order="C", copy=True)
        c, w = self._near_args(center, near_weights)
        u = np.zeros((len(ids), 20))
        self._check(self._extension("thp_qmmm_far_dipole_potential")(
            len(ids), ids.ctypes.data_as(ctypes.c_void_p), pos.ctypes.data_as(ctypes.c_void_p),
            c.ctypes.data_as(ctypes.c_void_p), self._n_atoms, w.ctypes.data_as(ctypes.c_void_p),
            d.ctypes.data_as(ctypes.c_void_p), u.ctypes.data_as(ctypes.c_void_p)),
            "qmmm_far_dipole_potential")
        return u

    def qmmm_far_mm_potential(self, multipoles: np.ndarray, center, near_weights,
                              links=None) -> np.ndarray:
        """PME far field of the QM multipoles (nqm, 10) at the MM atoms (collective).

        multipoles: q, mu, theta (xx yy zz xy xz yz) in e A^n, theta = 1/2
        (3rr - r^2), those of process 0 are used, at the QM atoms then the
        link atoms (see qmmm_far_potential). The bare Coulomb at the near
        sites is subtracted with their weight, as in qmmm_far_potential.
        Returns (N, 20) in e/A^(n+1), in the order of qmmm_far_potential,
        zero at the atoms without MM charge, multipole or polarizability.
        """
        ids, pos = self._qm_points(links)
        m = np.array(multipoles, dtype=np.float64, order="C", copy=True)
        if m.shape != (len(ids), 10):
            raise ValueError(f"multipoles must have shape ({len(ids)}, 10), got {m.shape}")
        c, w = self._near_args(center, near_weights)
        u = np.zeros((self._n_atoms, 20))
        self._check(self._extension("thp_qmmm_far_mm_potential")(
            len(ids), ids.ctypes.data_as(ctypes.c_void_p), pos.ctypes.data_as(ctypes.c_void_p),
            m.ctypes.data_as(ctypes.c_void_p), c.ctypes.data_as(ctypes.c_void_p), self._n_atoms,
            w.ctypes.data_as(ctypes.c_void_p), u.ctypes.data_as(ctypes.c_void_p)),
            "qmmm_far_mm_potential")
        return u

    def mm_gradient_from_potential(self, potential: np.ndarray) -> np.ndarray:
        """Gradient (N, 3) in kcal/mol/A of the MM charges and multipoles in an
        external potential (N, 20): the potential (kcal/mol/e) and its
        derivatives up to the third (kcal/mol/e/A^n) at each atom, in the
        order of qmmm_far_potential. The torques on the multipoles are
        included. Collective: the potential of process 0 is used."""
        u = np.array(potential, dtype=np.float64, order="C", copy=True)
        if u.shape != (self._n_atoms, 20):
            raise ValueError(f"potential must have shape ({self._n_atoms}, 20), got {u.shape}")
        grad = np.zeros((self._n_atoms, 3))
        self._check(self._extension("thp_qmmm_mm_gradient")(
            self._n_atoms, u.ctypes.data_as(ctypes.c_void_p), grad.ctypes.data_as(ctypes.c_void_p)),
            "mm_gradient_from_potential")
        return grad

    def broadcast(self, values: np.ndarray) -> np.ndarray:
        """Copy of a float array as held by process 0, on every process
        (collective). All processes must pass an array of the same shape."""
        buf = np.array(values, dtype=np.float64, order="C", copy=True)
        self._extension("thp_broadcast_doubles")(buf.size, buf.ctypes.data_as(ctypes.c_void_p))
        return buf

    # --- Atom groups (extension) ------------------------------------------------
    def initialize_clusters(self):
        """Groups of the keyfile (GROUP keywords)."""
        self._extension("thp_init_groups")()

    @property
    def n_groups(self) -> int:
        return self._extension("thp_get_n_groups")()

    def set_atom_group(self, atom_id: int, group_id: int):
        """Put atom atom_id (from 1) in group group_id."""
        self._check(self._extension("thp_set_atom_group")(atom_id, group_id),
                    f"set_atom_group({atom_id}, {group_id})")

    def set_group_list(self, groups):
        """Groups of all the atoms (N,)."""
        arr = np.ascontiguousarray(groups, dtype=np.int32)
        if arr.shape != (self._n_atoms,):
            raise ValueError(f"set_group_list: expected {self._n_atoms} groups, got shape {arr.shape}")
        self._check(self._extension("thp_set_group_list")(self._n_atoms, arr.ctypes.data_as(ctypes.c_void_p)),
                    "set_group_list")

    def set_group_weight(self, group_a: int, group_b: int, weight: float):
        """Weight of the interactions between groups group_a and group_b."""
        self._check(self._extension("thp_set_group_weight")(group_a, group_b, weight),
                    f"set_group_weight({group_a}, {group_b}, {weight})")

    def update_clusters(self):
        """Rebuild the group structures after set_atom_group/set_group_list."""
        self._extension("thp_update_groups")()
