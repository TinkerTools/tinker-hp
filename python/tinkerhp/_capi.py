"""ctypes binding of the C interface of Tinker-HP (include/tinkerhp.h).

The CPU and GPU libraries export the same core functions; the platform is
chosen by loading the library of that platform. Extensions are optional and
bound only if the library has them.
"""
import ctypes
import os
import re
import sys
from typing import Optional

# TINKERHP_API_VERSION of tinkerhp.h
API_VERSION = 1
PLATFORMS = ("cpu", "gpu")

# The library directory of the CPU code next to the package: cpu/lib in the
# released tree, lib in the development tree.
_TREE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
_LIB_DIR = next((d for d in (os.path.join(_TREE, "cpu", "lib"), os.path.join(_TREE, "lib"))
                 if os.path.isdir(d)), os.path.join(_TREE, "cpu", "lib"))
_DEFAULT_NAMES = {"cpu": "libtinkerhp.so", "gpu": "libtinkerhp_gpu.so"}

_c_int, _c_double, _c_char_p, _c_void_p = ctypes.c_int, ctypes.c_double, ctypes.c_char_p, ctypes.c_void_p
_int, _dbl, _str, _ptr, _none = _c_int, _c_double, _c_char_p, _c_void_p, None

# name: (restype, argtypes), as declared in tinkerhp.h
CORE = {
    # library
    "thp_api_version": (_int, []),
    "thp_platform": (_int, [_str, _int]),
    "thp_last_error": (_none, [_str, _int]),
    "thp_set_comm": (_int, [_int]),
    "thp_finalize_mpi": (_none, []),
    # lifecycle
    "thp_load": (_int, [_str, _str, _str, _str]),
    "thp_initialize": (_int, []),
    "thp_finalize": (_int, []),
    # system
    "thp_get_n_atoms": (_int, []),
    "thp_get_rank": (_int, []),
    "thp_get_nproc": (_int, []),
    "thp_get_masses": (_int, [_int, _ptr]),
    "thp_get_box": (_int, [_ptr]),
    "thp_set_box": (_int, [_dbl] * 6),
    # setup
    "thp_set_integrator": (_int, [_str]),
    "thp_get_integrator": (_int, [_str, _int]),
    "thp_set_ensemble": (_int, [_str]),
    "thp_set_thermostat": (_int, [_str]),
    "thp_set_barostat": (_int, [_str]),
    "thp_set_temperature": (_int, [_dbl]),
    "thp_set_pressure": (_int, [_dbl]),
    "thp_set_timestep": (_int, [_dbl]),
    "thp_set_respa_timesteps": (_int, [_dbl, _dbl]),
    "thp_set_respa1_timesteps": (_int, [_dbl, _dbl, _dbl]),
    "thp_set_cutoff": (_int, [_str, _dbl]),
    "thp_set_ewald_grid": (_int, [_int, _int, _int]),
    "thp_set_io_type": (_int, [_str]),
    "thp_set_output_frequency": (_int, [_int, _int]),
    "thp_set_polar_prediction": (_int, [_int]),
    # evaluation
    "thp_compute_energy": (_int, [ctypes.POINTER(_c_double)]),
    "thp_compute_gradient": (_int, [_int, ctypes.POINTER(_c_double)]),
    "thp_get_potential_energy": (_dbl, []),
    "thp_get_virial": (_int, [_ptr]),
    # state of the atoms
    "thp_get_positions": (_int, [_int, _ptr, _int]),
    "thp_get_velocities": (_int, [_int, _ptr, _int]),
    "thp_get_forces": (_int, [_int, _ptr, _int]),
    "thp_set_positions": (_int, [_int, _ptr]),
    "thp_set_velocities": (_int, [_int, _ptr]),
    # dynamics
    "thp_step": (_int, [_int, _int, _dbl]),
    "thp_save": (_int, [_int, _str]),
}

_STEP = (_none, [_int, _dbl])
EXTENSIONS = {
    **{f"thp_step_{name}": _STEP for name in
       ("verlet", "beeman", "respa", "respa1", "baoab", "baoabrespa", "baoabrespa1")},
    "thp_apply_a": (_none, [_dbl]),
    "thp_apply_b": (_none, [_dbl]),
    "thp_apply_o": (_none, [_dbl]),
    # RATTLE constraints
    "thp_get_n_constraints": (_int, []),
    "thp_get_constraints": (_int, [_int, _ptr, _ptr]),
    "thp_get_n_dof": (_int, []),
    "thp_constrain_positions": (_int, []),
    "thp_constrain_velocities": (_int, []),
    # atom groups
    "thp_init_groups": (_none, []),
    "thp_get_n_groups": (_int, []),
    "thp_set_atom_group": (_int, [_int, _int]),
    "thp_set_group_list": (_int, [_int, _ptr]),
    "thp_set_group_weight": (_int, [_int, _int, _dbl]),
    "thp_update_groups": (_none, []),
    # alchemical changes
    "thp_init_mutate": (_none, []),
    "thp_set_lambda": (_int, [_dbl]),
    "thp_set_lambda_components": (_int, [_dbl, _dbl, _dbl]),
    "thp_set_lambda_bounds": (_int, [_dbl, _dbl]),
    "thp_set_softcore": (_none, [_dbl] * 5),
    "thp_set_vdw_annihilate": (_int, [_int]),
    "thp_mutate_atom": (_int, [_int, _int, _int]),
    "thp_set_ligand_atoms": (_int, [_int, _ptr]),
    "thp_get_lambda": (_dbl, []),
    "thp_get_vlambda": (_dbl, []),
    "thp_get_elambda": (_dbl, []),
    "thp_get_tlambda": (_dbl, []),
    "thp_get_lambda_derivatives": (_int, [_ptr]),
    # evaluation at any positions, minimization, bonds
    "thp_compute_energy_and_gradient": (_int, [_int, ctypes.POINTER(_c_double), _ptr]),
    "thp_compute_fresh_energy": (_int, [ctypes.POINTER(_c_double)]),
    "thp_minimize": (_int, [_dbl, _int, ctypes.POINTER(_c_double), ctypes.POINTER(_c_double)]),
    "thp_get_n_bonds": (_int, []),
    # PLUMED
    "thp_plumed_stop_step": (_int, []),
    # multiple replicas (CPU)
    "thp_get_replica": (_int, []),
    "thp_get_n_replicas": (_int, []),
    "thp_get_bonds": (_int, [_int, _ptr, _ptr]),
    # QM/MM (CPU)
    "thp_set_qm_atoms": (_int, [_int, _ptr, _int]),
    "thp_qmmm_check_terms": (_int, []),
    "thp_set_qmmm_hook": (_none, [_ptr]),
    "thp_qmmm_set_box_limit": (_none, [_dbl]),
    "thp_get_mm_multipoles": (_int, [_int, _ptr]),
    "thp_get_polarizabilities": (_int, [_int, _ptr]),
    "thp_get_mm_lambda_multipoles": (_int, [_int, _ptr]),
    "thp_qmmm_set_delambdae": (_none, [_dbl]),
    "thp_get_energy_terms": (_int, [_ptr]),
    "thp_get_coulomb_constants": (_int, [_ptr]),
    "thp_get_ewald_coefficient": (_dbl, []),
    "thp_qmmm_mm_gradient": (_int, [_int, _ptr, _ptr]),
    "thp_qmmm_induce": (_int, [_int, _ptr, _ptr, _ptr]),
    "thp_qmmm_clear_field": (_none, []),
    "thp_broadcast_doubles": (_none, [_int, _ptr]),
    "thp_qmmm_far_potential": (_int, [_int, _ptr, _ptr, _ptr, _int, _ptr, _ptr]),
    "thp_qmmm_far_dipole_potential": (_int, [_int, _ptr, _ptr, _ptr, _int, _ptr, _ptr, _ptr]),
    "thp_qmmm_far_mm_potential": (_int, [_int, _ptr, _ptr, _ptr, _ptr, _int, _ptr, _ptr]),
    # arrays of the library (CPU)
    **{f"thp_ptr_{name}": (_ptr, []) for name in ("x", "y", "z", "v", "a", "mass", "groups",
                                                  "atomic")},
}


class TinkerHPError(ValueError):
    """An operation refused by Tinker-HP, with its message."""


def find_library(lib_path: Optional[str] = None, platform: str = "cpu") -> str:
    """Path of the library of a platform: lib_path if given, else
    $TINKERHP_<PLATFORM>_LIB, else $TINKERHP_LIB (CPU), else cpu/lib in the tree."""
    if platform not in PLATFORMS:
        raise ValueError(f"unknown platform {platform!r} (one of {', '.join(PLATFORMS)})")
    path = (lib_path or os.environ.get(f"TINKERHP_{platform.upper()}_LIB")
            or (os.environ.get("TINKERHP_LIB") if platform == "cpu" else None)
            or os.path.join(_LIB_DIR, _DEFAULT_NAMES[platform]))
    return os.path.normpath(path)


def _loaded_pythons() -> set:
    """Versions of the libpython mapped in the process (Linux; empty elsewhere)."""
    try:
        with open("/proc/self/maps") as f:
            return set(re.findall(r"libpython(\d+\.\d+)", f.read()))
    except OSError:
        return set()


class Library:
    """A loaded Tinker-HP library: the CDLL with the signatures of tinkerhp.h."""

    def __init__(self, lib_path: Optional[str] = None, platform: str = "cpu"):
        path = find_library(lib_path, platform)
        if not os.path.exists(path):
            hint = "" if lib_path else f" (set TINKERHP_{platform.upper()}_LIB or give lib_path)"
            raise FileNotFoundError(f"Tinker-HP {platform} library not found: {path}{hint}")
        self.path = path
        # global symbols: MKL loads its CPU specific kernels (libmkl_avx512...)
        # at run time, and they need the symbols of libmkl_core
        # a library with Deep-HP (GPU code) embeds the Python of its build
        hint = "built with Deep-HP, run with the Python of its deep-hp environment"
        before = _loaded_pythons()
        try:
            self.lib = ctypes.CDLL(path, mode=ctypes.RTLD_GLOBAL)
        except OSError as e:
            if "libpython" not in str(e):
                raise
            raise OSError(f"{e}: {path} is {hint}") from e
        mine = "%d.%d" % sys.version_info[:2]
        others = sorted(_loaded_pythons() - before - {mine})
        if others:
            raise ImportError(f"{path} loads Python {', '.join(others)}, this is Python {mine}: "
                              f"it is {hint}")
        missing = [name for name in CORE if not hasattr(self.lib, name)]
        if missing:
            raise ImportError(f"{path} is not a Tinker-HP library of interface version "
                              f"{API_VERSION}: missing {', '.join(missing[:5])}")
        for name, (restype, argtypes) in CORE.items():
            self._bind(name, restype, argtypes)
        for name, (restype, argtypes) in EXTENSIONS.items():
            if hasattr(self.lib, name):
                self._bind(name, restype, argtypes)
        version = self.lib.thp_api_version()
        if version != API_VERSION:
            raise ImportError(f"{path}: interface version {version}, this package needs {API_VERSION}")
        buf = ctypes.create_string_buffer(16)
        self.lib.thp_platform(buf, len(buf))
        self.platform = buf.value.decode()
        if self.platform != platform:
            raise ImportError(f"{path} is the {self.platform} library, not the {platform} one")

    def _bind(self, name, restype, argtypes):
        f = getattr(self.lib, name)
        f.restype = restype
        f.argtypes = argtypes

    def has(self, name: str) -> bool:
        return name in CORE or (name in EXTENSIONS and hasattr(self.lib, name))

    def last_error(self) -> str:
        buf = ctypes.create_string_buffer(512)
        self.lib.thp_last_error(buf, len(buf))
        return buf.value.decode("utf-8", "replace").strip()

    def check(self, status: int, what: str):
        """Raise TinkerHPError with the message of the library if status != 0."""
        if status != 0:
            msg = self.last_error()
            raise TinkerHPError(f"{what} failed (code {status})" + (f": {msg}" if msg else ""))
