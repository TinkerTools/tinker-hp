"""Python interface to Tinker-HP (libtinkerhp.so built with configure --enable-python).

Simulation drives a Tinker-HP system (setup, energies, forces, dynamics).
The ASE calculator lives in tinkerhp.ase_calculator, imported on demand
so that ASE stays optional.
"""
from .simulation import Simulation, TinkerHPError, find_library

__all__ = ["Simulation", "TinkerHPError", "find_library"]
