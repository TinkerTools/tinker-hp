"""Geometry optimization of the AMOEBA water box with ASE and the Tinker-HP calculator.

Run from examples/python, with ASE installed (pip install -e "python[ase]"
from the top of the repository):

    python3 ase_optimize.py
"""
import os

from ase.optimize import BFGS
from tinkerhp.ase_calculator import TinkerHPCalculator, read_tinker_xyz

HERE = os.path.dirname(os.path.abspath(__file__))
XYZ = os.path.join(HERE, "watersmall.xyz")

atoms = read_tinker_xyz(XYZ)
atoms.calc = TinkerHPCalculator(xyz=XYZ, key=os.path.join(HERE, "watersmall.key"),
                                prm=os.path.join(HERE, "..", "..", "params", "water03.prm"))
print(f"initial energy: {atoms.get_potential_energy():.4f} eV")
BFGS(atoms, trajectory="opt.traj", maxstep=0.04).run(fmax=0.05)   # largest force below 0.05 eV/A
print(f"optimized energy: {atoms.get_potential_energy():.4f} eV")
