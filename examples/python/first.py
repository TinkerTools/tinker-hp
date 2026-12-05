"""A first script: energy and a short dynamics of the AMOEBA water box.

Run from examples/python, after building cpu/lib/libtinkerhp.so (configure
--enable-python in cpu/) and installing the package (pip install -e python
from the top of the repository):

    python3 first.py
"""
import os

from tinkerhp import Simulation

HERE = os.path.dirname(os.path.abspath(__file__))

sim = Simulation(xyz=os.path.join(HERE, "watersmall.xyz"),
                 key=os.path.join(HERE, "watersmall.key"),
                 prm=os.path.join(HERE, "..", "..", "params", "water03.prm"))
sim.set_ensemble("NVT")
sim.set_temperature(300.0)
sim.set_timestep(1.0)
sim.initialize()
print(f"potential energy: {sim.compute_energy():.4f} kcal/mol")
sim.step(100)
print(f"after 100 steps of 1 fs: {sim.compute_energy():.4f} kcal/mol")
sim.finalize()
