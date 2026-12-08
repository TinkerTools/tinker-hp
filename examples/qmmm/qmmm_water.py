"""QM/MM molecular dynamics of one water molecule in a box of AMOEBA water.

The first molecule of watersmall.xyz (atoms 1-3) is treated with PySCF,
the 215 others with AMOEBA (water03). The QM region sees the MM permanent
multipoles and induced dipoles (polarizable electrostatic embedding); the
box is periodic: the MM sites within --rcut of the QM water are treated
exactly, the far ones and the periodic images of the QM water through PME
(tinkerhp.qmmm). The QM-MM van der Waals interactions are AMOEBA's.

NVT dynamics with the velocity Verlet integrator and the Bussi thermostat
(QM/MM supports single time step integrators only, and of the barostats
only the Monte Carlo one, whose moves need no virial).

Run from examples/qmmm, after building cpu/lib/libtinkerhp.so (configure
--enable-python in cpu/), with numpy and a PySCF that has pyscf.qmmm.pbc (2.6 does
not; 2.14 does):

    python3 qmmm_water.py
    python3 qmmm_water.py --steps 100 --xc b3lyp --basis 6-31g*
    mpirun -np 4 python3 qmmm_water.py        # MM part on 4 processes

PySCF runs on process 0 (its threads: OMP_NUM_THREADS); the others wait for
its results. The trajectory goes to qmmm_water_traj.xyz.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))

# PySCF before Tinker-HP: its libraries (libxc, libcint) load first
from tinkerhp.qmmm.pyscf_engine import PySCFEngine  # noqa: E402
from tinkerhp import Simulation  # noqa: E402
from tinkerhp.qmmm import QMMM  # noqa: E402

QM_ATOMS = [1, 2, 3]  # O, H, H of the first water
SYMBOLS = {1: "H", 8: "O"}

# the settings of watersmall.key, with a tighter polarization convergence:
# the MM dipoles are solved in the field of the QM density at each SCF cycle
KEY = """\
parameters {params}
a-axis 18.643
ewald
ewald-cutoff 7.0
vdw-cutoff 9.0
list-buffer 0.1
polarization MUTUAL
polar-alg 1
polar-eps 1e-7
thermostat BUSSI
randomseed {seed}
"""


def parse_args():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--steps", type=int, default=20, help="number of MD steps")
    p.add_argument("--dt", type=float, default=0.5, help="time step (fs)")
    p.add_argument("--temperature", type=float, default=300.0, help="thermostat temperature (K)")
    p.add_argument("--xc", default="hf", help="DFT functional, or hf for Hartree-Fock")
    p.add_argument("--basis", default="6-31g*", help="QM basis set")
    p.add_argument("--rcut", type=float, default=6.0,
                   help="radius (A) of the MM sites seen exactly by the QM water")
    p.add_argument("--print", dest="iprint", type=int, default=1, help="print every n steps")
    p.add_argument("--write", type=int, default=5, help="write a frame every n steps (0: none)")
    p.add_argument("--seed", type=int, default=12345, help="random seed (velocities, thermostat)")
    p.add_argument("--out", default="qmmm_water", help="prefix of the key and trajectory files")
    p.add_argument("--dipole", action="store_true",
                   help="also print the dipole (D) of the QM water in the box, and in vacuum at the same geometry")
    return p.parse_args()


def qm_geometry(xyz):
    """O-H distances (A) and H-O-H angle (degrees) of the QM water."""
    o, h1, h2 = xyz[QM_ATOMS[0] - 1], xyz[QM_ATOMS[1] - 1], xyz[QM_ATOMS[2] - 1]
    d1, d2 = h1 - o, h2 - o
    r1, r2 = np.linalg.norm(d1), np.linalg.norm(d2)
    angle = np.degrees(np.arccos(np.dot(d1, d2) / (r1 * r2)))
    return r1, r2, angle


def dipoles(engine):
    """Dipole (D) of the QM water from the last SCF in the box, and in vacuum at the same geometry."""
    from pyscf import dft, scf

    mol = engine.mf.mol
    box = np.linalg.norm(engine.mf.dip_moment(unit="Debye", verbose=0))
    vac = scf.RHF(mol) if engine.xc is None else dft.RKS(mol, xc=engine.xc)
    vac.verbose = 0
    vac.kernel()
    return box, np.linalg.norm(vac.dip_moment(unit="Debye", verbose=0))


def write_frame(f, step, time_ps, xyz, symbols, box):
    f.write(f"{len(xyz)}\n")
    f.write(f'step {step} time {time_ps:.4f} ps Lattice="{box} 0 0 0 {box} 0 0 0 {box}"\n')
    for s, (x, y, z) in zip(symbols, xyz):
        f.write(f"{s:2s} {x:12.6f} {y:12.6f} {z:12.6f}\n")


def main():
    args = parse_args()
    params = os.path.join(HERE, "..", "..", "params", "water03.prm")
    key = args.out + ".key"
    # every process writes the same file: no need for MPI from Python here
    with open(key, "w") as f:
        f.write(KEY.format(params=os.path.splitext(params)[0], seed=args.seed))

    sim = Simulation(xyz=os.path.join(HERE, "watersmall.xyz"), key=key, prm=params)
    sim.set_ensemble("NVT")
    sim.set_integrator("verlet")
    sim.set_temperature(args.temperature)
    sim.set_timestep(args.dt)
    sim.set_io_type("none")
    sim.set_qm_atoms(QM_ATOMS)  # before initialize()
    sim.initialize()
    # the dipoles of the previous step are a poor guess once the QM field
    # changes them: start each solve from scratch
    sim.set_polar_prediction(False)
    master = sim.rank == 0

    engine = PySCFEngine(basis=args.basis, xc=None if args.xc.lower() == "hf" else args.xc)
    qmmm = QMMM(sim, engine, rcut=args.rcut)
    qmmm.attach()  # every energy and gradient of Tinker-HP now includes QM and QM-MM

    if master:
        method = "HF" if engine.xc is None else engine.xc.upper()
        print(f"QM/MM: water {QM_ATOMS} with {method}/{args.basis}, "
              f"{sim.n_atoms - len(QM_ATOMS)} MM atoms (AMOEBA), {sim.n_procs} process(es)")
        print(f"periodic box {sim.get_box()[0]:.3f} A, near sites within {args.rcut} A, "
              f"polarizable embedding: {qmmm.polarizable}")
        print(f"{'step':>6s} {'time(ps)':>9s} {'E_pot':>14s} {'E_kin':>12s} {'E_tot':>14s} "
              f"{'T(K)':>8s} {'r(OH1)':>7s} {'r(OH2)':>7s} {'HOH':>7s}"
              + (f" {'mu_box':>7s} {'mu_vac':>7s}" if args.dipole else ""))

    symbols = [SYMBOLS.get(int(z), "X") for z in sim.atomic_numbers]
    box = sim.get_box()[0]
    traj = open(args.out + "_traj.xyz", "w") if master and args.write > 0 else None
    convert, gasconst = 418.4, 1.98720415e-3  # Tinker-HP's units.f90
    masses = sim.get_masses()

    for istep in range(1, args.steps + 1):
        sim.step(1, start_step=istep)
        epot = sim.potential_energy  # QM + QM-MM + MM, reduced over the processes
        if istep % args.iprint == 0 or (traj and istep % args.write == 0):
            # positions and velocities of all the atoms, on every process
            xyz = sim.get_positions()
            v = sim.get_velocities()
            ekin = 0.5 * float(np.sum(masses[:, None] * v * v)) / convert
            temp = 2.0 * ekin / (sim.n_dof * gasconst)
            if master and istep % args.iprint == 0:
                r1, r2, angle = qm_geometry(xyz)
                print(f"{istep:6d} {istep * args.dt / 1000:9.4f} {epot:14.4f} {ekin:12.4f} "
                      f"{epot + ekin:14.4f} {temp:8.2f} {r1:7.4f} {r2:7.4f} {angle:7.2f}"
                      + (" {:7.3f} {:7.3f}".format(*dipoles(engine)) if args.dipole else ""),
                      flush=True)
            if traj and istep % args.write == 0:
                write_frame(traj, istep, istep * args.dt / 1000, xyz, symbols, box)
                traj.flush()

    if traj:
        traj.close()
    qmmm.detach()
    sim.finalize()


if __name__ == "__main__":
    main()
