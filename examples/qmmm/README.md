# QM/MM: a quantum water molecule in polarizable water

Some questions need electrons: a bond that breaks, a metal centre, a
molecule whose electronic structure changes with its surroundings. QM/MM
describes a small region of the system with quantum chemistry (QM) and the
rest with a force field (MM). This tutorial runs the simplest case, one
water molecule computed with Hartree-Fock (PySCF) in a box of 215 water
molecules described by AMOEBA, and shows what the polarizable embedding
does: the quantum molecule and the polarizable force field polarize each
other.

| | |
|---|---|
| You will learn | how a QM/MM run is set up with the Python interface (`set_qm_atoms`, `QMMM`, `PySCFEngine`); polarizable embedding in a periodic box, near and far MM sites; the settings a QM/MM run needs; how the environment polarizes the QM region |
| Prerequisites | the CPU code built as a library (`--enable-python`); Python 3 with NumPy and PySCF 2.11 or later; the first tutorial, [`../basics/watersmall`](../basics/watersmall) |
| Runs on, time | CPU (QM/MM is in the CPU code only); about 1 s per step on 8 cores: 20 s for the first run; 1 ps (2000 steps) in 30 minutes on 16 cores |
| Size | 648 atoms: 3 QM atoms, 645 MM atoms, cubic box of 18.643 Å |

## 1. Install

From the top of the repository, build the CPU code as a library and install
the Python package with PySCF (the extra `[qmmm]`; see the manual's
[Python interface](https://tinkertools.github.io/tinker-hp/latest/getting-started/python.html)):

```sh
(cd cpu && ./configure --enable-python && make)
python3 -m venv ~/venvs/qmmm && source ~/venvs/qmmm/bin/activate
pip install -e "python[qmmm]"          # tinkerhp, numpy and pyscf
cd examples/qmmm
```

PySCF 2.11 is the first version with `pyscf.qmmm.pbc`, which periodic boxes
need.

## 2. The method

The energy is split into three parts: the QM energy of the first water
molecule (its electrons and nuclei), the force field energy of the 215
others, and their interaction. Tinker-HP removes the charges, multipoles and
polarizabilities of the QM atoms from the force field; the van der Waals
interaction between the two regions stays that of AMOEBA.

The electrostatic interaction is where the regions talk to each other. With
AMOEBA, each MM site carries a charge, a dipole and a quadrupole, and an
induced dipole. The QM electrons feel the field of all of them, and the
induced dipoles feel the field of the QM electrons and nuclei: this is the
**polarizable embedding**. The two are solved together, the induced dipoles
again at each iteration of the self-consistent field (SCF), so that the
density and the dipoles are consistent with each other.

The box is periodic. The MM sites within `rcut` (6 Å) of the QM molecule are
**near sites**, seen exactly by the QM density; the farther sites and the
periodic images of the QM molecule act through the particle mesh Ewald sums
of Tinker-HP, on atomic multipoles of the QM density, updated at each SCF iteration. A switching shell of
1 Å makes the sites cross `rcut` smoothly. The manual's
[QM/MM page](https://tinkertools.github.io/tinker-hp/latest/methods/qmmm.html)
gives the equations.

## 3. The script

QM/MM runs from Python: `qmmm_water.py` sets up the simulation and runs the
dynamics. Its key settings (written to `qmmm_water.key`) are those of
`watersmall.key`, with two changes:

| Keyword | Meaning |
|---|---|
| `parameters .../params/water03` | AMOEBA water |
| `ewald`, `ewald-cutoff 7.0`, `vdw-cutoff 9.0` | particle mesh Ewald, as in the force field runs |
| `polarization MUTUAL`, `polar-alg 1` | AMOEBA's induced dipoles, solved by preconditioned conjugate gradient (QM/MM accepts `polar-alg` 1 and 2) |
| `polar-eps 1e-7` | tighter than usual (1e-5): the dipoles are solved again at each SCF iteration, and a loose convergence spoils the forces |
| `thermostat BUSSI` | the Bussi thermostat for NVT |

and its core is:

```python
from tinkerhp.qmmm.pyscf_engine import PySCFEngine   # PySCF first: its libraries load first
from tinkerhp import Simulation
from tinkerhp.qmmm import QMMM

sim = Simulation(xyz="watersmall.xyz", key="qmmm_water.key", prm=".../params/water03.prm")
sim.set_ensemble("NVT"); sim.set_integrator("verlet")
sim.set_temperature(300.0); sim.set_timestep(0.5)
sim.set_qm_atoms([1, 2, 3])          # the first water, before initialize()
sim.initialize()
sim.set_polar_prediction(False)      # start each dipole solve from scratch

qmmm = QMMM(sim, PySCFEngine(basis="6-31g*"), rcut=6.0)
qmmm.attach()                        # every energy and force now includes QM/MM
sim.step(1)
```

| Call | What it does |
|---|---|
| `set_qm_atoms([1, 2, 3])` | the QM atoms, numbered as in the `.xyz` file; whole molecules (a region that cuts bonds needs `covalent=True`, which adds link atoms) |
| `set_polar_prediction(False)` | the dipoles of the previous step are a poor guess once the QM field changes them |
| `PySCFEngine(basis="6-31g*")` | Hartree-Fock in the 6-31G* basis; `xc="b3lyp"` (any PySCF functional) for DFT |
| `QMMM(sim, engine, rcut=6.0)` | connects the QM engine to the simulation; `rcut` is the radius of the near sites, below half the box |
| `attach()` | from now on, `step()`, `minimize()` and the energies of Tinker-HP include the QM and QM-MM terms |

The time step is 0.5 fs, for the fast vibrations of the QM hydrogens, with
the velocity Verlet integrator: QM/MM accepts single time step integrators
only (`verlet`, `baoab`), and of the barostats only the Monte Carlo one,
because it computes no virial.

## 4. A first run

```sh
OMP_NUM_THREADS=8 python3 qmmm_water.py          # 20 steps of 0.5 fs, HF/6-31G*, 300 K
```

The script prints a table, one line per step:

```text
  step  time(ps)          E_pot        E_kin          E_tot     T(K)  r(OH1)  r(OH2)     HOH
     1    0.0005    -49634.9845     585.8147    -49049.1698   303.75  0.9727  0.9748  104.57
     2    0.0010    -49636.0915     586.9677    -49049.1238   304.35  0.9595  0.9847  104.72
```

`E_pot` is the whole potential energy (kcal/mol): the QM energy of the
molecule (about −47 700 kcal/mol, the Hartree-Fock energy of its electrons
and nuclei) plus the QM-MM and MM terms. Only its changes matter.
`E_kin`, `E_tot` and `T` are those of the whole box; the last columns are
the geometry of the QM water: its two O-H distances (Å) and its H-O-H angle
(degrees), which vibrate within a few femtoseconds. PySCF runs on the cores
given by `OMP_NUM_THREADS`; Tinker-HP prints its usual header and the
trajectory goes to `qmmm_water_traj.xyz` (every 5 steps, with the box: VMD,
OVITO and ASE read it).

`qmmm_water.reference.log` holds this table: with the same seed and one
process, your run gives the same numbers.

## 5. The QM water is polarized by its environment

`--dipole` adds two columns: the dipole moment (D) of the QM water computed
from its density in the box, and that of the same molecule, at the same
geometry, alone in vacuum (an extra SCF without the MM sites). Run 1 ps,
printing every 10 steps:

```sh
OMP_NUM_THREADS=16 python3 qmmm_water.py --steps 2000 --print 10 --dipole --out run1ps > run1ps.log
grep -E '^ +[0-9]+ +[0-9.]+ ' run1ps.log > dipole.dat
gnuplot dipole.gnu        # dipole.png
```

Each line now ends with the two dipoles:

```text
  step  time(ps)          E_pot        E_kin          E_tot     T(K)  r(OH1)  r(OH2)     HOH  mu_box  mu_vac
    10    0.0050    -49645.5650     594.6514    -49050.9136   308.34  0.9491  0.9183  106.31   2.486   2.165
```

![Dipole of the QM water along 1 ps, in AMOEBA water and in vacuum at the same geometry](dipole.png)

In vacuum, the dipole of the molecule follows its vibrations only: 2.22 D
on average, the Hartree-Fock value in this basis (the experiment gives
1.85 D; Hartree-Fock overestimates it). In the box, the same molecule at
the same geometry has 2.71 D on average, 22 % more: the field of the
surrounding water, its permanent multipoles and induced dipoles, pulls the
electrons of the QM molecule. It also varies more than twice as much
(0.15 D against 0.06 D), because that field changes with the surroundings:
around 0.5 ps the dipole in the box steps up from about 2.6 to 2.8 D while
the one in vacuum does not move, a rearrangement of the neighbouring
molecules and not of the QM one.

The polarization goes both ways: the induced dipoles of the neighbouring MM
molecules respond to the QM density in turn, and the two are solved
together. A fixed charge force field would polarize the QM molecule too
(electrostatic embedding) but would not respond to it; a QM calculation of
the molecule alone, or with mechanical embedding, would miss the 22 %.

## Expected results

With the CPU library of Tinker-HP 1.3.0 and PySCF 2.14, one process,
16 threads on an AMD EPYC 7742 (about 0.8 s per step):

| | 1 ps, averages after the first 0.1 ps |
|---|---|
| Temperature | 294 ± 8 K (the whole box, Bussi thermostat at 300 K) |
| O-H distances of the QM water | 0.954 and 0.956 Å (± 0.025) |
| H-O-H angle | 104.3 ± 3.0° |
| Dipole in the box | 2.71 ± 0.15 D |
| Dipole in vacuum, same geometries | 2.22 ± 0.06 D |

The first run (20 steps) reproduces `qmmm_water.reference.log` exactly.
1 ps is short for averages: with another seed or number of processes, the
average dipole in the box may differ by about 0.1 D (the size of the step at
0.5 ps), much less than its gap of 0.5 D with the vacuum. The near region converges quickly: the energy
of the first step changes by less than 0.09 kcal/mol between `--rcut 4` and
`--rcut 8`.

## Going further

- DFT: `--xc b3lyp` (or any functional of PySCF; `-d3bj` adds the
  dispersion correction).
- The near region: rerun the first step with `--steps 1 --rcut 4`, 5, 6, 7
  and compare `E_pot`; the far sites take over smoothly what the near ones
  leave out.
- Several processes: `mpirun -np 4 python3 qmmm_water.py` shares the MM part;
  PySCF runs on the first process. For a box this small, one process with
  all the threads is often as fast.
- A GPU for the QM part: `Gpu4PySCFEngine` (`tinkerhp.qmmm.gpu4pyscf_engine`)
  takes the same options and runs the SCF with gpu4pyscf.
- A larger QM region, a QM region bonded to the MM one (link atoms),
  alchemical free energies with a QM region: the manual's
  [QM/MM page](https://tinkertools.github.io/tinker-hp/latest/methods/qmmm.html).

## Troubleshooting

- *`ImportError` for `pyscf.qmmm.pbc`*: PySCF older than 2.11.
- *Very slow under `mpirun`*: set `OMP_NUM_THREADS` to the cores divided by
  the processes.
- *`PySCF SCF did not converge`*: check the charge and spin of the QM region
  and its geometry.
- The other messages, and how to fix them, are in the manual's QM/MM page.
