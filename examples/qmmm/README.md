# QM/MM: one quantum water in AMOEBA water

The first water molecule of the box of
[`../basics/watersmall`](../basics/watersmall/README.md) is treated with
PySCF (Hartree-Fock or DFT), the 215 others with AMOEBA (`params/water03.prm`),
with polarizable embedding in the periodic box: the QM region sees the
permanent multipoles and the induced dipoles of the MM water, which respond
to its density. `qmmm_water.py` runs NVT dynamics with velocity Verlet and
the Bussi thermostat.

| | |
|---|---|
| Shows | the `tinkerhp.qmmm` package: QM/MM with polarizable embedding and periodic boundary conditions |
| Runs on | CPU library (with PySCF) |
| Size, time | 3 QM atoms, 645 MM atoms; about 1 s per step with Hartree-Fock/6-31G* on 8 threads |

## Run

Build the CPU library and install the package with PySCF (2.11 or later,
which has `pyscf.qmmm.pbc`), from the top of the repository:

```sh
(cd cpu && ./configure --enable-python && make)
pip install -e "python[qmmm]"
cd examples/qmmm
python3 qmmm_water.py                            # 20 steps of 0.5 fs, HF/6-31G*, 300 K
python3 qmmm_water.py --steps 100 --xc b3lyp     # DFT
python3 qmmm_water.py --basis 6-31g --rcut 5     # smaller basis and near region
mpirun -np 4 python3 qmmm_water.py               # MM part on 4 processes
```

PySCF runs on the first process (its threads: `OMP_NUM_THREADS`); the
trajectory goes to `qmmm_water_traj.xyz`. `python3 qmmm_water.py --help`
lists the options. The manual's QM/MM page describes the method, the
choice of the QM region and the settings.

## Expected results

`qmmm_water.reference.log` holds the table printed by the default run
(20 steps): potential, kinetic and total energy, temperature, and the
geometry of the QM water (O-H distances, H-O-H angle). With the same seed
and one process the run gives the same numbers; the temperature stays
around 300 K (the Bussi thermostat exchanges energy with the system, so the
total energy drifts by a few kcal/mol).
