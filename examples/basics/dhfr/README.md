# DHFR in water: the standard benchmark

Dihydrofolate reductase in 7023 water molecules (23 558 atoms), with the
AMOEBA protein force field (`params/amoebabio09.prm`): the joint
AMBER-CHARMM benchmark, used to compare the speed of codes and machines.

| | |
|---|---|
| Shows | a protein in water with a polarizable force field; the RESPA multiple time step integrator (2 fs); parallel runs |
| Runs on | CPU and GPU |
| Size, time | 23 558 atoms; minutes for 1000 steps on a few CPU cores or one GPU |

## Run

With `BIN` as in [`../watersmall`](../watersmall/README.md):

```sh
mpirun -np 8 $BIN/analyze.prod dhfr E
mpirun -np 8 $BIN/dynamic.prod dhfr 1000 2.0 1.0 2 300.0     # 2 ps, NVT, 300 K
mpirun -np 1 $BIN/dynamic.fpa dhfr 10000 2.0 1.0 2 300.0     # GPU: 20 ps
```

The time per step printed at the end of `dynamic` gives the speed (ns/day).
The structure is not equilibrated: the first steps heat up from the random
initial velocities.

## Expected results

`dhfr.reference.log`: the total potential energy is -67227.4514 kcal/mol
(CPU code); the GPU code gives it to about 0.02 kcal/mol, in double or
mixed precision, because the induced dipoles of a system of this size stop
converging at slightly different points (see [`../README.md`](../README.md)). The 10 steps of `dynamic` are those of 8 processes.
