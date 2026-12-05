# Multiple time steps: BAOAB-RESPA1

Ubiquitin in water with AMOEBA (`params/amoebabio09.prm`), integrated with
BAOAB-RESPA1: a Langevin integrator that splits the forces in three groups
(bonded, short-range non-bonded, long-range non-bonded), each with its own
time step, which allows an outer time step of 6 fs here.

| | |
|---|---|
| Shows | the `integrator baoabrespa1` keyword and a 6 fs outer time step |
| Runs on | CPU and GPU |
| Size, time | 9737 atoms; minutes |

## Run

With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md):

```sh
mpirun -np 8 $BIN/dynamic.prod ubiquitin 1000 6.0 1.0 2 300.0     # 6 ps, NVT, 300 K
```

The structure is not equilibrated: start with a few ps at a smaller outer
time step (2 or 3 fs) before using 6 fs. The manual describes the
integrators and the hydrogen mass repartitioning that allows longer steps
(`heavy-hydrogen`).

## Expected results

`ubiquitin.reference.log`: -27719.0427 kcal/mol (`analyze`), to about 0.01
kcal/mol for the GPU code (see [`../README.md`](../README.md)); then 10 steps of 6 fs
with 8 processes, about 300 K.
