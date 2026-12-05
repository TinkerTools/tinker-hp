# A box of AMOEBA water

216 water molecules with the AMOEBA 2003 water model (`params/water03.prm`)
in a cubic box of 18.643 Å, with particle mesh Ewald electrostatics and
mutual polarization. It is the smallest example and the quickest way to check
a build.

| | |
|---|---|
| Shows | `analyze`, `minimize` and `dynamic`; the NVT and NPT ensembles with the BAOAB Langevin integrator |
| Runs on | CPU and GPU |
| Size, time | 648 atoms; seconds |

## Run

With `BIN` the directory of the programs (`cpu/source` for the CPU code, with
the extension `.prod`; `gpu/build/<preset>/bin` for the GPU code, with
`.gpu`, `.fpa` or `.mixed`):

```sh
mpirun -np 2 $BIN/analyze.prod watersmall E                 # energy breakdown
mpirun -np 2 $BIN/minimize.prod watersmall 0.1              # to an RMS gradient of 0.1 kcal/mol/Å
mpirun -np 2 $BIN/dynamic.prod watersmall 1000 1.0 0.1 2 300.0       # 1 ps, NVT, 300 K
mpirun -np 2 $BIN/dynamic.prod watersmall 1000 1.0 0.1 4 300.0 1.0   # 1 ps, NPT, 300 K, 1 atm
```

and on a GPU, for instance, `mpirun -np 1 $BIN/dynamic.fpa watersmall 1000 1.0 0.1 2 300.0`.
The arguments of `dynamic` are the number of steps, the time step (fs), the
interval between saved frames (ps), the ensemble (2 NVT, 4 NPT), the
temperature (K) and, in NPT, the pressure (atm).

## Expected results

`watersmall.reference.log` holds the output of `analyze watersmall E` and of
10 steps of `dynamic` with the CPU code. The total potential energy is
-1932.3705 kcal/mol; the CPU code and the GPU code, in double or mixed
precision (`fpa`), reproduce it to 1e-3 kcal/mol. The steps of `dynamic` depend on the random numbers of
the Langevin integrator, which depend on the number of processes: compare
averages over a longer run (about 300 K and a density near 1.0 g/cm³), not
step by step.
