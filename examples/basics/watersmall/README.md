# First steps: a box of AMOEBA water

This tutorial runs Tinker-HP from start to finish on the smallest example: 216
water molecules described by the AMOEBA polarizable force field. You compute
the energy of the box, minimize it, equilibrate it at 300 K and then run it at
constant pressure, and you learn to read the input and output files along the
way. Every other example builds on these steps.

| | |
|---|---|
| You will learn | the `.xyz` and `.key` input files; `analyze`, `minimize` and `dynamic`; how to read their output; the NVT and NPT ensembles; trajectories and restart files |
| Prerequisites | a CPU build (or a GPU build) of Tinker-HP; MPI (`mpirun`) |
| Runs on, time | CPU and GPU; about 10 minutes on 4 CPU cores |
| Size | 648 atoms, cubic box of 18.643 Å |

Set `BIN` to the directory of the programs: `cpu/source` for the CPU code
(programs ending in `.prod`), `gpu/build/<preset>/bin` for the GPU code
(`.gpu` in double precision, `.fpa` or `.mixed` in mixed precision). The
commands below use the CPU programs; for the GPU, replace `.prod` by the
extension of your build and run one process per GPU (`mpirun -np 1`). Run
everything in this directory: the key file finds the force field through the
relative path `../../../params`.

## 1. The inputs

`watersmall.xyz` holds the coordinates, in the Tinker format: a title line
with the number of atoms, then one line per atom with its index, name,
Cartesian coordinates (Å), atom type in the force field, and the atoms it is
bonded to.

```text
   648  Water Cubic Box (18.643 Ang, 216 AMOEBA)
     1  O      8.679662    7.087692   -0.696862     1     2     3
     2  H      7.809455    6.755792   -0.382259     2     1
```

`watersmall.key` holds the settings, one keyword per line (the manual lists
them all):

| Keyword | Meaning |
|---|---|
| `parameters ../../../params/water03` | the force field: AMOEBA 2003 water (`params/water03.prm`) |
| `verbose` | more detailed output |
| `a-axis 18.643` | a cubic periodic box of 18.643 Å (`b-axis` and `c-axis` default to `a-axis`) |
| `ewald`, `ewald-cutoff 7.0` | particle mesh Ewald for the electrostatics, real space cutoff of 7 Å |
| `vdw-cutoff 9.0` | cutoff of the van der Waals interactions |
| `list-buffer 0.1` | buffer of the neighbor lists (Å) |
| `polarization mutual`, `polar-eps 1e-6` | mutual induced dipoles, converged to 1e-6 D |
| `polar-alg 1`, `polar-predict` | preconditioned conjugate gradient solver, with a predictor of the dipoles from the previous steps |
| `integrator baoab` | the BAOAB Langevin integrator, which is also the thermostat |
| `barostat langevin` | the Langevin piston barostat, used at constant pressure |
| `randomseed 12345` | a fixed seed, so that the runs are reproducible |
| `printout 1` | print the energies at every step |

## 2. Energy of the box: `analyze`

```sh
mpirun -np 2 $BIN/analyze.prod watersmall E
```

`E` asks for the total energy and its breakdown into the terms of the force
field. After the banner and the setup of particle mesh Ewald, the output ends
with:

```text
 Total Potential Energy :              -1932.3705 Kcal/mole

 Energy Component Breakdown :           Kcal/mole      Interactions

 Bond Stretching                         166.8264            432
 Angle Bending                            88.3871            216
 Urey-Bradley                             -4.6546            216
 Van der Waals                           961.4154          97948
 Atomic Multipoles                     -2198.8647          46159
 Polarization                           -945.4801          46159
```

The electrostatics of AMOEBA are split between the permanent atomic multipoles
and the polarization, the energy of the induced dipoles. This number is the
first check of any build: it must match `watersmall.reference.log` (see
Expected results).

## 3. Minimization: `minimize`

```sh
mpirun -np 4 $BIN/minimize.prod watersmall 0.1
```

`minimize` lowers the energy with the L-BFGS algorithm until the RMS gradient
is below 0.1 kcal/mol/Å. Each line is an iteration: the energy (`F Value`),
the RMS gradient (`G RMS`) and the changes of energy and coordinates:

```text
 QN Iter     F Value      G RMS     F Move    X Move   Angle  FG Call  Comment
     0    -1932.3705    31.0844                                   1
     1    -2094.8037    11.3227   162.4332    0.0164    0.00      2    Success
...
   371    -2646.2039     0.0886     0.0078    0.0007   75.31    372   SmallGrad

 LBFGS  --  Normal Termination due to SmallGrad

 Final Function Value :        -2646.2039
 Final RMS Gradient :              0.0886
```

(The lines `3D Domain Decomposition` between the iterations can be ignored.)
The minimized coordinates are written to `watersmall.xyz_2`: Tinker-HP never
overwrites a file, it adds a version number instead. Give the minimized box
its own name, with a copy of the key file in which the energies are printed
every 1000 steps instead of every step and the frames are appended to a single
trajectory file (`archive`):

```sh
mv watersmall.xyz_2 md.xyz
sed -e 's/^printout .*/printout        1000/' -e '$a archive' watersmall.key > md.key
```

## 4. Equilibration at 300 K: `dynamic` in the NVT ensemble

```sh
mpirun -np 4 $BIN/dynamic.prod md 10000 1.0 1.0 2 300.0
```

The arguments are the number of steps (10 000), the time step (1 fs), the
interval between two saved frames (1 ps), the ensemble (`2`, NVT: constant
volume and temperature) and the temperature (300 K): 10 ps in all. As there is
no restart file yet, the run starts from `md.xyz` with random velocities:

```text
 Tinker-HP find No Restart file for md system
      --- Initiate dynamic from begining ---
```

Every 1000 steps it prints the averages over these steps, with their
fluctuations, and the speed of the run:

```text
 Average Values for the last  1000 out of    10000 Dynamics Steps

 Simulation Time             10.0000 Picosecond
 Total Energy             ...
 Potential Energy         -1976.9690 Kcal/mole   (+/-  ...)
 Temperature                  283.95 Kelvin      (+/-     8.94)
 Pressure                    -236.64 Atmosphere  (+/-  1809.50)
 Density                      0.9970 Grams/cc    (+/-   0.0000)
 ...
 ns per day:          3.4695
```

Follow the temperature: the minimized box is at 0 K, and the kinetic energy
given by the initial velocities spreads into the potential energy, so the
temperature first drops to about 200 K. The Langevin thermostat then brings
it up within about 4 ps:

| Time (ps) | 1 | 2 | 3 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| Temperature (K) | 200 | 252 | 279 | 290 | 291 | 293 | 284 |
| Potential energy (kcal/mol) | -2220 | -2099 | -2003 | -1955 | -1947 | -1969 | -1977 |

With BAOAB, the CPU code prints a temperature of about 290 K and the GPU
code about 300 K, for the same dynamics: the CPU code measures the kinetic
energy on the full-step velocities, which BAOAB gives with an error that
grows with the time step (about 294 K at 0.5 fs), the GPU code on the
velocities right after the thermostat step. The positions, and so the
structure and energies, are sampled the same way.

The run writes two files:

- `md.arc`, the trajectory: one frame per picosecond, each in the `.xyz`
  format;
- `md.dyn`, the restart file: positions, velocities and accelerations of the
  last frame.

The instantaneous pressure of such a small box fluctuates by thousands of
atmospheres from step to step: only its average over a long run is
meaningful.

## 5. Production at 300 K and 1 atm: the NPT ensemble

```sh
mpirun -np 4 $BIN/dynamic.prod md 10000 1.0 1.0 4 300.0 1.0
```

Ensemble `4` (NPT) adds the pressure (1 atm): the Langevin piston barostat
now changes the volume of the box. Since `md.dyn` exists, the run continues
from it instead of starting again:

```text
 --- Tinker-HP: loading restart file for md system ---
```

To start again from the coordinates of `md.xyz`, remove or rename `md.dyn`.
The density now fluctuates, around 1.0 g/cm³:

| Time (ps) | 2 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|
| Density (g/cm³) | 0.998 | 0.984 | 1.005 | 1.016 | 0.984 |

and the new frames are appended to `md.arc`, which now holds 20 frames.

## Analysis

- Visualize the trajectory with VMD, which reads the Tinker format: `vmd md.arc`.
  The box is periodic and the molecules leave it and come back on the other
  side.
- Compute the energy of each frame of the trajectory with `analyze`:
  `mpirun -np 2 $BIN/analyze.prod md.arc E` prints the analysis of each
  frame in turn (`Analysis for Archive Structure : 2`, ...).
- To get the average density at 300 K and 1 atm, run the NPT step longer (a
  few hundred picoseconds) and average the `Density` lines of the output.

## Expected results

`watersmall.reference.log` holds the output of `analyze watersmall E` and of
10 steps of `dynamic watersmall 10 1.0 0.01 2 300.0` with the CPU code (2
processes). The total potential energy is -1932.3705 kcal/mol; the CPU code
and the GPU code, in double or mixed precision (`fpa`), reproduce it to 1e-3
kcal/mol. The steps of `dynamic` depend on the random numbers of the Langevin
integrator, which depend on the number of processes: compare averages over a
run, not single steps. The numbers of the tables above come from the CPU code
on 4 processes; another number of processes, or the GPU code, gives other
trajectories. The averages to expect are a density of about 1.0 g/cm³, and a
temperature of about 290 K with the CPU code and 300 K with the GPU code
(see step 4).

## Going further

- The manual: [input and output files](https://tinkertools.github.io/tinker-hp/latest/getting-started/files.html),
  [programs](https://tinkertools.github.io/tinker-hp/latest/getting-started/programs.html),
  [parallel runs](https://tinkertools.github.io/tinker-hp/latest/getting-started/running.html),
  [ensembles, thermostats and barostats](https://tinkertools.github.io/tinker-hp/latest/methods/ensembles.html).
- [`../dhfr`](../dhfr): a solvated protein, with a multiple time step
  integrator; [`../../dynamics/respa`](../../dynamics/respa): longer time steps.

## Troubleshooting

- *The run reads an old structure or restarts unexpectedly*: the programs read
  the latest version of a file (`md.xyz_3` if it exists) and continue from
  `md.dyn` if it exists. Remove the old versions and the restart file to start
  afresh.
- *`You need to Specify the parameter file in the keyfile or in the command
  line !`*: the force field was not found. Run the commands in this
  directory, or keep the relative path `../../../params` of the key file
  valid.
