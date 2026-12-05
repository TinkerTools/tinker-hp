---
owner: Olivier Adjoua
status: reviewed
---

# Programs

{avail}`programs`

All the programs take the coordinate file and the optional `-k` key file
({doc}`running`), followed by the arguments below, in this order.

## `dynamic`

Molecular dynamics.

| Argument | Meaning |
|---|---|
| steps | number of time steps |
| time step | in fs |
| dump interval | time between two written frames, in ps |
| ensemble | `1` NVE, `2` NVT, `4` NPT (periodic systems only) |
| temperature | in K (NVT and NPT, periodic systems only) |
| pressure | in atm (NPT, periodic systems only) |

The ensemble, temperature and pressure are read only for a periodic system;
a non periodic system takes the first three arguments and runs in the NVE
ensemble.

```sh
mpirun -np 16 dynamic water.xyz 100000 2.0 10 4 300 1
```

runs, for a periodic system, 100 000 steps of 2 fs (200 ps) at 300 K and 1 atm, writing a frame
every 10 ps. The integrator, thermostat and barostat are chosen in the key
file ({doc}`../methods/index`).

## `minimize`

Energy minimization with the limited memory BFGS algorithm, until the root
mean square gradient per atom is below the given value (kcal/mol/Å). The
minimized coordinates are written to a new version of the coordinate file
(`water.xyz_2`).

```sh
mpirun -np 16 minimize water.xyz 0.1
```

Every {kw}`PRINTOUT` iterations (1 by default) the energy and gradient are
printed, and every {kw}`WRITEOUT` iterations the current coordinates are
written to that new version. With {kw}`SAVE-CYCLE` they go
instead to one numbered file per save (`water.001`, ...), or are appended to
`water.arc` with {kw}`ARCHIVE`. At each write, the run stops if a file
`water.end` or `tinker.end` exists (`water.end` is then deleted).

```{keyword} WRITEOUT
:type: integer
:default: 1 (GPU 25)
:avail: programs
Interval, in iterations of `minimize`, between two writes of the
intermediate coordinates; the last iteration is always written. The GPU code
also accepts the spelling `IWRITE`, and its keyword {kw}`NO-MINIMIZE-XYZ` skips
the new version of the coordinate file (the intermediate coordinates are
then written only when {kw}`WRITEOUT` is given).
```

```{keyword} SAVE-CYCLE
:type: flag
:default: off
:avail: programs
Writes the intermediate coordinates of `minimize` to one file per write,
numbered by the iteration (`water.001`, ...), or appends them to `water.arc`
with {kw}`ARCHIVE`, instead of rewriting the new version of the coordinate
file. It has no effect on `dynamic`.
```

```{keyword} NO-MINIMIZE-XYZ
:type: flag
:default: off
:avail: no-minimize-xyz
Does not write the minimized coordinates to a new version of the coordinate
file. The intermediate coordinates are still written there with
{kw}`WRITEOUT`, or to numbered files with {kw}`SAVE-CYCLE`; without either,
`minimize` writes no coordinate file.
```

The optimizer works on the Cartesian coordinates multiplied by 12, and each
iteration does a line search along the L-BFGS direction. It stops on the RMS
gradient given on the command line (`SmallGrad`), on {kw}`FCTMIN`
(`SmallFct`), on {kw}`MAXITER` (`IterLimit`), or after two successive failed
line searches. The keywords below are rarely needed; the two codes share
them and their defaults.

```{keyword} LBFGS-VECTORS
:type: integer
:default: the smaller of 20 and 3 times the number of atoms
:avail: programs
Number of previous steps stored to build the L-BFGS direction. 0 gives the
steepest descent; a negative value or one above the default is reset to the
default, with a message.
```

```{keyword} STEEPEST-DESCENT
:type: flag
:default: off
:avail: programs
Minimizes along the gradient (same as `LBFGS-VECTORS 0`). Of
{kw}`LBFGS-VECTORS` and {kw}`STEEPEST-DESCENT`, the last one in the key file
is used.
```

```{keyword} MAXITER
:type: integer
:default: 1000000
:avail: programs
Maximum number of iterations of `minimize`.
```

```{keyword} FCTMIN
:type: real
:default: -1000000000
:units: kcal/mol
:avail: programs
Stops the minimization when the energy falls to this value or below.
```

```{keyword} STEPMAX
:type: real
:default: 5.0
:avail: programs
Maximum step of the line search, as the length of the displacement of all
the atoms together in the scaled coordinates (12 times the Cartesian ones):
5.0 is about 0.42 Å.
```

```{keyword} STEPMIN
:type: real
:default: 1e-16
:avail: programs
Minimum step of the line search, in the same scaled coordinates as
{kw}`STEPMAX`.
```

```{keyword} CAPPA
:type: real
:default: 0.9
:avail: programs
Accuracy of the line search, between 0 and 1: a step is accepted when the
energy has decreased and the gradient along the search direction has fallen
below this fraction of its initial value. A smaller value gives more exact
line searches, at the cost of more energy evaluations; 0 is read as 0.1.
```

```{keyword} SLOPEMAX
:type: real
:default: 10000
:avail: programs
When the gradient along the search direction grows by more than this factor
over the first step of a line search, the step is divided by 10 and the line
search restarts (`ScaleStep`).
```

```{keyword} ANGMAX
:type: real
:default: 180
:units: degree
:avail: programs
Maximum angle between the search direction and the downhill gradient; a
larger angle skips the line search (`WideAngle`). The default never does.
```

```{keyword} INTMAX
:type: integer
:default: 5
:avail: programs
Maximum number of cubic interpolations in one line search.
```

## `analyze`

Energy analysis of the structure, or of each frame of an archive or `.dcd`
trajectory, with one or more letters:

| Letter | Output |
|---|---|
| `E` | total potential energy and its components |
| `D` | total dipole moment |
| `M` | dipole moments of the molecules |

```sh
mpirun -np 16 analyze water.xyz E
```

## `bar`

Free energy differences by the Bennett acceptance ratio, in two stages.

1. `bar 1` computes, for the frames of two trajectories, their energies with
   both Hamiltonians, and writes them in a `.bar` file. It takes, for each
   state, its coordinates (and trajectory), key file and temperature. The
   trajectory of a state is `statea.arc` (run `dynamic` with {kw}`ARCHIVE`)
   or `statea.dcd` (with {kw}`DCDIO`):

   ```sh
   mpirun -np 16 bar 1 statea.xyz -k statea.key 300 stateb.xyz -k stateb.key 300
   ```

   The key file of a state is the first `-k` after its coordinates; without
   one, the last `-k` before them (so a single `-k` after the first state
   applies to both); without any, the key file of the same name.
2. `bar 2` computes the free energy difference from the `.bar` file,
   optionally followed by the first frame, last frame and step of each
   trajectory (otherwise asked):

   ```sh
   mpirun -np 1 bar 2 statea.bar
   ```

## `pimd`

Path integral molecular dynamics, for the nuclear quantum effects. The
arguments are those of `dynamic`, for a periodic system and with the
ensembles `2` (NVT) and `4` (NPT) only (otherwise the run stops). It uses the BAOAB integrators and, for NPT, the Langevin barostat;
the number of beads and the quantum methods are set in the key file
(methods, Quantum-HP).

## `testgrad`

{avail}`prog-testgrad`

Checks the gradient of each energy term, analytically and by finite
differences:

| Argument | Meaning |
|---|---|
| `Y`/`N` | compute the analytical gradient |
| `Y`/`N` | compute the numerical gradient |
| step | finite difference step, in Å (only with the numerical gradient; $\le 0$ gives $10^{-5}$) |
| `Y`/`N` | print the breakdown by term (only for more than 100 atoms; otherwise always printed) |

```sh
mpirun -np 4 testgrad water.xyz Y Y 0.0001 Y
```

## GPU only

{avail}`prog-gpu-only`

The GPU code has three more programs:

- `pibar`: Bennett acceptance ratio for path integral simulations, in the
  two stages of `bar`. `pibar 1` takes the same arguments as `bar 1`
  (coordinates, key file and temperature of each state, with the same `-k`
  rule). `pibar 2` takes

  ```sh
  pibar 2 file.bar [Y|N] [startA stopA stepA] [startB stopB stepB]
  ```

  where `Y` or `N` says whether to use the contraction file `file.bar.ctr`
  (asked when the answer is missing and that file exists). This slot is
  always reserved, so the frames of the trajectories are the arguments 4 to
  6 and 7 to 9 (counting the `2`), one later than for `bar 2`.
- `radial`: radial distribution function between two atom names or type
  numbers over the frames of an archive or `.dcd` trajectory. Its arguments
  are the first frame, last frame and step, the two names or types, the
  maximum distance in Å (non periodic systems only, 10 by default), the bin
  width in Å (0.01 by default) and `Y` to include the intramolecular pairs
  (`N` by default).
- `analyze_beads`: energy analysis (`E` only) of the bead trajectories
  `water_beads001.arc`, `water_beads002.arc`, ... (or `.dcd` with
  {kw}`DCDIO`), written by `pimd` with {kw}`ARCHIVE` (or {kw}`DCDIO`); its arguments
  are the analysis letter and the temperature of the trajectory in K.
