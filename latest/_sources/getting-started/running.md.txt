---
owner: Olivier Adjoua
status: reviewed
---

# Running

Every program is an MPI program, started with `mpirun` (or the launcher of
the machine, such as `srun`). It takes the coordinate file first, then the
optional key file with `-k`, then its own arguments ({doc}`programs`):

```sh
mpirun -np 16 dynamic water.xyz -k water.key 10000 2.0 10 2 300
```

(10 000 steps of 2 fs in the NVT ensemble at 300 K, for a periodic system.)

The arguments of `dynamic`, `minimize`, `analyze`, `pimd` and `testgrad` are
not asked interactively: when one is missing, the program prints what it
expects and stops. `bar` and the GPU programs `pibar`, `radial` and
`analyze_beads` still ask for the missing ones.

## Parallel runs

{avail}`pme-procs`

Tinker-HP distributes the atoms among the MPI processes by a spatial
decomposition of the periodic cell into domains, one per process; each
process computes the interactions of its atoms and exchanges the positions
and forces of the atoms near its boundaries with its neighbours. The
reciprocal space of PME is distributed separately, as 2D pencils of the FFT
grid.

On CPUs, one MPI process runs per core. On GPUs, one MPI process runs per
GPU, and the MPI library must be CUDA-aware for multi-GPU runs.

The reciprocal space scales less well than the real space, because of the
global communications of the FFTs. With many processes, part of them can be
dedicated to it with {kw}`PME-PROCS`; about a quarter of the processes is a
good start, to be tuned with the timings that {kw}`VERBOSE` prints.

```{keyword} PME-PROCS
:type: integer
:default: none (all processes do both)
:avail: pme-procs
Number of MPI processes dedicated to the reciprocal space of PME; the others
compute the real space terms. The value must be positive and smaller than
the number of processes (0, or no process left for the real space, stops
both codes). Charge flux ({doc}`../potential/amoebaplus`) cannot use it: the run
stops.
```

The domain of a process receives the positions of the atoms of the
neighbouring domains within a communication distance, which by default
follows from the non-bonded cutoffs: the largest list cutoff (van der Waals,
multipoles, repulsion, charge transfer, each plus {kw}`LIST-BUFFER`) with a
margin of a few Å, and on the GPU the cutoff of the machine learning
potential. {kw}`DD-CUTOFF` enlarges it for the terms that couple atoms
farther apart.

```{keyword} DD-CUTOFF
:type: real
:default: 0.0 (the distance set by the cutoffs)
:units: Å
:avail: dd-cutoff
Minimum communication distance of the spatial decomposition: the larger of
this value and the one set by the cutoffs is used, so it can only enlarge
it. Set it to the extent of the geometric restraints
({doc}`../methods/constraints`) whose atoms are farther apart than the
cutoffs: such a restraint stops the run, which asks for this keyword. A
larger value brings more neighbouring processes into the exchanges, and thus
more communication.
```

By default the cell is cut into $N_x \times N_y \times N_z$ domains from the
prime factors of the number of real space processes (all of them, or those
not given to {kw}`PME-PROCS`), the most cuts going to the longest edge; the
GPU code cuts along $z$ only with two processes. The FFTs of PME use a 2D
grid of $p_\mathrm{row} \times p_\mathrm{col}$ processes (2DECOMP&FFT). On
the CPU this grid is chosen by default so that $p_\mathrm{col}$ fits the
number of processes per node; on the GPU it is chosen by the library, which
times the possible grids.

```{keyword} DECOMP3D
:type: three integers
:default: chosen from the number of processes and the cell
:avail: decomp
Numbers of domains $N_x$, $N_y$, $N_z$ along the three axes. Their product
must equal the number of real space processes; otherwise a message is
printed and the default decomposition is used.
```

```{keyword} DECOMP1D
:type: flag
:default: off
:avail: decomp1d
Cuts the cell into slabs along $z$ only, one per real space process. It is
ignored with a single real space process. The first of {kw}`DECOMP3D` (when
valid) and {kw}`DECOMP1D` in the key file is used.
```

```{keyword} DECOMPFFT-GRID
:type: two integers
:default: chosen by the code (CPU) or the library (GPU)
:avail: decomp
Numbers of processes $p_\mathrm{row}$ and $p_\mathrm{col}$ of the 2D grid of
the FFTs; their product must equal the number of processes of the
reciprocal space (all of them, or the {kw}`PME-PROCS` ones).
```

```{keyword} DECOMPFFT-OPTIM
:type: flag
:default: off (CPU), the behaviour of the GPU code
:avail: decomp
Lets 2DECOMP&FFT choose the 2D grid of the FFTs, by timing the possible
grids at the start of the run. Of {kw}`DECOMPFFT-GRID` and
{kw}`DECOMPFFT-OPTIM`, the last one in the key file is used.
```

## GPU kernels

{avail}`run-mode`

The GPU code has two sets of kernels for the main terms: OpenACC kernels
(`LEGACY`) and CUDA kernels (`ADAPTED`), faster in mixed precision and on
large systems. It chooses them from the precision, the GPU and the size of
the system; {kw}`RUN-MODE` imposes one.

```{keyword} RUN-MODE
:type: LEGACY or ADAPTED
:default: ADAPTED in mixed precision; in double precision, ADAPTED above 10 000 atoms on GPUs with fast double precision (V100, A100), LEGACY otherwise
:avail: run-mode
Set of GPU kernels: `ADAPTED` uses CUDA kernels for the reciprocal space and
other terms, `LEGACY` the OpenACC kernels, which support every
{kw}`PME-ORDER`. The HIPPO and AMOEBA+ terms always run in `ADAPTED` mode,
unless the key file sets `LEGACY`.
```
