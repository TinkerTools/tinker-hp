---
owner: Louis Lagardère
status: reviewed
---

# Enhanced sampling

Tinker-HP couples to the two main libraries of collective variables and
biases, Colvars and PLUMED, and has its own steered molecular dynamics and
(on GPUs) accelerated molecular dynamics. With the multiple time step
integrators, Colvars, PLUMED and the steered MD bias act at the outer time
step.

## Colvars

{avail}`colvars`

Colvars {cite:p}`Fiorin2013` defines collective variables and applies biases
to them (umbrella sampling, metadynamics, ABF, OPES, ...). It is used when the
program is built with Colvars (`--enable-colvars` on the CPU,
`TINKERHP_ENABLE_COLVARS` on the GPU) and a Colvars input file with the same name as
the coordinates is present (`system.colvars` next to `system.xyz`). Its input
is described in the
[Colvars reference manual for Tinker-HP](https://colvars.github.io/master/html-tinkerhp/)
(also as a [PDF](https://colvars.github.io/master/colvars-refman-tinkerhp.pdf)),
which covers the variables, biases and options available with Tinker-HP. The alchemical
coupling of {doc}`free-energy` is the Colvars variable `alchLambda`.

Colvars cannot be combined with the Monte Carlo barostat, whose trial
energy does not include the bias: the run stops.

Colvars writes its state to `system.colvars.state` (`system_repsNNN` with
{kw}`REPLICAS`), and a run restarts from that file when it is present. Colvars
is evaluated once on the starting coordinates before the first step, without
applying its forces, so the restarted run continues the values and step count
of the state file, with `dynamic` and `pimd` alike.

Atom groups spanning several molecules are kept whole across the periodic
boundaries as described in {ref}`wrapping`.

```{citing} colvars
```

## PLUMED

{avail}`plumed`

PLUMED {cite:p}`Tribello2014` is used when the program is built with it
(`--enable-plumed`, `TINKERHP_ENABLE_PLUMED`) and the key file has a {kw}`PLUMED`
line. Tinker-HP gives PLUMED its units (kJ/mol, nm, ps) and its MPI
communicator. With {kw}`REPLICAS`, the replicas are PLUMED's multiple walkers
(`@replicas:`), and the log of replica $i$ is `log.i`. PLUMED cannot be used
with path integrals (`pimd`), nor with the Monte Carlo barostat. The groups
of PLUMED that span several molecules need {kw}`WRAP-TOGETHER`
({ref}`wrapping`).

```{keyword} PLUMED
:type: input file, log file
:default: none
:avail: plumed
Runs PLUMED with the given input file, writing its log to the second file.
```

```{citing} plumed
```

## Steered molecular dynamics

{avail}`smd`

Steered MD {cite:p}`Celerse2019` pulls the centre of mass $\mathbf{R}$ of a
group of atoms ({kw}`SMDATOMS`) along a direction $\mathbf{d}$
({kw}`SMDDIR`), from its initial position $\mathbf{R}_0$. With
$\Delta = \mathbf{d} \cdot (\mathbf{R} - \mathbf{R}_0)$ the displacement
along the direction:

- at constant velocity ({kw}`CVSMD`), a spring moving at the velocity $v$
  pulls it:
  $E = \tfrac12 k\,(v t - \Delta)^2$, plus, with a transverse spring
  {kw}`SMDK2`, $\tfrac12 k_2 \left(|\mathbf{R} - \mathbf{R}_0|^2 - \Delta^2\right)$;
- at constant force ({kw}`CFSMD`): $E = -F\, \Delta$, with $\mathbf{R}_0 = 0$
  (the code does not compute the initial centre of mass, which only shifts
  the energy).

The force on the centre of mass is distributed over the atoms in proportion
to their masses. The time, the centre of mass position and, with
{kw}`CVSMD`, the force on it are written to `SMD_output.dat` every
{kw}`SMDOUTPUTFREQ` steps.

```{keyword} CVSMD
:type: flag
:default: off
:avail: smd
Constant velocity steered MD.
```

```{keyword} CFSMD
:type: flag
:default: off
:avail: smd
Constant force steered MD.
```

```{keyword} SMDATOMS
:type: number of atoms, then atoms or a range
:default: none
:avail: smd
Atoms whose centre of mass is pulled: the number $N$ of atoms, then the $N$
atoms (`SMDATOMS 3 10 11 12`) or a range as `-first last`
(`SMDATOMS 100 -1 100`).
```

```{keyword} SMDDIR
:type: three reals
:default: none
:avail: smd
Pulling direction (normalized by the code).
```

```{keyword} SMDK
:type: real
:default: none (required, > 0)
:units: kcal/(mol Å²)
:avail: smd
Spring constant $k$ of constant velocity SMD.
```

```{keyword} SMDK2
:type: real
:default: 0.0 (off)
:units: kcal/(mol Å²)
:avail: smd
Transverse spring constant $k_2$.
```

```{keyword} SMDVEL
:type: real
:default: 0.0
:units: Å/ps
:avail: smd
Pulling velocity $v$, to be set positive: a negative value stops the run; 0
only gives a warning (the spring does not move, which with {kw}`SMDK2` is a
restraint of the centre of mass).
```

```{keyword} SMDFOR
:type: real
:default: none (required, > 0)
:units: kcal/(mol Å)
:avail: smd
Pulling force $F$ of constant force SMD.
```

```{keyword} SMDDT
:type: real
:default: 0.001
:units: ps
:avail: smd
Time by which the spring advances at each evaluation of the bias: it must
equal the time step (the outer one with the RESPA integrators, whose inner
steps do not compute the bias).
```

```{keyword} MANUALCOM
:type: three reals
:default: computed
:units: Å
:avail: smd
Initial centre of mass $\mathbf{R}_0$, instead of the one computed from the
coordinates. Read only for constant velocity SMD.
```

```{keyword} SMDFOL
:type: flag
:default: off
:avail: smd
Writes the position and the SMD force of each SMD atom to its own file
`SMD<atom>.dat`, with {kw}`CVSMD` on the CPU only (the GPU reads the
keyword but writes no file).
```

```{keyword} SMDOUTPUTFREQ
:type: integer
:default: 1
:avail: smd
Number of steps between two writes of `SMD_output.dat`.
```

```{keyword} RESTART-SMD
:type: real
:default: 0.0
:units: ps
:avail: smd
Time already elapsed, to continue a constant velocity SMD from a restart.
```

```{citing} smd
```

## Accelerated MD (GPU)

{avail}`amd`

Accelerated MD {cite:p}`Hamelberg2004` adds a boost $\Delta V$ to the
potential $V$ when it is below a threshold $E$, which lowers the barriers
while keeping the shape of the landscape:

$$
\Delta V = \frac{(E - V)^2}{\alpha + E - V} \quad (V < E),
$$ (amd)

applied to the dihedral energy ({kw}`AMDDIHEDRAL`; torsions, pi-torsions,
stretch-torsions and torsion-torsions), to the total potential energy
({kw}`AMDENERGY`), or to both ({kw}`AMDDUAL`). The boost is applied by the
`VERLET`, `BAOAB`, `RESPA`, `RESPA1` and `BAOABRESPA1` integrators, by the
multiple time step ones at each inner step; there the total energy boost
stops the run, so only the dihedral and water boosts are possible. `BEEMAN`
and `BAOABRESPA` apply no boost. Since the boost depends on the energies, they
are computed at every step while a boost is on, not only at the printed steps.
Gaussian accelerated MD
{cite:p}`Miao2015` ({kw}`GAMD`) uses instead the harmonic boost

$$
\Delta V = \tfrac12 k\,(E - V)^2 \quad (V < E),
$$ (gamd)

whose parameters $E$ and $k$ are set automatically from the statistics of $V$
during a conventional MD stage and an equilibration stage, so that the
standard deviation of $\Delta V$ stays below $\sigma_0$; the boost then has a
nearly Gaussian distribution, which makes its reweighting accurate.

```{keyword} AMDDIHEDRAL
:type: flag
:default: off
:avail: amd
Boost on the dihedral energy, with threshold {kw}`AMDDIHE` and
$\alpha$ = {kw}`AMDDIHALPHA`.
```

```{keyword} AMDENERGY
:type: flag
:default: off
:avail: amd
Boost on the total potential energy, with threshold {kw}`AMDEPE` and
$\alpha$ = {kw}`AMDEPALPHA`.
```

```{keyword} AMDDUAL
:type: flag
:default: off
:avail: amd
Both boosts: the dihedral boost acts on the dihedral energy
$V_{\mathrm{dih}}$, the total energy boost on the rest of the potential,
$V - V_{\mathrm{dih}}$ (with {kw}`GAMD`, its threshold and statistics too).
```

```{keyword} AMDDIHE
:type: real
:default: 0.0
:units: kcal/mol
:avail: amd
Threshold $E$ of the dihedral boost.
```

```{keyword} AMDDIHALPHA
:type: real
:default: 1.0
:units: kcal/mol
:avail: amd
$\alpha$ of the dihedral boost.
```

```{keyword} AMDEPE
:type: real
:default: 0.0
:units: kcal/mol
:avail: amd
Threshold $E$ of the total energy boost.
```

```{keyword} AMDEPALPHA
:type: real
:default: 1.0
:units: kcal/mol
:avail: amd
$\alpha$ of the total energy boost.
```

```{keyword} AMDOUTPUTFREQ
:type: integer
:default: 1
:avail: amd
Number of steps between two writes of `aMD_output.dat` and, with GaMD, of
the restart file `GaMD_restart.dat`. With GaMD it is also the interval at
which $V$ is sampled for its average and standard deviation ($V_{\min}$ and
$V_{\max}$ are updated at every step).
```

```{keyword} AMDDT
:type: real
:default: 0.001
:units: ps
:avail: amd
Time step used for the time written in `aMD_output.dat` and in the GaMD
restart file. Set it to the time step of the run, the outer one with the
multiple time step integrators: the code then computes the number of inner
steps from it and {kw}`DINTER` (with {kw}`DSHORT` for `RESPA1` and
`BAOABRESPA1`), divides the time step by it, and multiplies
{kw}`AMDOUTPUTFREQ` and the `GAMD-*STEPS` by it, so that they count outer
steps.
```

```{keyword} GAMD
:type: flag
:default: off
:avail: amd
Gaussian accelerated MD, applied to the energies chosen by
{kw}`AMDDIHEDRAL`, {kw}`AMDENERGY`, {kw}`AMDDUAL` or {kw}`AMDWATER1`, one of
which is required: `GAMD` alone applies no boost.
```

The four `GAMD-*STEPS` keywords are the numbers of steps of four
successive stages, which the code adds up: with the defaults, the
conventional MD stage ends at step 1200000, the boost is applied from then
on, with its parameters updated from step 1400000 to step 2400000, and the
production follows. The step count continues from the GaMD restart file.

```{keyword} GAMD-CMDPREPSTEPS
:type: integer
:default: 200000
:avail: amd
Length of the preparation of the conventional MD stage, after which the
statistics of $V$ are collected.
```

```{keyword} GAMD-CMDSTEPS
:type: integer
:default: 1000000
:avail: amd
Length of the conventional MD stage that collects the statistics, at
whose end $E$ and $k$ are first computed.
```

```{keyword} GAMD-EQPREPSTEPS
:type: integer
:default: 200000
:avail: amd
Length of the preparation of the equilibration stage, during which the
boost is applied with fixed parameters.
```

```{keyword} GAMD-EQSTEPS
:type: integer
:default: 1000000
:avail: amd
Length of the equilibration stage, during which the statistics are
collected and $E$ and $k$ updated at every step; the production follows.
```

```{keyword} GAMD-SIGMA0P
:type: real
:default: 6.0
:units: kcal/mol
:avail: amd
Upper limit $\sigma_0$ of the standard deviation of the total energy boost.
```

```{keyword} GAMD-SIGMA0D
:type: real
:default: 6.0
:units: kcal/mol
:avail: amd
Same for the dihedral boost.
```

```{keyword} GAMDIE
:type: 1 or 2
:default: 1
:avail: amd
Choice of the threshold $E$ {cite:p}`Miao2015`: 1, $E = V_{\max}$; 2,
$E = V_{\min} + (V_{\max} - V_{\min})/k_0$ when
$k_0 = (1 - \sigma_0/\sigma_V)(V_{\max} - V_{\min})/(V_{\mathrm{avg}} - V_{\min})$
lies in $(0, 1]$, and the threshold of 1 otherwise.
```

```{keyword} GAMD-RESTART
:type: flag
:default: off
:avail: amd
Restarts GaMD with the statistics and parameters of a previous run, read from
the file given by {kw}`GAMD-RESTARTFILE`. Without that keyword no file is
read and the statistics start from zero.
```

```{keyword} GAMD-RESTARTFILE
:type: file name
:default: none
:avail: amd
Restart file read with {kw}`GAMD-RESTART`, usually the `GaMD_restart.dat`
written by the previous run. It is read at startup, before the new run
overwrites `GaMD_restart.dat`. It holds one block per boost in use, in the
order dihedral, total potential energy, water, so the run that reads it must
use the same boosts.
```

### Water boost

With {kw}`GAMD`, {kw}`AMDWATER1` adds a third, separate boost on the bonded
energy of the water: the bond, angle, stretch-bend and angle-angle terms
that involve an atom of the first type of {kw}`AMDWATTYPES`. Its parameters
are set as for the other GaMD boosts, with $\sigma_0$ = {kw}`GAMD-SIGMA0W1`,
and its boost forces act on the atoms of both types. Without `GAMD` it
applies no boost. Its statistics are saved in the GaMD restart file with
those of the other boosts.

```{keyword} AMDWATER1
:type: flag
:default: off
:avail: amd
GaMD boost on the bonded energy of the water.
```

```{keyword} AMDWATTYPES
:type: 2 integers
:default: 349 350
:avail: amd
Atom types of the water oxygen and hydrogen.
```

```{keyword} GAMD-SIGMA0W1
:type: real
:default: none (required)
:units: kcal/mol
:avail: amd
Upper limit $\sigma_0$ of the standard deviation of the water boost. It has
no default: without it the water boost is zero.
```

```{keyword} AMDWATATOMS
:type: integers
:default: none
:avail: amd
Number of water atoms, optionally followed by their range as `-first last`
(`AMDWATATOMS 3000 -1001 4000`). It only sets the number of waters printed in
the summary: the boosted atoms are chosen by {kw}`AMDWATTYPES`.
```

```{citing} amd
```

:::{dropdown} Implementation
- CPU: `MOD_colvars.f90` and `colvarproxy_tinkerhp.cpp` (Colvars), the
  PLUMED initialization in `mdinit.f90`, `ksmd.f90` and `esmd1.f90` (SMD).
- GPU: the same interfaces, `ksmd.f90`, `esmd1.f90`, `kamd.f90`,
  `eamd1.f90` (aMD, GaMD).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
