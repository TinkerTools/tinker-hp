---
owner: Olivier Adjoua
status: reviewed
---

# Integrators and multiple time steps

{avail}`integrators`

The `dynamic` program integrates the equations of motion with the integrator
chosen by {kw}`INTEGRATOR`. The time step is given on its command line
({doc}`../getting-started/programs`); with the multiple time step integrators
it is the outer step, the forces that change fast being integrated with
shorter inner steps.

```{keyword} INTEGRATOR
:type: VERLET, BEEMAN, BAOAB, RESPA, RESPA1, BAOABRESPA or BAOABRESPA1
:default: VERLET
:avail: integrators
Integrator of `dynamic`. Any other name, or the keyword without a name, stops
the run (`BBK`, the Brünger-Brooks-Karplus Langevin integrator of earlier GPU
versions, was removed).
```

## Single time step integrators

- `VERLET`: velocity Verlet. With a thermostat other than Langevin
  ({doc}`ensembles`), the velocities are rescaled or redrawn after each
  step.
- `BEEMAN`: Beeman's algorithm with the "better Beeman" coefficients of
  Tinker.
- `BAOAB`: Langevin dynamics with the BAOAB splitting
  {cite:p}`Leimkuhler2013`, which samples the configurations with an error
  that is small and largely independent of the friction. One step of length
  $\Delta t$ is a half kick of the velocities (B), a half drift of the
  positions (A), an exact Ornstein-Uhlenbeck step (O), a half drift and a
  half kick:

  $$
  \mathbf{v} \leftarrow e^{-\gamma \Delta t}\, \mathbf{v}
  + \sqrt{\frac{k_B T}{m}\left(1 - e^{-2\gamma \Delta t}\right)}\;
  \mathbf{R}
  $$ (baoab-o)

  with $\gamma$ the friction ({kw}`FRICTION`) and $\mathbf{R}$ standard
  normal random numbers. BAOAB is a thermostat in itself, so it requires the
  NVT or NPT ensemble.

```{keyword} BEEMAN-MIXING
:type: integer
:default: 8
:avail: integrators
Coefficient $k$ of the `BEEMAN` integrator: the velocities are advanced by
$\Delta t\,[(k/2+1)\,\mathbf{a}(t) - \mathbf{a}(t-\Delta t)]/k$ before the
force evaluation and by
$\Delta t\,[(k/2-1)\,\mathbf{a}(t+\Delta t) + \mathbf{a}(t)]/k$ after it.
6 gives Beeman's original coefficients, 8 the "better Beeman" ones.
```

## Multiple time steps

{avail}`respa`

The reversible RESPA scheme {cite:p}`Tuckerman1992` splits the forces into
fast and slow parts and integrates the fast ones with $n$ inner steps of
$\Delta t / n$ between two half kicks of the slow ones:

$$
e^{iL\Delta t} \approx e^{iL_{\mathrm{slow}} \Delta t/2}
\left[e^{iL_{\mathrm{fast}} \Delta t/n}\right]^{n}
e^{iL_{\mathrm{slow}} \Delta t/2}
$$ (respa)

- `RESPA` and `BAOABRESPA` use two levels: the bonded terms are fast, all the
  non-bonded terms slow. The inner steps are velocity Verlet or BAOAB steps
  (the Langevin thermostat acting in the inner steps).
- `RESPA1` and `BAOABRESPA1` use three levels {cite:p}`Lagardere2019`:
  bonded (fast), short-range non-bonded (intermediate) and long-range
  non-bonded (slow). The short-range part of each pairwise term is its pair
  energy times the switch {eq}`switch-taper` that goes from 1 to 0 between
  $r_s - h$ and $r_s$ (with $r_s$ the short cutoff of the term and $h$ =
  {kw}`SHORT-HEAL`); the long-range part is the rest, with the reciprocal
  space sums. The short-range polarization solves its own induced dipoles,
  with the real space interactions within the short cutoff only.

The number of inner steps per outer step is
$n = \lceil \Delta t / \delta t \rceil$, the smallest integer with
$\Delta t / n \le \delta t$ (2 fs and 0.25 fs give 8 steps), with
$\delta t$ the inner time step ({kw}`DSHORT`); the inner step actually used is
$\Delta t / n$. With RESPA1 there are
$n_1 = \lceil \Delta t / \delta t_{\mathrm{inter}} \rceil$ intermediate
steps per outer step and
$n_2 = \lceil \delta t_{\mathrm{inter}} / \delta t_{\mathrm{short}} \rceil$
short steps per intermediate step, with $\delta t_{\mathrm{inter}}$ =
{kw}`DINTER` and $\delta t_{\mathrm{short}}$ = {kw}`DSHORT`.

Typical settings are a 2 fs outer step with `RESPA` and 0.25 fs inner steps,
or, with `BAOABRESPA1` and {kw}`HEAVY-HYDROGEN`, a 10 fs outer step, a 10/3 fs
intermediate step and a 1 fs short step {cite:p}`Lagardere2019`
(`DINTER 0.0034` and `DSHORT 0.001`). Give a {kw}`DINTER` slightly above
10/3 fs: the code takes $n_1 = 3$ steps of 10/3 fs from it, while a value just
below, such as `0.0033333`, gives four intermediate steps of 2.5 fs. As $n_2$
is computed from {kw}`DINTER`, `DSHORT 0.001` gives four short steps of
5/6 fs per intermediate step.

```{keyword} DSHORT
:type: real
:default: 0.00025 (GPU with RESPA and BAOABRESPA: 0.001)
:units: ps
:avail: respa
Inner (fastest) time step of the RESPA integrators. The GPU code sets a
default of 1 fs for the two-level integrators `RESPA` and `BAOABRESPA`, and
keeps 0.25 fs for `RESPA1` and `BAOABRESPA1`.
```

```{keyword} DINTER
:type: real
:default: 0.002
:units: ps
:avail: respa
Intermediate time step of `RESPA1` and `BAOABRESPA1`.
```

```{keyword} SHORT-HEAL
:type: real
:default: 0.5
:units: Å
:avail: respa
Width $h$ of the switching window between the short- and long-range parts.
```

```{keyword} EWALDSHORT-CUTOFF
:type: real
:default: 5.0
:units: Å
:avail: respa
Short cutoff of the real space electrostatics (charges, multipoles,
polarization); reduced to {kw}`EWALD-CUTOFF` if larger.
```

```{keyword} VDWSHORT-CUTOFF
:type: real
:default: 7.0
:units: Å
:avail: respa
Short cutoff of the van der Waals term.
```

```{keyword} REPULSSHORT-CUTOFF
:type: real
:default: 4.0
:units: Å
:avail: respa
Short cutoff of the Pauli repulsion.
```

```{keyword} DISPSHORT-CUTOFF
:type: real
:default: 7.0
:units: Å
:avail: respa
Short cutoff of the dispersion; with Ewald dispersion,
{kw}`DEWALDSHORT-CUTOFF` is used instead.
```

```{keyword} DEWALDSHORT-CUTOFF
:type: real
:default: 5.0
:units: Å
:avail: respa
Short cutoff of the real space dispersion Ewald sum; reduced to
{kw}`DEWALD-CUTOFF` if larger.
```

```{keyword} CHGTRNSHORT-CUTOFF
:type: real
:default: 4.0
:units: Å
:avail: respa
Short cutoff of the charge transfer.
```

```{keyword} POLAR-ALGSHORT
:type: 1, 2, 3 or 5
:default: POLAR-ALG
:avail: respa
Solver of the short-range induced dipoles of RESPA1 ({kw}`POLAR-ALG`). The
TCG settings have short-range counterparts in the same way: `TCGORDERSHORT`,
`TCGPRECSHORT`, `TCGGUESSSHORT`, `TCGPEEKSHORT` and `TCGOMEGASHORT`.
```

```{citing} respa
```

## Hydrogen mass repartitioning

{avail}`heavy-hydrogen`

The fastest motions are the stretching of bonds to hydrogens. Moving mass from
each heavy atom to its hydrogens slows them down without changing the
equilibrium distribution of the configurations {cite:p}`Feenstra1999`: with
{kw}`HEAVY-HYDROGEN`, each hydrogen gets the mass
$\min\bigl(4,\ M/(n_H + 1)\bigr)$ amu, where $M$ is the total mass of the
heavy atom and its $n_H$ hydrogens, and the heavy atom keeps the rest. An
atom still lighter than 4 amu (the hydrogens of a methyl group, for instance)
is then brought to 4 amu, the difference being taken from the first atom
bonded to it, or else two bonds away, that is heavier than 4 amu plus this
difference.

```{keyword} HEAVY-HYDROGEN
:type: flag
:default: off
:avail: heavy-hydrogen
Repartitions the masses of the hydrogens and of the atoms they are bonded to.
```

## Neighbour lists and centre of mass

```{keyword} NLUPDATE
:type: integer
:default: from LIST-BUFFER and the time step
:avail: integrators
Number of steps between two updates of the neighbour lists. By default
$\lfloor 0.02\, b / \Delta t \rfloor$ in NVT and NPT and
$\lfloor 0.015\, b / \Delta t \rfloor$ in NVE ($\Delta t$ in ps, $b$ =
{kw}`LIST-BUFFER`) (20 for 2 fs steps and a 2 Å buffer). The GPU code
warns when the value given exceeds the computed one.
```

```{keyword} LIST-BUFFER
:type: real
:default: 2.0 (GPU mixed or single precision: 0.7, or 0.4 above 95000 atoms; 1.0 and 0.5 with RESPA1 and BAOABRESPA1)
:units: Å
:avail: integrators
Skin of the neighbour lists: pairs are listed up to the cutoff plus this
buffer, so that the lists stay valid between updates. The GPU code built in
mixed or single precision uses smaller defaults: 0.7 Å, or 0.4 Å above 95000
atoms (1.0 Å and 0.5 Å with `RESPA1` and `BAOABRESPA1`).
```

```{keyword} REMOVE-INERTIA
:type: integer
:default: 0 (never)
:avail: integrators
Number of steps between two removals of the motion of the centre of mass (and
of the rotation for non-periodic systems). Ignored with the Andersen
thermostat, the quantum thermal baths, inactive atoms and, on the GPU, steered
MD, aMD and the Langevin integrators (`BAOAB`, `BAOABRESPA`, `BAOABRESPA1`;
the CPU code applies it there).
```

:::{dropdown} Implementation
- CPU: `mdinit.f90` (keywords, defaults, checks, `respa_ratios`),
  `verlet.f90`, `beeman.f90`, `baoab.f90`, `respa.f90`, `respa1.f90`,
  `baoabrespa.f90`, `baoabrespa1.f90`; the short-range switch
  `switch_respa` in `switch.f90`; the short cutoffs in `cutoffs.f90`; mass
  repartitioning in `katom.f90`.
- GPU: the same integrator files; dispatch in `dynamic.f90`.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
