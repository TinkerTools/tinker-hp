---
owner: Olivier Adjoua
status: reviewed
---

# Thermostats and barostats

The ensemble is chosen on the command line of `dynamic` (NVE, NVT or NPT,
{doc}`../getting-started/programs`), the methods that control the
temperature and the pressure in the key file. Each run checks that its
integrator, thermostat and barostat work together and stops otherwise,
instead of sampling another ensemble silently.

## Thermostats

{avail}`thermostats`

The Langevin integrators (`BAOAB`, `BAOABRESPA`, `BAOABRESPA1`) are their own
thermostat, set by {kw}`FRICTION`, and require the NVT or NPT ensemble. With
them, {kw}`THERMOSTAT` only selects the quantum thermal baths (`QTB`,
`ADQTB`, which need these integrators) or, on the GPU, the Nosé-Hoover-Langevin
variants `NOSE_LGV` and `NOSE_MLGV` (below); any other value gives Langevin
dynamics with {kw}`FRICTION`. The other integrators use {kw}`THERMOSTAT`:

- `BUSSI` (default): stochastic velocity rescaling {cite:p}`Bussi2007`. At
  each step the kinetic energy $K$ is rescaled to a value drawn so that it
  relaxes to its target $\bar{K} = \tfrac12 N_f k_B T_0$ with the time
  constant $\tau_T$ while sampling the canonical distribution:

  $$
  \mathrm{d}K = (\bar{K} - K)\,\frac{\mathrm{d}t}{\tau_T}
  + 2 \sqrt{\frac{K \bar{K}}{N_f}}\, \frac{\mathrm{d}W}{\sqrt{\tau_T}}
  $$ (bussi)

  with $N_f$ the number of degrees of freedom and $W$ a Wiener process.
  $N_f$ is $3N$ minus the constraints, minus the 3 degrees of freedom of the
  centre of mass (6 without periodic boundaries) when its motion is removed
  ({kw}`REMOVE-INERTIA`, which is ignored with the Andersen thermostat, the
  quantum thermal baths, inactive atoms and, on the GPU, steered MD, aMD and
  the Langevin integrators: with the latter the GPU keeps $3N$ while the CPU removes the motion of
  the centre of mass and subtracts 3 or 6). Both codes also subtract them
  when the thermostat keeps the total momentum (Bussi, Berendsen), since the
  motion of the centre of mass is then not thermalized.
- `BERENDSEN`: weak coupling {cite:p}`Berendsen1984`, the velocities scaled
  by $\lambda = \sqrt{1 + (\Delta t/\tau_T)(T_0/T - 1)}$. It does not
  sample the canonical ensemble.
- `ANDERSEN` {avail}`andersen`: stochastic collisions {cite:p}`Andersen1980`, the velocities
  being redrawn from the Maxwell-Boltzmann distribution: at each step, the
  velocity of each atom is redrawn with probability
  $p = 1000\, \Delta t\, \nu / N^{2/3}$, with $\Delta t$ in ps, $\nu$ =
  {kw}`COLLISION` and $N$ the number of active atoms (of molecules, below).
  It replaces `BEEMAN` by `VERLET`, and cannot be combined
  with constraints. With molecular Monte Carlo volume moves
  ({kw}`VOLUME-SCALE`), the collisions redraw the velocities of whole
  molecules.
- `NONE`: no thermostat.

The quantum thermostats `QTB` and `ADQTB` are described with Quantum-HP.

On the GPU, the noise of the Langevin integrators and the initial velocities
are drawn for all the atoms from a random stream shared by the processes, so
that with a given {kw}`RANDOMSEED` they do not depend on the number of
processes.

```{keyword} RANDOMSEED
:type: integer
:default: from the clock
:avail: randomseed
Seed of the random numbers of the run (initial velocities, stochastic
thermostats and Langevin noise, Monte Carlo moves). Values below 1 are taken
as 1, and each MPI process adds its rank so that the processes draw
different numbers. Without it, the seed is computed from the date and time to
the second, so two runs started in the same second get the same numbers; each
process then adds its rank (CPU) or 11 times its rank (GPU). On the GPU, the
same per-process seed also seeds the cuRAND generator of the device, and the
stream shared by the processes starts from the value given (or from the clock
seed of process 0), without the rank.
```

```{keyword} THERMOSTAT
:type: BUSSI, BERENDSEN, ANDERSEN, NONE, QTB, ADQTB, NOSE_LGV or NOSE_MLGV
:default: BUSSI
:avail: thermostats
Thermostat of the non-Langevin integrators. With the Langevin integrators,
only `QTB`, `ADQTB` and, on the GPU, `NOSE_LGV` and `NOSE_MLGV` have an
effect. The keyword without a name stops the run, and so does, in an NVT or
NPT run with a non-Langevin integrator, a name it cannot apply.
```

```{keyword} TAU-TEMPERATURE
:type: real
:default: 0.2
:units: ps
:avail: thermostats
Coupling time $\tau_T$ of the Bussi and Berendsen thermostats.
```

```{keyword} COLLISION
:type: real
:default: 0.1
:units: fs⁻¹ (see text)
:avail: andersen
Collision frequency $\nu$ of the Andersen thermostat, scaled by $N^{-2/3}$
to give the probability of a collision per atom (or molecule) and step.
```

```{keyword} FRICTION
:type: real
:default: 1.0
:units: ps⁻¹
:avail: thermostats
Friction $\gamma$ of the Langevin integrators, {eq}`baoab-o`.
```

### Nosé-Hoover-Langevin thermostats

{avail}`nose-langevin`

On the GPU, `NOSE_LGV` and `NOSE_MLGV` replace the Langevin step (O) of the
BAOAB integrators by a Nosé-Hoover thermostat whose variable is itself
coupled to a Langevin bath. With `NOSE_LGV`, one global variable $\xi$ (in
ps⁻¹) scales all the velocities by $e^{-\xi \Delta t/2}$ before and after
its own O step, and is driven by the kinetic energy:

$$
\dot{\xi} = \frac{1}{Q}\Bigl(\sum_i m_i v_i^2 - 3 N k_B T\Bigr)
- \gamma\, \xi + \sqrt{\frac{2 \gamma k_B T}{Q}}\, \eta(t)
$$ (nose-lgv)

with $Q$ = {kw}`MASS_NOSE_LGV`, $\gamma$ = {kw}`FRICTION` and $\eta$ a white
noise. `NOSE_MLGV` (massive) uses one such variable per degree of freedom,
driven by $m_i v_{i\alpha}^2 - k_B T$.

```{keyword} MASS_NOSE_LGV
:type: real
:default: 20.0
:units: amu Å²
:avail: nose-langevin
Mass $Q$ of the variables of the Nosé-Hoover-Langevin thermostats,
{eq}`nose-lgv`.
```

## Barostats

{avail}`barostats`

{kw}`BAROSTAT` chooses the method that keeps the pressure at its target
$P_0$ in the NPT ensemble:

- `BERENDSEN`: weak coupling {cite:p}`Berendsen1984`. The
  coordinates and the cell are scaled at each step by
  $\mu = \bigl[1 + (\kappa \Delta t / \tau_P)(P - P_0)\bigr]^{1/3}$, with
  $\kappa$ the compressibility ({kw}`COMPRESS`). It does not sample the
  isothermal-isobaric ensemble.
- `BUSSI` (default): stochastic cell rescaling {cite:p}`Bernetti2020`
  {avail}`barostat-bussi`, the Berendsen update plus a noise with which it
  samples the isothermal-isobaric ensemble, the velocities being scaled by
  the inverse of the cell deformation ({cite:t}`DelTatto2022` for the
  anisotropic cell).
  {kw}`COMPRESS` only sets its relaxation time, not the volume fluctuations.
- `MONTECARLO`: at each step, with probability 1/{kw}`VOLUME-TRIAL`, an
  isotropic volume change $V \to V'$ uniform within $\pm$ {kw}`VOLUME-MOVE`
  is tried and accepted with probability

  $$
  \min\Bigl\{1,\ \exp\bigl[-\beta(\Delta U + P_0\, \Delta V)
  + N \ln(V'/V)\bigr]\Bigr\}
  $$ (barostat-mc)

  with $N$ the number of active atoms (of molecules with {kw}`VOLUME-SCALE`
  `MOLECULAR`); the $N \ln(V'/V)$ term is the Jacobian of the scaled
  coordinates. The velocities are scaled by the inverse of the length
  scaling. By default the atoms are scaled individually, so it cannot be
  combined with
  constraints; with {kw}`VOLUME-SCALE` `MOLECULAR`, the centres of mass of
  the molecules are scaled instead, which keeps the constraints.
  It is the barostat imposed by the TCG polarization solver, and it cannot be
  used with Colvars or PLUMED, whose bias the trial energy does not include.
- `LANGEVIN`: Langevin piston, an extended dynamics of the volume with a mass
  ({kw}`MASSPISTON`) and a friction ({kw}`FRICTIONPISTON`), only with the
  `BAOAB` and `BAOABRESPA` integrators. The initial piston velocities are
  drawn from their equilibrium distribution. Its state is saved in the
  restart file (in the same format by both codes), so that a restart with
  the same {kw}`PRESSURE` mode continues the piston dynamics.

```{keyword} BAROSTAT
:type: BERENDSEN, BUSSI, MONTECARLO, LANGEVIN or NONE
:default: BUSSI
:avail: barostats
Barostat of the NPT ensemble. Any other name stops an NPT run; the keyword
without a name stops any run.
```

```{keyword} TAU-PRESSURE
:type: real
:default: 2.0
:units: ps
:avail: barostats
Coupling time $\tau_P$ of the Berendsen and Bussi barostats.
```

```{keyword} COMPRESS
:type: real
:default: 4.6e-5
:units: atm⁻¹
:avail: barostats
Isothermal compressibility $\kappa$ (the default is that of water).
```

```{keyword} VOLUME-TRIAL
:type: integer
:default: 20
:avail: barostats
Average number of steps between two Monte Carlo volume moves.
```

```{keyword} VOLUME-MOVE
:type: real
:default: 100.0
:units: Å³
:avail: barostats
Maximum volume change of a Monte Carlo move.
```

```{keyword} VOLUME-SCALE
:type: ATOMIC or MOLECULAR
:default: ATOMIC
:avail: volume-scale
Scaling of a Monte Carlo volume move: the atoms individually, or the centres
of mass of the molecules (the ideal gas term then counts the molecules).
```

```{keyword} MASSPISTON
:type: real
:default: 1e5
:units: amu Å²
:avail: barostats
Mass of the Langevin piston.
```

```{keyword} FRICTIONPISTON
:type: real
:default: 20.0
:units: ps⁻¹
:avail: barostats
Friction of the Langevin piston.
```

### Anisotropic cells

{avail}`pressure-modes`

{kw}`PRESSURE` chooses how the cell deforms with the Berendsen, Bussi and
Langevin barostats (the Monte Carlo barostat is isotropic only):

- `ISOTROPIC` (default): one scaling of the cell, from the pressure;
- `SEMIISO`: one scaling of $x$ and $y$ together, driven by the average of
  the $xx$ and $yy$ stresses, and one of $z$, driven by the $zz$ stress
  (membranes, interfaces normal to $z$);
- `ANISO`: the deformation follows the whole stress tensor: the three
  lengths, and the angles the cell type allows (none in an orthogonal cell,
  $\beta$ in a monoclinic one, all three in a triclinic one).

The cell keeps Tinker's orientation ($a$ along $x$, $b$ in the $xy$ plane).
`SEMIISO` and `ANISO` stop the run in a truncated octahedron
({kw}`OCTAHEDRON`), whose lengths must stay equal.

```{keyword} PRESSURE
:type: ISOTROPIC, SEMIISO or ANISO
:default: ISOTROPIC
:avail: pressure-modes
Deformation of the cell under pressure control. The older keywords
`ANISO-PRESSURE` and `FREEZE-A-AXIS` (`B`, `C`) stop the run.
```

### Pressure output

The pressure is computed from the virial of the forces. The CPU code always
computes the virial and prints the pressure of a periodic system. The GPU
code computes it only when the barostat needs it (Berendsen, Bussi and
Langevin piston); otherwise, in NVE, NVT or with the Monte Carlo barostat, it
neither computes nor prints the pressure unless {kw}`VIRIALTERM` is given.

```{keyword} VIRIALTERM
:type: flag
:default: off (on with the Berendsen, Bussi and Langevin piston barostats)
:avail: virialterm
Computes the virial at each step, so that the GPU code prints the pressure
in any ensemble, at the cost of the virial computation. The CPU code does
not read it.
```

```{keyword} VIRNUM
:type: flag
:default: off
:avail: virnum
Meant to compute $\partial U/\partial V$ by finite differences of the
energy (two isotropic volume changes of $10^{-6} V$) instead of from the
virial. It has no effect, and both codes print a notice saying so: the
finite difference routine is not called during `dynamic`, and the pressure
comes from the virial.
The GPU `testgrad` program always compares the virial with this finite
difference.
```

```{keyword} KIN_PRES_AVG
:type: flag
:default: off
:avail: kin-pres-avg
Meant to use the kinetic energy of the target temperature,
$N_f k_B T_0 / 2$, instead of the instantaneous one in the pressure. Read by
the CPU code only, where it has no effect (the code that would use it is
commented out) and prints a notice; the GPU code does not read it.
```

:::{dropdown} Implementation
- CPU: `mdinit.f90` (keywords, defaults, compatibility checks), `temper.f90`
  (thermostats), `pressure.f90` (stress, Berendsen, Bussi and Monte Carlo
  barostats, cell deformation `deform_box`, Langevin piston forces and
  propagators), the piston steps in the BAOAB integrators.
- GPU: `mdinit.f90`, `temper.f90`, `pressure.f90` (the same routines),
  `baoab_util.f90` (piston steps), `sm_restart.f90` (piston state).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
