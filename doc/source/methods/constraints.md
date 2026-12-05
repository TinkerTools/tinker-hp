---
owner: Olivier Adjoua
status: reviewed
---

# Constraints and restraints

Constraints fix internal coordinates exactly, removing degrees of freedom;
restraints add an energy term that holds coordinates near target values.

## Constraints (RATTLE)

{avail}`rattle`

Distances between atoms are held fixed by the RATTLE algorithm
{cite:p}`Andersen1983`, which corrects the positions and the velocities
after each update so that every constrained distance $d_{ij}$ keeps its value
and its time derivative stays zero, to the tolerance {kw}`RATTLE-EPS`. Angles
are constrained through the distance between their end atoms. The target
values are the ideal bond lengths and angles of the force field
({kw}`BOND`, {kw}`ANGLE`), or the distance given by {kw}`RATTLE-DISTANCE`.

Constraints work with every integrator; each removes one degree of freedom
from the temperature. They cannot be combined with the Andersen thermostat
or the atomic Monte Carlo barostat, which move atoms individually (the
molecular Monte Carlo moves of {kw}`VOLUME-SCALE` keep them), nor with path
integrals or the quantum thermostats, and a constraint cannot link two
molecules. The GPU code applies them on a single process only and stops
with several MPI processes.

```{keyword} RATTLE
:type: none, BONDS, ANGLES, WATER, DIATOMIC or TRIATOMIC
:default: none
:avail: rattle
Constraints: without a value (or with any value not listed), the bonds to
hydrogen; `BONDS` all the bonds; `ANGLES` all the bonds and the independent
angles ($2n - 3$ per centre with $n$ neighbours, leaving out the angles
redundant in small rings); `WATER` the water molecules (rigid water);
`DIATOMIC` the bond of every diatomic molecule; `TRIATOMIC` the bonds and the
angle of every triatomic molecule.
```

```{keyword} RATTLE-DISTANCE
:type: two atoms and a distance
:default: none
:units: Å
:avail: rattle
Constrains the distance between two atoms to the given value; without a
value, to their ideal bond length if they are bonded, otherwise to their
initial distance.
```

```{keyword} RATTLE-EPS
:type: real
:default: 1e-6
:units: Å²
:avail: rattle
Convergence tolerance of RATTLE: on $|d_0^2 - d^2|$ for the positions, with
$d_0$ the target distance, and `RATTLE-EPS`/$\Delta t$ for the velocities.
The iterations (over-relaxation factor 1.25) stop the run when the
constraints are not met after 500 of them (`RATTLE -- Warning, Distance
Constraints not Satisfied`, or `Velocity Constraints` for the velocities).
```

Tinker's `RATTLE-PLANE`, `RATTLE-LINE` and `RATTLE-ORIGIN` (atoms held in a
plane, on a line or at the origin) are not implemented: the CPU code ignores
them, and the GPU code stops on them.

```{citing} rattle
```

## Geometric restraints

{avail}`restraints`

The restraints are flat-bottomed harmonic terms,

$$
E = k\, \Delta^2
$$ (restraint)

with $\Delta$ the distance of the restrained coordinate to its allowed
interval $[x_{\min}, x_{\max}]$ (zero inside). Each keyword takes an optional
force constant $k$ and an optional interval; without an interval the target
is the current geometry at the start of the run. Angles and torsions are given
in degrees and restrained in radians.

With several processes, a restraint whose atoms are farther apart than the
halo of the spatial decomposition stops the run; {kw}`DD-CUTOFF` must then be
raised to its extent. The group restraints are computed from centres of mass summed over
the processes, whatever their distance.

```{keyword} RESTRAIN-POSITION
:type: atom [x y z [k [radius]]]  |  -first last [k [radius]]  |  atom X|Y|Z value [k [range]]
:default: k = 100
:units: Å, kcal/(mol Å²)
:avail: restraints
Restrains atoms to positions (their initial ones by default), with no energy
within `radius`. A negative first atom restrains the range of atoms from
`first` to `last` to their initial positions. The third form restrains one
Cartesian coordinate of an atom.
```

```{keyword} RESTRAIN-DISTANCE
:type: "atom, atom [, k [, min [, max]]]"
:default: k = 100
:units: kcal/(mol Å²), Å
:avail: restraints
Distance restraint between two atoms.
```

```{keyword} RESTRAIN-ANGLE
:type: "three atoms [, k [, min [, max]]]"
:default: k = 10
:units: kcal/(mol rad²), degree
:avail: restraints
Angle restraint.
```

```{keyword} RESTRAIN-TORSION
:type: "four atoms [, k [, min [, max]]]"
:default: k = 1
:units: kcal/(mol rad²), degree
:avail: restraints
Dihedral angle restraint.
```

```{keyword} RESTRAIN-GROUPS
:type: "group, group [, k [, min [, max]]]"
:default: k = 100
:units: kcal/(mol Å²), Å
:avail: restraints
Restraint on the distance between the centres of mass of two groups of
atoms (defined with {kw}`GROUP`).
```

```{keyword} RESTRAIN-BACKBONE
:type: "[k]"
:default: k = 100
:units: kcal/(mol Å²)
:avail: restraints
Restrains the CA atoms of a protein to their initial positions.
```

```{keyword} RESTRAIN-PLANE
:type: "X|Y|Z, atom, value [, k [, width]]"
:default: k = 100
:units: Å, kcal/(mol Å²)
:avail: restraints
Restrains one coordinate of an atom to a plane, with no energy within
`width`.
```

```{keyword} RESTRAINTERM
:type: none, NONE or ONLY
:default: on
:avail: restraints
Without a value, turns the restraints on. `NONE` turns them off, `ONLY`
turns off every other term.
```

Three more restraints, inherited from Tinker, are used in specific setups.

```{keyword} ENFORCE-CHIRALITY
:type: flag
:default: off
:units: Å³, kcal/(mol Å⁶)
:avail: restraints
Keeps the chirality of the starting structure. For every atom with four
neighbours $a, b, c, d$, the signed volume
$V = \mathbf{r}_{ad} \cdot (\mathbf{r}_{bd} \times \mathbf{r}_{cd})$
($\mathbf{r}_{ad} = \mathbf{r}_a - \mathbf{r}_d$) gets a restraint
{eq}`restraint` with $k = 10$ and the interval $[V_0/2,\, 2V_0]$, $V_0$
being its initial value. Centres where a terminal neighbour has the atom
type of another neighbour (CH₂, CH₃ groups) are skipped, and a centre found
nearly flat ($|V_0| \le 0.1\,|x_{ad}\, x_{bd}\, x_{cd}|$) gets the interval
$[-2|V_0|,\, 2|V_0|]$, which allows both signs.
```

```{keyword} BASIN
:type: depth width
:default: off
:units: kcal/mol, Å⁻²
:avail: restraints
Shallow Gaussian well between every pair of atoms,
$E = |D| \left(1 - e^{-w r^2}\right)$, with $D$ the depth (its sign is
ignored), $w$ the width and $r$ the minimum image distance of the pair;
it draws all the atoms together. A depth or width of zero, or a missing one, leaves it off. It loops over all
the pairs ($N^2$ cost); with several processes, a pair is seen only within
the halo of the spatial decomposition.
```

```{keyword} WALL
:type: real
:default: off
:units: Å
:avail: restraints
Spherical droplet boundary of radius $R$ centred on the origin of the
coordinates: each atom at distance $r_i$ from the origin gets
$E = 2048/\rho^{12} - 64/\rho^{6}$, with $\rho = R + 2.5 - r_i$ (Å,
kcal/mol), a well of $-0.5$ kcal/mol at $r_i = R + 0.5$ followed by a
steep wall. A value of zero or below leaves it off.
```

The GPU code can also write the restrained distances along the dynamics for
umbrella sampling analysis.

```{keyword} U-SAMPLING
:type: flag
:default: off
:avail: restraints-us
Writes, every 0.5 ps of `dynamic`, the distance and the energy of each
{kw}`RESTRAIN-DISTANCE` to `<name>.usd` and of each {kw}`RESTRAIN-GROUPS`
to `<name>.US`, `<name>` being the coordinate file argument as typed on the
command line. Each line holds the time (ps), the distance (Å), the restraint
energy (kcal/mol) and, when there are several restraints of the kind, their
number. The lines are written at each save of the trajectory. The time step
and the save interval are read from the command line arguments of
`dynamic`; with a save interval below 0.5 ps, or with several processes, it
prints a warning and turns itself off. The other programs print a notice
that it has no effect.
```

:::{dropdown} Implementation
- CPU: `shakeup.f90` (constraint setup and their distribution over the
  processes, by clusters of coupled constraints), `rattle.f90`; `kgeom.f90`
  and `egeom.f90` (restraints).
- GPU: `shakeup.f90`, `rattle.f90`, `kgeom.f90`, `egeom1.gpu.f90`;
  `MOD_USampling.f90` and `mdsave.f90` (U-SAMPLING output).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
