---
owner: Olivier Adjoua
status: reviewed
---

# Input and output files

{avail}`io`

A Tinker-HP run reads three files, which follow the Tinker formats: the
coordinates (`.xyz`), the key file (`.key`) with the settings, and the
parameter file (`.prm`) of the force field. A molecular dynamics run also
reads and writes a restart file (`.dyn`).

## Coordinates: `.xyz`

The first line gives the number of atoms (and optionally a title); the
second line can give the periodic cell (three lengths and three angles).
Then each atom has a line with its number, name, Cartesian coordinates in Å,
atom type in the parameter file, and the numbers of the atoms bonded to it:

```text
     6  two water molecules
     1  O      8.679662    7.087692   -0.696862    101     2     3
     2  H      7.809455    6.755792   -0.382259     88     1
     3  H      8.722232    6.814243   -1.617561     88     1
     4  O     -0.117313    8.244447    6.837616    101     5     6
     5  H      0.216892    7.895445    6.050027     88     4
     6  H      0.444268    7.826013    7.530196     88     4
```

The connectivity defines the bonded terms and the bonded neighbours whose
non-bonded interactions are scaled.

## Settings: `.key`

The key file holds one keyword per line, with its values; the case does not
matter and lines starting with `#` are comments. A keyword given on several
lines takes the value of the last one, except the keywords that add to a
list (atoms, parameters). Every keyword of this manual
is listed in the {doc}`../reference/keywords`. A program uses the key file
given with `-k file.key` on the command line, or else the one with the same
name as the coordinates (`water.key` for `water.xyz`), or else `tinker.key`
in the directory of the coordinates.

```text
parameters   amoebabio18
a-axis       18.643
ewald
vdw-cutoff   9.0
integrator   respa
thermostat   bussi
```

```{keyword} PARAMETERS
:type: file name
:default: the coordinate file name with `.prm`
:avail: io
Parameter file of the force field (the `.prm` extension can be omitted).
When the environment variable `TINKER_PARAMS` is set, a relative name is
looked for in that directory: the CPU code first tries the name as given,
the GPU code looks only there. An absolute name is used as it is. The force fields distributed with
Tinker-HP are in `params/` (see its `0README`).
```

```{keyword} A-AXIS
:type: real
:default: none (no periodic cell)
:units: Å
:avail: io
Length $a$ of the periodic cell. `X-AXIS` is a synonym.
```

```{keyword} B-AXIS
:type: real
:default: A-AXIS
:units: Å
:avail: io
Length $b$ of the periodic cell. `Y-AXIS` is a synonym.
```

```{keyword} C-AXIS
:type: real
:default: A-AXIS
:units: Å
:avail: io
Length $c$ of the periodic cell. `Z-AXIS` is a synonym.
```

```{keyword} ALPHA
:type: real
:default: 90.0
:units: degree
:avail: io
Angle between $b$ and $c$.
```

```{keyword} BETA
:type: real
:default: 90.0
:units: degree
:avail: io
Angle between $a$ and $c$.
```

```{keyword} GAMMA
:type: real
:default: 90.0
:units: degree
:avail: io
Angle between $a$ and $b$.
```

Orthogonal, monoclinic and triclinic cells are supported. The truncated
octahedron ({kw}`OCTAHEDRON`) stops the CPU code; the GPU code supports it
with a single MPI process. The cell is kept in
Tinker's orientation: $a$ along $x$, $b$ in the $xy$ plane.

```{keyword} OCTAHEDRON
:type: flag
:default: off
:avail: octahedron
Truncated octahedron cell, of edge {kw}`A-AXIS`.
```

```{keyword} VERBOSE
:type: flag
:default: off
:avail: io
Prints more information during the run, including detailed timings of
molecular dynamics.
```

```{keyword} ECHO
:type: text
:default: none
:avail: io
Copies the rest of the line to the output when the key file or the parameter
file is read, for instance to label a run.
```

## Parameters: `.prm`

The parameter file gives the force field: its functional forms and their
global settings (the same keywords as in a key file, such as
{kw}`VDWTYPE` or {kw}`RADIUSRULE`), followed by the parameter lines of each
term ({kw}`VDW`, {kw}`MULTIPOLE`, {kw}`POLARIZE`, {kw}`BOND`, ...), which
are described with the terms in {doc}`../potential/index`. Any parameter
line can also be given in the key file, where it replaces the one of the
parameter file.

```{keyword} FORCEFIELD
:type: name
:default: none
:avail: io
Name of the force field, given at the top of the parameter file. Only
`MMFF94` changes the calculation: it switches on the parameter assignment of
MMFF94 ({ref}`mmff94`); any other name is a label.
```

```{keyword} ATOM
:type: parameter line: type, class, symbol, description, atomic number, mass, valence
:default: none
:avail: io
Defines an atom type: its class (the index of the parameters given per class,
such as {kw}`BOND`; 0 gives the type number), the name written for its atoms
in the output coordinates, a quoted description, the atomic number, the mass
in atomic mass units and the number of bonded neighbours. In the key file, a
negative type $-i$ sets these values for atom $i$ only.
```

```{keyword} BIOTYPE
:type: parameter line: biotype, atom name, residue, type
:default: none
:avail: io
Atom type of an atom of a biopolymer residue, used by the Tinker tools that
build the coordinates of proteins and nucleic acids. Tinker-HP reads these
lines but does not use them.
```

## Output and restart files

During molecular dynamics, the coordinates are written every dump interval
(see {doc}`programs`), as Tinker does: one file per frame (`water.001`,
`water.002`, ...) by default, appended to a single archive with
{kw}`ARCHIVE`, or to a binary CHARMM `.dcd` trajectory with {kw}`DCDIO`.
{kw}`ARCHIVE` or {kw}`DCDIO` is what you normally want for production:
`bar` reads the trajectory from `water.arc` or `water.dcd`, not from the
numbered files. The restart file `water.dyn` (positions, velocities and accelerations) is
written at each dump; when it exists at the start of a run, the run
continues from it.

```{keyword} ARCHIVE
:type: flag
:default: off
:avail: io
Appends the frames to the archive file `.arc` instead of writing one file per
frame.
```

```{keyword} DCDIO
:type: flag
:default: off
:avail: io
Writes the trajectory in the binary CHARMM `.dcd` format; `analyze` and
`bar` then read the frames from the `.dcd` file. The CPU code also accepts
the Tinker 8 spelling `DCD-ARCHIVE`.
```

```{keyword} SAVE-VELOCITY
:type: flag
:default: off
:avail: io
Writes the velocities at each dump, in `water.vel` with {kw}`ARCHIVE`, or
else in one file per frame (`water.001v`, ...).
```

```{keyword} SAVE-FORCE
:type: flag
:default: off
:avail: io
Writes the forces at each dump, in `water.frc` with {kw}`ARCHIVE`, or
else in one file per frame (`water.001f`, ...). The CPU code ignores it with
the multiple time step integrators (`RESPA`, `RESPA1`, `BAOABRESPA`,
`BAOABRESPA1`).
```

```{keyword} SAVE-INDUCED
:type: flag
:default: off
:avail: io
Writes the induced dipoles at each dump, in `water.uind` with {kw}`ARCHIVE`,
or else in one file per frame (`water.001u`, ...).
```

```{keyword} DUMPDYN
:type: real
:default: the dump interval
:units: ps
:avail: dumpdyn
Interval between two writes of the restart file `.dyn`, rounded to a
multiple of the dump interval given on the command line of `dynamic` (at
least one dump). Without it the restart file is written at each dump. The
CPU code does not read it and writes the restart file at each dump.
```

A file that already exists is not overwritten: a new one is written with
the next version number (`water.xyz_2`, `water.xyz_3`, ...).

```{keyword} NOVERSION
:type: flag
:default: off
:avail: noversion
Turns off the version numbers of the CPU code, which by default reads the
latest version of the coordinate and restart files (`water.xyz_3` when it
exists) and writes a new file under the next one. With {kw}`NOVERSION` the
files are read and written under their plain name; a file to be created
that already exists (such as `water.xyz` for `minimize`) is still not
overwritten: its name is taken from the next command line argument, or
asked. The GPU code ignores it and prints a notice: its output files are
always versioned.
```

```{keyword} OVERWRITE
:type: flag
:default: off
:avail: io
Read for compatibility with Tinker; it has no effect in either code.
```

```{keyword} PRINTOUT
:type: integer
:default: dynamics 100 (GPU mixed precision 1000, or 5000 below 10 000 atoms or with partial charges below 50 000 atoms); `minimize` 1
:avail: io
Printing interval, in steps of dynamics or iterations of `minimize`. In
dynamics, the averages and fluctuations of the energies, temperature,
pressure and density are printed every {kw}`PRINTOUT` steps, over these
steps; with {kw}`VERBOSE`, the energies of the steps are printed as well.
The GPU code prints the averages, followed by the speed of the run (ns/day),
only with {kw}`VERBOSE`. In mixed precision it computes the energies every
{kw}`PRINTOUT`/100 steps only, prints them at those steps and averages over
them. The GPU code reads `PRINTOUT 1` as 100 in dynamics.
```

```{keyword} DIGITS
:type: integer
:default: 4
:avail: io
Number of decimals of the printed energies (`analyze`, `minimize`,
`testgrad`): 4, 6 from `DIGITS 6`, 8 from `DIGITS 8`. It also sets the
decimals of the written coordinates (`.xyz`, `.arc`): 6 up to `DIGITS 6`, 8
up to `DIGITS 8`, 10 beyond. Development builds of the GPU code default to
8.
```

(wrapping)=
## Periodic wrapping

In a periodic cell, the molecules that leave the cell are translated back
into it, whole: the center of mass of each molecule is wrapped, so that a
molecule is never split. The dynamics, Colvars and PLUMED continue from these
wrapped coordinates. An atom group that spans several molecules and is used
through its center or a fit to a reference must have its molecules wrapped
together, otherwise its center jumps by a fraction of the cell when one of
them is wrapped.

The molecules are wrapped one by one, except those joined into a block,
which are translated together from the center of mass of the block. Colvars
joins automatically the molecules of each atom group used through its
center, its dipole, an orientation or a fit (`distance`, `angle`,
`dihedral`, `rmsd`, `gyration`, `orientation`, path variables, an explicit
`centerToReference` or `rotateToReference`, ...), and the output names each
group whose molecules are joined. The groups of pairwise components
(`coordNum`, `hBond`, `distancePairs`, ...) keep their molecules wrapped one
by one. {kw}`WRAP-TOGETHER` joins the other groups: those of a `coordNum`
reduced to its centers (`group1CenterOnly`, `group2CenterOnly`), of
components nested in `linearCombination`, `customColvar` or
`neuralNetwork`, and the groups of PLUMED (whose actions also rebuild their
groups across the boundaries, see `WHOLEMOLECULES`).

```{keyword} WRAP-TOGETHER
:type: list of atoms
:default: none
:avail: wrap-together
Wraps the molecules of these atoms as one block. The atoms follow the Tinker
list convention (a negative number followed by a positive one is a range), up
to 40 numbers per line. Lines that share a molecule are merged into one
block. An empty list, a value that is not an integer or an atom out of range
stops the run.
```

```{keyword} PBCUNWRAP
:type: flag
:default: off
:avail: io
Writes unwrapped coordinates: each atom is translated back by the lattice
vectors of all the wrappings it underwent. By default the coordinates are
written wrapped. The GPU code stops when an atom has been wrapped more than
126 times along one axis (continue from the last restart file).
```

## Active atoms

{avail}`active-atoms`

By default every atom moves. {kw}`ACTIVE`, {kw}`INACTIVE` and {kw}`SPHERE`
freeze part of the system: the inactive atoms keep their initial positions,
in molecular dynamics (no velocity, not counted in the degrees of freedom,
and the motion of the center of mass is then not removed) and in
`minimize`. The atoms are selected once, from the initial coordinates. The
lists follow the Tinker list convention (a negative number followed by a
positive one is a range, `-10 25` for the atoms 10 to 25), and several lines
add to the same list.

```{keyword} SPHERE
:type: x, y, z, radius; or atom, radius
:default: none
:units: Å
:avail: active-atoms
Makes active only the atoms within the radius of a point, given by its
coordinates or by an atom number. Several lines add their spheres.
```

```{keyword} INACTIVE
:type: list of atoms
:default: none
:avail: active-atoms
Makes these atoms inactive; with {kw}`SPHERE`, removes them from the
spheres.
```

```{keyword} ACTIVE
:type: list of atoms
:default: all the atoms
:avail: active-atoms
Makes active only these atoms. It overrides {kw}`INACTIVE` and
{kw}`SPHERE`.
```

The energy terms skip the interactions in which all the atoms are inactive,
since they are constant: on the CPU, the bonded terms and the real space
pairs of the non-bonded terms; the reciprocal space of PME and the
polarization still include every atom. The GPU code skips only the bonded
terms, and the pairs of the HIPPO repulsion and dispersion; its other
non-bonded terms compute every pair, which changes the energy by a constant
but not the forces on the active atoms. `pimd` with inactive atoms stops.
