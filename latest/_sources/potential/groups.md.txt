---
owner: Louis Lagardère
status: reviewed
---

# Groups of atoms

{avail}`groups`

Atoms can be gathered into groups, numbered from 1; the atoms in no group
form group 0. Each pair of groups $(g, h)$ has a weight $w_{gh}$, 1 by
default, which multiplies the interactions between an atom of $g$ and an atom
of $h$ (and $w_{gg}$ those within $g$). Groups serve to compute the
interactions between parts of a system, to switch some of them off, and as a
building block of other features: restraints between centres of mass
({kw}`RESTRAIN-GROUPS`), the region of Deep-HP embedding (group 1,
{doc}`deephp`) and QM/MM.

```{keyword} GROUP
:type: group number, then atoms and ranges
:default: none
:avail: groups
Puts atoms into a group: `GROUP 1 -1 24 30` puts atoms 1 to 24 and 30 in
group 1 (a negative number followed by a positive one is a range). A line
holds at most 20 numbers; several lines add up.
```

```{keyword} GROUP-MOLECULE
:type: flag
:default: off
:avail: groups
Makes each molecule a group, and keeps only the intermolecular interactions
(as {kw}`GROUP-INTER`).
```

## Weights

```{keyword} GROUP-SELECT
:type: group, group [, weight]
:default: weight 1.0
:avail: groups
Sets the weight $w_{gh}$ of the interactions between two groups (or within
one, with the same group twice).
```

```{keyword} GROUP-INTRA
:type: flag
:default: off
:avail: groups
Keeps only the interactions within each group: $w_{gg} = 1$, $w_{gh} = 0$.
```

```{keyword} GROUP-INTER
:type: flag
:default: off
:avail: groups
Keeps only the interactions between different groups: $w_{gg} = 0$,
$w_{gh} = 1$.
```

The interactions with an empty group get the weight 0.

## Which terms are scaled

- **Pairwise terms** (van der Waals, repulsion, dispersion, charge
  transfer) are multiplied by the weight of the groups of the two atoms.
  Dispersion computed by PME ({kw}`DEWALD`) is scaled as the charges below,
  in its real space sum only.
- **Charges and permanent multipoles**: $s_{ij}$ is replaced by
  $w_{gh}\, s_{ij}$ in the real space correction of {eq}`ewald-real`. This
  scales the whole interaction of the pairs closer than {kw}`EWALD-CUTOFF`;
  the pairs beyond are not scaled. The GPU code does the same, but adds by
  default the recombination below to the multipoles (see the warning).
- **Bonded terms** are multiplied by the weight when their atoms belong to at
  most two groups, and left unscaled otherwise.
- **Polarization** is many-body: it cannot be split into pairs. With two
  groups $A$ and $B$, its energy is recombined from the polarization energies
  of $A$ alone, $B$ alone and $A + B$:

  $$
  E = w_{AB}\, E(A + B) + (w_{AA} - w_{AB})\, E(A) + (w_{BB} - w_{AB})\, E(B)
  $$ (groups-polar)

  where $E(A)$ and $E(B)$ are the polarization energies of the isolated
  groups in the gas phase (no periodic images, no Ewald summation, no
  cutoff: their cost grows as the square of the size of the group) and
  $E(A + B)$ the periodic PME energy of the whole system. The term of a group
  whose weight $w_{gg}$ equals $w_{AB}$ is not computed: give the large group
  (the solvent) $w_{gg} = w_{AB}$. The recombination requires at most two
  groups (or, with atoms in no group, these atoms interacting with the same
  weight as between groups 1 and 2); the run stops otherwise, unless all the
  weights are 1. The isolated groups are solved with PCG or Jacobi/DIIS
  ({kw}`POLAR-ALG` 1 or 2): with the TCG solver, scaled weights stop the run.

{avail}`groups-gpu-switch`

The GPU code applies the recombination {eq}`groups-polar` to the
polarization and, on top of the pair weights, to the permanent multipoles.
Its two sets are group 1 and all the other atoms (group 0 and the groups
from 2 on), which must all have the same weight among themselves and the
same weight with group 1; the run stops otherwise. Define only group 1 and
leave the rest of the system in group 0: groups 1 and 2 covering the whole
system, as on the CPU, stop the run. Each recombination can be turned off:

```{keyword} NO-GROUP-POLAR
:type: flag
:default: off
:avail: groups-gpu-switch
Turns off the recombination of the polarization (GPU code): the
polarization is then not scaled by the group weights at all.
```

```{keyword} NO-GROUP-MPOLE
:type: flag
:default: off
:avail: groups-gpu-switch
Turns off the recombination of the permanent multipoles (GPU code), which
keep the pair weights of the real space, as on the CPU.
```

:::{warning}
On the GPU, the multipole energy is wrong with group weights other than 1
unless {kw}`NO-GROUP-MPOLE` is set: the recombination is added to energies
already scaled pair by pair, with isolated group energies that are not
those of the groups. And a weight of 0 between groups 0 and 1 (for instance
with {kw}`GROUP-INTRA`) skips the periodic multipole and polarization terms:
what remains are the gas-phase energies of the two isolated sets, or
nothing for a term whose recombination is turned off with
{kw}`NO-GROUP-MPOLE` or {kw}`NO-GROUP-POLAR`.
:::

:::{dropdown} Implementation
- CPU: `cluster.f90` (keywords, weights `wgrp`), `groups.f90` (weight of a
  set of atoms), `switch_group.f90`, `epolar1_group.f90`,
  `epolar3_group.f90`, `newinduce_group.f90` (polarization of the groups).
- GPU: the same, with `empole1_group.f90` and `empole3_group.f90` for the
  multipoles.
:::
