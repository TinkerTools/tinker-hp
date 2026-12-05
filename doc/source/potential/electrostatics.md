---
owner: Louis Lagardère
status: reviewed
---

# Fixed charges and permanent multipoles

The permanent electrostatics of a force field is described either by point
charges (AMBER, CHARMM, OPLS) or by atomic multipoles up to quadrupoles
(AMOEBA). The induced dipoles of polarizable force fields are described
with the polarization. Both are always computed by Ewald summation
({doc}`ewald`).

## Energy

The electrostatic energy is a sum over pairs of atoms (including their
periodic images):

$$
E_{\mathrm{ele}} = f \sum_{i<j} s_{ij}\; \hat{M}_i \hat{M}_j \,\frac{1}{r_{ij}},
\qquad
f = \frac{\kw{ELECTRIC}}{\kw{DIELECTRIC}}
$$ (ele-energy)

where $s_{ij}$ is the scale factor of bonded neighbours and $\hat{M}_i$ the
multipole operator of atom $i$:

$$
\hat{M}_i = q_i + \boldsymbol{\mu}_i \cdot \nabla_i
+ \frac13\, \boldsymbol{\Theta}_i : \nabla_i \nabla_i
$$ (mpole-operator)

with $\nabla_i$ the derivative with respect to $\mathbf{r}_i$ and
$\boldsymbol{\Theta}_i$ the traceless quadrupole, defined for a set of
charges $e_a$ at $\mathbf{x}_a$ as
$\boldsymbol{\Theta} = \tfrac12 \sum_a e_a (3\,\mathbf{x}_a \mathbf{x}_a - x_a^2 \mathbf{I})$.
For point charges $\hat{M}_i = q_i$ and the pair energy is
$f s_{ij} q_i q_j / r_{ij}$. Equation {eq}`ele-energy` is the Cartesian form
$\mathbf{M}_i^{\top} \mathbf{T}_{ij} \mathbf{M}_j$ of {cite:t}`Ren2003`.

```{keyword} ELECTRIC
:type: real
:default: 332.063714
:units: kcal Å/(mol e²)
:avail: charge
Conversion factor of $q_i q_j / r_{ij}$ to kcal/mol, numerator of $f$ in
{eq}`ele-energy`. Used by every electrostatic term.
```

```{keyword} DIELECTRIC
:type: real
:default: 1.0
:avail: charge
Relative permittivity, denominator of $f$ in {eq}`ele-energy`. Used by every
electrostatic term.
```

## Point charges

{avail}`charge`

```{keyword} CHARGE
:type: parameter line: atom type, charge
:default: none
:units: e
:avail: charge
Partial charge $q_i$ of an atom type.
```

```{keyword} CHARGETERM
:type: none, NONE or ONLY
:default: on
:avail: charge
Without a value, turns the point charge term on. `NONE` turns it off,
`ONLY` turns off every other term.
```

Bonded neighbours have their interaction scaled by $s_{ij}$ (a value above 1
is read as its inverse):

```{keyword} CHG-12-SCALE
:type: real
:default: 0.0
:avail: charge
Scale factor $s_{ij}$ of 1-2 pairs.
```

```{keyword} CHG-13-SCALE
:type: real
:default: 0.0
:avail: charge
Scale factor $s_{ij}$ of 1-3 pairs.
```

```{keyword} CHG-14-SCALE
:type: real
:default: 1.0
:avail: charge
Scale factor $s_{ij}$ of 1-4 pairs. AMBER force fields set it to $1/1.2$.
```

```{keyword} CHG-BUFFER
:type: real
:default: 0.0
:units: Å
:avail: charge
Buffer $b$ added to the distance of the point charges (MMFF94 uses 0.05):
the real space Ewald pair energy becomes
$f q_i q_j [\operatorname{erfc}(\alpha r) + s_{ij} - 1]/(r + b)$, with $r$
in the error function; the reciprocal space is not buffered.
```

```{keyword} CHG-15-SCALE
:type: real
:default: 1.0
:avail: charge
Scale factor $s_{ij}$ of 1-5 pairs.
```

## Atomic multipoles

{avail}`mpole`

Each atom carries a charge, a dipole and a quadrupole, given in a local
frame defined by neighbouring atoms, so that they follow the rotations of
the molecule. At each step they are rotated into the global frame.

```{keyword} MULTIPOLE
:type: parameter lines: atom type, z, x [, y] axis types, then the multipoles
:default: none
:units: e, e bohr, e bohr²
:avail: mpole
Permanent multipoles of an atom type in its local frame, over five lines:

- atom type, the types of the axis atoms (signed, see the table below) and
  the charge $q$;
- the dipole $\mu_x, \mu_y, \mu_z$;
- the quadrupole $\Theta_{xx}$; $\Theta_{yx}, \Theta_{yy}$;
  $\Theta_{zx}, \Theta_{zy}, \Theta_{zz}$.

The dipole and quadrupole are in atomic units and converted to e Å and e Å²
on input.
```

```{keyword} MPOLETERM
:type: none, NONE or ONLY
:default: on
:avail: mpole
Without a value, turns the permanent multipole term on. `NONE` turns it off,
`ONLY` turns off every other term. `MULTIPOLETERM` is a synonym.
```

### Local frames

Let $\hat{\mathbf{u}}_z$, $\hat{\mathbf{u}}_x$ and $\hat{\mathbf{u}}_y$ be the
unit vectors from atom $i$ to its z, x and y axis atoms. The frame type
follows from the signs of the axis types of the {kw}`MULTIPOLE` line:

| Frame | Axis types | $\hat{\mathbf{z}}$ along | $\hat{\mathbf{x}}$ from |
|---|---|---|---|
| None | z = 0 | (global frame) | |
| Z-Only | x = 0 | $\hat{\mathbf{u}}_z$ | global $x$ axis (or $y$ when nearly parallel to $\hat{\mathbf{z}}$) |
| Z-then-X | z, x > 0 | $\hat{\mathbf{u}}_z$ | $\hat{\mathbf{u}}_x$ |
| Bisector | z or x < 0 | $\hat{\mathbf{u}}_z + \hat{\mathbf{u}}_x$ | $\hat{\mathbf{u}}_x$ |
| Z-Bisect | x, y < 0 | $\hat{\mathbf{u}}_z$ | $\hat{\mathbf{u}}_x + \hat{\mathbf{u}}_y$ |
| 3-Fold | z, x, y < 0 | $\hat{\mathbf{u}}_z + \hat{\mathbf{u}}_x + \hat{\mathbf{u}}_y$ | $\hat{\mathbf{u}}_x$ |

$\hat{\mathbf{x}}$ is the component of the given vector orthogonal to
$\hat{\mathbf{z}}$, normalized, and $\hat{\mathbf{y}} = \hat{\mathbf{z}}
\times \hat{\mathbf{x}}$.

A Z-then-X frame with a y axis atom describes a chiral centre: the sign of
the y type selects the enantiomer, and when the actual geometry has the
other handedness the components that change sign under reflection through
the xz plane ($\mu_y$, $\Theta_{xy}$, $\Theta_{yz}$) are inverted.

### Scaling of bonded neighbours

```{keyword} MPOLE-12-SCALE
:type: real
:default: 0.0
:avail: mpole
Scale factor $s_{ij}$ of the multipole interaction of 1-2 pairs.
```

```{keyword} MPOLE-13-SCALE
:type: real
:default: 0.0
:avail: mpole
Scale factor $s_{ij}$ of 1-3 pairs.
```

```{keyword} MPOLE-14-SCALE
:type: real
:default: 1.0
:avail: mpole
Scale factor $s_{ij}$ of 1-4 pairs.
```

```{keyword} MPOLE-15-SCALE
:type: real
:default: 1.0
:avail: mpole
Scale factor $s_{ij}$ of 1-5 pairs.
```

```{citing} mpole
```

:::{dropdown} Implementation
- CPU: `kcharge.f90` and `kmpole.f90` (parameters, frame types, unit
  conversion), `chkpole.f90` (chirality), `rotpole.f90` (rotation to the
  global frame), `echarge.f90` and `empole.f90` (energy and gradient),
  `prmkey.f90` and `initprm.f90` (keywords and defaults).
- GPU: `kcharge.f90`, `kmpole.f90`, `chkpole.gpu.f90`, `rotpole.gpu.f90`;
  `echarge1.gpu.f90`, `echargecu.tpl.f90` (CUDA) and `echarge3.gpu.f90`;
  `empole1.gpu.f90`, `empolecu.tpl.f90` (CUDA) and `empole3.gpu.f90`.
- The quadrupoles are stored divided by 3, which absorbs the factor
  $\tfrac13$ of {eq}`mpole-operator`.
- In the real space Ewald sum, scaled pairs get the term
  $(s_{ij} - 1)/r$ added to the Ewald kernel ({eq}`ewald-real`).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
