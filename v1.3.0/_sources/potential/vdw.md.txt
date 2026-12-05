---
owner: Louis Lagardère
status: reviewed
---

# Van der Waals

{avail}`vdw`

The van der Waals term is a sum of pair potentials over the atoms within the
cutoff $r_c$:

$$
E_{\mathrm{vdw}} = \sum_{i<j} s_{ij}\, S(r'_{ij})\, u_{ij}(r'_{ij})
$$ (vdw-total)

where $u_{ij}$ is the buffered 14-7 or the Lennard-Jones potential
({kw}`VDWTYPE`), $S$ the switching function {eq}`switch-taper`, $s_{ij}$ the
scale factor of bonded neighbours and $r'_{ij}$ the distance between the
interaction sites of the two atoms, which differ from the atomic positions
for reduced atoms ({ref}`vdw-reduction`). The alchemical (soft-core) form
used in free energy calculations is described with the free energy methods.

```{keyword} VDWTERM
:type: none, NONE or ONLY
:default: on
:avail: vdw
Without a value, turns the van der Waals term on. `NONE` turns it off,
`ONLY` turns off every other term.
```

```{keyword} NONBONDTERM
:type: NONE or ONLY
:default: on
:avail: nonbondterm
Switch of all the nonbonded terms at once (Tinker 8 keyword): van der Waals,
HIPPO repulsion and dispersion, charges, multipoles, polarization and charge
transfer. `NONE` turns them off, `ONLY` turns off every other term. Without a
value it changes nothing. The valence counterpart is {kw}`VALENCETERM`.
```

```{keyword} VDWTYPE
:type: LENNARD-JONES or BUFFERED-14-7
:default: LENNARD-JONES
:avail: vdw
Functional form of $u_{ij}$. The AMOEBA parameter files set
`BUFFERED-14-7`. Any other form of Tinker (such as the MM3 form of
`mm3.prm`) is not implemented and stops the run.
```

## Buffered 14-7 potential

{avail}`vdw-buffered147`

The buffered 14-7 potential of Halgren {cite:p}`Halgren1992`, used by the
AMOEBA force fields, is

$$
u_{ij}(r) = \varepsilon_{ij}
\left(\frac{1+\delta}{\rho_{ij}+\delta}\right)^{7}
\left(\frac{1+\gamma}{\rho_{ij}^{7}+\gamma} - 2\right),
\qquad \rho_{ij} = \frac{r}{R^0_{ij}}
$$ (vdw-buffered147)

with $R^0_{ij}$ the distance of the minimum, $\varepsilon_{ij}$ the well
depth ({ref}`vdw-combining`), and the buffering constants $\delta$ and
$\gamma$.

```{keyword} DELTA-HALGREN
:type: real
:default: 0.07
:avail: vdw-buffered147
Buffering constant $\delta$ of {eq}`vdw-buffered147`.
```

```{keyword} GAMMA-HALGREN
:type: real
:default: 0.12
:avail: vdw-buffered147
Buffering constant $\gamma$ of {eq}`vdw-buffered147`.
```

```{citing} vdw-buffered147
```

## Lennard-Jones potential

{avail}`vdw-lj`

The Lennard-Jones potential, used by the AMBER, CHARMM and OPLS force fields,
is written with the distance of its minimum $R^0_{ij}$:

$$
u_{ij}(r) = \varepsilon_{ij}\left[\left(\frac{R^0_{ij}}{r}\right)^{12}
- 2\left(\frac{R^0_{ij}}{r}\right)^{6}\right]
$$ (vdw-lj)

that is $4\varepsilon_{ij}[(\sigma_{ij}/r)^{12} - (\sigma_{ij}/r)^6]$ with
$R^0_{ij} = 2^{1/6}\sigma_{ij}$.

(vdw-combining)=
## Parameters and combining rules

The parameter file gives a radius $R_i$ and a well depth $\varepsilon_i$ per
atom class (or per atom type, {kw}`VDWINDEX`). The parameters of a pair
follow from combining rules, unless the pair has its own {kw}`VDWPR` line.

```{keyword} VDW
:type: parameter line: class, radius, well depth [, reduction factor]
:default: none
:units: Å, kcal/mol
:avail: vdw
Van der Waals parameters of an atom class: $R_i$ (see {kw}`RADIUSTYPE` and
{kw}`RADIUSSIZE`), $\varepsilon_i$ and the optional reduction factor $k_i$
({ref}`vdw-reduction`).
```

```{keyword} VDW14
:type: parameter line: class, radius, well depth
:default: the VDW values
:units: Å, kcal/mol
:avail: vdw
Radius and well depth of an atom class in 1-4 pairs (atoms separated by three
bonds), combined in the same way as {kw}`VDW` ones.
```

```{keyword} VDWPR
:type: parameter line: class, class, radius, well depth
:default: none
:units: Å, kcal/mol
:avail: vdw
$R^0_{ij}$ and $\varepsilon_{ij}$ of a pair of classes, replacing the
combining rules for that pair (with {kw}`RADIUSTYPE` `SIGMA`, $R^0_{ij}$ is
multiplied by $2^{1/6}$; {kw}`RADIUSSIZE` does not apply). The CPU code also accepts the Tinker 8
spelling `VDWPAIR`.
```

```{keyword} VDWINDEX
:type: CLASS or TYPE
:default: CLASS
:avail: vdw
Whether {kw}`VDW` lines are indexed by atom class or atom type.
```

Before combination, the radii are converted to radii of the minimum:

```{keyword} RADIUSTYPE
:type: R-MIN or SIGMA
:default: R-MIN
:avail: vdw
`SIGMA` means the {kw}`VDW` radii are zeros of the potential, multiplied by
$2^{1/6}$ on input.
```

```{keyword} RADIUSSIZE
:type: RADIUS or DIAMETER
:default: RADIUS
:avail: vdw
`DIAMETER` means the {kw}`VDW` values are diameters, halved on input.
```

The distance of the minimum of a pair is then

$$
R^0_{ij} =
\begin{cases}
R_i + R_j & \kw{ARITHMETIC} \\
2\sqrt{R_i R_j} & \kw{GEOMETRIC} \\[1ex]
2\,\dfrac{R_i^3 + R_j^3}{R_i^2 + R_j^2} & \kw{CUBIC-MEAN}
\end{cases}
$$ (vdw-radius-rules)

and its well depth

$$
\varepsilon_{ij} =
\begin{cases}
\sqrt{\varepsilon_i \varepsilon_j} & \kw{GEOMETRIC} \\[1ex]
\tfrac12(\varepsilon_i + \varepsilon_j) & \kw{ARITHMETIC} \\[1ex]
\dfrac{2\varepsilon_i \varepsilon_j}{\varepsilon_i + \varepsilon_j} & \kw{HARMONIC} \\[2ex]
\dfrac{4\varepsilon_i \varepsilon_j}{\left(\sqrt{\varepsilon_i}+\sqrt{\varepsilon_j}\right)^2} & \kw{HHG} \\[2ex]
2\sqrt{\varepsilon_i \varepsilon_j}\,\dfrac{R_i^3 R_j^3}{R_i^6 + R_j^6} & \kw{W-H}
\end{cases}
$$ (vdw-epsilon-rules)

The cubic mean and HHG rules are those of Halgren {cite:p}`Halgren1992`, the
W-H rule that of Waldman and Hagler {cite:p}`Waldman1993`. The AMOEBA
parameter files use `CUBIC-MEAN` and `HHG`, with radii given as diameters.

```{keyword} RADIUSRULE
:type: ARITHMETIC, GEOMETRIC, CUBIC-MEAN or MMFF94
:default: ARITHMETIC
:avail: vdw
Combining rule of the radii, {eq}`vdw-radius-rules`.
```

```{keyword} EPSILONRULE
:type: GEOMETRIC, ARITHMETIC, HARMONIC, HHG, W-H or MMFF94
:default: GEOMETRIC
:avail: vdw
Combining rule of the well depths, {eq}`vdw-epsilon-rules`.
```

`MMFF94`, for both, is the rule of MMFF94 ({ref}`mmff94`): it builds the
radii and depths from the atomic polarizabilities and the other parameters
of the `MMFFVDW` lines {cite:p}`Halgren1992,Halgren1996`, with smaller radii and depths
for the pairs of a hydrogen bond donor and an acceptor.

(vdw-reduction)=
## Reduced interaction sites

For an atom $i$ with a single bonded neighbour $p$ (usually a hydrogen) and a
nonzero reduction factor $k_i$ (fourth value of its {kw}`VDW` line), the
interaction site is moved along the bond toward $p$:

$$
\mathbf{r}'_i = \mathbf{r}_p + k_i\,(\mathbf{r}_i - \mathbf{r}_p)
$$ (vdw-reduction)

and the distances $r'_{ij}$ of {eq}`vdw-total` are taken between these
sites. The force on the site is shared between $i$ (fraction $k_i$) and $p$
(fraction $1-k_i$). Other atoms interact from their own positions.

## Bonded neighbours

Pairs of atoms separated by one to four bonds have their interaction scaled
by $s_{ij}$; all other pairs have $s_{ij} = 1$. A value above 1 is read as
its inverse (`VDW-14-SCALE 2.0` means $s_{ij} = 0.5$).

```{keyword} VDW-12-SCALE
:type: real
:default: 0.0
:avail: vdw
Scale factor $s_{ij}$ of 1-2 pairs (bonded atoms).
```

```{keyword} VDW-13-SCALE
:type: real
:default: 0.0
:avail: vdw
Scale factor $s_{ij}$ of 1-3 pairs.
```

```{keyword} VDW-14-SCALE
:type: real
:default: 1.0
:avail: vdw
Scale factor $s_{ij}$ of 1-4 pairs.
```

```{keyword} VDW-15-SCALE
:type: real
:default: 1.0
:avail: vdw
Scale factor $s_{ij}$ of 1-5 pairs.
```

## Cutoff and long-range correction

The pair potential is switched off between $r_t$ ({kw}`VDW-TAPER`) and $r_c$
({kw}`VDW-CUTOFF`) by {eq}`switch-taper`.

```{keyword} VDW-CUTOFF
:type: real
:default: 9.0 (10¹² without a periodic box)
:units: Å
:avail: vdw
Cutoff $r_c$ of the van der Waals term. The {kw}`CUTOFF` keyword sets it together
with the cutoffs of the other terms.
```

```{keyword} VDW-TAPER
:type: real
:default: 0.90
:avail: vdw
Start $r_t$ of the switching window: a fraction of {kw}`VDW-CUTOFF` if below 1,
a distance in Å otherwise. The {kw}`TAPER` keyword sets it together with the
tapers of the other terms.
```

{avail}`vdw-correction`

The energy missing beyond the start of the switching window can be added as
a mean-field correction, assuming a uniform distribution of the atoms:

$$
E_{\mathrm{lrc}} = \frac{2\pi}{V} \sum_{a} \sum_{b} N_a N_b
\int_{r_t}^{\infty} \bigl[1 - S(r)\bigr]\, u_{ab}(r)\, r^2 \,\mathrm{d}r
$$ (vdw-lrc)

where $a$ and $b$ run over the van der Waals classes (or types), $N_a$ is the
number of atoms of class $a$ and $V$ the volume of the cell. The integral is
computed numerically up to 100 Å. Without a periodic box the correction is
zero. It depends on the volume, so it
also contributes to the virial. In alchemical runs with lambda dynamics, its
derivative with respect to $\lambda_{\mathrm{vdw}}$ is added to
$\partial U/\partial\lambda$.

```{keyword} VDW-CORRECTION
:type: flag
:default: off
:avail: vdw-correction
Adds the long-range correction {eq}`vdw-lrc` to the van der Waals energy.
```

:::{dropdown} Implementation
- CPU: `kvdw.f90` (parameters, combining rules, reduction factors),
  `ehal.f90` and `elj.f90` (energy and gradient), `evcorr.f90` (long-range
  correction), `prmkey.f90` and `cutoffs.f90` (keywords), `initprm.f90`
  (defaults).
- GPU: `kvdw.f90`; `ehal1.gpu.f90`, `ehalcu.tpl.f90` (CUDA kernel) and
  `ehal3.gpu.f90` for the buffered 14-7; `elj1.gpu.f90`, `eljcu.tpl.f90` and
  `elj3.gpu.f90` for the Lennard-Jones; `evcorr.f90`.
- The integral of {eq}`vdw-lrc` uses a midpoint rule with a 0.5 Å step from
  $r_t$ to 100 Å, and the per-class counts include the alchemical
  scaling of mutated atoms.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
