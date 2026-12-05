---
owner: Louis Lagardère
status: reviewed
---

# AMOEBA+ terms

AMOEBA+ {cite:p}`Liu2019` adds three short-range effects to the AMOEBA
electrostatics: the penetration of the electron clouds of neighbouring
atoms, charge transfer, and charges that depend on the geometry (charge
flux). Each is turned on by the presence of its parameters in the parameter
file.

## Charge penetration

{avail}`chgpen`

Point multipoles miss the attraction between overlapping electron clouds.
With charge penetration, the charge of atom $i$ is split into a core charge
$Z_i$, a point charge, and a valence part $q_i - Z_i$ which, together with
the dipole and quadrupole, is smeared with an exponent $\alpha_i$
{cite:p}`Rackers2017`. Writing $\hat{V}_i$ for the multipole operator
{eq}`mpole-operator` with $q_i - Z_i$ in place of $q_i$, the pair energy of
{eq}`ele-energy` becomes

$$
E_{ij} = f s_{ij} \left[\frac{Z_i Z_j}{r}
+ Z_i\, \hat{V}_j \frac{\lambda_j(r)}{r}
+ Z_j\, \hat{V}_i \frac{\lambda_i(r)}{r}
+ \hat{V}_i \hat{V}_j \frac{\lambda_{ij}(r)}{r}\right]
$$ (chgpen-energy)

where the core-valence damping $\lambda_i$ and the valence-valence damping
$\lambda_{ij}$ go to 1 at long range. The derivatives taken by $\hat{V}$
use, for each power $r^{-n}$, a damping factor of the same order. At the
level of charges, with $x = \alpha_i r$, the two models of Slipchenko and
Gordon {cite:p}`Slipchenko2007` are:

| | `GORDON1` | `GORDON2` |
|---|---|---|
| $\lambda_i$ | $1 - \left(1 + \tfrac{x}{2}\right) e^{-x}$ | $1 - e^{-x}$ |
| $\lambda_{ij}$, $\alpha_i = \alpha_j$ | $1 - \left(1 + \tfrac{11x}{16} + \tfrac{3x^2}{16} + \tfrac{x^3}{48}\right) e^{-x}$ | $1 - \left(1 + \tfrac{x}{2}\right) e^{-x}$ |
| $\lambda_{ij}$, $\alpha_i \ne \alpha_j$ | $1 - t_i^2 \left(1 + 2t_j + \tfrac{\alpha_i r}{2}\right) e^{-\alpha_i r} - t_j^2 \left(1 + 2t_i + \tfrac{\alpha_j r}{2}\right) e^{-\alpha_j r}$ | $1 - t_i\, e^{-\alpha_i r} - t_j\, e^{-\alpha_j r}$ |

with $t_i = \alpha_j^2/(\alpha_j^2 - \alpha_i^2)$ and
$t_j = \alpha_i^2/(\alpha_i^2 - \alpha_j^2)$. Only the real space part of the
Ewald sum is modified: the damping vanishes at long range.

```{keyword} CHGPEN
:type: parameter line: atom class, core charge, damping exponent
:default: none
:units: e, Å⁻¹
:avail: chgpen
Core charge $Z_i$ (its absolute value is used) and exponent $\alpha_i$ of an
atom class; a negative index gives the values of a single atom.
```

```{keyword} PENETRATION
:type: GORDON1 or GORDON2
:default: GORDON1
:avail: chgpen
Damping functions of the charge penetration.
```

```{citing} chgpen
```

## Polarization with charge penetration

As soon as one atom has charge penetration parameters, the ordinary Thole
values have no effect: the induced dipoles are damped by the smeared
densities instead of the Thole function, unless the {kw}`POLARIZE` lines give
a second (direct field) Thole value $a^d$, which keeps the Thole damping:

- **Without a second Thole value** (HIPPO), the permanent field uses the core-valence
  damping $\lambda_i$ and the mutual interactions the valence-valence
  damping $\lambda_{ij}$ (at the orders of the field and of its gradient).
  The mutual interactions are then scaled by bonds, with the factors
  {kw}`INDUCE-12-SCALE` to {kw}`INDUCE-15-SCALE`, instead of
  {kw}`MUTUAL-11-SCALE` to {kw}`MUTUAL-14-SCALE`.
- {avail}`polar-tholed` **With a second Thole value** $a^d$ on the {kw}`POLARIZE` lines (AMOEBA+),
  the permanent field is damped with
  $v = a^d_{ij}\,\bigl(r/(\alpha_i\alpha_j)^{1/6}\bigr)^{3/2}$:

  $$
  \lambda_3 = 1 - e^{-v}, \qquad
  \lambda_5 = 1 - \left(1 + \tfrac{v}{2}\right) e^{-v}, \qquad
  \lambda_7 = 1 - \left(1 + 0.65\,v + 0.15\,v^2\right) e^{-v}
  $$ (polar-tholed)

  and the mutual interactions keep the Thole damping {eq}`polar-thole`. The
  pair value $a^d_{ij}$ combines like $a_{ij}$, and in the CPU code a
  {kw}`POLPAIR` line can give it as its last value (a line without it sets
  $a^d_{ij} = 0$, no damping of the direct field for that pair).

```{keyword} INDUCE-12-SCALE
:type: real
:default: 1.0
:avail: chgpen
Scale factor of the mutual interactions of 1-2 pairs with charge penetration
damping.
```

```{keyword} INDUCE-13-SCALE
:type: real
:default: 1.0
:avail: chgpen
Same for 1-3 pairs.
```

```{keyword} INDUCE-14-SCALE
:type: real
:default: 1.0
:avail: chgpen
Same for 1-4 pairs.
```

```{keyword} INDUCE-15-SCALE
:type: real
:default: 1.0
:avail: chgpen
Same for 1-5 pairs.
```

```{citing} polar-tholed
```

## Charge transfer

{avail}`chgtrn`

Charge transfer between neighbouring molecules is modelled by a short-range
attraction, summed over the pairs within its cutoff:

$$
E_{\mathrm{ct}} = -f \sum_{i<j} s_{ij}\, S(r_{ij})
\left(C_i\, e^{-\eta_j r_{ij}} + C_j\, e^{-\eta_i r_{ij}}\right)
$$ (chgtrn)

where $C_i$ and $\eta_i$ are the magnitude and damping exponent of atom $i$,
$s_{ij}$ the scale factors of the multipoles ({kw}`MPOLE-12-SCALE`, ...) and
$S$ the switching function {eq}`switch-taper`. With
`CHARGETRANSFER COMBINED`, the pair term is instead
$\sqrt{|C_i C_j|}\; e^{-(\eta_i + \eta_j)\, r_{ij}/2}$. A zero exponent is
replaced by 1000 Å⁻¹, as in Tinker 8, which switches the atom off.

```{keyword} CHGTRN
:type: parameter line: atom class, magnitude, damping exponent
:default: none
:units: Å⁻¹ (exponent)
:avail: chgtrn
Magnitude $C_i$ and exponent $\eta_i$ of an atom class; a negative index
gives the values of a single atom.
```

```{keyword} CHGTRNTERM
:type: none, NONE or ONLY
:default: on
:avail: chgtrn
Without a value, turns the charge transfer term on. `NONE` turns it off,
`ONLY` turns off every other term.
```

```{keyword} CHARGETRANSFER
:type: SEPARATE or COMBINED
:default: SEPARATE
:avail: chgtrn
Form of the pair term of {eq}`chgtrn`.
```

```{keyword} CHGTRN-CUTOFF
:type: real
:default: 6.0
:units: Å
:avail: chgtrn
Cutoff of the charge transfer term.
```

```{keyword} CHGTRN-TAPER
:type: real
:default: 0.90
:avail: chgtrn
Start of the switching window: a fraction of {kw}`CHGTRN-CUTOFF` if below 1,
a distance in Å otherwise.
```

```{citing} chgtrn
```

## Charge flux

{avail}`chgflx`

The atomic charges (the monopoles of the multipoles) change with the bond
lengths and angles {cite:p}`Liu2020`, while the total charge is conserved.
For a bond A-B with ideal length $r_0$,

$$
\Delta q_A = -j_b\, (r_{AB} - r_0), \qquad \Delta q_B = +j_b\, (r_{AB} - r_0)
$$ (chgflx-bond)

and for an angle A-B-C with ideal angle $\theta_0$ (in radians) and the
ideal lengths of its bonds,

$$
\Delta q_A = j_{\theta,1}\, \Delta\theta + j_{b,1}\, \Delta r_{CB}, \qquad
\Delta q_C = j_{\theta,2}\, \Delta\theta + j_{b,2}\, \Delta r_{AB}, \qquad
\Delta q_B = -\Delta q_A - \Delta q_C
$$ (chgflx-angle)

The ideal values are those of the {kw}`BOND` and {kw}`ANGLE` parameters. The
modified charges enter the multipole and polarization energies, and the
forces include the derivatives of the charges. Charge flux cannot be combined
with processes dedicated to the reciprocal space ({kw}`PME-PROCS`): the run
stops.

```{keyword} BNDCFLUX
:type: parameter line: class, class, flux
:default: none
:units: e/Å
:avail: chgflx
Bond charge flux $j_b$ of {eq}`chgflx-bond`; its sign follows the order of
the classes on the line.
```

```{keyword} ANGCFLUX
:type: parameter line: three classes, then j_θ1, j_θ2, j_b1, j_b2
:default: none
:units: e/rad, e/Å
:avail: chgflx
Angle charge fluxes of {eq}`chgflx-angle`.
```

```{keyword} CHGFLXTERM
:type: none, NONE or ONLY
:default: on
:avail: chgflxterm
Without a value, turns the charge flux on. `NONE` turns it off, `ONLY`
turns off every other term.
```

```{citing} chgflx
```

:::{dropdown} Implementation
- CPU: `kmpole.f90` (CHGPEN), `damping.f90` (`damppole`, `dampdir`,
  `dampmut`, `damptholed`), `empole.f90` and `polfield.f90` (penetration in
  the energy and fields), `polstuff.f90` (mutual damping and `INDUCE`
  scaling), `kchgtrn.f90` and `echgtrn.f90` (charge transfer),
  `kchgflx.f90`, `alterchg.f90` and `dcflux.f90` (charge flux and its
  gradient).
- GPU: `MOD_kcpen.f90`, `damping.inc.f90`, `empole_cpencu.tpl.f90`,
  `epolar_cpencu.tpl.f90`, `efld0_cpen.cu.f90` and `tmatxb_pme_cpen.cu.f90`
  (penetration); `echgtrn1.gpu.f90` and `echgtrncu.tpl.f90` (charge
  transfer); `alterchg.gpu.f90` and `dcflux.gpu.f90` (charge flux).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
