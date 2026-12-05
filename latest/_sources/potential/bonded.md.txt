---
owner: Louis Lagardère
status: reviewed
---

# Bonded terms

The bonded terms depend on the internal coordinates of atoms linked by one to
three bonds. Their parameters are looked up by atom classes in the parameter
file.

Conventions, common to all the terms below:

- Force constants carry no factor $\tfrac12$: a bond is $k\,\Delta r^2$, not
  $\tfrac12 k\,\Delta r^2$.
- Angles are in degrees in the parameter files and in the expressions below;
  each term has a *unit* keyword, a factor that converts the result to
  kcal/mol. Its default, $(\pi/180)^2$ for a quadratic term in an angle, makes
  the force constant an energy per rad².
- Torsional terms are Fourier series
  $\sum_n V_n\,[1 + \cos(n\varphi - \delta_n)]$ in the dihedral angle
  $\varphi$, with $V_n$ in kcal/mol and the phases $\delta_n$ in degrees.
- Each term has a switch keyword of the form `BONDTERM`: without a value it
  turns the term on, `NONE` turns it off and `ONLY` turns off every other term.

```{keyword} VALENCETERM
:type: NONE or ONLY
:default: on
:avail: valenceterm
Switch of all the terms of this page at once (Tinker 8 keyword): `NONE` turns
them off, `ONLY` turns off every other term. Without a value it changes
nothing.
```

## Bond stretching

{avail}`bond`

$$
E_{\mathrm{bond}} = \kw{BONDUNIT} \sum_{\mathrm{bonds}} k_b\, \Delta r^2
\left(1 + c\,\Delta r + q\,\Delta r^2\right),
\qquad \Delta r = r - r_0
$$ (bond-harmonic)

with the anharmonic coefficients $c$ ({kw}`BOND-CUBIC`) and $q$
({kw}`BOND-QUARTIC`), zero by default. The AMOEBA parameter files use the
MM3 values $c = -2.55$ Å⁻¹ and $q = 3.793125$ Å⁻².

```{keyword} BOND
:type: parameter line: class, class, force constant, length
:default: none
:units: kcal/(mol Å²), Å
:avail: bond
Force constant $k_b$ and ideal length $r_0$ of a bond. `BOND3`, `BOND4` and
`BOND5` give separate values for bonds in 3-, 4- and 5-membered rings.
```

```{keyword} BONDTERM
:type: none, NONE or ONLY
:default: on
:avail: bond
Switch of the bond stretching term.
```

```{keyword} BONDTYPE
:type: HARMONIC, MORSE, MORSE4 or FLATBTM
:default: HARMONIC
:avail: bond
Form of the bonds given by {kw}`BOND` lines: {eq}`bond-harmonic`, the
Morse forms below with the exponent $a = 2$ Å⁻¹, or the flat-bottom form
with the width {kw}`FLATBTM-DELTA`. Any other value stops the run.
```

```{keyword} BONDUNIT
:type: real
:default: 1.0
:avail: bond
Conversion factor of the bond energy.
```

```{keyword} BOND-CUBIC
:type: real
:default: 0.0
:units: Å⁻¹
:avail: bond
Cubic coefficient $c$ of {eq}`bond-harmonic`.
```

```{keyword} BOND-QUARTIC
:type: real
:default: 0.0
:units: Å⁻²
:avail: bond
Quartic coefficient $q$ of {eq}`bond-harmonic`.
```

### Morse bonds

{avail}`bond-morse`

$$
E = \kw{BONDUNIT}\, \frac{k_b}{a^2}\left(1 - e^{-a\,\Delta r}\right)^2
$$ (bond-morse)

and its expansion to fourth order

$$
E = \kw{BONDUNIT}\, k_b\, \Delta r^2
\left(1 - a\,\Delta r + \tfrac{7}{12}\, a^2 \Delta r^2\right)
$$ (bond-morse4)

Both have the curvature $2k_b$ of {eq}`bond-harmonic` at $r_0$.

```{keyword} MORSE
:type: parameter line: class, class, force constant, length [, exponent]
:default: exponent 2.0
:units: kcal/(mol Å²), Å, Å⁻¹
:avail: bond-morse
Morse bond: $k_b$, $r_0$ and the exponent $a$ of {eq}`bond-morse`. Used
only for the bonds with no matching {kw}`BOND` line.
```

```{keyword} MORSE4
:type: parameter line: class, class, force constant, length [, exponent]
:default: exponent 2.0
:units: kcal/(mol Å²), Å, Å⁻¹
:avail: bond-morse
Quartic expansion of the Morse bond, {eq}`bond-morse4`. Used only for the
bonds with no matching {kw}`BOND` line.
```

### Flat-bottom bonds

{avail}`bond-flatbottom`

The energy is zero up to $r_0 + \delta$, compressed bonds included, and
harmonic beyond:
$E = \kw{BONDUNIT}\, k_b\, (\Delta r - \delta)^2$ for
$\Delta r > \delta$. It only keeps the bonds from breaking, for instance in
non-reactive simulations with a machine learning potential.

```{keyword} FLATBTM
:type: parameter line: class, class, force constant, length [, width]
:default: width 0.3
:units: kcal/(mol Å²), Å, Å
:avail: bond-flatbottom
Flat-bottom bond: $k_b$, $r_0$ and the width $\delta$. Used only for the
bonds with no matching {kw}`BOND`, {kw}`MORSE` or {kw}`MORSE4` line.
```

```{keyword} FLATBTM-DELTA
:type: real
:default: 0.3
:units: Å
:avail: flatbtm-delta
Default width $\delta$ of the flat-bottom bonds: for the {kw}`FLATBTM`
lines without one, and for the bonds made flat-bottom by {kw}`BONDTYPE`.
```

## Angle bending

{avail}`angle`

$$
E_{\mathrm{angle}} = \kw{ANGLEUNIT} \sum_{\mathrm{angles}} k_\theta\,
\Delta\theta^2 \left(1 + c\,\Delta\theta + q\,\Delta\theta^2
+ p\,\Delta\theta^3 + s\,\Delta\theta^4\right),
\qquad \Delta\theta = \theta - \theta_0
$$ (angle-harmonic)

with the anharmonic coefficients of {kw}`ANGLE-CUBIC`, {kw}`ANGLE-QUARTIC`,
{kw}`ANGLE-PENTIC` and {kw}`ANGLE-SEXTIC` (zero by default; AMOEBA uses the
MM3 values). For a central atom with exactly three neighbours, an
{kw}`ANGLEP` parameter makes the angle *in-plane*: $\theta$ is measured at
the projection of the central atom on the plane of its three neighbours.
With MMFF94 ({ref}`mmff94`), an angle whose ideal value is 180° is *linear*:
$E = 2\,\kw{ANGLEUNIT}\,(180/\pi)^2\, k_\theta\,(1 + \cos\theta)$.

```{keyword} ANGLE
:type: parameter line: class, class, class, force constant, angle(s)
:default: none
:units: kcal/(mol rad²), degree
:avail: angle
Force constant $k_\theta$ and ideal angle $\theta_0$. Up to three ideal
angles can be given, for a central atom bearing 0, 1 or 2 hydrogens (not
counting the end atoms of the angle).
`ANGLE3`, `ANGLE4` and `ANGLE5` give separate values in small rings.
```

```{keyword} ANGLEP
:type: parameter line: class, class, class, force constant, angle(s)
:default: none
:units: kcal/(mol rad²), degree
:avail: angle
In-plane angle of a trigonal centre, same values as {kw}`ANGLE`.
```

The Partridge-Schwenke bend {cite:p}`Partridge1997` of water ({kw}`ANGLEPS`)
couples the angle H-O-H to the lengths $r_1$ and $r_2$ of its two O-H bonds:

$$
E_{\mathrm{PS}} = e^{-\beta\,(\Delta r_1^2 + \Delta r_2^2)}
\sum_{j} c_j \left(x_1^{a_j} x_2^{b_j} + x_1^{b_j} x_2^{a_j}\right) x_3^{c_j},
\qquad x_k = \frac{\Delta r_k}{r_e},\;
x_3 = \cos\theta - \cos\theta_e
$$ (angle-ps)

with $\Delta r_k = r_k - r_e$. The 244 coefficients $c_j$ and exponents of
the intramolecular part of the Partridge-Schwenke water surface are built
into the code, in kcal/mol; {kw}`ANGLEUNIT` and the anharmonic coefficients
do not apply. None of the parameter files of Tinker-HP uses it.

```{keyword} ANGLEPS
:type: parameter line: class, class, class, angle, distance, exponent
:default: none
:units: degree, Å, Å⁻²
:avail: angle
Ideal angle $\theta_e$, bond length $r_e$ and Gaussian exponent $\beta$ of
{eq}`angle-ps`, which replaces {eq}`angle-harmonic` for the angles of these
classes.
```

```{keyword} ANGLEF
:type: parameter line: class, class, class, force constant, phase, periodicity
:default: none
:units: kcal/mol, degree
:avail: angle
Fourier angle: $E = 2\,\kw{ANGLEUNIT}\,\bigl(180/(\pi n)\bigr)^2\, k_\theta
\left[1 + \cos(n\theta - \theta_0)\right]$, which has the curvature of
{eq}`angle-harmonic` at its minimum.
```

```{keyword} ANGLETERM
:type: none, NONE or ONLY
:default: on
:avail: angle
Switch of the angle bending term.
```

```{keyword} ANGLEUNIT
:type: real
:default: (π/180)²
:avail: angle
Conversion factor of the angle energy.
```

```{keyword} ANGLE-CUBIC
:type: real
:default: 0.0
:units: degree⁻¹
:avail: angle
Coefficient $c$ of {eq}`angle-harmonic`.
```

```{keyword} ANGLE-QUARTIC
:type: real
:default: 0.0
:units: degree⁻²
:avail: angle
Coefficient $q$ of {eq}`angle-harmonic`.
```

```{keyword} ANGLE-PENTIC
:type: real
:default: 0.0
:units: degree⁻³
:avail: angle
Coefficient $p$ of {eq}`angle-harmonic`.
```

```{keyword} ANGLE-SEXTIC
:type: real
:default: 0.0
:units: degree⁻⁴
:avail: angle
Coefficient $s$ of {eq}`angle-harmonic`.
```

## Urey-Bradley

{avail}`urey`

A Urey-Bradley term acts on the distance $r_{AC}$ between the two outer atoms
of an angle A-B-C:

$$
E_{\mathrm{UB}} = \kw{UREYUNIT} \sum k_u\, \Delta r_{AC}^2
\left(1 + c\,\Delta r_{AC} + q\,\Delta r_{AC}^2\right)
$$ (urey)

An angle can have instead an angle repulsion term
$\kw{UREYUNIT}\, k_u\, e^{-r_{AC}/r_0}$ ({kw}`ANGREP`) or a quartic
Urey-Bradley term $\kw{UREYUNIT}\, k_u\, [(r_0/r_{AC})^2 - 1]^2$
({kw}`UREYQUARTIC`).

```{keyword} UREYBRAD
:type: parameter line: class, class, class, force constant, distance
:default: none
:units: kcal/(mol Å²), Å
:avail: urey
Force constant $k_u$ and ideal distance $r_0$ of {eq}`urey`.
```

```{keyword} ANGREP
:type: parameter line: class, class, class, prefactor, distance
:default: none
:units: kcal/mol, Å
:avail: urey
Angle repulsion between the outer atoms.
```

```{keyword} UREYQUARTIC
:type: parameter line: class, class, class, force constant, distance
:default: none
:units: kcal/mol, Å
:avail: urey
Quartic Urey-Bradley term.
```

```{keyword} UREYTERM
:type: none, NONE or ONLY
:default: on
:avail: urey
Switch of the Urey-Bradley terms. The CPU code also accepts the Tinker 8
spelling `UREYBRADTERM`.
```

```{keyword} UREYUNIT
:type: real
:default: 1.0
:avail: urey
Conversion factor of the Urey-Bradley energy.
```

```{keyword} UREY-CUBIC
:type: real
:default: 0.0
:units: Å⁻¹
:avail: urey
Coefficient $c$ of {eq}`urey`.
```

```{keyword} UREY-QUARTIC
:type: real
:default: 0.0
:units: Å⁻²
:avail: urey
Coefficient $q$ of {eq}`urey`.
```

## Stretch-bend and angle-angle couplings

{avail}`strbnd`

For an angle A-B-C, with the deviations $\Delta r_{AB}$ and $\Delta r_{CB}$ of
its bonds from their ideal lengths:

$$
E_{\mathrm{sb}} = \kw{STRBNDUNIT} \sum
\left(k_1\, \Delta r_{AB} + k_2\, \Delta r_{CB}\right) \Delta\theta
$$ (strbnd)

```{keyword} STRBND
:type: parameter line: class, class, class, force constants
:default: none
:units: kcal/(mol Å rad)
:avail: strbnd
Force constants $k_1$ and $k_2$ of {eq}`strbnd`.
```

```{keyword} STRBNDTERM
:type: none, NONE or ONLY
:default: on
:avail: strbnd
Switch of the stretch-bend term.
```

```{keyword} STRBNDUNIT
:type: real
:default: π/180
:avail: strbnd
Conversion factor of the stretch-bend energy.
```

{avail}`angang`

Two angles that share their central atom are coupled by
$E = \kw{ANGANGUNIT}\, k\, \Delta\theta_1\, \Delta\theta_2$.

```{keyword} ANGANG
:type: parameter line: class, force constants
:default: none
:units: kcal/(mol rad²) for the product $k$
:avail: angang
Angle-angle values of a central atom class: three values, for angles with
0, 1 or 2 hydrogens among their two end atoms. The force constant $k$ of a
pair of angles is the product of the values of the two angles.
```

```{keyword} ANGANGTERM
:type: none, NONE or ONLY
:default: on
:avail: angang
Switch of the angle-angle term.
```

```{keyword} ANGANGUNIT
:type: real
:default: (π/180)²
:avail: angang
Conversion factor of the angle-angle energy.
```

## Out-of-plane terms

{avail}`opbend`

For a trigonal centre B bonded to A, C and D, the out-of-plane bend of D is

$$
E_{\mathrm{opb}} = \kw{OPBENDUNIT} \sum k\, \chi^2
\left(1 + c\,\chi + q\,\chi^2 + p\,\chi^3 + s\,\chi^4\right)
$$ (opbend)

where $\chi$ is the angle between the bond B-D and the plane A-B-C
(`W-D-C`, Wilson-Decius-Cross) or the plane A-C-D (`ALLINGER`).

```{keyword} OPBEND
:type: parameter line: class, class, class, class, force constant
:default: none
:units: kcal/(mol rad²)
:avail: opbend
Force constant $k$ of the out-of-plane bend of the first atom (D) at the
second (B); the last two classes, or all classes but the second, can be 0 as
wildcards.
```

```{keyword} OPBENDTYPE
:type: W-D-C or ALLINGER
:default: W-D-C
:avail: opbend
Definition of the angle $\chi$.
```

```{keyword} OPBENDTERM
:type: none, NONE or ONLY
:default: on
:avail: opbend
Switch of the out-of-plane bend.
```

```{keyword} OPBENDUNIT
:type: real
:default: (π/180)²
:avail: opbend
Conversion factor of the out-of-plane bend energy.
```

```{keyword} OPBEND-CUBIC
:type: real
:default: 0.0
:units: degree⁻¹
:avail: opbend
Coefficient $c$ of {eq}`opbend`.
```

```{keyword} OPBEND-QUARTIC
:type: real
:default: 0.0
:units: degree⁻²
:avail: opbend
Coefficient $q$ of {eq}`opbend`.
```

```{keyword} OPBEND-PENTIC
:type: real
:default: 0.0
:units: degree⁻³
:avail: opbend
Coefficient $p$ of {eq}`opbend`.
```

```{keyword} OPBEND-SEXTIC
:type: real
:default: 0.0
:units: degree⁻⁴
:avail: opbend
Coefficient $s$ of {eq}`opbend`.
```

{avail}`opdist`

The out-of-plane distance term acts on the distance $d$ of the central atom
from the plane of its three neighbours:
$E = \kw{OPDISTUNIT}\, k\, d^2 (1 + c\,d + q\,d^2 + p\,d^3 + s\,d^4)$.

```{keyword} OPDIST
:type: parameter line: class, class, class, class, force constant
:default: none
:units: kcal/(mol Å²)
:avail: opdist
Force constant $k$ of the out-of-plane distance of a trigonal centre, whose
class comes first; the three other classes can be 0 as wildcards.
```

```{keyword} OPDISTTERM
:type: none, NONE or ONLY
:default: on
:avail: opdist
Switch of the out-of-plane distance term.
```

```{keyword} OPDISTUNIT
:type: real
:default: 1.0
:avail: opdist
Conversion factor of the out-of-plane distance energy.
```

```{keyword} OPDIST-CUBIC
:type: real
:default: 0.0
:units: Å⁻¹
:avail: opdist
Coefficient $c$ of the out-of-plane distance.
```

```{keyword} OPDIST-QUARTIC
:type: real
:default: 0.0
:units: Å⁻²
:avail: opdist
Coefficient $q$ of the out-of-plane distance.
```

```{keyword} OPDIST-PENTIC
:type: real
:default: 0.0
:units: Å⁻³
:avail: opdist
Coefficient $p$ of the out-of-plane distance.
```

```{keyword} OPDIST-SEXTIC
:type: real
:default: 0.0
:units: Å⁻⁴
:avail: opdist
Coefficient $s$ of the out-of-plane distance.
```

## Improper terms

{avail}`improper`

The CHARMM improper dihedral is harmonic in the dihedral angle $\xi$ of four
atoms around a centre:
$E = \kw{IMPROPUNIT}\, k\, (\xi - \xi_0)^2$, with $\xi_0$ replaced by
$-\xi_0$ when that is closer to $\xi$.

```{keyword} IMPROPER
:type: parameter line: class, class, class, class, force constant, angle
:default: none
:units: kcal/(mol rad²), degree
:avail: improper
Force constant $k$ and ideal angle $\xi_0$. In the key file of the CPU code,
negative atom numbers instead of classes set the values of one improper
dihedral.
```

```{keyword} IMPROPTERM
:type: none, NONE or ONLY
:default: on
:avail: improper
Switch of the improper dihedral term.
```

```{keyword} IMPROPUNIT
:type: real
:default: (π/180)²
:avail: improper
Conversion factor of the improper dihedral energy.
```

{avail}`imptors`

The AMBER improper torsion is a Fourier series of up to three terms in the
improper dihedral angle:
$E = \kw{IMPTORUNIT} \sum_{n=1}^{3} V_n [1 + \cos(n\varphi - \delta_n)]$.

```{keyword} IMPTORS
:type: parameter line: four classes, then V, phase, periodicity per term
:default: none
:units: kcal/mol, degree
:avail: imptors
Fourier coefficients of an improper torsion. In the key file, negative atom
numbers instead of classes set the values of one improper torsion.
```

```{keyword} IMPTORSTERM
:type: none, NONE or ONLY
:default: on
:avail: imptors
Switch of the improper torsion term. The CPU code also accepts the Tinker 8
spelling `IMPTORTERM`.
```

```{keyword} IMPTORUNIT
:type: real
:default: 1.0
:avail: imptors
Conversion factor of the improper torsion energy.
```

## Torsions

{avail}`torsion`

$$
E_{\mathrm{tors}} = \kw{TORSIONUNIT} \sum_{\mathrm{dihedrals}}
\sum_{n=1}^{6} V_n \left[1 + \cos(n\varphi - \delta_n)\right]
$$ (torsion)

```{keyword} TORSION
:type: parameter line: four classes, then V, phase, periodicity per term
:default: none
:units: kcal/mol, degree
:avail: torsion
Fourier coefficients $V_n$, $\delta_n$ of a dihedral, up to $n = 6$.
`TORSION4` and `TORSION5` give separate values in 4- and 5-membered rings.
```

```{keyword} TORSIONTERM
:type: none, NONE or ONLY
:default: on
:avail: torsion
Switch of the torsion term.
```

```{keyword} TORSIONUNIT
:type: real
:default: 1.0
:avail: torsion
Conversion factor of the torsion energy.
```

{avail}`pitors`

The pi-orbital torsion of a bond between two trivalent atoms acts on the
angle $\varphi$ between their p orbitals (the normals to the planes of each
atom and its two other neighbours):
$E = \kw{PITORSUNIT}\, V \left[1 + \cos(2\varphi - 180°)\right]$.

```{keyword} PITORS
:type: parameter line: class, class, force constant
:default: none
:units: kcal/mol
:avail: pitors
Barrier $V$ of a pi-orbital torsion.
```

```{keyword} PITORSTERM
:type: none, NONE or ONLY
:default: on
:avail: pitors
Switch of the pi-orbital torsion term.
```

```{keyword} PITORSUNIT
:type: real
:default: 1.0
:avail: pitors
Conversion factor of the pi-orbital torsion energy.
```

### Couplings with a torsion

{avail}`strtor`

The stretch-torsion term couples each of the three bonds $b$ of a dihedral
to the torsion, with the phases $\delta_n$ of its {kw}`TORSION` parameters:

$$
E_{\mathrm{st}} = \kw{STRTORUNIT} \sum_{b=1}^{3} \Delta r_b
\sum_{n=1}^{3} K_{bn} \left[1 + \cos(n\varphi - \delta_n)\right]
$$ (strtor)

```{keyword} STRTORS
:type: parameter line: four classes, nine force constants
:default: none
:units: kcal/(mol Å)
:avail: strtor
$K_{bn}$ of {eq}`strtor`: three per bond, for the first, central and last
bonds.
```

```{keyword} STRTORTERM
:type: none, NONE or ONLY
:default: on
:avail: strtor
Switch of the stretch-torsion term.
```

```{keyword} STRTORUNIT
:type: real
:default: 1.0
:avail: strtor
Conversion factor of the stretch-torsion energy.
```

{avail}`angtor`

The angle-torsion term couples the two angles $a$ of a dihedral to the
torsion in the same way:

$$
E_{\mathrm{at}} = \kw{ANGTORUNIT} \sum_{a=1}^{2} \Delta\theta_a
\sum_{n=1}^{3} K_{an} \left[1 + \cos(n\varphi - \delta_n)\right]
$$ (angtor)

```{keyword} ANGTORS
:type: parameter line: four classes, six force constants
:default: none
:units: kcal/(mol rad)
:avail: angtor
$K_{an}$ of {eq}`angtor`: three per angle.
```

```{keyword} ANGTORTERM
:type: none, NONE or ONLY
:default: on
:avail: angtorterm
Switch of the angle-torsion term. The GPU code does not read it: the term is
on whenever {kw}`ANGTORS` parameters apply.
```

```{keyword} ANGTORUNIT
:type: real
:default: π/180
:avail: angtor
Conversion factor of the angle-torsion energy.
```

{avail}`tortor`

The torsion-torsion term gives the energy of two consecutive dihedrals
$(\varphi, \psi)$ on a 2D grid, interpolated by bicubic splines (the CMAP
correction of protein backbones):
$E = \kw{TORTORUNIT}\, f(\varphi, \psi)$.

```{keyword} TORTORS
:type: "parameter lines: five classes, grid sizes, then (φ, ψ, energy) per point"
:default: none
:units: degree, kcal/mol
:avail: tortor
Energy grid of a torsion-torsion term. The CPU code also reads the format
of current Tinker 8 files, with up to three points per line, in any order;
the GPU code needs one point per line, with $\varphi$ changing fastest.
```

```{keyword} TORTORTERM
:type: none, NONE or ONLY
:default: on
:avail: tortor
Switch of the torsion-torsion term.
```

```{keyword} TORTORUNIT
:type: real
:default: 1.0
:avail: tortor
Conversion factor of the torsion-torsion energy.
```

(mmff94)=
## MMFF94

{avail}`mmff`

The Merck force field MMFF94 {cite:p}`Halgren1996` is distributed as
`params/mmff94.prm`, whose `FORCEFIELD MMFF94` line switches on its own
parameter assignment. Its parameters are given per MMFF atom type (the
coordinates must use these types) in its own parameter lines (`MMFFBOND`,
`MMFFANGLE`, `MMFFSTRBND`, `MMFFOPBEND`, `MMFFTORSION`, `MMFFVDW`, `MMFFBCI`,
`MMFFPBCI`, ...), not in the lines of the previous sections. The code then
assigns:

- bonds, angles and stretch-bends by the MMFF bond and angle types (bonds
  between conjugated atoms, angles in 3- and 4-membered rings), through the
  equivalent types (`MMFFEQUIV`) when a parameter is missing, and by the
  empirical rules of MMFF (`MMFFBONDER`, `MMFFCOVRAD`, `MMFFDEFSTBN`) as a last
  resort; the angles of linear centres take the linear form of the angle
  term;
- torsions by the MMFF torsion types, with aromatic rings from `MMFFAROM`;
- the charges from the formal charges and the bond charge increments
  (`MMFFBCI`, `MMFFPBCI`);
- the van der Waals radii and depths by the `MMFF94` combining rules
  ({kw}`RADIUSRULE`).

The functional forms are those of the sections above, with the units and
anharmonic coefficients of `mmff94.prm`, the buffered 14-7 van der Waals
term and buffered point charges ({kw}`CHG-BUFFER`). As every Tinker-HP run
uses PME ({kw}`EWALD`), the electrostatics are an Ewald sum, which the
original MMFF94 does not use.

:::{dropdown} Implementation
- CPU: one parameter routine and one energy routine per term: `kbond.f90`
  and `ebond.f90`, `kangle.f90` and `eangle.f90`, `kurey.f90` and
  `eurey.f90`, `kstrbnd.f90` and `estrbnd.f90`, `kangang.f90` and
  `eangang.f90`, `kopbend.f90` and `eopbend.f90`, `kopdist.f90` and
  `eopdist.f90`, `kimprop.f90` and `eimprop.f90`, `kimptor.f90` and
  `eimptor.f90`, `ktors.f90` and `etors.f90`, `kpitors.f90` and
  `epitors.f90`, `kstrtor.f90` and `estrtor.f90`, `kangtor.f90` and
  `eangtor.f90`, `ktortor.f90` and `etortor.f90`; the units and anharmonic
  coefficients in `prmkey.f90` and `initprm.f90`.
- GPU: the same parameter routines, the `e*1.gpu.f90` and `e*3.gpu.f90`
  drivers and the kernels `ker_bond.inc.f90`, `ker_angle.inc.f90`,
  `ker_urey.inc.f90`, `ker_strbnd.inc.f90`, `ker_opbend.inc.f90`,
  `ker_tors.inc.f90`, `ker_strtor.inc.f90`, `ker_angtor.inc.f90` and
  `ker_tortor.inc.f90`; `eangang1.f90` and `eopdist1.f90` on the host.
- MMFF94 (both codes): `kbondm`, `kanglem`, `kstrbndm`, `kopbendm`, `ktorsm`
  and `kchargem` in the parameter routines, the `MMFF*` lines in
  `readprm.f90`; `ANGLEPS` in `kangle.f90` (`initialize_angleps`).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
