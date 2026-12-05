---
owner: Louis Lagardère
status: reviewed
---

# Notation and units

## Units

Equations are written in the units of the parameter (`.prm`) and key (`.key`)
files, so that a parameter can be put in an equation as it is read.

| Quantity | Unit |
|---|---|
| energy | kcal/mol |
| distance | Å |
| time | ps (the time step is given in fs on the command line of `dynamic`) |
| mass | g/mol (amu) |
| charge | elementary charge $e$ |
| angle | degree in the parameter files, radian in the equations |
| temperature | K |
| pressure | atm |
| multipoles (`.prm`) | atomic units ($e$, $e\,a_0$, $e\,a_0^2$), converted to $e$, $e$ Å, $e$ Å² on input |
| dipoles (output) | Debye |

A page states it explicitly when a method uses other units (for instance eV
for some machine learning potentials).

## Symbols

| Symbol | Meaning |
|---|---|
| $\mathbf{r}_i$ | position of atom $i$ |
| $\mathbf{r}_{ij} = \mathbf{r}_j - \mathbf{r}_i$, $r_{ij} = \lVert\mathbf{r}_{ij}\rVert$ | separation of atoms $i$ and $j$ (minimum image under periodic boundary conditions) |
| $q_i$, $\boldsymbol{\mu}_i$, $\boldsymbol{\Theta}_i$ | permanent charge, dipole and quadrupole of atom $i$ |
| $\boldsymbol{\mu}^{\mathrm{ind}}_i$, $\alpha_i$ | induced dipole and polarizability of atom $i$ |
| $f$ | electric conversion factor $\kw{ELECTRIC}/\kw{DIELECTRIC}$, 332.063714 kcal Å/(mol $e^2$) by default |
| $\lambda$, $\lambda_{\mathrm{vdw}}$, $\lambda_{\mathrm{ele}}$ | alchemical coupling parameters |
| $r_c$, $r_t$ | cutoff and start of the switching window (taper) of a term |
| $S(r)$ | switching function, {eq}`switch-taper` |
| $s_{ij}$ | scale factor of the interaction of bonded neighbours (1-2, ..., 1-5 pairs) |
| $V$ | volume of the periodic cell |
| $\alpha$ | Ewald coefficient (Å⁻¹) |
| $\mathbf{m}$ | reciprocal lattice vector |

Sums $\sum_{i<j}$ run over the pairs of atoms within the cutoff of the term.

## Cutoffs and switching

Pairwise short-range terms are switched off smoothly between $r_t$ and $r_c$:
the pair energy is multiplied by

$$
S(r) =
\begin{cases}
1 & r \le r_t \\
1 - 10x^3 + 15x^4 - 6x^5, \quad x = \dfrac{r - r_t}{r_c - r_t} & r_t < r < r_c \\
0 & r \ge r_c
\end{cases}
$$ (switch-taper)

the quintic that goes from 1 to 0 with continuous first and second
derivatives. Each term has its own cutoff and taper keywords (for example
{kw}`VDW-CUTOFF` and {kw}`VDW-TAPER`); a taper value below 1 is a fraction
of the cutoff, a value of 1 or more is a distance in Å.

### Global cutoff keywords

{kw}`CUTOFF` and {kw}`TAPER` set the cutoffs and tapers of several terms at
once. The key file is read in order and the last line wins: `CUTOFF 12`
after `VDW-CUTOFF 10` gives a van der Waals cutoff of 12 Å, while
`VDW-CUTOFF 10` after `CUTOFF 12` keeps 10 Å for the van der Waals term only.
Both codes require Ewald summation ({kw}`EWALD`), so the charge and multipole
cutoffs are then always replaced by {kw}`EWALD-CUTOFF`, and the dispersion
cutoff by {kw}`DEWALD-CUTOFF` with Ewald dispersion, whatever their own
keywords say; the taper fractions are converted to distances after that.

```{keyword} CUTOFF
:type: real
:default: none (each term keeps its own default)
:units: Å
:avail: cutoffs
Sets {kw}`VDW-CUTOFF`, {kw}`EWALD-CUTOFF`, {kw}`MPOLE-CUTOFF`,
{kw}`DISP-CUTOFF`, {kw}`REPULS-CUTOFF` and {kw}`CHGTRN-CUTOFF` to the same
value. It does not set {kw}`CHG-CUTOFF` (which follows
{kw}`EWALD-CUTOFF` anyway), {kw}`DEWALD-CUTOFF`, the short cutoffs of the
RESPA1 integrators nor {kw}`MLPOT-CUTOFF`.
```

```{keyword} TAPER
:type: real
:default: none (each term keeps its own default)
:avail: cutoffs
Sets the start of the switching window of the van der Waals, dispersion,
repulsion, charge transfer, charge and multipole terms ({kw}`VDW-TAPER`,
{kw}`DISP-TAPER`, {kw}`REPULS-TAPER`, {kw}`CHGTRN-TAPER`,
{kw}`MPOLE-TAPER`) to the same value, a fraction of the cutoff of each term
if below 1, a distance in Å otherwise.
```

```{keyword} MPOLE-CUTOFF
:type: real
:default: 9.0 (10¹² without a periodic box)
:units: Å
:avail: mpole
Cutoff of the permanent multipoles. It has no effect: with the Ewald
summation that both codes require, the real space multipole and polarization
sums use {kw}`EWALD-CUTOFF`. Both codes print a notice when it is given.
```

```{keyword} MPOLE-TAPER
:type: real
:default: 0.65
:avail: mpole
Start of the switching window of the permanent multipoles (fraction of the
cutoff if below 1). It has no effect with Ewald summation, whose real space
sums are not switched; both codes print a notice when it is given.
```

```{keyword} CHG-CUTOFF
:type: real
:default: 9.0 (10¹² without a periodic box)
:units: Å
:avail: charge
Cutoff of the fixed point charges. Like {kw}`MPOLE-CUTOFF`, it is replaced
by {kw}`EWALD-CUTOFF`. The CPU code also reads it as `CHARGE-CUTOFF`, and
reads `CHARGE-TAPER` for the charge taper (default 0.65); the GPU code has no
charge taper keyword, only {kw}`TAPER` sets it. Neither taper has an effect
with Ewald summation. Both codes print a notice when one of these keywords is
given.
```

```{keyword} TRUNCATE
:type: flag
:default: off
:avail: truncate
Turns the switching off: every term is cut sharply at its cutoff, the energy
being discontinuous there. With {kw}`VDW-CORRECTION`, the long-range
correction {eq}`vdw-lrc` is then integrated from the cutoff.
```

:::{dropdown} Implementation
- CPU: `switch.f90` (coefficients $c_0, \dots, c_5$ of $S(r)$ written as a
  polynomial in $r$), `cutoffs.f90` (defaults, conversion of the taper
  fractions).
- GPU: `switch.f90`, `cutoffs.f90`.
:::
