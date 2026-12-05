---
owner: Louis Lagardère
status: reviewed
---

# Repulsion and dispersion (HIPPO)

The HIPPO force field replaces the van der Waals term by two physically
motivated terms: an anisotropic Pauli repulsion built on the atomic
multipoles, and a damped dispersion. Both are turned on by the presence of
their parameters; they are usually combined with charge penetration
({doc}`amoebaplus`).

:::{note}
The GPU code does not implement these two terms: it stops when the
parameter file turns either of them on. {kw}`REPULSIONTERM` `NONE` and
{kw}`DISPERSIONTERM` `NONE` turn them off.
:::

## Pauli repulsion

{avail}`repel`

Pauli repulsion is proportional to the square of the overlap of the valence
densities of two atoms. Following Rackers and Ponder {cite:p}`Rackers2019`,
each atom carries a size $K_i$, a damping exponent $\alpha_i$ and repulsion
multipoles: the valence charge $-N_i$ (minus its number of valence
electrons), and the permanent dipole and quadrupole of its {kw}`MULTIPOLE`
parameters. The pair energy is

$$
E_{\mathrm{rep}} = \sum_{i<j} s_{ij}\, S(r_{ij})\, K_i K_j\,
\hat{V}_i \hat{V}_j\, \frac{\mathcal{S}^2_{ij}(r_{ij})}{r_{ij}}
$$ (repel)

where $\hat{V}_i$ is the multipole operator {eq}`mpole-operator` of the
repulsion multipoles and $\mathcal{S}^2_{ij}/r$ stands for the kernels of
orders $r^{-1}$ to $r^{-11}$ obtained from the overlap of two Slater
densities of exponents $\alpha_i$ and $\alpha_j$ (equal or different). $s_{ij}$
are the scale factors of bonded neighbours and $S$ the switching function
{eq}`switch-taper`.

```{keyword} REPULSION
:type: parameter line: atom class, size, damping exponent, valence electrons
:default: none
:units: (kcal/mol)^½ Å^½, Å⁻¹, e
:avail: repel
$K_i$, $\alpha_i$ and $N_i$ of an atom class; a negative index gives the
values of a single atom.
```

```{keyword} REPULSIONTERM
:type: none, NONE or ONLY
:default: on
:avail: repel
Without a value, turns the repulsion term on. `NONE` turns it off, `ONLY`
turns off every other term.
```

```{keyword} REPULS-CUTOFF
:type: real
:default: 6.0
:units: Å
:avail: repel
Cutoff of the repulsion.
```

```{keyword} REPULS-TAPER
:type: real
:default: 0.90
:avail: repel
Start of the switching window: a fraction of {kw}`REPULS-CUTOFF` if below 1,
a distance in Å otherwise.
```

```{keyword} REP-12-SCALE
:type: real
:default: 0.0
:avail: repel
Scale factor $s_{ij}$ of the repulsion of 1-2 pairs.
```

```{keyword} REP-13-SCALE
:type: real
:default: 0.0
:avail: repel
Scale factor of 1-3 pairs.
```

```{keyword} REP-14-SCALE
:type: real
:default: 1.0
:avail: repel
Scale factor of 1-4 pairs.
```

```{keyword} REP-15-SCALE
:type: real
:default: 1.0
:avail: repel
Scale factor of 1-5 pairs.
```

```{citing} repel
```

## Damped dispersion

{avail}`disp`

$$
E_{\mathrm{disp}} = -\sum_{i<j} s_{ij}\, S(r_{ij})\,
\frac{C_i C_j}{r_{ij}^6}\, f_{\mathrm{damp}}(r_{ij})^2,
\qquad
f_{\mathrm{damp}} = \tfrac32 \lambda_5 - \tfrac12 \lambda_3
$$ (disp)

with $C_i C_j$ the $C_6$ coefficient of the pair and $\lambda_3$, $\lambda_5$
the overlap damping factors of two Slater densities. With $x = \alpha_i r$,
for equal exponents:

$$
\lambda_3 = 1 - \left(1 + x + \tfrac{x^2}{2} + \tfrac{7x^3}{48}
+ \tfrac{x^4}{48}\right) e^{-x}, \qquad
\lambda_5 = 1 - \left(1 + x + \tfrac{x^2}{2} + \tfrac{x^3}{6}
+ \tfrac{x^4}{24} + \tfrac{x^5}{144}\right) e^{-x}
$$ (disp-damp)

and for $\alpha_i \ne \alpha_j$, with $x_i = \alpha_i r$,
$t_i = \alpha_j^2/(\alpha_j^2 - \alpha_i^2)$ and
$t_j = \alpha_i^2/(\alpha_i^2 - \alpha_j^2)$:

$$
\begin{aligned}
\lambda_3 &= 1 - \sum_{k \in \{i,j\}} t_k^2 \left[\left(1 + x_k + \tfrac{x_k^2}{2}\right)
+ 2 t_{\bar{k}} (1 + x_k)\right] e^{-x_k} \\
\lambda_5 &= 1 - \sum_{k \in \{i,j\}} t_k^2 \left[\left(1 + x_k + \tfrac{x_k^2}{2}
+ \tfrac{x_k^3}{6}\right) + 2 t_{\bar{k}} \left(1 + x_k + \tfrac{x_k^2}{3}\right)\right] e^{-x_k}
\end{aligned}
$$ (disp-damp-unequal)

where $\bar{k}$ is the other atom of the pair.

```{keyword} DISPERSION
:type: parameter line: atom class, C6 factor, damping exponent
:default: none
:units: (kcal/mol)^½ Å³, Å⁻¹
:avail: disp
$C_i$ and $\alpha_i$ of an atom class; a negative index gives the values of
a single atom.
```

```{keyword} DISPERSIONTERM
:type: none, NONE or ONLY
:default: on
:avail: disp
Without a value, turns the dispersion term on. `NONE` turns it off, `ONLY`
turns off every other term. `DISPTERM` is a synonym.
```

```{keyword} DISP-CUTOFF
:type: real
:default: 9.0 (10¹² without a periodic box)
:units: Å
:avail: disp
Cutoff of the dispersion without Ewald summation.
```

```{keyword} DISP-TAPER
:type: real
:default: 0.90
:avail: disp
Start of the switching window: a fraction of {kw}`DISP-CUTOFF` if below 1,
a distance in Å otherwise.
```

```{keyword} DISP-12-SCALE
:type: real
:default: 0.0
:avail: disp
Scale factor $s_{ij}$ of the dispersion of 1-2 pairs.
```

```{keyword} DISP-13-SCALE
:type: real
:default: 0.0
:avail: disp
Scale factor of 1-3 pairs.
```

```{keyword} DISP-14-SCALE
:type: real
:default: 1.0
:avail: disp
Scale factor of 1-4 pairs.
```

```{keyword} DISP-15-SCALE
:type: real
:default: 1.0
:avail: disp
Scale factor of 1-5 pairs.
```

```{citing} disp
```

### Long-range dispersion

{avail}`disp-correction`

Without Ewald summation, the missing dispersion beyond the cutoff can be added
as a mean-field correction, as for the van der Waals term {eq}`vdw-lrc`,
with the undamped pair energy $-C_a C_b/r^6$.

```{keyword} DISP-CORRECTION
:type: flag
:default: off
:avail: disp-correction
Adds the long-range dispersion correction (without {kw}`DEWALD`).
```

With {kw}`DEWALD`, the $r^{-6}$ sum is instead computed by particle mesh
Ewald summation {cite:p}`Essmann1995`. The real space part, within
{kw}`DEWALD-CUTOFF` and with no switching, is

$$
E_{\mathrm{real}} = -\sum_{i<j} \frac{C_i C_j}{r_{ij}^6}
\left[e^{-a^2 r_{ij}^2}\left(1 + a^2 r_{ij}^2 + \tfrac12 a^4 r_{ij}^4\right)
+ s_{ij} f_{\mathrm{damp}}^2 - 1\right]
$$ (disp-ewald-real)

with $a$ the dispersion Ewald coefficient; the self term is
$+\tfrac{a^6}{12} \sum_i C_i^2$, and the reciprocal part is computed on a
grid like {eq}`ewald-recip`.

```{keyword} DEWALD
:type: flag
:default: off
:avail: disp
Computes the dispersion by particle mesh Ewald summation.
```

```{keyword} DEWALD-CUTOFF
:type: real
:default: 7.0
:units: Å
:avail: disp
Real space cutoff of the dispersion Ewald sum.
```

```{keyword} DEWALD-ALPHA
:type: real
:default: from DEWALD-CUTOFF
:units: Å⁻¹
:avail: disp
Dispersion Ewald coefficient $a$, by default chosen from the cutoff as for
{kw}`EWALD-ALPHA`.
```

```{keyword} DPME-GRID
:type: one or three integers
:default: 0.8 points per Å
:avail: disp
Grid of the dispersion PME, rounded up to an allowed FFT size; both PME terms
then use the larger of their two grids.
```

```{keyword} DPME-ORDER
:type: integer
:default: 4
:avail: disp
B-spline order of the dispersion PME. A single order is used for all the
PME terms (see {kw}`PME-ORDER`).
```

:::{dropdown} Implementation
- CPU: `krepel.f90` and `erepel.f90` (repulsion, with the damping in
  `damprep` of `damping.f90`, which evaluates the kernels of exponents
  that differ by less than 0.1 Å⁻¹ in quadruple precision, `damprep_q`), `kdisp.f90` and `edisp.f90` (dispersion,
  real space, PME and self terms), `evcorr.f90` (long-range correction,
  mode `DISP`), `kewald.f90` and `cutoffs.f90` (dispersion PME settings).
- GPU: `krepel.f90` and `kdisp.f90` read the parameters, then
  `mechanic.f90` stops the run.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
