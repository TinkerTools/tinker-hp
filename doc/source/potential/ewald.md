---
owner: Louis Lagardère
status: reviewed
---

# Ewald summation

{avail}`ewald`

Tinker-HP computes the electrostatic interactions of periodic systems with
the smooth particle mesh Ewald method (PME)
{cite:p}`Darden1993,Essmann1995`, extended to multipoles
{cite:p}`Sagui2004`. PME is required: a run stops if the key file has no
{kw}`EWALD` keyword.

```{keyword} EWALD
:type: flag
:default: off (required)
:avail: ewald
Computes the electrostatics by particle mesh Ewald summation. Every
Tinker-HP run needs it.
```

## Ewald decomposition

The sum of {eq}`ele-energy` over all pairs and their periodic images is split
into a short-range real space sum, a smooth reciprocal space sum and a self
term:

$$
E_{\mathrm{ele}} = E_{\mathrm{real}} + E_{\mathrm{recip}} + E_{\mathrm{self}}
\;\bigl(+\, E_{\mathrm{surf}}\bigr)
$$ (ewald-sum)

The real space sum runs over the pairs closer than the Ewald cutoff $r_c$,
with no switching:

$$
E_{\mathrm{real}} = f \sum_{i<j,\; r_{ij} < r_c} \hat{M}_i \hat{M}_j
\left[\frac{\operatorname{erfc}(\alpha r_{ij})}{r_{ij}}
+ \frac{s_{ij} - 1}{r_{ij}}\right]
$$ (ewald-real)

where $\hat{M}_i$ is the multipole operator {eq}`mpole-operator` (the charge
$q_i$ for point charges) and the second term removes the scaled fraction of
the interactions of bonded neighbours, which the reciprocal sum includes in
full. The reciprocal space sum is

$$
E_{\mathrm{recip}} = \frac{f}{2\pi V} \sum_{\mathbf{m} \ne 0}
\frac{\exp(-\pi^2 m^2/\alpha^2)}{m^2}\, \bigl|\tilde\rho(\mathbf{m})\bigr|^2
$$ (ewald-recip)

with $\mathbf{m}$ the reciprocal lattice vectors, $V$ the volume of the cell
and the structure factor

$$
\tilde\rho(\mathbf{m}) = \sum_j \Bigl(q_j + 2\pi i\, \boldsymbol{\mu}_j \cdot \mathbf{m}
- \frac{4\pi^2}{3}\, \mathbf{m} \cdot \boldsymbol{\Theta}_j \cdot \mathbf{m}\Bigr)
e^{2\pi i\, \mathbf{m} \cdot \mathbf{r}_j}
$$ (ewald-structure)

The $\mathbf{m} = 0$ term is left out: a cell with a net charge $Q$ is
implicitly neutralized by a uniform background charge, whose energy
$-\pi f Q^2/(2V\alpha^2)$ is not added.

The self term removes the interaction of each atom with its own
Gaussian screening charge:

$$
E_{\mathrm{self}} = -\frac{f \alpha}{\sqrt{\pi}} \sum_i \left(q_i^2
+ \frac{2\alpha^2}{3}\, \lVert\boldsymbol{\mu}_i\rVert^2
+ \frac{8\alpha^4}{45}\, \boldsymbol{\Theta}_i : \boldsymbol{\Theta}_i\right)
$$ (ewald-self)

```{keyword} EWALD-CUTOFF
:type: real
:default: 7.0
:units: Å
:avail: ewald
Real space cutoff $r_c$ of {eq}`ewald-real`. The {kw}`CUTOFF` keyword sets it
together with the cutoffs of the other terms.
```

With Ewald summation, {kw}`CHG-CUTOFF`, {kw}`MPOLE-CUTOFF` and the charge and
multipole tapers have no effect: the real space sums of these terms use
{kw}`EWALD-CUTOFF`, without switching.

```{keyword} EWALD-ALPHA
:type: real
:default: from EWALD-CUTOFF
:units: Å⁻¹
:avail: ewald
Ewald coefficient $\alpha$ of the charges and permanent multipoles. By
default it is chosen so that
$\operatorname{erfc}(\alpha r_c)/r_c = 10^{-8}$ Å⁻¹, which makes the real
space sum negligible beyond the cutoff. The polarization keeps the
coefficient derived from {kw}`EWALD-CUTOFF` unless {kw}`PEWALD-ALPHA` is
given.
```

## Particle mesh

PME evaluates the structure factor {eq}`ewald-structure` by spreading the multipoles on a regular grid of
$K_1 \times K_2 \times K_3$ points with cardinal B-splines of order $p$, and
computing the reciprocal sum with fast Fourier transforms
{cite:p}`Essmann1995`. The error decreases with a finer grid and a higher
order.

Along each cell vector of length $L_d$, the grid has by default the
smallest size $K_d \ge 1.2\, L_d$ (1.2 points per Å) among the sizes the FFT
handles efficiently: even numbers whose prime factors are 2, 3 and 5, from
16 to 864. With PME for dispersion, both terms use the larger of the two
grids.

```{keyword} PME-GRID
:type: one or three integers
:default: 1.2 points per Å
:avail: ewald
Grid sizes $K_1, K_2, K_3$ (one value sets all three). Each is rounded up to
the next allowed FFT size.
```

```{keyword} PME-ORDER
:type: integer
:default: 5
:avail: ewald
B-spline order $p$. A single order is used for all the PME terms: the
largest of `PME-ORDER`, `PPME-ORDER` (polarization, 5 by default) and
`DPME-ORDER` (dispersion, 4 by default). Lowering it below 5 therefore
also needs `PPME-ORDER`.
```

:::{warning}
On the GPU, keep the order at 5, or set {kw}`RUN-MODE` `LEGACY`. The CUDA
kernels of the reciprocal space are compiled for order 5 only. These
kernels are used in the `ADAPTED` mode ({doc}`../getting-started/running`),
the default in mixed precision.
:::

## Boundary condition

By default the system is surrounded by a conductor ("tinfoil" boundary) and
{eq}`ewald-sum` has no surface term. With {kw}`EWALD-BOUNDARY`, it is
surrounded by vacuum, which adds the energy of the dipole of the cell:

$$
E_{\mathrm{surf}} = \frac{2\pi f}{3V}
\Bigl\lVert \sum_i \bigl(q_i \mathbf{r}_i + \boldsymbol{\mu}_i\bigr) \Bigr\rVert^2
$$ (ewald-surf)

```{keyword} EWALD-BOUNDARY
:type: flag
:default: off (tinfoil)
:avail: ewald-boundary
Vacuum boundary condition: adds the surface term {eq}`ewald-surf`. The GPU
code does not implement it and stops when it is requested.
```

```{citing} ewald
```

:::{dropdown} Implementation
- CPU: `kewald.f90` (defaults, $\alpha$ from the cutoff in `ewaldcof`, grid
  sizes), `cutoffs.f90` ({kw}`EWALD`, {kw}`EWALD-CUTOFF`), `pmestuff.f90`
  (B-spline spreading and gathering), the reciprocal and self parts in
  `echarge.f90` and `empole.f90`. The FFTs use 2DECOMP&FFT, distributed
  over the processes of the reciprocal space.
- GPU: `kewald.f90`, `cutoffs.f90`, `pmestuff.gpu.f90` and `pmestuff.cu.f90`
  (CUDA), with the energy routines of {doc}`electrostatics`.
- Without a periodic box, the codes build a cubic box around the system,
  of edge $2(r_{\max} + \max(r_c, r_c^{\mathrm{disp}}))$ on the CPU, with
  $r_c^{\mathrm{disp}}$ the {kw}`DEWALD-CUTOFF`, and $2(r_{\max} + r_c)$ on
  the GPU, and use no surface term; the default grids then have 0.7 points
  per Å.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
