---
owner: Louis Lagardère
status: reviewed
---

# Polarization

{avail}`polar`

Polarizable force fields such as AMOEBA put an isotropic polarizability
$\alpha_i$ on each atom. The electric field induces on it a dipole
$\boldsymbol{\mu}^{\mathrm{ind}}_i$, which in turn polarizes the other atoms:
the induced dipoles are the solution of a linear system, solved iteratively
at every step.

```{keyword} POLARIZETERM
:type: none, NONE or ONLY
:default: on
:avail: polar
Without a value, turns the polarization term on. `NONE` turns it off, `ONLY`
turns off every other term.
```

```{keyword} POLARIZATION
:type: MUTUAL
:default: MUTUAL
:avail: polar
Polarization model. Only mutual polarization is implemented; any other value
(for instance `DIRECT`) stops the run.
```

## Induced dipoles

The induced dipoles satisfy

$$
\boldsymbol{\mu}^{\mathrm{ind}}_i = \alpha_i \Bigl(\mathbf{E}^{\mathrm{perm}}_i
+ \sum_{j \ne i} u_{ij}\, \mathbf{T}_{ij}\, \boldsymbol{\mu}^{\mathrm{ind}}_j\Bigr)
$$ (polar-induce)

where $\mathbf{E}^{\mathrm{perm}}_i$ is the field of the permanent multipoles
at atom $i$ and $\mathbf{T}_{ij}$ the damped dipole field tensor

$$
\mathbf{T}_{ij}\, \boldsymbol{\mu} = \frac{3\lambda_5\,
(\boldsymbol{\mu} \cdot \hat{\mathbf{r}}_{ij})\, \hat{\mathbf{r}}_{ij}
- \lambda_3\, \boldsymbol{\mu}}{r_{ij}^3}
$$ (polar-tensor)

Written for all atoms at once, {eq}`polar-induce` is the linear system
$(\boldsymbol{\alpha}^{-1} - \mathbf{T})\,\boldsymbol{\mu}^{\mathrm{ind}}
= \mathbf{E}^{\mathrm{perm}}$, of dimension $3N$, solved by the methods of
{ref}`polar-solvers`.

The polarization energy is

$$
E_{\mathrm{pol}} = -\frac{f}{2} \sum_i
\boldsymbol{\mu}^{\mathrm{ind}(d)}_i \cdot \mathbf{E}^{\mathrm{perm}(p)}_i
$$ (polar-energy)

for converged dipoles. Two sets of dipoles are solved,
$\boldsymbol{\mu}^{(d)}$ and $\boldsymbol{\mu}^{(p)}$, which differ by the
scaling of the permanent field of bonded neighbours ({ref}`polar-scaling`).
For converged dipoles the energy equals
$-\frac{f}{2}\, \mathbf{E}^{(d)} \cdot \mathbf{A}^{-1} \mathbf{E}^{(p)}$, with
$\mathbf{A} = \boldsymbol{\alpha}^{-1} - \mathbf{T}$, so that its gradient
involves both sets of dipoles but none of their derivatives.

All the fields and the mutual interactions are computed by Ewald summation
({doc}`ewald`), the induced dipoles entering the sums as point dipoles.

```{keyword} PEWALD-ALPHA
:type: real
:default: from EWALD-CUTOFF
:units: Å⁻¹
:avail: polar
Ewald coefficient of the polarization. By default it is the value that
{kw}`EWALD-CUTOFF` gives the permanent multipoles, not changed by
{kw}`EWALD-ALPHA`; in a cell whose smallest edge $L$ is below 6 Å it is
increased to $\alpha + (1 - \alpha)(6 - L)/2$, and the PME grid to at least
64 points.
```

```{keyword} PPME-ORDER
:type: integer
:default: 5
:avail: polar
B-spline order of the polarization PME. A single order is used for all the
PME terms (see {kw}`PME-ORDER`).
```

## Parameters and Thole damping

```{keyword} POLARIZE
:type: parameter line: atom type, polarizability, Thole value, group atom types
:default: none
:units: Å³
:avail: polar
Polarizability $\alpha_i$ and Thole value $a_i$ of an atom type, followed by
the atom types that belong to the same polarization group when bonded to it
({ref}`polar-scaling`).
```

The interactions between dipoles at short range are damped, following
Thole {cite:p}`Thole1981`, as if each dipole were spread over a smeared
charge distribution. With

$$
v = a_{ij} \left(\frac{r_{ij}}{(\alpha_i \alpha_j)^{1/6}}\right)^{3}
$$ (polar-thole-v)

the damping factors of {eq}`polar-tensor` are

$$
\lambda_3 = 1 - e^{-v}, \qquad
\lambda_5 = 1 - (1 + v)\, e^{-v}, \qquad
\lambda_7 = 1 - \left(1 + v + \tfrac35 v^2\right) e^{-v}
$$ (polar-thole)

($\lambda_7$ damps the quadrupole field). The pair Thole value is
$a_{ij} = \min(a_i, a_j)$, or $\max(a_i, a_j)$ when the minimum is zero,
unless a {kw}`POLPAIR` line gives it. The same factors damp the permanent
field $\mathbf{E}^{\mathrm{perm}}$ and the mutual interactions.

:::{note}
The GPU code has no {kw}`POLPAIR`. In most of its kernels (permanent field, mutual
interactions, energy), the GPU code takes $a_{ij} = \min(a_i, a_j)$ even
when it is zero, so that a pair with one zero Thole value is not damped.
:::

```{keyword} POLPAIR
:type: parameter line: atom type, atom type, Thole value
:default: none
:avail: polar-polpair
Thole value $a_{ij}$ of a pair of atom types, replacing the combination rule.
```

```{citing} polar
```

(polar-scaling)=
## Polarization groups and scaling

Atoms are gathered into polarization groups: an atom and its bonded
neighbours whose types are listed on its {kw}`POLARIZE` line belong to the
same group (for instance a peptide unit or a water molecule). Groups are
then related like atoms: 1-1 (same group), 1-2 (groups bonded to each
other), and so on. Three sets of scale factors use this information:

- $d$ scales the permanent field of $\boldsymbol{\mu}^{(d)}$, by group
  relation: the dipoles do not feel the permanent multipoles of their own
  group;
- $p$ scales the permanent field of $\boldsymbol{\mu}^{(p)}$ and of the
  energy {eq}`polar-energy`, by bonds, with separate values for the bonded
  pairs within one group;
- $u_{ij}$ in {eq}`polar-induce` scales the mutual interactions, by group
  relation.

A value above 1 is read as its inverse.

```{keyword} DIRECT-11-SCALE
:type: real
:default: 0.0
:avail: polar
Scale factor $d$ of the permanent field between atoms of the same group.
```

```{keyword} DIRECT-12-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $d$ between atoms of 1-2 groups.
```

```{keyword} DIRECT-13-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $d$ between atoms of 1-3 groups.
```

```{keyword} DIRECT-14-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $d$ between atoms of 1-4 groups.
```

```{keyword} POLAR-12-SCALE
:type: real
:default: 0.0
:avail: polar
Scale factor $p$ of 1-2 pairs (bonded atoms) in different groups.
```

```{keyword} POLAR-13-SCALE
:type: real
:default: 0.0
:avail: polar
Scale factor $p$ of 1-3 pairs in different groups.
```

```{keyword} POLAR-14-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $p$ of 1-4 pairs in different groups.
```

```{keyword} POLAR-15-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $p$ of 1-5 pairs in different groups.
```

```{keyword} POLAR-12-INTRA
:type: real
:default: 0.0
:avail: polar
Scale factor $p$ of 1-2 pairs within one group.
```

```{keyword} POLAR-13-INTRA
:type: real
:default: 0.0
:avail: polar
Scale factor $p$ of 1-3 pairs within one group.
```

```{keyword} POLAR-14-INTRA
:type: real
:default: 0.5
:avail: polar
Scale factor $p$ of 1-4 pairs within one group. When its scaling
workspace is too large, the GPU code switches to a routine that multiplies
the factor of {kw}`POLAR-14-SCALE` by this one for these pairs instead of
replacing it, and stops if {kw}`POLAR-12-INTRA`, {kw}`POLAR-13-INTRA` or
{kw}`POLAR-15-INTRA` differ from the matching `-SCALE` value, or with
charge penetration; the defaults give the same result.
```

```{keyword} POLAR-15-INTRA
:type: real
:default: 1.0
:avail: polar
Scale factor $p$ of 1-5 pairs within one group.
```

```{keyword} MUTUAL-11-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $u_{ij}$ of the mutual interactions within one group.
```

```{keyword} MUTUAL-12-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $u_{ij}$ between 1-2 groups.
```

```{keyword} MUTUAL-13-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $u_{ij}$ between 1-3 groups.
```

```{keyword} MUTUAL-14-SCALE
:type: real
:default: 1.0
:avail: polar
Scale factor $u_{ij}$ between 1-4 groups.
```

```{keyword} D-EQUALS-P
:type: flag
:default: off
:avail: polar
Uses the $p$ scaling for both fields, so that the two sets of dipoles are
equal. The CPU code then solves a single set; the GPU code still solves two.
```

(polar-solvers)=
## Solvers

{eq}`polar-induce` is solved iteratively at each step, starting from a guess
(the predictor below in molecular dynamics). The cost of the polarization
is the number of iterations times the cost of a matrix-vector product, which
is a PME computation.

```{keyword} POLAR-ALG
:type: 1, 2, 3 or 5
:default: 1
:avail: polar
Solver of the induced dipoles: 1 preconditioned conjugate gradient, 2
Jacobi/DIIS, 3 truncated conjugate gradient, 5 divide and conquer
Jacobi/DIIS. The GPU code stops on 2 and 3, and on 5 in the cases given
below.
```

```{keyword} POLAR-EPS
:type: real
:default: 1e-5
:avail: polar
Convergence threshold of the iterative solvers (see below). In NVE
molecular dynamics, the GPU code sets it to $10^{-6}$ by default.
```

```{keyword} POLAR-ITER
:type: integer
:default: 500
:avail: polar
Maximum number of iterations of the solver.
```

```{keyword} POLAR-GUESS
:type: integer
:default: 0
:avail: polar
Initial dipoles when the predictor is not used: 0 for
$\alpha_i \mathbf{E}^{\mathrm{perm}}_i$, any other value for the dipoles of
the previous step.
```

```{keyword} POLAR-PRT
:type: integer
:default: 0
:avail: polar
Output of the solver: 1 prints the convergence summary, 2 adds every
iteration and timings, 3 prints the induced dipoles
$\boldsymbol{\mu}^{(d)}$, 4 also the dipoles $\boldsymbol{\mu}^{(p)}$. The CPU code also
accepts the Tinker 8 spelling `POLAR-PRINT`.
```

### Preconditioned conjugate gradient

{avail}`polar-pcg`

The default solver {cite:p}`Lipparini2014`. It stops when the preconditioned
residual $\mathbf{r}$ satisfies
$\sqrt{\mathbf{r} \cdot \mathbf{P}\mathbf{r} / 3N} < $ {kw}`POLAR-EPS`. The
CPU preconditioner is sparse,
$\mathbf{P} = c\,\boldsymbol{\alpha} + \boldsymbol{\alpha}\,
\mathbf{T}_{\mathrm{near}}\, \boldsymbol{\alpha}$, the first-order expansion
of the inverse of the polarization matrix (for $c = 1$), with
$\mathbf{T}_{\mathrm{near}}$ restricted to the pairs within
{kw}`USOLVE-CUTOFF` and $c$ = {kw}`USOLVE-ACCEL`. If it is not positive
definite, or the solve does not converge within {kw}`POLAR-ITER`, the solve
starts again with the diagonal preconditioner
$\mathbf{P} = \boldsymbol{\alpha}$, kept for the rest of the run. The GPU
code always uses the diagonal preconditioner.

```{keyword} USOLVE-CUTOFF
:type: real
:default: 4.5
:units: Å
:avail: polar-pcg-sparse
Cutoff of the sparse preconditioner.
```

```{keyword} USOLVE-DIAGONAL
:type: flag
:default: off
:avail: polar-pcg-sparse
Uses the diagonal preconditioner (equivalent to `USOLVE-CUTOFF 0`).
```

```{keyword} USOLVE-ACCEL
:type: real
:default: 1.0
:avail: polar-pcg-sparse
Factor $c$ of the polarizabilities on the diagonal of the sparse
preconditioner (2 in Tinker 8).
```

### Jacobi/DIIS

{avail}`polar-jacobi`

Jacobi iterations accelerated by direct inversion in the iterative subspace
(DIIS) {cite:p}`Lipparini2014`. It stops when the root mean square change of
the dipoles between two iterations is below {kw}`POLAR-EPS`. The GPU code
stops when this solver is requested.

### Divide and conquer Jacobi/DIIS

{avail}`polar-dc`

The atoms are split into blocks whose internal interactions are solved
exactly, and the Jacobi/DIIS iterations run over the blocks. The GPU code
builds the blocks on a grid only (not by k-means), and stops when this
solver is requested with {kw}`PME-PROCS` or a RESPA1 integrator (`RESPA1`,
`BAOABRESPA1`).

```{keyword} CLUSTER-ALG
:type: 1 or 2
:default: 2
:avail: polar-dc
Algorithm that builds the blocks: 1 k-means clustering (CPU only; the GPU
code stops with it), 2 blocks of a spatial grid.
```

```{keyword} BLOCK-SIZE
:type: integer
:default: 60
:avail: polar-dc
Number of atoms per block.
```

```{keyword} NO-COM-DIIS
:type: 0 or 1
:default: 0
:avail: polar-dc
With 1, each process builds its own DIIS extrapolation instead of a global
one.
```

```{keyword} PRECOMPUTE
:type: 0 or 1
:default: 0
:avail: polar-dc-precompute
With 1, stores the dipole interaction tensors of the pairs once per solve
and reuses them in the iterations instead of recomputing them. The CPU code
reads the keyword but has no such variant, and prints a notice. The GPU code
does not support it and stops with {kw}`POLAR-ALG` 5.
```

### Truncated conjugate gradient

{avail}`polar-tcg`

The truncated conjugate gradient (TCG) does a fixed number of conjugate
gradient steps (1 or 2) instead of iterating to convergence. The energy and
its gradient are those of the truncated expansion, computed analytically, so
they are exactly consistent and the dynamics does not drift, at a fixed and
lower cost {cite:p}`Aviat2017`. No polarization virial is computed: with
a barostat, TCG imposes the Monte Carlo barostat, and the printed pressure
misses the polarization part. TCG stops with charge penetration. The GPU
code does not implement TCG and stops when it is requested.

```{keyword} TCGORDER
:type: 1 or 2
:default: 2
:avail: polar-tcg
Number of conjugate gradient steps.
```

```{keyword} TCGPREC
:type: 0 or 1
:default: 1
:avail: polar-tcg
Uses the diagonal preconditioner.
```

```{keyword} TCGGUESS
:type: 0 or 1
:default: 0
:avail: polar-tcg
Starts from $\alpha_i \mathbf{E}^{\mathrm{perm}}_i$ instead of zero.
```

```{keyword} TCG-GUESS
:type: flag
:default: off
:avail: polar-tcg
Tinker 8 spelling of `TCGGUESS 1`.
```

```{keyword} TCG-NOGUESS
:type: flag
:default: off
:avail: polar-tcg
Tinker 8 spelling of `TCGGUESS 0` (the default).
```

```{keyword} TCGPEEK
:type: 0 or 1
:default: 1
:avail: polar-tcg
Adds a final Jacobi "peek" step scaled by {kw}`TCGOMEGA`. It has no effect,
and is skipped, with {kw}`TCGPREC` and without {kw}`TCGGUESS`.
```

```{keyword} TCGOMEGA
:type: real
:default: 1.0
:avail: polar-tcg
Scaling of the peek step.
```

```{keyword} TCGOMEGAFIT
:type: flag
:default: off
:avail: polar-tcg
With the peek step, fits {kw}`TCGOMEGA` every {kw}`TCGOMEGAFITFREQ` steps so
that the TCG energy matches that of the conjugate gradient converged to
$10^{-10}$.
```

```{keyword} TCGOMEGAFITFREQ
:type: integer
:default: 1000
:avail: polar-tcg
Number of steps between two fits of {kw}`TCGOMEGAFIT`.
```

```{keyword} TCG-PEEK
:type: real
:default: none
:avail: polar-tcg
Tinker 8 spelling: turns the peek step on (`TCGPEEK 1`) and sets
{kw}`TCGOMEGA` to the value given.
```

With the RESPA1 integrators, the short-range induced dipoles solved with
TCG ({kw}`POLAR-ALGSHORT` 3) have their own settings. {kw}`TCGORDER`,
{kw}`TCGPREC`, {kw}`TCGGUESS`, {kw}`TCGPEEK` and {kw}`TCGOMEGA` also set
their short-range counterpart, so a `*SHORT` keyword must come after the
corresponding long-range one in the key file. The Tinker 8 spellings set
both.

```{keyword} TCGORDERSHORT
:type: 1 or 2
:default: 1, or TCGORDER
:avail: polar-tcg
Number of conjugate gradient steps of the short-range solve.
```

```{keyword} TCGPRECSHORT
:type: 0 or 1
:default: 1, or TCGPREC
:avail: polar-tcg
Diagonal preconditioner of the short-range solve.
```

```{keyword} TCGGUESSSHORT
:type: 0 or 1
:default: 0, or TCGGUESS
:avail: polar-tcg
Starting guess $\alpha_i \mathbf{E}^{\mathrm{perm}}_i$ of the short-range
solve.
```

```{keyword} TCGPEEKSHORT
:type: 0 or 1
:default: 0, or TCGPEEK
:avail: polar-tcg
Peek step of the short-range solve; skipped, like {kw}`TCGPEEK`, with
{kw}`TCGPRECSHORT` and without {kw}`TCGGUESSSHORT`.
```

```{keyword} TCGOMEGASHORT
:type: real
:default: 1.0, or TCGOMEGA
:avail: polar-tcg
Scaling of the short-range peek step.
```

## Predictor

{avail}`polar-predict`

In molecular dynamics, the initial dipoles of the solver are extrapolated
from those of the previous steps, which reduces the number of iterations.
The default is the always stable predictor-corrector (ASPC) of Kolafa
{cite:p}`Kolafa2004`.

```{keyword} POLAR-PREDICT
:type: ASPC, GEAR, LSQR, SVLS or NONE
:default: ASPC
:avail: polar-predict
Predictor of the induced dipoles in molecular dynamics: ASPC, Gear
extrapolation, least squares fit (LSQR) of the previous dipoles, or none.
Without a value, the CPU code uses ASPC and the GPU code LSQR. The GPU code
also has `SVLS` ({avail}`polar-predict-svls`). Both codes select LSQR for
any value they do not recognise (`SVLS` included on the CPU).
```

```{keyword} POLAR-PREDICT-DIM
:type: integer
:default: 6
:avail: polar-predict-dim
Number of previous sets of dipoles kept by the LSQR and SVLS predictors: 6
by default (5 with SVLS), 2 with the RESPA1 integrators, at most 32. The GPU
ASPC coefficients go up to 7 sets only. The CPU code always keeps 7.
```

```{citing} polar-predict
```

:::{dropdown} Implementation
- CPU: `kpolar.f90` (parameters, groups, Thole pair values), `damping.f90`
  (Thole factors), `polfield.f90` (permanent field), `induce.f90` (solvers,
  preconditioners, predictor), `epolar.f90` (energy and gradient), the TCG
  in `epolar1tcg*.f90` and `tcgstuff.f90`, the divide and conquer blocks in
  `cluster.f90`; `prmkey.f90`, `initprm.f90` and `mdinit.f90` (keywords and
  defaults).
- GPU: `kpolar.f90` (with the refusals of the solvers), `newinduce_pme2.gpu.f90` and `dcinduce_pme2.gpu.f90` (solvers), `epolar1.gpu.f90`
  and `epolar3.gpu.f90` (energy and gradient), with CUDA kernels.
- The predictor is turned on by default only in molecular dynamics
  (`mdinit.f90`).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
