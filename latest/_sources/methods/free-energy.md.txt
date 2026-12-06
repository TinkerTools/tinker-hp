---
owner: Louis Lagardère
status: reviewed
---

# Alchemical free energies

{avail}`alchemy`

Alchemical free energy calculations (solvation, binding) switch off the
interactions of a group of atoms, the "ligand", with the rest of the system,
through a coupling parameter $\lambda$ that goes from 1 (fully coupled) to 0
(decoupled). Tinker-HP scales the van der Waals and the electrostatic
interactions with separate parameters $\lambda_{\mathrm{vdw}}$ and
$\lambda_{\mathrm{ele}}$, which can be set for a series of fixed-$\lambda$
simulations, or follow a single $\lambda$ that is itself a dynamic variable
(lambda dynamics, lambda-ABF).

```{keyword} LIGAND
:type: list of atoms and ranges
:default: none
:avail: alchemy
Alchemical atoms: positive numbers are atoms, a negative number followed by
a positive one is a range (`LIGAND -1 24` for atoms 1 to 24). Several lines
add up.
```

## Van der Waals: soft-core

The van der Waals interactions of the ligand with its environment are scaled
by $\lambda_{\mathrm{vdw}}$ with a soft-core form, which removes the
singularity at $r = 0$ when the interactions vanish. By default the
interactions within the ligand are kept intact ("decoupling"); with
{kw}`VDW-ANNIHILATE` they are scaled too.

For the buffered 14-7 potential {eq}`vdw-buffered147`, with
$\rho = r/R^0_{ij}$ and $s = \alpha_{\mathrm{sc}}(1 - \lambda_{\mathrm{vdw}})^2$:

$$
u_{ij}(r) = \varepsilon_{ij}\, \lambda_{\mathrm{vdw}}^{\,n}\;
\frac{(1+\delta)^7}{s + (\rho + \delta)^7}
\left(\frac{1+\gamma}{s + \rho^7 + \gamma} - 2\right)
$$ (alch-sc-hal)

For the Lennard-Jones potential {eq}`vdw-lj`, the distance is replaced by
the soft-core distance

$$
r_{\mathrm{sc}} = R^0_{ij}\left[\frac{\alpha_{\mathrm{sc}}}{2^{k/6}}
(1 - \lambda_{\mathrm{vdw}})^{s_{\mathrm{exp}}} + \rho^{k}\right]^{1/k},
\qquad
u_{ij}(r) = \lambda_{\mathrm{vdw}}^{\,t}\, \varepsilon_{ij}
\left[\left(\frac{R^0_{ij}}{r_{\mathrm{sc}}}\right)^{12}
- 2\left(\frac{R^0_{ij}}{r_{\mathrm{sc}}}\right)^{6}\right]
$$ (alch-sc-lj)

The long-range correction {eq}`vdw-lrc` follows the scaling of the
ligand's interactions; it is linear in $\lambda_{\mathrm{vdw}}$, and with
lambda dynamics its derivative is added to
$\partial E/\partial \lambda_{\mathrm{vdw}}$. The HIPPO repulsion and dispersion of the ligand pairs
(the same pairs as above) are scaled by $\lambda_{\mathrm{vdw}}$ too (CPU
only: the GPU code refuses these terms): the repulsion energy is multiplied
by the soft-core factor
$\lambda_{\mathrm{vdw}}\, r/\sqrt{1 - \lambda_{\mathrm{vdw}} + r^2}$ ($r$ in
Å), the dispersion energy by $\lambda_{\mathrm{vdw}}$.

```{keyword} VDW-LAMBDA
:type: real
:default: 1.0
:avail: alchemy
$\lambda_{\mathrm{vdw}}$ of a fixed-$\lambda$ simulation.
```

```{keyword} VDW-SC-ALPHA
:type: real
:default: 0.3
:avail: alchemy
Soft-core parameter $\alpha_{\mathrm{sc}}$ of {eq}`alch-sc-hal` and
{eq}`alch-sc-lj`.
```

```{keyword} VDW-SC-EXP
:type: real
:default: 2.0
:avail: alchemy
Exponent $n$ of $\lambda_{\mathrm{vdw}}$ in the buffered 14-7 soft-core
{eq}`alch-sc-hal`. The defaults of `VDW-SC-ALPHA` and `VDW-SC-EXP` differ
from those of Tinker 8 (0.7 and 5).
```

```{keyword} VDW-SC-K
:type: real
:default: 6.0
:avail: alchemy
Power $k$ of the Lennard-Jones soft-core distance {eq}`alch-sc-lj`.
```

```{keyword} VDW-SC-S
:type: real
:default: 2.0
:avail: alchemy
Exponent $s_{\mathrm{exp}}$ of $(1 - \lambda_{\mathrm{vdw}})$ in
{eq}`alch-sc-lj`.
```

```{keyword} VDW-SC-T
:type: real
:default: 1.0
:avail: alchemy
Exponent $t$ of $\lambda_{\mathrm{vdw}}$ in {eq}`alch-sc-lj`.
```

```{keyword} VDW-ANNIHILATE
:type: flag
:default: off (decoupling)
:avail: alchemy
Scales also the van der Waals interactions within the ligand.
```

## Electrostatics

The electrostatic parameters of the ligand atoms are multiplied by
$\lambda_{\mathrm{ele}}$: charges, multipoles, polarizabilities, and the
charge penetration and charge flux parameters. The interactions of the ligand
with its environment therefore scale as $\lambda_{\mathrm{ele}}$, those within
the ligand as $\lambda_{\mathrm{ele}}^2$, and the polarization non-linearly:
the electrostatic leg is an annihilation, to be completed by the same leg in
the gas phase. The charge transfer energy of the pairs involving a ligand
atom is multiplied by $\lambda_{\mathrm{ele}}$.

```{keyword} ELE-LAMBDA
:type: real
:default: 1.0
:avail: alchemy
$\lambda_{\mathrm{ele}}$ of a fixed-$\lambda$ simulation.
```

The torsions of the ligand around chosen bonds can also be scaled, by
$\lambda_{\mathrm{tors}}$, to help the sampling of the decoupled state:

```{keyword} TORS-LAMBDA
:type: real
:default: 1.0
:avail: alchemy
Scaling $\lambda_{\mathrm{tors}}$ of the amplitudes of the torsions whose
four atoms are in the ligand and whose central bond is a
{kw}`ROTATABLE-BOND`.
```

```{keyword} ROTATABLE-BOND
:type: pairs of atoms
:default: none
:avail: alchemy
Bonds whose torsions are scaled by {kw}`TORS-LAMBDA`.
```

## Fixed-λ simulations and BAR

{avail}`bar`

A series of simulations at fixed values of {kw}`VDW-LAMBDA` and
{kw}`ELE-LAMBDA` (the electrostatics switched off first, then the van der
Waals interactions) gives the free energy difference between consecutive
windows with the Bennett acceptance ratio {cite:p}`Bennett1976`, computed by
the `bar` program from their trajectories
({doc}`../getting-started/programs`).

```{citing} bar
```

## Lambda dynamics and lambda-ABF

{avail}`lambdadyn`

With {kw}`LAMBDADYN`, a single $\lambda \in [0, 1]$ defines both parameters
through the "lambda path":

$$
\lambda_{\mathrm{vdw}} = \min\!\left(1, \frac{\lambda}{b_v}\right),
\qquad
\lambda_{\mathrm{ele}} = \max\!\left(0, \frac{\lambda - b_e}{1 - b_e}\right)
$$ (alch-path)

with $b_v$ = {kw}`BOUND-VDW-LAMBDA` and $b_e$ = {kw}`BOUND-ELE-LAMBDA` (by
default 0.5 both: the van der Waals interactions are switched on over
$[0, 0.5]$, the electrostatics over $[0.5, 1]$). $\lambda$ is then a
collective variable of Colvars {cite:p}`Fiorin2013`, an extended variable
that Tinker-HP provides with the derivative

$$
\frac{\partial E}{\partial \lambda} =
\frac{\partial E}{\partial \lambda_{\mathrm{vdw}}}\,
\frac{\mathrm{d}\lambda_{\mathrm{vdw}}}{\mathrm{d}\lambda}
+ \frac{\partial E}{\partial \lambda_{\mathrm{ele}}}\,
\frac{\mathrm{d}\lambda_{\mathrm{ele}}}{\mathrm{d}\lambda}
$$ (alch-dedl)

where $\partial E/\partial \lambda_{\mathrm{ele}}$ includes the polarization.
Any Colvars bias can act on $\lambda$. Lambda-ABF {cite:p}`Lagardere2024`
propagates it with a strongly damped Langevin dynamics of large mass and
flattens its free energy profile with the adaptive biasing force; the free
energy is the thermodynamic integral of the mean force, and multiple walkers
({kw}`REPLICAS`) share the sampling. The profile is written by Colvars in the
`.pmf` file (`.all.pmf` with multiple walkers), and the values of $\lambda$
along the run in the `.colvars.traj` file.

The Colvars input (`system.colvars`, next to `system.xyz`) defines $\lambda$
and the bias, here over the van der Waals leg $[0, 0.5]$:

```text
colvar {
  name l
  extendedLagrangian on
  extendedLangevinDamping 1000
  extendedTemp 300
  extendedMass 150000
  lowerBoundary 0.0
  upperBoundary 0.5
  reflectingLowerBoundary
  reflectingUpperBoundary
  width 0.01
  alchLambda {
  }
  outputTotalForce
  outputAppliedForce
  subtractAppliedForce
}

abf {
  colvars l
  fullSamples 5000
  shared                 # multiple walkers
  sharedFreq 1000
}
```

The damping, mass and width above are those of {cite:t}`Lagardere2024`,
found accurate for a wide range of systems: keep them. `extendedTemp` is the
temperature of the simulation. The electrostatics leg uses the same input
with `lowerBoundary 0.5` and `upperBoundary 1.0`. Without `shared` and
`sharedFreq`, the `abf` block runs a single walker.

Lambda-ABF-OPES {cite:p}`Ansari2025` adds an OPES bias on $\lambda$ to the
adaptive biasing force: ABF lowers the free energy barriers while OPES
fills the valleys, which speeds up the convergence. Keep the `abf` block
above and add an `opes_metad` block on the same variable:

```text
opes_metad {
  name opes_l
  colvars l
  newHillFrequency 300
  barrier 5
  adaptiveSigma on
  neighborList on
  printTrajectoryFrequency 1000
  pmf on
  pmfColvars l
  pmfHistoryFrequency 1000
  outputEnergy on
  explore on
}
```

The options of these blocks are described in the
[Colvars reference manual for Tinker-HP](https://colvars.github.io/master/html-tinkerhp/).
The directory `examples/free-energy/lambda-abf` holds the inputs of three
examples: a water molecule decoupled in bulk water with AMOEBA and with
TIP3P, and a guest decoupled from its host.

```{keyword} LAMBDADYN
:type: flag
:default: off
:avail: lambdadyn
Lambda dynamics: $\lambda$ becomes the `alchLambda` variable of Colvars,
which requires a build with Colvars. Without a Colvars input file, the GPU
code stops, while the CPU code keeps $\lambda$ fixed at {kw}`LAMBDA` (and
computes $\partial E/\partial \lambda$). The CPU code refuses it with
{kw}`PME-PROCS`; the GPU code does not check it.
```

```{keyword} LAMBDA
:type: real
:default: 1.0
:avail: lambdadyn
Initial value of $\lambda$ in lambda dynamics. A Colvars state file, when
present, takes precedence. Without {kw}`LAMBDADYN`, the GPU code also sets
$\lambda_{\mathrm{vdw}}$ and $\lambda_{\mathrm{ele}}$ from `LAMBDA` through
{eq}`alch-path`, in place of {kw}`VDW-LAMBDA` and {kw}`ELE-LAMBDA`; the CPU
code then ignores it.
```

```{keyword} BOUND-VDW-LAMBDA
:type: real
:default: 0.5
:avail: lambdadyn
Value $b_v$ of $\lambda$ at which $\lambda_{\mathrm{vdw}}$ reaches 1, in
$]0, 1]$.
```

```{keyword} BOUND-ELE-LAMBDA
:type: real
:default: 0.5
:avail: lambdadyn
Value $b_e$ of $\lambda$ at which $\lambda_{\mathrm{ele}}$ starts from 0, in
$[0, 1[$ and at most $b_v$.
```

```{keyword} REPLICAS
:type: integer
:default: 1
:avail: lambdadyn
Number of replicas (walkers) run together; the MPI processes are split
evenly among them.
```

```{keyword} LAMBDASTART
:type: one real per replica
:default: LAMBDA for every replica
:avail: lambdadyn
Starting value of $\lambda$ of each replica, in replica order, in place of
{kw}`LAMBDA`. The GPU code reads it only with {kw}`LAMBDADYN` and stops on a
value it cannot read; the CPU code takes a missing value as 0.
```

```{citing} lambdadyn
```

### Binding free energies

For an absolute binding free energy, restraints keep the ligand in its site
and define the bound state, which makes the weakly coupled states converge.
They are defined in Colvars as well, with any of the usual schemes (Boresch
restraints, for instance), or with the distance to bound configuration (DBC)
variable {cite:p}`Salari2018` used by {cite:t}`Lagardere2024`: the RMSD of
(some of) the ligand atoms in the moving frame of the binding site.

```text
colvar {
  name DBC
  rmsd {
    refPositionsFile alchemy_site.pdb    # reference ligand coordinates
    atoms {
      atomNumbers 1 3 5 7 9 11 12        # ligand atoms
      centerReference yes
      rotateReference yes
      fittingGroup {                     # binding site atoms
        atomNumbers 1207 1315 1370 1386 1556 1566 1599 1616 1730 1827
      }
      refPositionsFile alchemy_site.pdb  # reference site coordinates
    }
  }
}
```

The DBC variable can be chosen by monitoring a plain MD run of the complex
with the Colvars Dashboard of VMD {cite:p}`Henin2022`, and the free energy of
its restraint is computed numerically in the gas phase, as in the SAFEP
approach {cite:p}`SantiagoMcRae2023`.

### Restarts

$\lambda$ and the biases restart from the Colvars state file, the atoms from
the `.dyn` file: both must come from the same step, so the restart
frequencies of Tinker-HP (the dump interval) and of Colvars
(`colvarsRestartFrequency`) should match. With multiple walkers, a global
`system.dyn` takes precedence over the per-walker files `system_reps000.dyn`,
`system_reps001.dyn`, ...; remove it to restart each walker from its own.

:::{dropdown} Implementation
- CPU: `mutate.f90` (keywords, ligand, `altelec` and `alttors` scaling,
  `def_lambdadyn` path), the soft-core in `ehal.f90` and `elj.f90`, the
  scaling of the HIPPO repulsion and dispersion in `erepel.f90` and
  `edisp.f90`, the $\lambda$ derivatives accumulated in `delambdav` and `delambdae` by the
  energy routines (`evcorr1` in `evcorr.f90` for the long-range
  correction), `MOD_colvars.f90` and `colvarproxy_tinkerhp.cpp` (Colvars
  interface).
- GPU: `mutate.f90`, the soft-core in the van der Waals kernels
  (`elj1.gpu.f90`, `eljcu.tpl.f90`, `pair_ehal.inc.f90`, ...), the charge
  transfer of the ligand pairs in `pair_chgtrn.inc.f90`.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
