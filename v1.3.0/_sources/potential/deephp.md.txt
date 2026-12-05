---
owner: Thomas Plé
status: reviewed
---

# Machine learning potentials (Deep-HP)

{avail}`deephp`

Deep-HP runs machine learning potentials inside Tinker-HP molecular dynamics
{cite:p}`Inizan2023`, on GPUs, with the neighbour lists and the domain
decomposition of the code. The models are FeNNol models {cite:p}`Ple2024`
(files with the `.fnx` extension), evaluated by the FeNNol library (JAX)
through a Python bridge. The ML potential can describe the whole system, a
subset of atoms added to the force field, or a region embedded in the force
field.

:::{note}
Deep-HP is available in the GPU code only, built with
`TINKERHP_ENABLE_NN` (presets `gpu-*-nn`). The models run in the Python
environment of `deep-hp/` (JAX, FeNNol, CuPy), which `uv` sets up at
configure time ({doc}`../getting-started/install`). JAX allocates the
device memory on demand (`XLA_PYTHON_CLIENT_PREALLOCATE=false`, unless set
in the environment), as it shares the GPU with the rest of the code.
:::

## Energy

With the ML potential on the whole system ({kw}`MLPOT` `ONLY`), the energy is
the one of the model, $E = E_{\mathrm{ML}}(\mathbf{r}_1, \dots,
\mathbf{r}_N)$, and every force field term is off. Otherwise the ML energy of
the selected atoms is added to the force field terms that are on:

$$
E = E_{\mathrm{FF}} + E_{\mathrm{ML}}\bigl(\{\mathbf{r}_i\}_{i \in \mathrm{ML}}\bigr)
$$ (deephp-sum)

The model sees the neighbours of each ML atom within its cutoff. It
receives the positions in Å, and its energies are converted from the energy
unit stored in the model to kcal/mol (forces to kcal/(mol Å)). For a
message passing model, whose atoms see further than one cutoff through the
successive layers, {kw}`MLPOT-RFIELD` gives that receptive field so that each
process receives all the atoms its ML atoms depend on.

```{keyword} MLPOT
:type: none, ONLY, EMBD or NONE
:default: NONE
:avail: deephp
Without a value, adds the ML energy of the {kw}`MLATOM` atoms (all atoms by
default) to the force field terms that are on. `ONLY` uses the ML potential
alone and turns off the force field. `EMBD` embeds the ML region
defined by group 1 in the force field ({ref}`deephp-embedding`). `NONE`
turns the ML potential off.
```

```{keyword} ML-MODEL
:type: file name
:default: none
:avail: deephp
Path of the FeNNol model file (`.fnx`).
```

```{keyword} MLPOT-CUTOFF
:type: real
:default: none (required)
:units: Å
:avail: deephp
Cutoff of the ML model. It must be at least the cutoff stored in the model
file (and in {kw}`ML-MODEL2` with {kw}`DMTS`), which the code reads from the
file and checks; the run stops if it is not set or smaller.
```

```{keyword} MLPOT-RFIELD
:type: real
:default: MLPOT-CUTOFF
:units: Å
:avail: deephp
Receptive field of the model, for message passing models; a value below
{kw}`MLPOT-CUTOFF` is replaced by it.
```

```{keyword} MLATOM
:type: list of atoms and ranges
:default: all atoms
:avail: deephp
Atoms described by the ML potential when it is not embedded: positive
numbers are atoms, a negative number followed by a positive one is a range.
Several lines add up, and inactive atoms are left out.
```

```{keyword} ML-QTOT
:type: real
:default: 0.0
:units: e
:avail: deephp
Total charge of the ML atoms, for models that use it.
```

```{keyword} ML-QLIGAND
:type: real
:default: 0.0
:units: e
:avail: deephp
Charge of the ligand, for models that use it in alchemical free energy
calculations.
```

Three technical settings of the Python bridge rarely need to change.

```{keyword} ML-PORT
:type: integer
:default: 0
:avail: deephp
How each MPI process binds JAX to its GPU. With 0 or a positive value, each
process starts its own JAX coordinator on `localhost` that sees only its
GPU: 0 picks a free port, a positive value uses the port `ML-PORT` + rank.
A negative value starts no coordinator and selects the GPU by its index
among the visible devices.
```

```{keyword} GC-STRIDE
:type: integer
:default: 1000
:avail: deephp
Number of model evaluations between two Python garbage collections, which
release the memory of the temporary arrays. It must be at least 1: a smaller
value stops the run.
```

```{keyword} ML-POS-BUFFER
:type: integer
:default: 10
:avail: deephp
Spare room, in atoms, added to the buffers that pass the positions, energies
and forces of the ML atoms when they are reallocated for a larger number of
atoms (not at the first allocation), so that small changes of the local
atom count do not reallocate them.
```

```{citing} deephp
```

(deephp-embedding)=
## Embedding

{avail}`deephp-embd`

With `MLPOT EMBD`, the atoms of group 1 form the ML region $P$, like the QM
region of a QM/MM calculation. The ML energy of the region replaces the force
field interactions within it, scaled by their weight $w_{11}$
({doc}`groups`, 1 by default); the interactions of the region with the rest
of the system stay those of the force field:

$$
E = E_{\mathrm{FF}}^{\mathrm{MM-MM}} + E_{\mathrm{FF}}^{\mathrm{ML-MM}}
+ E_{\mathrm{ML}}^{\mathrm{ML-ML}}
$$ (deephp-embd)

The integrators `VERLET`, `RESPA` and `BAOABRESPA` compute it as the force
field energy of the whole system plus a correction of the region,
$E_{\mathrm{FF}} + w_{11}\,[E_{\mathrm{ML}}(P) - E_{\mathrm{FF}}(P)]$, where
$E_{\mathrm{FF}}(P)$ is the force field energy of the region alone. The other
integrators, and the programs ANALYZE and MINIMIZE, instead set the weight of
the force field interactions within the region to 0 and add
$w_{11}\,E_{\mathrm{ML}}(P)$. The two are the same for pairwise terms but not
for polarization, which is not additive over the pairs: the first keeps the
polarization energy of the whole system and removes that of the region
alone.

The group must be defined (`GROUP 1 ...`), or the run stops. The embedding
is refused with the integrators RESPA1 and BAOABRESPA1. With RESPA and
BAOABRESPA, the inner steps use the bonded force field terms only, and the
outer step adds the nonbonded terms and the correction
$E_{\mathrm{ML}} - E_{\mathrm{FF}}$ of the region.

By default, the ML energy replaces every force field interaction inside the
region, as in {eq}`deephp-embd`. With one or more keywords of the form
`BONDTERM-EMBD NONE`, for the terms `BOND`, `ANGLE`, `STRBND`, `UREY`,
`ANGANG`, `OPBEND`, `OPDIST`, `IMPROP`, `IMPTORS`, `TORSION`, `PITORS`,
`STRTOR` and `TORTOR`, only the listed bonded terms are removed inside the
region; all the other force field terms inside the region, nonbonded ones
included, are kept alongside the ML energy. These switches are read by the
integrators `VERLET`, `RESPA` and `BAOABRESPA` only; the other integrators
and the programs ANALYZE and MINIMIZE ignore them. Any value other than
`NONE` leaves the term as it is.

```{keyword} BONDTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the bond stretching term ({kw}`BONDTERM`) inside the ML region.
```

```{keyword} ANGLETERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the angle bending term inside the ML region.
```

```{keyword} STRBNDTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the stretch-bend term inside the ML region.
```

```{keyword} UREYTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the Urey-Bradley term inside the ML region.
```

```{keyword} ANGANGTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the angle-angle term inside the ML region.
```

```{keyword} OPBENDTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the out-of-plane bending term inside the ML region.
```

```{keyword} OPDISTTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the out-of-plane distance term inside the ML region.
```

```{keyword} IMPROPTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the improper dihedral term inside the ML region.
```

```{keyword} IMPTORSTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the improper torsion term inside the ML region.
```

```{keyword} TORSIONTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the torsion term inside the ML region.
```

```{keyword} PITORSTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the pi-orbital torsion term inside the ML region.
```

```{keyword} STRTORTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the stretch-torsion term inside the ML region.
```

```{keyword} TORTORTERM-EMBD
:type: NONE
:default: off
:avail: deephp-embd
Removes only the torsion-torsion term inside the ML region.
```

```{citing} deephp-embd
```

## Distilled multiple time step (DMTS)

{avail}`deephp-dmts`

With {kw}`DMTS` {cite:p}`Cattin2026,Gouraud2026`, a cheaper second model
({kw}`ML-MODEL2`), typically distilled from the main one, moves into the fast
inner steps of the {kw}`INTEGRATOR` `RESPA` or `BAOABRESPA`, and the main
model ({kw}`ML-MODEL`) is evaluated only at the outer step, as a correction:

$$
\mathbf{F}_{\mathrm{fast}} = \mathbf{F}_{\mathrm{bonded}} + \mathbf{F}_{2},
\qquad
\mathbf{F}_{\mathrm{slow}} = \mathbf{F}_{\mathrm{nonbonded}}
+ \mathbf{F}_{1} - \mathbf{F}_{2}
$$ (deephp-dmts)

where $\mathbf{F}_1$ and $\mathbf{F}_2$ are the forces of the main and second
models, the latter subtracted at the outer step from the same positions. The
inner time step is {kw}`DSHORT`. Without DMTS, these integrators evaluate
the ML potential in the inner steps, with the bonded terms. The energy and virial of the second
model are removed in the same way, so the slow level carries those of the
main model. DMTS cannot be combined with the
embedding ({kw}`MLPOT` `EMBD`), and another integrator stops the run.

The second model can be force-only (non-conservative): a FeNNol model with
no energy term whose forces are a direct output. Its energy and $\lambda$
derivatives are then zero, and its virial is the sum of the pair virials of
its force terms. The output names are found in the model; the keywords below
override them. A force-only model cannot be the main model.
{kw}`ML-FORCES-KEY2` makes the second model force-only even when it has
energy terms; {kw}`ML-VIRIAL-KEY2` and {kw}`ML-FORCE-MAX` stop the run with a
conservative second model. All three stop the run when {kw}`ML-MODEL2` is
the file of {kw}`ML-MODEL`.

```{keyword} DMTS
:type: none
:default: off
:avail: deephp-dmts
Turns the distilled multiple time step on. It requires {kw}`MLPOT` and
{kw}`ML-MODEL2`: without {kw}`MLPOT`, the run stops at the first step, when
it fails to start the model.
```

```{keyword} ML-MODEL2
:type: file name
:default: none
:avail: deephp-dmts
Path of the second FeNNol model, evaluated in the fast steps. Only with
{kw}`DMTS`.
```

```{keyword} ML-FORCES-KEY2
:type: output name
:default: inferred from the model
:avail: deephp-dmts
Name of the force output of a force-only {kw}`ML-MODEL2`. Without it, the
code takes the only force output of the model (of its `PAIR_FORCES`,
`direct_forces_key` and `add` modules) and stops when there are several.
```

```{keyword} ML-VIRIAL-KEY2
:type: list of output names
:default: inferred from the model
:avail: deephp-dmts
Names of the pair virial outputs of a force-only {kw}`ML-MODEL2`, summed into
its virial. Without it, the `*_virial_tensor` outputs of its force terms, or
the forces name followed by `_virial_tensor` when {kw}`ML-FORCES-KEY2` is
given.
```

```{keyword} ML-FORCE-MAX
:type: real
:default: none (no check)
:units: kcal/(mol Å)
:avail: deephp-dmts
Largest force norm accepted from a force-only {kw}`ML-MODEL2`. Above it, the
run saves the current configuration and stops, which catches a model leaving
its domain of validity.
```

```{citing} deephp-dmts
```

## Alchemical free energies

The ML potential takes part in the alchemical transformations: the model
receives the coupling parameters $\lambda_{\mathrm{vdw}}$ and
$\lambda_{\mathrm{ele}}$ of the mutated atoms, and returns the derivatives of
its energy with respect to them for lambda dynamics.

:::{dropdown} Implementation
- GPU: `kmlpot.f90` (keywords, ML atoms), `mlpot.f90` (initialization of
  the Python bridge `init_ml_ressources`, neighbour pairs of the ML atoms,
  call of `ml_models`, energy, forces, virial, embedding weights in
  `set_embedding_weights`), `MOD_mlpot.f90`, `mlinterface.py`; the `-EMBD`
  switches in `prmkey.f90`; the embedding in the integrators
  (`gradient_embd` in `verlet.f90`, `respa.f90`,
  `baoabrespa.f90`), with the outer-step correction in `grad_embd_slow` and
  the kept terms in `gradembedding2` (`respa.f90`). DMTS: `gradfast` and
  `gradslow` in `respa.f90` (model switch and subtraction of the second model),
  `init_dmts` and the force-only evaluation in `mlinterface.py`, the
  integrator check in `mdinit.f90`.
- CPU: not implemented.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
