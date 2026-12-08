# Deep-HP: molecular dynamics with machine learning potentials

Machine learning (ML) potentials reach the accuracy of the quantum chemistry
they are trained on at a fraction of its cost. Deep-HP runs them inside
Tinker-HP, on GPUs. This tutorial uses the water box of the first tutorial
(216 molecules) three ways: with the ANI-2x model alone, with one molecule
described by ANI-2x and embedded in AMOEBA water, and with the FeNNix-Bio1
foundation model accelerated by a distilled multiple time step (DMTS).

| | |
|---|---|
| You will learn | the `MLPOT`, `ML-MODEL` and `MLPOT-CUTOFF` keywords; an ML potential alone or embedded in a polarizable force field; DMTS with a force-only model; where to get models |
| Prerequisites | a GPU build with Deep-HP (an `-nn` preset, see the manual, Deep-HP), which also sets up the Python environment `gpu/deep-hp/.venv`; the first tutorial, [`../basics/watersmall`](../basics/watersmall) |
| Runs on, time | GPU only; each `analyze` about 10 s (mostly the start of JAX), 60 ps of DMTS about 4 minutes on one A100 |
| Size | 648 atoms, cubic box of 18.643 Å |
| Models | `gpu/ml_models/ani2x.fnx` and `gpu/ml_models/fennix-bio1M-dmts-forces.fnx` (in the repository), `fennix-bio1M.fnx` (to download, step 3) |

Set `BIN` to the programs of your Deep-HP build (for instance
`../../gpu/build/gpu-fpa-nn/bin`; the programs end in `_nn.fpa`), and run
everything in this directory, one GPU per process.

## 1. An ML potential alone: ANI-2x

`water_ml.key` replaces the force field by the model:

| Keyword | Meaning |
|---|---|
| `mlpot only` | the energy is that of the ML model alone; every force field term is off |
| `ml-model ../../gpu/ml_models/ani2x.fnx` | the model: a FeNNol file (`.fnx`) |
| `mlpot-cutoff 5.5` | the cutoff of the neighbour lists of the model: at least the cutoff stored in it, 5.1 Å for ANI-2x (`gpu/deep-hp/.venv/bin/fennol_inspect ../../gpu/ml_models/ani2x.fnx` prints it) |
| `parameters ../../params/water03`, `a-axis 18.643` | still needed: the atom types and the box |
| `integrator verlet`, `thermostat bussi` | a simple integrator for a short test |

```sh
mpirun -np 1 $BIN/analyze_nn.fpa water_ml E
```

At start, the program loads the model through Python and JAX (the line
`Could not find platform dependent libraries <exec_prefix>` is harmless),
then prints:

```text
 Total Potential Energy :      -10357035.40768433 Kcal/mole
 ML Potential                  -10357035.40768433            648
```

The energy is very negative because ANI-2x, trained on quantum chemistry,
includes the energies of the isolated atoms: only differences of energy
matter. Then 100 steps of 0.5 fs:

```sh
mpirun -np 1 $BIN/dynamic_nn.fpa water_ml 100 0.5 0.1 2 300.0
```

The structure comes from AMOEBA: with ANI-2x it relaxes, and the
temperature rises (319 K after 50 steps, 356 K after 100): a structure
prepared with another potential must be equilibrated again.

## 2. An ML molecule in a polarizable environment

`water_embd.key` describes the first molecule (group 1, atoms 1 to 3) with
ANI-2x and the 215 others with AMOEBA:

| Keyword | Meaning |
|---|---|
| `group 1 -1 3` | group 1: atoms 1 to 3 |
| `mlpot embd` | the atoms of group 1 are described by the model, embedded in the force field of the others |
| `polar-alg 1`, `polar-eps 1e-5` | the AMOEBA polarization of the environment |

```sh
mpirun -np 1 $BIN/analyze_nn.fpa water_embd E
mpirun -np 1 $BIN/dynamic_nn.fpa water_embd 100 0.5 0.1 2 300.0
```

```text
 Total Potential Energy :         -49916.81537492 Kcal/mole
 Van der Waals                       961.41656569          97948
 Atomic Multipoles                 -2248.51937702          46159
 Polarization                       -945.48640987          46159
 ML Potential                     -47934.17230225              3
```

The ML term covers the 3 atoms of the molecule; the force field terms its
interactions with the others and the rest of the box. This is how a ligand,
or the active site of an enzyme, gets ML accuracy while the solvent stays
cheap. The temperature stays near 300 K (288 K and 298 K after 50 and 100
steps).

## 3. A foundation model with a distilled multiple time step

FeNNix-Bio1(M) is a foundation model for biomolecular simulation. It is not
in the repository (38 MB): download it from
[FeNNol-PMC](https://github.com/FeNNol-tools/FeNNol-PMC), under its Academic
Software Licence (academic, non-commercial use):

```sh
curl -L -o ../../gpu/ml_models/fennix-bio1M.fnx \
  https://github.com/FeNNol-tools/FeNNol-PMC/raw/main/FENNIX-BIO1/fennix-bio1M.fnx
```

Evaluating it at every femtosecond is expensive. With DMTS, a small model
distilled from it (`fennix-bio1M-dmts-forces.fnx`, force-only: it predicts
forces, not energies) moves the atoms in inner steps of 1 fs, and
FeNNix-Bio1(M) corrects them every 6 fs. `water_dmts.key`:

| Keyword | Meaning |
|---|---|
| `mlpot only`, `dmts` | the ML potential alone, integrated with DMTS |
| `ML-MODEL ../../gpu/ml_models/fennix-bio1M.fnx` | the main model, at the outer step |
| `ML-MODEL2 ../../gpu/ml_models/fennix-bio1M-dmts-forces.fnx` | the distilled model, at the inner steps |
| `mlpot-cutoff 7.5` | the cutoff of FeNNix-Bio1(M), the larger of the two |
| `integrator baoabrespa`, `dshort 0.001` | the two-level integrator, inner step 1 fs |
| `heavy-hydrogen` | hydrogen mass repartitioning, which allows the 6 fs outer step |
| `list-buffer 1.0`, `printout 10` | a larger neighbour list buffer for the long step; averages every 10 steps |

```sh
mpirun -np 1 $BIN/analyze_nn.fpa water_dmts E
mpirun -np 1 $BIN/dynamic_nn.fpa water_dmts 1000 6.0 1.0 2 300.0
```

`analyze` reports which outputs of the distilled model are used:

```text
 DMTS model 2 is force-only (non-conservative): forces 'direct_forces', virial [...] (from model)
 Total Potential Energy :          -5153.55326784 Kcal/mole
```

The time step given to `dynamic` (6 fs) is the outer step. The 1000 steps
(6 ps) take less than a minute on an A100; over a longer run (10 000 steps,
60 ps, remove `water_dmts.dyn` first to start afresh) the temperature
averages 301 ± 10 K and the potential energy goes down from about −5080 to
about −5200 kcal/mol as the box relaxes from the AMOEBA structure.

## Expected results

`water_ml.reference.log`, `water_embd.reference.log` and
`water_dmts.reference.log` hold the outputs of `analyze` from the GPU code
in mixed precision (`fpa`) on an A100: −10357035.41, −49916.82 (of which
−47934.17 for the ML molecule) and −5153.55 kcal/mol. Tinker-HP 1.3.0
reproduces them to 3e-4 kcal/mol; other GPUs and the double precision build
give slightly different ML energies.

| Run | Result with the GPU code of Tinker-HP 1.3.0 (A100) |
|---|---|
| `water_ml`, 100 steps of 0.5 fs | heats up: 319 K, then 356 K |
| `water_embd`, 100 steps of 0.5 fs | 288 K, then 298 K |
| `water_dmts`, 1000 steps of 6 fs | 314 ± 17 K (averages over 10 steps), 305 K over the second half |
| `water_dmts`, 10 000 steps of 6 fs | 301 ± 10 K; potential energy about −5200 kcal/mol at the end |

## Going further

- Your own model: any FeNNol model (`.fnx`) can be given to `ML-MODEL`; the
  FeNNol documentation describes training one.
- The manual, [Deep-HP](https://tinkertools.github.io/tinker-hp/latest/potential/deephp.html):
  the other modes of `MLPOT`, the embedding, the charges of the ML region,
  message passing models (`MLPOT-RFIELD`) and every DMTS keyword.
- Embed a ligand in a protein: describe the ligand with FeNNix-Bio1(M)
  (`group`, `mlpot embd`) in a system prepared as in
  [`../preparation`](../preparation).

## Troubleshooting

- *`Could not find platform dependent libraries <exec_prefix>`* at start:
  printed by the embedded Python, harmless.
- *The model file is not found*: the paths of `ML-MODEL` are relative to the
  directory of the run; download `fennix-bio1M.fnx` into `gpu/ml_models`
  (step 3).
- *A run continues from an earlier one*: `dynamic` restarts from
  `water_dmts.dyn` when it exists; remove it to start afresh.
