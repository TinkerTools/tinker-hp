# Deep-HP: machine learning potentials

The water box of [`../basics/watersmall`](../basics/watersmall) (216
molecules in a cubic box of 18.643 Å) with the ANI-2x model
(`gpu/ml_models/ani2x.fnx`, a FeNNol model):

- `water_ml`: ANI-2x alone (`MLPOT ONLY`);
- `water_embd`: the first molecule (group 1, atoms 1-3) described by ANI-2x
  and embedded in the 215 others, described by AMOEBA (`MLPOT EMBD`);
- `water_dmts`: the FeNNix-Bio1(M) foundation model with the distilled
  multiple time step (`DMTS`): a small force-only (non-conservative) model
  distilled from it, `gpu/ml_models/fennix-bio1M-dmts-forces.fnx`, moves the
  atoms in inner steps of 1 fs, and FeNNix-Bio1(M) corrects them every 6 fs.

| | |
|---|---|
| Shows | a machine learning potential, alone or embedded in a polarizable force field |
| Runs on | GPU code built with Deep-HP (`-nn` presets) |
| Size, time | 648 atoms; about 15 s on one GPU, mostly the start of JAX; 1 min for 6 ps of DMTS on an A100 |

## Run

Build with an `-nn` preset (see the manual, Deep-HP), which also creates the
Python environment `gpu/deep-hp/.venv`. With
`BIN=../../gpu/build/gpu-fpa-nn/bin`, one GPU per process:

```sh
mpirun -np 1 $BIN/analyze_nn.fpa water_ml E
mpirun -np 1 $BIN/dynamic_nn.fpa water_ml 100 0.5 0.1 2 300.0
mpirun -np 1 $BIN/analyze_nn.fpa water_embd E
mpirun -np 1 $BIN/dynamic_nn.fpa water_embd 100 0.5 0.1 2 300.0
```

`ML-MODEL` gives the model and `MLPOT-CUTOFF` its cutoff (5.5 Å for
ANI-2x); a model of your own is a FeNNol `.fnx` file.

FeNNix-Bio1(M) (38 MB) is not in the repository: download it from
[FeNNol-PMC](https://github.com/FeNNol-tools/FeNNol-PMC), under its Academic
Software Licence (academic, non-commercial use), into `gpu/ml_models`:

```sh
curl -L -o ../../gpu/ml_models/fennix-bio1M.fnx \
  https://github.com/FeNNol-tools/FeNNol-PMC/raw/main/FENNIX-BIO1/fennix-bio1M.fnx
mpirun -np 1 $BIN/analyze_nn.fpa water_dmts E
mpirun -np 1 $BIN/dynamic_nn.fpa water_dmts 1000 6.0 1.0 2 300.0
```

The time step given to `dynamic` (6 fs) is the outer step of FeNNix-Bio1(M),
`DSHORT` (1 fs) the inner step of the small model; `HEAVY-HYDROGEN`
repartitions the masses. The manual (Deep-HP, DMTS) describes the keywords,
among them those of force-only models.

## Expected results

`water_ml.reference.log` (-10357035.41 kcal/mol, the ANI-2x energy, which
includes the energies of the isolated atoms) and `water_embd.reference.log`
(-49916.82 kcal/mol, of which -47934.17 for the ML molecule), and
`water_dmts.reference.log` (-5153.55 kcal/mol, FeNNix-Bio1(M)), from the GPU
code in mixed precision (`fpa`) on an A100; two runs agree to 1e-4
kcal/mol. Other GPUs and the double precision build give slightly
different ML energies. The starting structure is the AMOEBA
water box: with ANI-2x alone it relaxes and heats up in the first steps.
With DMTS, the potential energy goes down from -5153 to about -5190
kcal/mol as the box relaxes, and the 1000 steps (6 ps) average 312 ± 11 K.
The line `Could not find platform dependent libraries <exec_prefix>`, printed
by the embedded Python at start, is harmless.
