# AMOEBA+ water

The box of 216 water molecules of [`../../basics/watersmall`](../../basics/watersmall/README.md)
with AMOEBA+, which adds charge penetration and charge transfer to AMOEBA:

- `water_amoebaplus`: AMOEBA+ (`params/amoebaplus.prm`);
- `water_amoebapluscf`: AMOEBA+ with geometry-dependent charge flux
  (`params/amoebapluscf.prm`): the charges of a water molecule change with
  its bond lengths and angle.

| | |
|---|---|
| Shows | charge penetration, charge transfer, charge flux; the RESPA integrator with `dshort`/`dinter` |
| Runs on | CPU and GPU |
| Size, time | 648 atoms; seconds |

## Run

With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md):

```sh
mpirun -np 2 $BIN/analyze.prod water_amoebaplus E
mpirun -np 2 $BIN/dynamic.prod water_amoebapluscf 1000 2.0 0.1 2 300.0
```

## Expected results

`water_amoebaplus.reference.log` (-1916.5576 kcal/mol) and
`water_amoebapluscf.reference.log` (-1915.9918 kcal/mol), to 1e-3 kcal/mol
for the CPU code and the GPU code in double precision. `analyze` lists the
charge transfer as its own term; charge penetration is part of the atomic
multipoles and polarization terms.
