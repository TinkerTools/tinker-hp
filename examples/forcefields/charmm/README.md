# CHARMM force field

The Trp-cage miniprotein with CHARMM22 and its CMAP backbone correction
(`params/charmm22cmap.prm`), in a periodic box of 40 Å without solvent.

| | |
|---|---|
| Shows | CHARMM with CMAP (the torsion-torsion term), particle mesh Ewald |
| Runs on | CPU and GPU |
| Size, time | 304 atoms; seconds |

## Run

With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md):

```sh
mpirun -np 2 $BIN/analyze.prod trpcage_charmm E
mpirun -np 2 $BIN/dynamic.prod trpcage_charmm 1000 1.0 0.1 2 300.0
```

The CMAP grids print `CSPLINE -- Warning, Non-Periodic Input Values` while
the parameters are read; the warning is harmless.

## Expected results

`trpcage_charmm.reference.log`: -112.6689 kcal/mol, to 1e-3 kcal/mol for the
CPU code and the GPU code in double precision.
