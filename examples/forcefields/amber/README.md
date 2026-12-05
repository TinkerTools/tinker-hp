# AMBER force fields

Two systems with fixed charge AMBER force fields:

- `nacl_amber`: Na⁺ and Cl⁻ in 214 TIP3P water molecules, AMBER ff99
  (`params/amber99.prm`), in a cubic box of 18.643 Å;
- `trpcage_amber`: the Trp-cage miniprotein, AMBER ff99SB
  (`params/amber99sb.prm`), in a periodic box of 40 Å without solvent.

| | |
|---|---|
| Shows | fixed charge force fields with particle mesh Ewald |
| Runs on | CPU and GPU |
| Size, time | 644 and 304 atoms; seconds |

## Run

With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md):

```sh
mpirun -np 2 $BIN/analyze.prod nacl_amber E
mpirun -np 2 $BIN/dynamic.prod nacl_amber 1000 1.0 0.1 2 300.0
mpirun -np 2 $BIN/analyze.prod trpcage_amber E
```

## Expected results

`nacl_amber.reference.log` (-1803.3823 kcal/mol) and
`trpcage_amber.reference.log` (-346.8562 kcal/mol), to 1e-3 kcal/mol for
the CPU code and the GPU code in double precision. The water box starts from
a crude structure: it heats up quickly in the first steps of `dynamic`.
