# PLUMED: metadynamics of an ion pair

Na⁺ (atom 643) and Cl⁻ (atom 644) in 214 TIP3P water molecules with AMBER
ff99 (`params/amber99.prm`). PLUMED adds a metadynamics bias on their
distance (`plumed.dat`), which drives the pair between contact and
separated states; a flat-bottom restraint of Tinker-HP
(`restrain-distance`) keeps them within 9 Å.

| | |
|---|---|
| Shows | the `plumed` keyword and a PLUMED input (distance, metadynamics, output) |
| Runs on | CPU and GPU, built with PLUMED (`--enable-plumed`, or a `-plumed` preset) |
| Size, time | 644 atoms |

## Run

With the programs of a build with PLUMED (`dynamic_plumed.prod`, or
`dynamic_plumed_colvars_tcl.prod` with every interface, for the CPU code;
`dynamic_plm.fpa` for the GPU code):

```sh
mpirun -np 4 $BIN/dynamic_plumed.prod nacl 1000000 1.0 1.0 2 300.0     # 1 ns, NVT, 300 K
```

PLUMED works in its own units: nm for the distance and kJ/mol for the bias.
`plumed.dat` defines the distance `d1`, a metadynamics bias on it (a hill of
0.3 kJ/mol and width 0.2 nm every 500 steps, on a grid from 0.1 to 1.0 nm),
and prints `d1` and the bias every 100 steps.

## Expected results

PLUMED writes `COLVAR` (time, distance, bias) and `HILLS` (the deposited
hills); its output starts with `PLUMED: PLUMED is starting` and the version
of the bundled PLUMED (2.10). The ions start about 0.5 nm apart; as hills
accumulate, the pair visits the contact and solvent-separated distances.
The free energy along the distance is the opposite of the accumulated bias:
`plumed sum_hills --hills HILLS` (from the PLUMED build in
`cpu/plumed/<compiler>/bin`, or any PLUMED installation) writes it once the
run has sampled both states.
