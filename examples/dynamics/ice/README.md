# Ice II under pressure: a triclinic cell

A crystal of ice II, 1440 AMOEBA water molecules (`params/water03.prm`) in
its triclinic cell (38.90 × 46.68 × 31.12 Å, all angles 113.1°), at the
density of ice II at 198 K and 3000 atm (1.180 g/cm³).

| | |
|---|---|
| Shows | a triclinic periodic cell, the long-range van der Waals correction, minimization before dynamics, NPT at high pressure |
| Runs on | CPU and GPU |
| Size, time | 4320 atoms; minutes |

The van der Waals cutoff plus the list buffer must stay below half the
smallest width of the cell, which is much less than its edges here: the
keyfile uses an 8 Å cutoff, and `vdw-correction` adds the energy beyond it.
Tinker-HP stops with "cutoff + list buffer should be less than half the
smallest width of the box" otherwise.

## Run

The crystal coordinates are far from the equilibrium geometry of AMOEBA
water: minimize first, then run the dynamics from the minimized structure.
With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md):

```sh
mpirun -np 8 $BIN/minimize.prod iceII 1.0        # writes iceII.xyz_2
cp iceII.xyz_2 iceII_min.xyz && cp iceII.key iceII_min.key
mpirun -np 8 $BIN/dynamic.prod iceII_min 10000 2.0 1.0 4 198.0 3000.0   # 20 ps, NPT, 198 K, 3000 atm
```

## Expected results

`iceII.reference.log`: -12624.1158 kcal/mol for the crystal as given, to
about 0.01 kcal/mol for the GPU code (see [`../README.md`](../README.md)). The
minimization to an RMS gradient of 1 kcal/mol/Å ends near -20314 kcal/mol
(the exact value depends on the path of the minimizer).
