# Nuclear quantum effects (Quantum-HP)

Path integral molecular dynamics (RPMD, with the `pimd` program) and the
quantum thermal bath (QTB and adaptive QTB, with `dynamic`) on two systems:

- `liquid_water/`: 216 water molecules with the flexible q-SPC/Fw model
  (`params/qspcf.prm`), in `RPMD/`, `QTB/` and `adQTB/`;
- `solvated_benzene/`: a benzene molecule in AMOEBA water, with the
  parameters of `solvated_benzene/qamoeba09.prm`, in `RPMD/` and `adQTB/`.

| | |
|---|---|
| Shows | RPMD with 32 beads, QTB and adQTB thermostats, radial distribution functions and vibrational spectra |
| Runs on | CPU and GPU |
| Size, time | 648 atoms (water); long runs for converged results |

## Run

The water runs use `BAOABRESPA` with a 0.5 fs inner step and a friction of
20 ps⁻¹, in NVT at 300 K. With `BIN` as in
[`../basics/watersmall`](../basics/watersmall/README.md):

```sh
cd liquid_water/RPMD                 # 32 beads (NBEADS in watersmall.key)
mpirun -np 1 $BIN/pimd.prod watersmall 10000 2 1 2 300
cd ../QTB                            # then ../adQTB, same command
mpirun -np 1 $BIN/dynamic.prod watersmall 100000 2 1 2 300
```

The benzene runs are described in `solvated_benzene/RPMD/README.md` and
`solvated_benzene/adQTB/README.md`. The manual's Quantum-HP page explains
the keywords and what to check: the printed RPMD temperature is that of the
quantum kinetic energy (about 900 to 1000 K for water at 300 K), the
centroid temperature is 300 K.

## Expected results

These are converged averages, not short reference runs:

- `liquid_water/RPMD/gr_32beads.ref` and `gr_classical.ref`: O-O, O-H and
  H-H radial distribution functions with 32 beads and with 1 bead
  (classical); `liquid_water/compute_rdf.py` (Python 3 and NumPy) computes
  them from the trajectory;
- `liquid_water/QTB/` and `liquid_water/adQTB/`: the same functions
  (`gr_*.ref`) and the vibrational spectra of O and H
  (`QTB_spectra_*.out.ref`), and for adQTB the adapted friction
  (`gamma_restart.out.ref`).

Shorter runs agree with them within their statistical noise.
