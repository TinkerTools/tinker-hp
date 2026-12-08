# Nuclear quantum effects: path integrals and the quantum thermal bath

Light nuclei, hydrogen above all, are not classical particles: even at 300 K
they keep a zero-point energy and are delocalized, which changes the
structure of water and its vibrations. This tutorial includes these nuclear
quantum effects in liquid water (Quantum-HP) with two families of methods:
ring polymer molecular dynamics (RPMD, the `pimd` program), which replaces
each atom by a ring of 32 replicas (beads), and the quantum thermal bath (QTB
and its adaptive version, adQTB, with `dynamic`), a thermostat whose random
force carries the quantum energy of each vibration. It compares their
structure with the classical one, and computes vibrational spectra.

| | |
|---|---|
| You will learn | RPMD with `nbeads`; the QTB and adQTB thermostats (`thermostat qtb`, `adqtb`); what the printed temperatures mean; radial distribution functions and vibrational spectra from the runs |
| Prerequisites | a CPU or GPU build of Tinker-HP; Python 3 with numpy for `compute_rdf.py`; the first tutorial, [`../basics/watersmall`](../basics/watersmall) |
| Runs on, time | CPU and GPU; on one A100: 20 ps of RPMD with 32 beads in about 3 minutes, 200 ps of QTB or adQTB in about 2 minutes |
| Size | 648 atoms (216 water molecules), q-SPC/Fw water (`params/qspcf.prm`), a flexible model fitted for quantum simulations |

Set `BIN` as in [`../basics/watersmall`](../basics/watersmall); the GPU
programs are `pimd.fpa` and `dynamic.fpa` (with `mpirun -np 1`), the CPU ones
`pimd.prod` and `dynamic.prod`.

## 1. The inputs

`liquid_water/RPMD`, `QTB` and `adQTB` hold the same box and the same
settings, except the treatment of the nuclei:

| Keyword | Meaning |
|---|---|
| `parameters ../../../../params/qspcf` | q-SPC/Fw water |
| `integrator baoabrespa`, `dshort 0.5e-3` | a two-level Langevin integrator: 2 fs outer step, 0.5 fs inner step for the bonds |
| `friction 20.` | the friction of the Langevin thermostat, 20 ps⁻¹ |
| `nbeads 32` (RPMD) | 32 beads per atom |
| `cay_corr` (RPMD) | the Cayley form of the free ring polymer step, stable with large time steps |
| `thermostat qtb` / `thermostat adqtb` (QTB, adQTB) | the quantum thermal bath |
| `tseg .5`, `omegacut 15000.` | the length of the segments of random force (ps) and the highest frequency it carries (cm⁻¹) |
| `register_spectra`, `startsavespec`, `skipseg` | write the spectra of the leakage diagnostic; the segment from which they are averaged; the segments before the adaptation starts |
| `adqtb_optimizer SIMPLE`, `a_gamma`, `adqtb_tau_adapt` (adQTB) | how the friction of each frequency is adapted |

## 2. RPMD: the nuclei as ring polymers

```sh
cd liquid_water/RPMD
mpirun -np 1 $BIN/pimd.fpa watersmall 10000 2 1 2 300     # 20 ps, NVT, 300 K
```

Each step prints two temperatures (here the CPU code; the GPU code prints
the same columns without the pressure):

```text
    MD Step      E total   E Potential     E Kinetic       Temp    Temp_cl       Pres
       200      739.3972    -1010.3468     1749.7440     905.87     296.54    3062.46
```

`Temp` is the temperature of the quantum kinetic energy of the beads, about
900 to 1000 K for water at 300 K: the zero-point motion of the O-H bonds.
`Temp_cl`, that of the centroids of the ring polymers (the classical
temperature), is the 300 K of the thermostat. Each bead writes its trajectory, `watersmall_beads001.arc` to
`watersmall_beads032.arc`.

## 3. QTB and adQTB: a quantum thermostat

```sh
cd ../QTB
mpirun -np 1 $BIN/dynamic.fpa watersmall 100000 2 1 2 300   # 200 ps
cd ../adQTB
mpirun -np 1 $BIN/dynamic.fpa watersmall 100000 2 1 2 300
```

The QTB costs as much as a classical run: one copy of the system, whose
thermostat gives each vibration the energy of a quantum oscillator at 300 K.
The printed temperature is again that of a quantum kinetic energy (about
940 K). The random force of a classical thermostat is the same at all
frequencies; that of the QTB is not, and in anharmonic systems energy leaks
from the high to the low frequencies (zero-point energy leakage). adQTB
corrects it by adapting the friction of each frequency until the
fluctuation-dissipation theorem holds; it writes the adapted friction in
`gamma_restart.out`, from which a new run continues.

Both write the vibrational spectra of each atom type,
`QTB_spectra_O_1.out` and `QTB_spectra_H_2.out` (columns: frequency in
cm⁻¹, the velocity spectrum `mCvv`, the velocity-force spectrum, the
deviation from the fluctuation-dissipation theorem `dFDT`, and the
friction).

## 4. Structure: radial distribution functions

```sh
cd ../QTB && python3 ../compute_rdf.py watersmall.arc        # writes gr.dat
cd ../adQTB && python3 ../compute_rdf.py watersmall.arc
cd ../RPMD && cat watersmall_beads0*.arc > allbeads.arc && python3 ../compute_rdf.py allbeads.arc
```

`gr.dat` holds the O-O, O-H and H-H radial distribution functions (columns
2 to 4). Plot them against the references, for instance in gnuplot:
`plot 'gr.dat' u 1:2 w l, 'gr_32beads.ref' u 1:2 w l, 'gr_classical.ref' u 1:2 w l`.

## Expected results

The `.ref` files are averages of long runs. The runs above, with the GPU
code of Tinker-HP 1.3.0 on an A100, reproduce them:

| | First O-O peak (height) | RMS difference from the reference g(r) |
|---|---|---|
| RPMD, 32 beads, 20 ps | 2.85 (reference 2.86) | 0.02 (O-O), 0.01 (O-H, H-H) |
| QTB, 200 ps | 2.53 (reference 2.61) | about 0.01 |
| adQTB, 200 ps | 2.75 (reference 2.81) | about 0.01 |
| classical (`gr_classical.ref`, one bead) | 3.25 | |

![O-O and H-H radial distribution functions of classical, RPMD, QTB and adQTB water](gr.png)

The classical curves are those of `gr_classical.ref`; the others come from
the three runs above (columns 2 and 4 of `gr.dat`).

The quantum nuclei soften the structure: the first O-O peak drops from 3.25
(classical) to about 2.85 (RPMD), and the intramolecular H-H peak broadens.
QTB, which suffers from zero-point energy leakage, over-softens it (2.53);
adQTB corrects it (2.75), close to RPMD at the cost of a classical run.

The spectra of H have their bending peak at 1490 cm⁻¹ and their stretching
peak at 3647 cm⁻¹, as in `QTB_spectra_H_2.out.ref`. In adQTB, the friction
in the stretching region moves away from its initial 20 ps⁻¹ (18.1 ps⁻¹ for
H after 200 ps, 17.8 in `gamma_restart.out.ref`, from a longer run).

The CPU code gives the same temperatures (943 K for QTB, 906 K and a
centroid at 297 K for RPMD over the first steps).

## 5. Going further: benzene in water

`solvated_benzene/` holds a benzene molecule in AMOEBA water (3000 atoms,
the parameters of `solvated_benzene/qamoeba09.prm`), with RPMD (`RPMD/`, 32
beads, polarization on the centroids: `centroid_longrange`,
`polar_centroid`) and adQTB (`adQTB/`, which also computes the infrared
spectrum, `ir_spectra`, and adapts the friction of selected atom types with
`adqtb_modifier`):

```sh
cd solvated_benzene/RPMD
mpirun -np 1 $BIN/pimd.fpa benzenebox 200000 2 1 2 300         # NVT; NPT: ... 4 300 1
cd ../adQTB
mpirun -np 1 $BIN/dynamic.fpa benzenebox 200000 2 1 2 300
```

Both were checked for 1000 steps with the GPU code of Tinker-HP 1.3.0 (about
70 s for RPMD and 10 s for adQTB on an A100); the full 400 ps runs give the
converged spectra.

## Going further

- The manual: [nuclear quantum effects](https://tinkertools.github.io/tinker-hp/latest/methods/quantum.html),
  with every keyword of RPMD, QTB and adQTB.
- Run RPMD with fewer beads (`nbeads 8`, 16) and watch the O-O peak move
  towards the classical one.
- Run the QTB longer and compare its H spectrum with adQTB's.

## Troubleshooting

- *The temperature is 900 K instead of 300 K*: it is the quantum kinetic
  temperature (sections 2 and 3); the thermostat holds the system at 300 K.
