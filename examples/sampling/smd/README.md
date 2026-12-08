# Steered molecular dynamics: pulling benzene out of lysozyme

A benzene molecule bound in the buried pocket of the L99A mutant of T4
lysozyme (PDB 181L) is pulled out of the pocket by steered molecular dynamics
(SMD): a spring attached to the benzene is moved at constant velocity, and
the force needed to drag the benzene along tells where it meets resistance.
The work done along the pull is the starting point of free energy estimates
from nonequilibrium pulls.

| | |
|---|---|
| You will learn | the `CVSMD` keywords; the SMD output file; plotting the pulling distance, force and work; why one pull does not give a free energy |
| Prerequisites | a GPU build of Tinker-HP; gnuplot and tclsh for the plots; the first tutorial, [`../../basics/watersmall`](../../basics/watersmall) |
| Runs on, time | GPU (in Tinker-HP 1.3.0, SMD is unstable with the CPU code: fixed in a later release); a 2 ns pull is 1 000 000 steps of 2 fs, about 20 minutes on one RTX 3090 |
| Size | 19 789 atoms: lysozyme, benzene, water and ions, cubic box of 60 Å, CHARMM22 with CMAP and benzene parameters (`charmm22cmap-benzene.prm`) |

Set `BIN` as in [`../../basics/watersmall`](../../basics/watersmall) and run
everything in this directory.

## 1. The method: constant velocity SMD

A harmonic spring of constant k links the center of mass (COM) **R**(t) of
the steered atoms to a dummy point that starts on the initial COM **R**₀ and
moves at constant velocity v along a direction **n**:

U(t) = ½ k (v t − (**R**(t) − **R**₀)·**n**)²

As long as the benzene follows the dummy point, the spring is relaxed; when
the benzene is held back (by the walls of the pocket), the spring stretches
and pulls harder. The force of the spring along **n** is recorded during the
pull, and its integral along the path is the work W.

## 2. The key file

`cvsmd.key` is a usual setup (the 60 Å box, particle mesh Ewald for the
charges, `integrator respa` with 2 fs steps, `archive`) followed by the SMD
block:

| Keyword | Meaning |
|---|---|
| `CVSMD` | constant velocity SMD |
| `SMDk 7.00` | spring constant k, kcal/mol/Å² |
| `SMDvel 0.01` | velocity v of the dummy point, Å/ps: 2 ns move it by 20 Å |
| `SMDatoms 12 -2604 2615` | the steered atoms: 12 atoms, the range 2604 to 2615 (the benzene) |
| `SMDdir -4.834 5.513 -2.323` | the direction **n**, towards the exit of the pocket (normalized by Tinker-HP) |
| `SMDoutputfreq 500` | a line of `SMD_output.dat` every 500 steps (1 ps) |
| `SMDdt 0.002` | the advance of the spring at each step: it must equal the time step (ps) |

Four atoms of the protein are held fixed (`inactive 2 845 1964 2582`), so
that the protein does not drift along with the benzene, and the CMAP term is
turned off (`tortorterm none`).

With the domain decomposition, every steered atom must be known by the
process that computes the COM: when the steered atoms spread over more than
a few Å, set `dd-cutoff` to at least their radius of gyration.

## 3. Run

```sh
mpirun -np 1 $BIN/dynamic.fpa system -k cvsmd.key 1000000 2.0 1.0 4 300.0 1.0
```

with the program of your GPU build (`.fpa` in mixed precision, `.gpu` in
double precision). `-k cvsmd.key` gives the key file, as its name differs
from the one of `system.xyz`; then 1 000 000 steps of 2 fs, a frame every
1 ps, NPT at 300 K and 1 atm.

## 4. The output

`SMD_output.dat` first lists the SMD parameters, the steered atoms, the
initial COM and the normalized direction:

```text
   Automatic coordinates of the SMD COM :
           -7.879       5.403       1.177
   ...
   Normalized motion directory vector:
     -0.628497236     0.716778085    -0.302027116
```

(a missing or wrong parameter is reported there, and the run stops), then
one line per picosecond:

| Column | Content |
|---|---|
| 1 | `SMD` |
| 2 | time (ps) |
| 3, 4, 5 | x, y, z of the COM (Å) |
| 6, 7, 8 | x, y, z of the spring force (kcal/mol/Å) |

## 5. Plots

The scripts read `SMD_output.dat` in this directory; their parameters (the
initial COM, the direction, v, the time step and the output interval) are
set for this example, and must be changed for another system:

1. **Displacement of the COM along n against time**, with the dummy point:
   `gnuplot cvsmd_distance_vs_time.gnu` writes `Time_distance.png`
   (`xCOM`, `yCOM`, `zCOM` at the top: the initial COM; `xdir`, `ydir`,
   `zdir`: the normalized direction).
2. **Pulling force along n against time**: `gnuplot force_vs_time.gnu`
   writes `Force_time.png` (`xdir`, `ydir`, `zdir`: the normalized
   direction).
3. **Work against the distance pulled**: `tclsh work.tcl` integrates the
   force along the pull into `work.dat`, then `gnuplot work.gnu` writes
   `work.png` (`nx`, `ny`, `nz`, `v`, `dt` and `outputfreq` at the top of
   `work.tcl`).

## Expected results

`cvsmd.SMD_output.ref` is the output of a complete 2 ns pull with the GPU
code of Tinker-HP 1.3.0, and `cvsmd_distance.png`, `cvsmd_force.png` and
`cvsmd_work.png` are its three plots:

![Displacement of the COM along n and the dummy point against time](cvsmd_distance.png)

![Pulling force along n against time](cvsmd_force.png)

![Pulling work against the distance pulled](cvsmd_work.png)

Along the pull:

| Time (ps) | 250 | 400 | 500 | 750 | 1000 | 1500 | 2000 |
|---|---|---|---|---|---|---|---|
| Dummy point (Å) | 2.5 | 4.0 | 5.0 | 7.5 | 10.0 | 15.0 | 20.0 |
| COM along n (Å) | 1.2 | 2.9 | 4.4 | 7.8 | 9.9 | 15.0 | 20.1 |
| Work (kcal/mol) | 10.9 | 22.6 | 26.5 | 29.2 | 28.5 | 36.1 | 37.7 |

- While the benzene is in the pocket, it lags behind the dummy point and the
  force rises, up to about 9 kcal/mol/Å (averaged over 50 ps) around 370 ps;
- it leaves the pocket between 400 and 750 ps: the force falls and the COM
  catches up with the dummy point;
- once in the solvent the force averages about 1 kcal/mol/Å (the friction of
  water at 0.01 Å/ps) and the work keeps increasing slowly, to about 38
  kcal/mol after 20 Å.

Another pull, with other random numbers, gives a similar profile with a peak force between 8 and 10 kcal/mol/Å; the work at
the end varies by a few kcal/mol.

A single pull overestimates the free energy of the process: part of the work
is dissipated (the friction above). Free energies come from many pulls,
through the Jarzynski equality exp(−ΔF/kT) = ⟨exp(−W/kT)⟩, or its second
order cumulant expansion ΔF ≈ ⟨W⟩ − (⟨W²⟩ − ⟨W⟩²)/2kT when the work
distribution is close to Gaussian, and from slower pulls.

## Going further

- Estimate the cost of 20 pulls at 1, 0.1, 0.01 and 0.001 Å/ps.
- Run 10 pulls at 0.1 Å/ps (200 ps each) and compare ΔF from the Jarzynski
  equality and from the cumulant expansion.
- The manual describes every SMD keyword, including the second spring
  restraining the motion perpendicular to **n** (`SMDk2`):
  [sampling methods](https://tinkertools.github.io/tinker-hp/latest/methods/sampling.html).

## Troubleshooting

- *`SMD_output.dat` stops with a message*: a keyword of the SMD block is
  missing or wrong; the message names it.
- *`work.tcl` gives a wrong scale*: `dt` and `outputfreq` at its top must be
  those of the run (the time between two lines of `SMD_output.dat` is
  `dt` × `outputfreq`).
