# Steered molecular dynamics: benzene leaving lysozyme

A benzene molecule bound in the buried pocket of lysozyme (PDB 181L),
solvated and neutralized (19 789 atoms, CHARMM22 with CMAP and benzene
parameters in `charmm22cmap-benzene.prm`), is pulled out of the pocket by
steered molecular dynamics (SMD), at constant velocity (CVSMD) or with a
constant force (CFSMD).

| | |
|---|---|
| Shows | the `CVSMD` and `CFSMD` keywords, the SMD output, the pulling work |
| Runs on | CPU and GPU |
| Size, time | 19 789 atoms; a 2 ns pull is 200 000 steps of 10 fs (BAOAB-RESPA1 with `heavy-hydrogen`) |

## Method

In **CVSMD**, a harmonic spring of constant `SMDk` links the center of mass
(COM) of the steered atoms to a dummy point that moves at constant velocity
`SMDvel` along the direction **n** (`SMDdir`, normalized by Tinker-HP):

U = ½ k (v t − (**R**(t) − **R**₀)·**n**)²

where **R**₀ is the initial COM. An optional second spring (`SMDk2`)
restrains the motion perpendicular to **n**. In **CFSMD**, a constant force
`SMDfor` (kcal/mol/Å) is applied to the COM along **n**. The manual's
sampling page describes every SMD keyword.

Here the steered atoms are the 12 atoms of benzene (`SMDatoms 12 -2604 2615`,
the atoms 2604 to 2615), pulled along (-4.834, 5.513, -2.323), towards the
exit of the pocket; CVSMD uses k = 7 kcal/mol/Å² and v = 0.01 Å/ps, so 2 ns
pull the COM by 20 Å; CFSMD a force of 5 kcal/mol/Å.

With the domain decomposition, every steered atom must be known by a process
that computes the COM: when they spread over more than a few Å, set
`dd-cutoff` to at least the radius of gyration of the steered atoms.

## Run

With `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md),
each run in its own copy of the directory (both write `SMD_output.dat`):

```sh
mpirun -np 8 $BIN/dynamic.prod system -k cvsmd.key 200000 10.0 1.0 4 300.0 1.0   # CVSMD, NPT
mpirun -np 8 $BIN/dynamic.prod system -k cfsmd.key 200000 10.0 1.0 2 300.0       # CFSMD, NVT
```

## Output and analysis

`SMD_output.dat` first lists the SMD parameters read from the keyfile, the
steered atoms, the initial COM and the normalized direction (with a message
and a stop if a parameter is missing or wrong), then one line per output
interval (`SMDoutputfreq` steps), starting with `SMD`:

| Column | Content |
|---|---|
| 2 | time (ps) |
| 3, 4, 5 | x, y, z of the COM (Å) |
| 6, 7, 8 | x, y, z of the spring force (CVSMD only) |

The `.gnu` scripts (gnuplot) and `work.tcl` (tclsh) plot three curves from
`SMD_output.dat`:

1. **Distance of the COM from its start against time**, both methods:
   `gnuplot cvsmd_distance_vs_time.gnu` (or `cfsmd_...`), which writes
   `Time_distance.png`. Set `xCOM`, `yCOM`, `zCOM` in the script to the
   initial COM printed at the top of `SMD_output.dat`.
2. **Pulling force against time**, CVSMD: `gnuplot force_vs_time.gnu`
   (`Force_time.png`).
3. **Pulling work against distance**, CVSMD: `tclsh work.tcl` integrates the
   force along the pull into `work.dat`, then `gnuplot work.gnu`. Set the
   normalized direction `nx`, `ny`, `nz` (from `SMD_output.dat`), the
   velocity `v`, the time step `dt` (ps) and `outputfreq` at the top of
   `work.tcl` to those of the run.

## Expected results

`cvsmd.SMD_output.ref` and `cfsmd.SMD_output.ref` are the outputs of
complete runs, and the `.png` files their curves:

- CVSMD (`cvsmd_distance.png`, `cvsmd_force.png`, `cvsmd_work.png`): the
  COM follows the dummy point; the pulling force rises to a plateau of about
  10 kcal/mol/Å between 300 and 500 ps, while benzene leaves the pocket,
  then falls as the structure relaxes. The work along the pull reaches about
  36 kcal/mol.
- CFSMD (`cfsmd_distance.png`): 5 kcal/mol/Å does not take benzene out of
  the pocket within the run; a larger force or a longer run is needed.

A single pull overestimates the free energy of the process: free energies
come from many pulls, through the Jarzynski equality,
exp(−βΔF) = ⟨exp(−βW)⟩, or its second order cumulant expansion when the
work distribution is close to Gaussian, and from slower pulls. Exercises:
estimate the cost of 20 pulls at 1, 0.1, 0.01 and 0.001 Å/ps; run 10 pulls
at 0.1 Å/ps and compare ΔF from the Jarzynski equality and from the
cumulant expansion.
