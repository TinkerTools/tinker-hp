# Alchemical free energies with lambda-ABF-OPES

What is the free energy of taking a water molecule out of liquid water? This
tutorial computes it, the hydration free energy of water with the AMOEBA
polarizable force field, by decoupling one molecule from the others. The
coupling parameter λ (1: fully interacting, 0: decoupled) is a dynamical
variable (lambda dynamics); adaptive biasing force (ABF) flattens the free
energy along it, and an OPES bias on the same variable fills its valleys:
lambda-ABF-OPES (Lagardère et al., J. Chem. Theory Comput. 2024,
https://doi.org/10.1021/acs.jctc.3c01249; Ansari et al. 2025). The same
inputs then give the hydration free energy with TIP3P, and an advanced
section describes the absolute binding free energy of a guest to a host.

| | |
|---|---|
| You will learn | `lambdadyn`, `ligand` and soft-core keywords; the Colvars `alchLambda` variable with ABF and OPES biases; splitting a decoupling into electrostatic and van der Waals legs; reading the free energy and checking its convergence |
| Prerequisites | a build with Colvars: CPU `./configure --enable-colvars` (programs `dynamic_colvars_tcl.prod`), or a GPU `-colvars` preset (`dynamic_clv.fpa`); Python 3; the first tutorial, [`../../basics/watersmall`](../../basics/watersmall) |
| Runs on, time | CPU and GPU; water, 648 atoms: about 2 hours for the ELEC leg and 40 minutes for the VDW leg on one GPU (RTX 3090), about 1.5 hours per TIP3P leg on 16 CPU cores |
| Files | `water-amoeba-example/`, `water-tip3p-example/`, `sampl6-9-example/`, `free_energy.py` |

Set `BIN` to the programs of a build with Colvars and run each leg in its
own directory.

## 1. The decoupling and its two legs

The molecule to decouple is given by `ligand -1 3` (atoms 1 to 3) in the key
files. Its interactions with the rest of the system are switched off in two
legs, each in its own directory:

- `ELEC`: λ from 1 to 0.5 switches off its charges, multipoles and
  polarization (`lambda 1.0`, the starting value, in `ELEC/watersmall.key`);
- `VDW`: λ from 0.5 to 0 switches off its van der Waals interactions with a
  soft core, which avoids the singularity when the molecule vanishes
  (`lambda 0.5`, `vdw-annihilate`, `vdw-sc-exp 2`, `vdw-sc-alpha 0.3`).

`lambdadyn` makes λ a dynamical variable of Colvars: `watersmall.colvars`
defines it (`alchLambda`) between the bounds of the leg, as a particle of
mass `extendedmass` coupled to a thermostat at 300 K, and puts two biases on
it:

```text
abf {                      # adaptive biasing force: estimates the mean force
  colvars l                # on lambda and cancels it, flattening the free energy
  fullSamples 200
  historyFreq 1000         # a copy of the free energy profile every 1000 steps
}
opes_metad {               # OPES: an adaptive bias that fills the free energy
  name opes_l              # valleys along lambda, up to `barrier` kcal/mol
  colvars l
  barrier 5
  ...
}
```

ABF estimates the free energy along λ from the mean force; OPES only helps λ
move. Without the `opes_metad` block, the same input runs plain lambda-ABF.

## 2. Run the two legs

```sh
cd water-amoeba-example/ELEC
mpirun -np 1 $BIN/dynamic_clv.fpa watersmall 2000000 1.0 1.0 2 300.0    # 2 ns at 1 fs, NVT, 300 K
cd ../VDW
mpirun -np 1 $BIN/dynamic_clv.fpa watersmall 200000 10.0 1.0 2 300.0    # 2 ns at 10 fs
```

(on the CPU, `mpirun -np 4 $BIN/dynamic_colvars_tcl.prod ...`). The `ELEC`
leg uses the BAOAB integrator at 1 fs; the `VDW` leg BAOAB-RESPA1 with
`heavy-hydrogen`, which allows 10 fs steps.

Each run writes, besides the trajectory, the Colvars files of the leg:

| File | Content |
|---|---|
| `watersmall.colvars.traj` | λ, the total and applied forces on it, every 1000 steps |
| `watersmall.pmf` | the free energy A(λ) from ABF at the end of the run |
| `watersmall.hist.pmf` | A(λ) every `historyFreq` steps: its convergence |
| `watersmall.colvars.opes_l.*` | the OPES bias and its kernels |
| `watersmall.colvars.state` | the restart of Colvars: a new run continues from it |

Check in `watersmall.colvars.traj` (second column) that λ travels the whole
range of the leg several times: a λ stuck at one end means the bias has not
converged yet.

## 3. The free energy

For each leg, the free energy difference between its two ends is
A(λ_min) − A(λ_max) in `watersmall.pmf`. `free_energy.py` prints it, with its
history (one line every 250 ps); from `water-amoeba-example/`:

```sh
python3 ../free_energy.py ELEC/watersmall --ps 1     # 1000 steps of 1 fs between two profiles
python3 ../free_energy.py VDW/watersmall --ps 10     # 1000 steps of 10 fs
```

```text
lambda from 0.500 to 1.000
time (ns)   A(lambda_min) - A(lambda_max) (kcal/mol)
    0.250      8.415
    0.500      8.118
    ...
    2.000      7.796
final          7.796
```

The decoupling free energy is the sum of the two legs, and the hydration
free energy is its opposite (taking the molecule from vacuum into water):

ΔG_hyd = −(ΔA_ELEC + ΔA_VDW)

(water has no intramolecular non-bonded interactions to correct for).

## Expected results

From 2 ns per leg with the GPU code of Tinker-HP 1.3.0:

| | ΔA_ELEC (1 → 0.5) | ΔA_VDW (0.5 → 0) | ΔG_hyd |
|---|---|---|---|
| AMOEBA, lambda-ABF-OPES | 7.80 | −2.19 | **−5.61** kcal/mol |
| AMOEBA, lambda-ABF (no OPES block) | 7.77 | −2.12 | **−5.64** kcal/mol |
| TIP3P, lambda-ABF-OPES (CPU code) | 8.30 | −2.14 | **−6.16** kcal/mol |

The experimental hydration free energy of water is −6.3 kcal/mol. Expect
your values within a few tenths of kcal/mol: each run is a single
trajectory.

![A(λ) over both legs, and the hydration free energy against the simulation time](free_energy.png)

Left, the free energy along λ of the two AMOEBA runs at the end, the `VDW`
leg (0 to 0.5) joined to the `ELEC` leg (0.5 to 1) and A(1) set to 0: A(0) is
the decoupling free energy, the opposite of ΔG_hyd. Right, ΔG_hyd from the
profiles written every 10 ps of each leg (`watersmall.hist.pmf`): the sum of
the two legs stays within 0.2 kcal/mol of its final value after about 1 ns
per leg, with both methods.

**Convergence.** The histories of the two AMOEBA runs stay within 0.2
kcal/mol of their final value after about 0.85 ns for the `ELEC` leg (both
methods), and after 0.16 ns (ABF) and 0.8 ns (ABF-OPES) for the `VDW` leg.
On this system OPES does not speed up the convergence: the free energy along
λ is smooth, without valleys to fill, and ABF alone converges in a fraction
of a nanosecond. OPES pays off for harder transformations, with rugged free
energy profiles along λ, such as the decoupling of a ligand from its host
below. Both methods give the same free energy, as they should: OPES changes
how λ is sampled, not what ABF estimates.

## 4. Another force field: TIP3P

`water-tip3p-example/` has the same two legs with the TIP3P water model
(CHARMM22 parameters, `integrator verlet` at 1 fs, 2 ns per leg). Run them
as above and compare the hydration free energy with AMOEBA's: the
electrostatic leg carries the difference.

## 5. Advanced: the binding free energy of a guest to a host

`sampl6-9-example/` computes the absolute binding free energy of the guest 9
of the SAMPL6 challenge (`cg9`) to the host cucurbit[8]uril (`cb8`), with
AMOEBA (about 6400 atoms). The same two legs are run twice:

- in water, `solv/ELEC` and `solv/VDW` (the guest alone, `cg9`):
  ΔG_solv,elec and ΔG_solv,vdw;
- in the complex, `complex/ELEC` and `complex/VDW` (`cb8-cg9`):
  ΔG_comp,elec and ΔG_comp,vdw.

Each leg runs 10 ns in the NPT ensemble, for instance
`mpirun -np 1 $BIN/dynamic_clv.fpa cg9 10000000 1.0 1.0 4 300.0 1.0` in
`solv/ELEC`.

In the complex, the decoupled guest would drift away from the host: a
distance-to-bound-configuration (DBC) restraint, defined in the `.colvars`
files of `complex/`, keeps it in the binding site. Its free energy is
computed separately, in the gas phase: `DBC-gas/` runs 20 ns (20 000 000
steps of 1 fs; its `.colvars` file changes the restraint in 20 stages of 1
ns) with the output in `dyn.out`, then `python3 integrate.py` integrates the
derivatives printed in `dyn.out` into ΔG_restr,DBC. Releasing the harmonic
restraint on the center of mass of the guest (3.5 Å, 100 kcal/mol/Å²) gives
ΔG_restr,COM = 1.2912 kcal/mol (from the `freefix` program of Tinker 8),
which includes the standard state of 1 M. Then

ΔG_bind = (ΔG_comp,elec + ΔG_comp,vdw) − (ΔG_solv,elec + ΔG_solv,vdw) + ΔG_restr,DBC + ΔG_restr,COM

A second collective variable, the distance between the Cl⁻ ion and the
nitrogen of the guest, carries a λ-dependent restraint (`script.tcl`) that
keeps them apart at intermediate λ; it is specific to this system. The
paper gives the reference values. Each of the four legs was checked for 100
ps with the GPU code of Tinker-HP 1.3.0: λ covers the whole range of its leg
(1 to 0.5, or 0.5 to 0).

## Going further

- The manual: [free energy methods](https://tinkertools.github.io/tinker-hp/latest/methods/free-energy.html),
  with every keyword of lambda dynamics, and the
  [Colvars reference for Tinker-HP](https://colvars.github.io/master/html-tinkerhp/).
- Run the `ELEC` leg twice more and compare the three histories: the spread
  between independent runs tells the real uncertainty.
- Change `barrier` in the `opes_metad` block, or remove the block, and
  compare the λ trajectories in `watersmall.colvars.traj`.

## Troubleshooting

- *λ does not move*: `lambdadyn` needs a build with Colvars and the
  `.colvars` file of the leg next to the key file (the programs of a build
  with Colvars have `colvars` or `clv` in their name).
- *A new run does not start from λ = 1 (or 0.5)*: Colvars continues from
  `watersmall.colvars.state` when it exists; remove it (and the `.pmf`,
  `.grad`, `.count` files) to start afresh.
