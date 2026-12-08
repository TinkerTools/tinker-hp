# Umbrella sampling: the free energy of an ion pair in water

How much does it cost to break a salt bridge in water? This tutorial computes
the potential of mean force (PMF), the free energy along the distance between
the trimethylammonium cation and the acetate anion of an ion pair in a box of
water, described by the AMOEBA polarizable force field. The distance is
restrained in 15 windows (umbrella sampling), and the weighted histogram
analysis method (WHAM) combines the windows into the PMF.

| | |
|---|---|
| You will learn | distance restraints (`restrain-distance`); setting up umbrella windows; checking their overlap; WHAM; reading a PMF |
| Prerequisites | a CPU or GPU build of Tinker-HP; Python 3 with numpy; gnuplot (optional); the first tutorial, [`../../basics/watersmall`](../../basics/watersmall) |
| Runs on, time | CPU and GPU; 15 windows of 1 ns: about 25 minutes each on one A100 GPU, about 6 hours each on 8 CPU cores; the windows are independent and can run at the same time |
| Size | 2472 atoms (the ion pair and 817 water molecules), cubic box of 30 Å |

Set `BIN` as in [`../../basics/watersmall`](../../basics/watersmall) and run
everything in this directory.

## 1. The system and the restraint

`complex.xyz` holds the two ions and the water. The atoms that matter:

| Atoms | Molecule |
|---|---|
| 1-14 | trimethylammonium, (CH₃)₃NH⁺: atom 1 is the H on the nitrogen, atom 2 the nitrogen |
| 15-21 | acetate, CH₃COO⁻: atoms 20 and 21 are the two oxygens |
| 22-2472 | water |

The salt bridge is the hydrogen bond N-H···O between them; its coordinate is
the distance d between atom 2 (N) and atom 20 (O). `AMOEBABIO18_modified.prm`
is AMOEBA (`amoebabio18`) with the parameters of these two ions (types 401 to
407 and 501 to 514).

In each window, the key file adds a harmonic restraint on d, centered on a
value d₀ of its own:

```text
restrain-distance   2 20 10 d₀
```

that is, an energy k (d − d₀)² with k = 10 kcal/mol/Å² (Tinker's convention,
without the factor ½). Each window then samples the distances around its d₀,
even where the free energy is high; the restraint is removed afterwards by
WHAM. The rest of `window.key` is a usual setup: the 30 Å box, particle mesh
Ewald, the RESPA integrator (2 fs) with the Bussi thermostat and the Monte
Carlo barostat, and `archive` to write the frames to a single file,
`complex.arc`.

With the domain decomposition, both restrained atoms must be known by the
same process. Their distance stays below the cutoffs here; for restrained
atoms further apart, set `dd-cutoff` to at least their distance.

## 2. Create the windows

```sh
./windows.sh
```

creates 15 directories, `2.2` to `5.0` every 0.2 Å, each with `complex.xyz`
and a `complex.key` where the `XXX` of `window.key` is replaced by the
center of the window.

## 3. Run the windows

In each directory, 1 ns in the NPT ensemble at 300 K and 1 atm:

```sh
cd 2.2 && mpirun -np 8 $BIN/dynamic.prod complex 500000 2.0 0.25 4 300.0 1.0 && cd ..
```

and the same in `2.4`, ..., `5.0`; on a GPU, `mpirun -np 1` with the GPU
program, one window per GPU. All windows start from the same structure, in
contact (d ≈ 2.8 Å): the first picoseconds pull the pair to the center of the
window, which is why the analysis leaves out the first 10 % of each run.

## 4. WHAM: from the windows to the PMF

```sh
python3 windows.py
```

reads the trajectories, computes d in each frame (with the minimum image
in the periodic box) and prints, for each window, the number of frames used
and the mean distance:

```text
2.2: 3600 frames, mean distance 2.680
2.4: 3600 frames, mean distance 2.721
2.6: 3600 frames, mean distance 2.758
2.8: 3600 frames, mean distance 2.828
3.0: 3600 frames, mean distance 2.926
3.2: 3600 frames, mean distance 3.137
...
5.0: 3600 frames, mean distance 5.008
pmf: minimum at 2.78 A
```

The windows at 2.2 to 2.6 Å do not reach their center: the repulsion between
the ions at short range is stronger than the restraint, and they all sample
the contact. From 3.2 Å on, each window stays close to its center.

`windows.py` writes:

- `hist2.2`, ..., `hist5.0`: the histogram of d in each window. Neighbouring
  windows must overlap; plot them together to check it, for instance in
  gnuplot: `plot for [w in "2.2 2.4 2.6 2.8 3.0 3.2 3.4 3.6 3.8 4.0 4.2 4.4 4.6 4.8 5.0"] 'hist'.w w l title w`.
  Here every pair of neighbouring windows shares between 47 % (3.2 and 3.4
  Å, the least sampled region) and 83 % of its distribution. A gap between
  two windows would leave the PMF undefined there: add a window in between.
- `pmf`: the PMF in kcal/mol, with its minimum at 0.

WHAM finds the unbiased distribution P(d) from the biased histograms nᵢ(d)
of the windows (Nᵢ frames each, bias Uᵢ(d) = k (d − d₀ᵢ)²) by iterating to
self-consistency

P(d) = Σᵢ nᵢ(d) / Σᵢ Nᵢ exp(−(Uᵢ(d) − fᵢ)/kT),   exp(−fᵢ/kT) = Σ_d P(d) exp(−Uᵢ(d)/kT)

and the PMF is −kT ln P(d). The function `wham` of `windows.py` does exactly
this, in a few lines.

```sh
gnuplot PMF.gnu      # PMF.png
```

## Expected results

The numbers above come from 1 ns windows run with the GPU code of Tinker-HP
1.3.0 (mixed precision, one A100 per window), and so does the PMF below
(`PMF.png`, from `gnuplot PMF.gnu`).

![PMF along the N-O distance](PMF.png)

The PMF has:

- a minimum at the contact distance, **2.78 Å**: the N-H···O hydrogen bond
  of the salt bridge;
- a barrier of **about 1.0 kcal/mol at 3.2 Å**, between the contact pair and
  the pair separated by water;
- beyond the barrier, a slow decrease to about 0.1 kcal/mol at 5 Å.

So in water, with a polarizable force field, the separated ions are about as
stable as the contact pair at this distance: the salt bridge is weak. The PMF
is the free energy along d itself; to compare the bound and separated states
as concentrations, add the volume term 2 kT ln d, which favours the larger
distances.

Your PMF will differ by a few tenths of kcal/mol: other random numbers, or
the CPU code, give other trajectories. WHAM as written in `windows.py` agrees
with MBAR (pymbar) on the same samples to 0.02 kcal/mol.

## Going further

- Convergence: compare the PMF of the first and second halves of each window
  (`--skip 0.5` uses only the second half), or run 2 ns per window.
- Add windows at 3.1 and 3.3 Å, where the overlap is the smallest, and see how
  the barrier changes.
- [pymbar](https://github.com/choderalab/pymbar) implements MBAR, which
  generalizes WHAM without histograms and gives error bars.
- The manual: [restraints and sampling](https://tinkertools.github.io/tinker-hp/latest/methods/sampling.html).

## Troubleshooting

- *`windows.py` reports `no 3.0/complex.arc, left out`*: that window did not
  run (or not in its directory); the PMF is then computed without it, and the
  overlap of its neighbours tells whether that leaves a gap.
- *The PMF is noisy or has a step*: look at the histograms of the windows
  around it; too little overlap or too short runs.
