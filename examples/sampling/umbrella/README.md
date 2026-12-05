# Umbrella sampling: an ion pair in water

The salt bridge between an acetate and a trimethylammonium in a box of water
(2472 atoms), described with an AMOEBA parameter file for this system
(`AMOEBABIO18_modified.prm`). The potential of mean force (PMF) along the
distance between atom 2 (acetate) and atom 20 (trimethylammonium) is
reconstructed from 15 restrained windows, from 2.2 to 5.0 Å, with the
weighted histogram analysis method (WHAM).

| | |
|---|---|
| Shows | the `restrain-distance` keyword, umbrella windows, WHAM |
| Runs on | CPU and GPU |
| Size, time | 2472 atoms; 15 windows of at least 1 ns each |

## Method

Each window adds a harmonic restraint on the distance d between the two
atoms, centered on its own value d₀:

E = k (d − d₀)²   (`restrain-distance 2 20 10 d₀`, k = 10 kcal/mol/Å²)

Each window samples the region around its d₀; WHAM combines the biased
distributions into the unbiased PMF. The windows must overlap: their
histograms must cover the whole range without gaps.

With the domain decomposition, both restrained atoms must be known to the
same process. Their distance stays below the cutoffs here; for restrained
atoms further apart, set `dd-cutoff` to at least their distance.

## Run

1. Create the 15 windows (directories `2.2` to `5.0`, each with
   `complex.xyz` and a `complex.key` restrained at its center):

   ```sh
   ./windows.sh
   ```

2. Run each window, in its directory, for at least 1 ns (NPT, 300 K, 1 atm;
   with `BIN` as in [`../../basics/watersmall`](../../basics/watersmall/README.md)):

   ```sh
   cd 2.2 && mpirun -np 8 $BIN/dynamic.prod complex 500000 2.0 0.25 4 300.0 1.0
   ```

3. From this directory, extract the distances of each window, their
   histograms and the `metadata` file of WHAM, then run WHAM (the program of
   A. Grossfield, http://membrane.urmc.rochester.edu/content/wham) and plot
   the PMF:

   ```sh
   python3 windows.py                         # wham<d>, hist<d>, metadata
   wham 2.2 5.0 100 0.0001 300 0 metadata out # range, bins, tolerance, T, padding
   gnuplot PMF.gnu                            # PMF.png
   ```

   `windows.py` leaves out the first 10 % of each window (equilibration under
   the restraint; `--skip`). Tinker's restraint is k (d − d₀)² while WHAM
   uses K/2 (d − d₀)², so `metadata` gives K = 2k = 20.

## Expected results

With AMOEBA, the PMF has a minimum at the contact distance, around 2.7 to
2.8 Å, and a barrier of about 1 kcal/mol to separate the pair; with
CHARMM22 and CMAP the same salt bridge is much stronger, about 4.7 kcal/mol,
as fixed charge force fields tend to overstabilize salt bridges. The
histograms (`hist<d>`) overlap most around 2.7 to 2.8 Å; the region between
3.0 and 3.2 Å is the least sampled, and longer windows or more windows there
(3.05, 3.1, 3.15) improve it. Comparing the PMFs of 1 ns and 2 ns windows
checks the convergence.
