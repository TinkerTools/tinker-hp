#!/usr/bin/env python3
"""Potential of mean force from the umbrella windows, with WHAM.

For each window directory (2.2, 2.4, ...), reads complex.arc, computes the
distance between the two restrained atoms in each frame (minimum image in the
periodic box) and writes, in the current directory:

- hist<window>: the histogram of these distances, to check that neighbouring
  windows overlap;
- pmf: the potential of mean force (kcal/mol) along the distance, from the
  weighted histogram analysis method (WHAM), with its minimum set to 0.

    python3 windows.py [--atoms 2 20] [--k 10] [--skip 0.1] [--temperature 300]

--skip leaves out that fraction of each trajectory (equilibration under the
restraint). The bias of each window is Tinker's restraint, k (d - d0)^2.
Requires numpy.
"""

import argparse
import math
import os

import numpy as np

WINDOWS = ["2.2", "2.4", "2.6", "2.8", "3.0", "3.2", "3.4", "3.6", "3.8", "4.0",
           "4.2", "4.4", "4.6", "4.8", "5.0"]
BOLTZMANN = 0.0019872041  # kcal/mol/K


def frames(path):
    """Yield (box lengths or None, {atom: (x, y, z)}) for each frame of a Tinker .arc file."""
    with open(path) as stream:
        while True:
            header = stream.readline()
            if not header.strip():
                return
            natoms = int(header.split()[0])
            line = stream.readline()
            fields = line.split()
            box = None
            try:
                values = [float(item) for item in fields]
                if len(values) == 6:
                    box = values[:3]
                    line = stream.readline()
            except ValueError:
                pass
            coordinates = {}
            for index in range(natoms):
                if index:
                    line = stream.readline()
                fields = line.split()
                coordinates[int(fields[0])] = tuple(float(item) for item in fields[2:5])
            yield box, coordinates


def distance(a, b, box):
    total = 0.0
    for i in range(3):
        delta = b[i] - a[i]
        if box:
            delta -= box[i] * round(delta / box[i])
        total += delta * delta
    return math.sqrt(total)


def wham(counts, centers, k, grid, kt, tolerance=1e-7, max_iterations=100000):
    """Unbiased probability on the grid from the biased histograms (one row per window).

    Iterates the WHAM equations
        P(x) = sum_i n_i(x) / sum_i N_i exp(-(U_i(x) - f_i)/kT)
        exp(-f_i/kT) = sum_x P(x) exp(-U_i(x)/kT)
    with U_i(x) = k (x - d0_i)^2, until the free energies f_i change by less
    than the tolerance (kcal/mol).
    """
    bias = np.exp(-k * (grid[None, :] - centers[:, None]) ** 2 / kt)  # windows x bins
    total = counts.sum(axis=1)
    f = np.zeros(len(centers))
    for _ in range(max_iterations):
        denominator = (total[:, None] * bias * np.exp(f[:, None] / kt)).sum(axis=0)
        probability = counts.sum(axis=0) / denominator
        probability /= probability.sum()
        new_f = -kt * np.log((bias * probability[None, :]).sum(axis=1))
        new_f -= new_f[0]
        if np.abs(new_f - f).max() < tolerance:
            return probability
        f = new_f
    raise SystemExit("windows.py: WHAM did not converge")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--atoms", type=int, nargs=2, default=(2, 20))
    parser.add_argument("--k", type=float, default=10.0, help="force constant of restrain-distance")
    parser.add_argument("--skip", type=float, default=0.1)
    parser.add_argument("--temperature", type=float, default=300.0)
    parser.add_argument("--bins", type=int, default=100)
    parser.add_argument("--range", type=float, nargs=2, default=(2.0, 5.2))
    args = parser.parse_args()
    first, second = args.atoms
    low, high = args.range
    edges = np.linspace(low, high, args.bins + 1)
    grid = 0.5 * (edges[1:] + edges[:-1])
    centers, counts = [], []
    for window in WINDOWS:
        path = os.path.join(window, "complex.arc")
        if not os.path.exists(path):
            print(f"{window}: no {path}, left out")
            continue
        series = [distance(c[first], c[second], box) for box, c in frames(path)]
        series = np.array(series[int(args.skip * len(series)):])
        histogram, _ = np.histogram(series, bins=edges)
        np.savetxt(f"hist{window}", np.column_stack([grid, histogram]), fmt=["%.4f", "%d"])
        centers.append(float(window))
        counts.append(histogram)
        print(f"{window}: {len(series)} frames, mean distance {series.mean():.3f}")
    kt = BOLTZMANN * args.temperature
    probability = wham(np.array(counts, dtype=float), np.array(centers), args.k, grid, kt)
    sampled = probability > 0
    pmf = -kt * np.log(probability[sampled])
    pmf -= pmf.min()
    np.savetxt("pmf", np.column_stack([grid[sampled], pmf]), fmt="%.4f",
               header="distance (A)  PMF (kcal/mol)")
    print(f"pmf: minimum at {grid[sampled][np.argmin(pmf)]:.2f} A")


if __name__ == "__main__":
    main()
