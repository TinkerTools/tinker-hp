#!/usr/bin/env python3
"""Distances of the restrained atoms along each umbrella window, for WHAM.

For each window directory (2.2, 2.4, ...), reads complex.arc and writes, in
the current directory:

- wham<window>: the frame number and the distance between the two
  restrained atoms (minimum image in the periodic box);
- hist<window>: a histogram of these distances, to check that neighbouring
  windows overlap;
- metadata: one line per window for the wham program of A. Grossfield,
  "wham<window> <center> <K>". Tinker's restraint is k (d - d0)^2 while WHAM
  expects K/2 (d - d0)^2, so K = 2 k.

    python3 windows.py [--atoms 2 20] [--k 10] [--skip 0.1]

--skip leaves out that fraction of each trajectory (equilibration under the
restraint).
"""

import argparse
import math
import os

WINDOWS = ["2.2", "2.4", "2.6", "2.8", "3.0", "3.2", "3.4", "3.6", "3.8", "4.0",
           "4.2", "4.4", "4.6", "4.8", "5.0"]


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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--atoms", type=int, nargs=2, default=(2, 20))
    parser.add_argument("--k", type=float, default=10.0, help="force constant of restrain-distance")
    parser.add_argument("--skip", type=float, default=0.1)
    parser.add_argument("--bins", type=int, default=100)
    parser.add_argument("--range", type=float, nargs=2, default=(2.0, 5.2))
    args = parser.parse_args()
    first, second = args.atoms
    low, high = args.range
    width = (high - low) / args.bins
    with open("metadata", "w") as metadata:
        for window in WINDOWS:
            path = os.path.join(window, "complex.arc")
            if not os.path.exists(path):
                print(f"{window}: no {path}, left out")
                continue
            series = [distance(c[first], c[second], box) for box, c in frames(path)]
            series = series[int(args.skip * len(series)):]
            with open(f"wham{window}", "w") as out:
                for frame, value in enumerate(series):
                    out.write(f"{frame} {value:.4f}\n")
            counts = [0] * args.bins
            for value in series:
                index = int((value - low) / width)
                if 0 <= index < args.bins:
                    counts[index] += 1
            with open(f"hist{window}", "w") as out:
                for index, count in enumerate(counts):
                    out.write(f"{low + (index + 0.5) * width:.4f} {count}\n")
            metadata.write(f"wham{window} {window} {2 * args.k}\n")
            mean = sum(series) / len(series) if series else float("nan")
            print(f"{window}: {len(series)} frames, mean distance {mean:.3f}")


if __name__ == "__main__":
    main()
