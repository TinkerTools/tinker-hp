#!/usr/bin/env python3
"""Free energy of one lambda-ABF(-OPES) leg, and how it converged.

Reads the free energy profile along lambda written by Colvars (ABF) in
<prefix>.pmf, and its history, one profile every `historyFreq` steps, in
<prefix>.hist.pmf. Prints the free energy difference between the two ends
of the leg, A(lambda_min) - A(lambda_max), at the end of the run and along
the history.

    python3 free_energy.py ELEC/watersmall --ps 1      # historyFreq 1000 steps of 1 fs
    python3 free_energy.py VDW/watersmall --ps 10      # historyFreq 1000 steps of 10 fs

--ps is the time between two profiles of the history (historyFreq times the
time step), to print the history in nanoseconds; --every prints one line of
the history out of that many.
"""

import argparse


def profiles(path):
    """The profiles of a Colvars .pmf or .hist.pmf file, each a list of (lambda, A)."""
    out, current = [], []
    with open(path) as stream:
        for line in stream:
            if line.startswith("# 1"):  # header of a new profile
                if current:
                    out.append(current)
                current = []
            elif line.strip() and not line.startswith("#"):
                x, a = line.split()[:2]
                current.append((float(x), float(a)))
    if current:
        out.append(current)
    return out


def difference(profile):
    """A at the lowest lambda minus A at the highest lambda of the profile."""
    return profile[0][1] - profile[-1][1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("prefix", help="the system name in the leg directory, for instance ELEC/watersmall")
    parser.add_argument("--ps", type=float, default=1.0, help="time between two profiles of the history (ps)")
    parser.add_argument("--every", type=int, default=250, help="print one history line out of this many")
    args = parser.parse_args()
    final = profiles(args.prefix + ".pmf")[-1]
    history = profiles(args.prefix + ".hist.pmf")
    print(f"lambda from {final[0][0]:.3f} to {final[-1][0]:.3f}")
    print("time (ns)   A(lambda_min) - A(lambda_max) (kcal/mol)")
    for index, profile in enumerate(history, start=1):
        if index % args.every == 0 or index == len(history):
            print(f"{index * args.ps / 1000:9.3f}   {difference(profile):8.3f}")
    print(f"final       {difference(final):8.3f}")


if __name__ == "__main__":
    main()
