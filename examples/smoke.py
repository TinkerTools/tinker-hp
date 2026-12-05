#!/usr/bin/env python3
"""Smoke test: the small examples give the potential energy of their reference.

For each example below, runs `analyze <system> E` with the programs of a build
and compares the total potential energy with the one of the example's
<system>.reference.log, within the tolerance of the build (see examples/README.md).

    python3 examples/smoke.py --code cpu --bin cpu/source [--np 2]
    python3 examples/smoke.py --code gpu --bin gpu/build/gpu-fpa/bin --precision fpa

Exit status 1 if an example fails.
"""

import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

# (example directory, system, codes it runs on)
CASES = [
    ("basics/watersmall", "watersmall", ("cpu", "gpu")),
    ("forcefields/amber", "nacl_amber", ("cpu", "gpu")),
    ("forcefields/charmm", "trpcage_charmm", ("cpu", "gpu")),
]

# kcal/mol: summation order (processes, compilers) and the convergence of the
# induced dipoles (polar-eps 1e-6); measured differences with the references
# are below 2e-4 in double precision and 8e-4 with fpa (examples/README.md)
TOLERANCE = {"cpu": 1e-3, "double": 1e-3, "fpa": 5e-3, "mixed": 5e-3}

TOTAL = re.compile(r"Total Potential Energy :\s+(-?\d+\.\d+)")


def program(bindir, name, code, precision):
    suffix = {"cpu": ".prod", "double": ".gpu", "fpa": ".fpa", "mixed": ".mixed"}
    extension = suffix["cpu" if code == "cpu" else precision]
    # analyze.fpa, or with the enabled interfaces: analyze_nn.fpa, analyze_plumed_colvars_tcl.prod
    found = [os.path.join(bindir, name + extension)]
    found += sorted(p for p in glob.glob(os.path.join(bindir, f"{name}_*{extension}"))
                    if not os.path.basename(p).startswith(f"{name}_beads"))
    found = [p for p in found if os.path.exists(p)]
    if not found:
        sys.exit(f"smoke: no {name}{extension} or {name}_*{extension} in {bindir}")
    return found[0]


def total_energy(text, where):
    found = TOTAL.findall(text)
    if not found:
        raise ValueError(f"no total potential energy in {where}")
    return float(found[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--code", choices=("cpu", "gpu"), required=True)
    parser.add_argument("--bin", required=True, help="directory of the programs")
    parser.add_argument("--precision", choices=("double", "fpa", "mixed"), default="double",
                        help="precision of a GPU build")
    parser.add_argument("--np", type=int, default=2, help="MPI processes (CPU)")
    args = parser.parse_args()
    analyze = program(os.path.abspath(args.bin), "analyze", args.code, args.precision)
    tolerance = TOLERANCE["cpu" if args.code == "cpu" else args.precision]
    failed = 0
    for directory, system, codes in CASES:
        if args.code not in codes:
            continue
        source = os.path.join(HERE, directory)
        with open(os.path.join(source, f"{system}.reference.log")) as stream:
            reference = total_energy(stream.read(), f"{directory}/{system}.reference.log")
        with tempfile.TemporaryDirectory() as work:
            # run in a copy beside params/, as the keyfiles use ../../../params
            copy = os.path.join(work, "examples", directory)
            shutil.copytree(source, copy)
            os.symlink(os.path.join(HERE, "..", "params"), os.path.join(work, "params"))
            nprocs = args.np if args.code == "cpu" else 1
            run = subprocess.run(["mpirun", "-np", str(nprocs), analyze, system, "E"],
                                 cwd=copy, capture_output=True, text=True)
        try:
            energy = total_energy(run.stdout, f"the output of {directory}")
        except ValueError as error:
            print(f"FAIL {directory}: {error}\n{run.stdout[-2000:]}{run.stderr[-2000:]}")
            failed += 1
            continue
        difference = energy - reference
        status = "ok  " if abs(difference) <= tolerance else "FAIL"
        failed += status == "FAIL"
        print(f"{status} {directory}: {energy:.4f} kcal/mol, reference {reference:.4f} "
              f"(difference {difference:+.4f}, tolerance {tolerance})")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
