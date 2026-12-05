#!/usr/bin/env python3
"""Give the water molecules of a Tinker .xyz file the atom types of a force field.

Tinker's pdbxyz leaves crystal waters (or any residue it does not know) with
atom type 0. For a file of water molecules (O followed by its two H, as
written by pdbxyz from a PDB file with hydrogens), this script sets the type
of each O and each H, for instance 349 and 350 for the AMOEBA water of
params/amoebabio18.prm.

    set_water_types.py water.xyz water-typed.xyz --oxygen 349 --hydrogen 350
"""

import argparse
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source")
    parser.add_argument("target")
    parser.add_argument("--oxygen", type=int, required=True, help="atom type of the water oxygen")
    parser.add_argument("--hydrogen", type=int, required=True, help="atom type of the water hydrogen")
    args = parser.parse_args()
    with open(args.source) as stream:
        lines = stream.read().splitlines(keepends=True)
    natoms = int(lines[0].split()[0])
    start = 2 if len(lines) > 1 and len(lines[1].split()) == 6 and not lines[1].split()[1].isalpha() else 1
    out = lines[:start]
    for line in lines[start:start + natoms]:
        fields = line.split()
        element = fields[1][0].upper()
        if element not in "OH":
            raise SystemExit(f"set_water_types: atom {fields[0]} is {fields[1]}, not O or H")
        atom_type = args.oxygen if element == "O" else args.hydrogen
        spans = [m.span() for m in re.finditer(r"\S+", line)]
        begin, end = spans[5]
        out.append(line[:begin] + f"{atom_type:>{end - begin}d}" + line[end:])
    out.extend(lines[start + natoms:])
    with open(args.target, "w") as stream:
        stream.writelines(out)
    print(f"{args.target}: {natoms} atoms typed")


if __name__ == "__main__":
    main()
