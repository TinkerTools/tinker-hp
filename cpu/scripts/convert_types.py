#!/usr/bin/env python3
"""Convert the atom types of a Tinker .xyz file between two versions of a parameter file.

Some atom types of the Tinker parameter files were renumbered between releases
(for example the ions of amoebabio18 and most types of amoeba09). An .xyz file
built with the old file still runs with the new one, but with the wrong
parameters on the renumbered atoms. This script maps each atom type of the old
file to the type of the new file with the same description, symbol and atomic
number, and rewrites the type column of the .xyz file.

    convert_types.py OLD.prm NEW.prm input.xyz output.xyz

It stops, writing nothing, when a type used in the .xyz file has no match or
more than one match in the new file.
"""

import re
import sys

ATOM = re.compile(r'^\s*atom\s+(\d+)\s+(\d+)\s+(\S+)\s+"([^"]*)"\s+(\d+)', re.IGNORECASE)


def atom_types(path):
    """{type: (symbol, description, atomic number)} of a parameter file."""
    types = {}
    with open(path) as stream:
        for line in stream:
            match = ATOM.match(line)
            if match:
                types[int(match[1])] = (match[3], " ".join(match[4].split()), int(match[5]))
    if not types:
        sys.exit(f"convert_types: no atom types in {path}")
    return types


def type_map(old, new):
    """{old type: new type}, or None for a type without a unique match.

    Types are matched by description and atomic number (symbols changed, e.g.
    Mg+ to Mg2). Types sharing a description (the three imidazole HC of
    amoeba09) are paired in order when both files have as many of them.
    """
    def groups(types):
        result = {}
        for number in sorted(types):
            symbol, description, atomic = types[number]
            result.setdefault((description, atomic), []).append(number)
        return result
    new_groups = groups(new)
    # A description unique in both files also matches when the atomic number
    # was corrected (Glutamic Acid HE2 of amoebabio18: 8 to 1).
    new_by_description = {}
    for number, (_, description, _) in new.items():
        new_by_description.setdefault(description, []).append(number)
    old_descriptions = [description for _, description, _ in old.values()]
    mapping = {}
    for key, numbers in groups(old).items():
        candidates = new_groups.get(key, [])
        if not candidates and len(numbers) == 1 and old_descriptions.count(key[0]) == 1:
            candidates = new_by_description.get(key[0], [])
        paired = candidates if len(candidates) == len(numbers) else [None] * len(numbers)
        mapping.update(zip(numbers, paired))
    return mapping


def is_box_line(fields):
    try:
        values = [float(item) for item in fields]
    except ValueError:
        return False
    return len(values) == 6


def convert(lines, mapping, old):
    """Converted lines of an .xyz file, and the types that could not be converted."""
    out = [lines[0]]
    natoms = int(lines[0].split()[0])
    start = 1
    if len(lines) > 1 and is_box_line(lines[1].split()):
        out.append(lines[1])
        start = 2
    failed = {}
    for line in lines[start:start + natoms]:
        fields = line.split()
        old_type = int(fields[5])
        new_type = mapping.get(old_type)
        if new_type is None:
            failed[old_type] = old.get(old_type)
            out.append(line)
            continue
        # keep the column layout: replace the sixth field in place
        spans = [m.span() for m in re.finditer(r"\S+", line)]
        begin, end = spans[5]
        out.append(line[:begin] + f"{new_type:>{end - begin}d}" + line[end:])
    out.extend(lines[start + natoms:])
    return out, failed


def main(argv):
    if len(argv) != 4:
        sys.exit(__doc__)
    old_prm, new_prm, source, target = argv
    old = atom_types(old_prm)
    mapping = type_map(old, atom_types(new_prm))
    with open(source) as stream:
        lines = stream.read().splitlines(keepends=True)
    converted, failed = convert(lines, mapping, old)
    if failed:
        details = "\n".join(f"  type {number}: {old.get(number, 'not in ' + old_prm)}" for number, _ in sorted(failed.items()))
        sys.exit(f"convert_types: no unique match in {new_prm} for:\n{details}\nNothing written.")
    changed = sum(1 for a, b in zip(lines, converted) if a != b)
    with open(target, "w") as stream:
        stream.writelines(converted)
    print(f"{target}: {changed} atoms renumbered")


if __name__ == "__main__":
    main(sys.argv[1:])
