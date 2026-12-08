# Preparing a system: from a PDB file to a Tinker-HP simulation

Tinker-HP reads Tinker XYZ files: besides the coordinates, each atom line
gives its atom type in the force field and the atoms it is bonded to. This
tutorial builds such a file for ubiquitin (PDB 1UBQ) with the AMOEBA force
field (`params/amoebabio18.prm`), solvates it in a box of water, checks its
charge and runs a first minimization and molecular dynamics with Tinker-HP.
The preparation itself uses the programs of the Tinker 8 package.

| | |
|---|---|
| You will learn | `pdbxyz`, `xyzedit` and `analyze` of Tinker 8; reading the `.seq` file; protonation states; building a water box and solvating; checking the charge; writing the key file |
| Prerequisites | Tinker 8 (https://github.com/TinkerTools/tinker, here version 26.1.2); a CPU or GPU build of Tinker-HP; the first tutorial, [`../basics/watersmall`](../basics/watersmall) |
| Runs on, time | Tinker 8 for the preparation (minutes); Tinker-HP for the simulation (about 15 minutes on 32 CPU cores, or one GPU) |
| Files | `1UBQ.pdb` (from the Protein Data Bank), `water.xyz` (one AMOEBA water molecule), `ubq-water.key`, `set_water_types.py` (see Other cases) |

Set `TINKER8` to the directory of the Tinker 8 programs and `BIN` to the
programs of Tinker-HP (see [`../basics/watersmall`](../basics/watersmall)),
and run everything in this directory. The Tinker 8 programs ask questions
when an answer is not given on the command line; the answers to type are
given below, and each step can also be run in one line by feeding them to
the program with `printf`.

## 1. Convert the PDB file: `pdbxyz`

```sh
$TINKER8/pdbxyz 1UBQ.pdb -p ../../params/amoebabio18
```

`-p` gives the parameter file. `pdbxyz` adds the hydrogens, assigns the atom
types of `amoebabio18.prm` and writes two files:

- `1UBQ.xyz`, the Tinker XYZ file: 1406 atoms;
- `1UBQ.seq`, the residues it recognized:

  ```text
     A     1  MET GLN ILE PHE VAL LYS THR LEU THR GLY LYS THR ILE THR LEU
     A    16  GLU VAL GLU PRO SER ASP THR ILE GLU ASN VAL LYS ALA LYS ILE
     ...
     A    76  GLY
  ```

Compare the `.seq` file with the PDB file. A residue that `pdbxyz` does not
know (a ligand, a modified residue) is missing from it, and its atoms get the
atom type 0; list them with `awk 'NR>2 && $6==0' 1UBQ.xyz` (nothing here).
The 58 crystal waters of the PDB file are dropped: the protein is solvated
below.

`pdbxyz` also copies the crystal cell of the PDB file (`CRYST1`) into the
second line of `1UBQ.xyz`:

```text
  1406  STRUCTURE OF UBIQUITIN REFINED AT 1.8 ANGSTROMS RESOLUTION
    50.840000   42.770000   28.950000   90.000000   90.000000   90.000000
```

That box is the unit cell of the crystal, too small for a protein in
solution: remove the line.

```sh
sed 2d 1UBQ.xyz > ubq.xyz
```

## 2. Charge and protonation states

```sh
$TINKER8/analyze ubq.xyz -p ../../params/amoebabio18 M
```

`M` prints the electric moments; the first line gives the total charge:

```text
 Total Electric Charge :                  1.00000 Electrons
```

Ubiquitin is neutral at pH 7 (11 Lys and Arg, 11 Asp and Glu), so one
residue is not in the expected state. `pdbxyz` protonates Asp, Glu, Lys and
Arg as at pH 7, but builds histidines with both ring nitrogens protonated,
His (+). The atom types of the `.xyz` file show it for His 68 (atoms 1085 to
1096, types 106 to 116 are `Histidine (+)` in `amoebabio18.prm`).

The protonation state of each histidine is a choice to make for each system,
from its environment or a pKa prediction (PROPKA, H++). Here His 68, exposed
to the solvent, is made neutral with its hydrogen on NE2 (`Histidine (HE)`,
types 127 to 136): remove the hydrogen of ND1 (atom 1093) and change the
types of the residue with `xyzedit`.

```sh
$TINKER8/xyzedit ubq.xyz -p ../../params/amoebabio18
```

`xyzedit` lists its 28 operations and asks for one; type, in turn:

| Prompt | Answer |
|---|---|
| `Number of the Desired Choice` | `4` (Remove User Specified Individual Atoms) |
| `Numbers of the Atoms to be Removed` | `1093` |
| `Number of the Desired Choice` | `8` (Replace Old Atom Type with a New Type) |
| `Numbers of the Old and New Atom Types` | `106,127` |
| ... | `8` and `107,128`, `108,129`, `109,130`, `111,131`, `112,132`, `113,133`, `114,134`, `115,135`, `116,136` |
| `Number of the Desired Choice` | Enter, to write the file and exit |

or, in one line:

```sh
printf '4\n1093\n8\n106,127\n8\n107,128\n8\n108,129\n8\n109,130\n8\n111,131\n8\n112,132\n8\n113,133\n8\n114,134\n8\n115,135\n8\n116,136\n\n' \
  | $TINKER8/xyzedit ubq.xyz -p ../../params/amoebabio18
```

The result is written to `ubq.xyz_2` (1405 atoms): `xyzedit` renumbers the
atoms and updates the bonds after the removal. Check the charge again with
`analyze ubq.xyz_2 ... M`: it is now 0.

The same method changes any other residue (a protonated Glu or Asp, a
neutral Lys): add or remove the hydrogen, then change the types of the
residue to those of the other state, listed in the `.prm` file.

## 3. A box of water

Keep at least 10 Å of water between the protein and the edges of the box,
so that it does not interact with its periodic images. The protein extends
over 32 × 35 × 39 Å, so a cubic box of 60 Å is enough. At 1 g/cm³ (0.0334
molecules/Å³), 60³ Å³ hold 7224 water molecules. `water.xyz` holds one AMOEBA
water molecule (types 349 and 350 of `amoebabio18.prm`); fill the box with
copies of it:

```sh
$TINKER8/xyzedit water.xyz -p ../../params/amoebabio18
```

| Prompt | Answer |
|---|---|
| `Number of the Desired Choice` | `26` (Create and Fill a Periodic Boundary Box) |
| `Enter Number of Copies to Put in Box` | `7224` |
| `Enter Periodic Box Dimensions (X,Y,Z)` | `60,60,60` |
| `Refine the Periodic Box Configuration [Y]` | Enter |
| `Number of the Desired Choice` | Enter |

(`printf '26\n7224\n60,60,60\n\n\n' | $TINKER8/xyzedit water.xyz -p ../../params/amoebabio18`.)
The molecules are placed at random and the box is then relaxed by a short
minimization; the result is `water.xyz_2`, 21 672 atoms, centered on the
origin.

## 4. Solvate the protein

```sh
$TINKER8/xyzedit ubq.xyz_2 -p ../../params/amoebabio18
```

| Prompt | Answer |
|---|---|
| `Number of the Desired Choice` | `16` (Translate Center of Mass to the Origin) |
| `Number of the Desired Choice` | `27` (Soak Current Molecule in Box of Solvent) |
| `Enter Name of Solvent Box Coordinates` | `water.xyz_2` |
| `Number of the Desired Choice` | Enter |

(`printf '16\n27\nwater.xyz_2\n\n' | $TINKER8/xyzedit ubq.xyz_2 -p ../../params/amoebabio18`.)
The protein, moved to the center of the box, replaces the water molecules
that overlap it. The result, `ubq.xyz_3`, holds the protein and about 6700
water molecules (6697 in our run, 21 322 atoms; the number varies with the
random water box). It has no box line: the box is given in the key file.

## 5. Neutralize

Ewald summation needs a neutral system. Check the charge once more:

```sh
$TINKER8/analyze ubq.xyz_3 -p ../../params/amoebabio18 M | grep 'Total Electric Charge'
```

It is 0 here, so no ions are needed. For a charged protein, `xyzedit`
operation 28 (Place Monoatomic Ions around a Solute) adds counter-ions: it
asks for the atoms of the solute, the atom type of the ion (352 for Na⁺ in
`amoebabio18.prm`, see the `.prm` file for Cl⁻) and their number. Check the
charge again afterwards.

## 6. The key file and a first simulation with Tinker-HP

Name the system after its key file:

```sh
mv ubq.xyz_3 ubq-water.xyz
```

`ubq-water.key` gives the settings of the simulation:

| Keyword | Meaning |
|---|---|
| `parameters ../../params/amoebabio18` | the force field used for the preparation |
| `a-axis 60.0` | the cubic box of step 3 |
| `vdw-cutoff 9.0`, `ewald`, `ewald-cutoff 7.0` | cutoffs and particle mesh Ewald, as in the first tutorial |
| `polar-alg 1`, `polar-eps 1e-5`, `polar-predict` | the polarization solver, converged to 1e-5 D |
| `integrator respa` | a multiple time step integrator allowing 2 fs steps |
| `printout 500`, `archive`, `randomseed 12345` | averages every 500 steps, one trajectory file, reproducible runs |

Check the energy, then minimize the solvated system to an RMS gradient of 1
kcal/mol/Å, which removes the bad contacts left by the solvation:

```sh
mpirun -np 32 $BIN/analyze.prod ubq-water E
mpirun -np 32 $BIN/minimize.prod ubq-water 1.0
```

The energy goes from -11 014 to -75 288 kcal/mol in 226 iterations (about 2
minutes on 32 cores). Then equilibrate it for 10 ps at 300 K, with 2 fs
steps:

```sh
mv ubq-water.xyz_2 ubq-md.xyz && cp ubq-water.key ubq-md.key
mpirun -np 32 $BIN/dynamic.prod ubq-md 5000 2.0 1.0 2 300.0
```

| Time (ps) | 1 | 2 | 3 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| Temperature (K) | 256 | 296 | 300 | 301 | 302 | 301 | 301 |
| Potential energy (kcal/mol) | -62 500 | -60 134 | -59 985 | -60 091 | -60 460 | -60 968 | -61 012 |

The temperature reaches 300 K within 2 to 3 ps (1.5 ns/day on 32 cores,
about 10 minutes). On a GPU, use `mpirun -np 1` and the GPU programs, as in
the first tutorial. From there, an NPT equilibration of a few hundred
picoseconds (ensemble `4`, as in the first tutorial) adjusts the density
before production.

## Expected results

The numbers above come from Tinker 8 version 26.1.2 and the CPU code of
Tinker-HP 1.3.0 on 32 processes. The conversion (1406 atoms), the
protonation change (1405 atoms, charge 0) and the 7224 molecules of the
water box are the same for everybody; the water box is random, so the
number of water molecules left after the solvation (about 6700) and every
energy from there on differ slightly between runs.

## Other cases

These cases need tools beyond Tinker 8 and are described without a
step-by-step run.

- **Crystal waters.** `pdbxyz` drops the waters of the PDB file. To keep
  them, split the PDB file into the protein and the waters, add the
  hydrogens to the waters (for instance with the `psfgen` plugin of VMD and
  the CHARMM topology of water), convert them with `pdbxyz` (they come out
  with type 0), set their types with the script of this directory:

  ```sh
  python3 set_water_types.py CRY.xyz CRY-typed.xyz --oxygen 349 --hydrogen 350
  ```

  and append them to the protein with `xyzedit` operation 25 (Append a
  Second XYZ File to Current One) before solvating.
- **Ligands and modified residues** (the glycerol of PDB 3S8L, the 2DM
  nucleotide of PDB 1S88). Put the atoms in a separate PDB file, add the
  missing hydrogens with a molecular editor, convert it with `pdbxyz` and
  append it with `xyzedit`. A residue inside a chain must also be connected
  to its neighbours: add the bonds between its first and last atoms and the
  atoms of the previous and next residues, in the bond lists of both atoms.
  Its atoms keep type 0 until it is parametrized, for instance with Poltype
  for AMOEBA.
- **Nucleic acids and complexes.** `pdbxyz` converts nucleic acids (PDB
  6GPI) and protein-nucleic acid complexes (PDB 1AOI) the same way; for a
  structure with several chains or alternate locations, it asks which to
  keep. For an NMR structure with several models it writes them all: keep
  the one you want.
- **Large systems.** Check that no water was placed in a hydrophobic core
  or a buried cavity, and use a larger margin than 10 Å if the solute moves
  or rotates.

## Going further

- The manual: [input files](https://tinkertools.github.io/tinker-hp/latest/getting-started/files.html),
  [keywords](https://tinkertools.github.io/tinker-hp/latest/reference/keywords.html).
- [`../basics/dhfr`](../basics/dhfr): a larger solvated protein, the standard
  benchmark.
- The Tinker 8 user guide describes every operation of `xyzedit`.

## Troubleshooting

- *`pdbxyz` asks for the parameter file*: give it with `-p` before the
  program starts (the second argument alone is not read as the parameter
  file).
- *`Total Electric Charge` is not an integer*: some atoms have the wrong
  type or type 0; look for them in the `.xyz` file.
