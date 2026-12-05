# Preparing a system: from a PDB file to Tinker-HP inputs

Tinker-HP reads Tinker XYZ files: besides the coordinates, each atom line
gives the atom type of the force field (a number of the `.prm` file) and the
atoms it is bonded to. They are built with the programs of the Tinker 8
package (https://github.com/TinkerTools/tinker): `pdbxyz` converts a PDB
file, `xyzedit` edits, combines, solvates and neutralizes, `analyze` checks
the charge. This guide follows the usual steps on ubiquitin (PDB 1UBQ) with
AMOEBA (`params/amoebabio18.prm`). The atom types below are those of this
file; the menu options of `xyzedit` are named by their title, as their
numbers change between Tinker versions.

| | |
|---|---|
| Shows | `pdbxyz`, `xyzedit` and `analyze` of Tinker 8; protonation states, crystal waters, ligands, solvation, ions |
| Runs on | Tinker 8 (the prepared files run on the CPU and GPU codes) |
| Files | `set_water_types.py` |

## 1. Convert the PDB file

Run `pdbxyz` and give it the PDB file (`1UBQ.pdb`) and the parameter file
(`params/amoebabio18.prm`) when it asks for them. It writes `1UBQ.xyz` (the Tinker XYZ file) and `1UBQ.seq` (the residues it
recognized). Compare the `.seq` file with the PDB file: a residue that
`pdbxyz` does not know (a ligand, a modified amino acid or nucleotide) is
missing from it, and its atoms get the atom type 0. For an NMR structure
with several models, `pdbxyz` writes them all: keep the one you want. The
same command converts nucleic acids (for instance PDB 6GPI) and complexes of
proteins and nucleic acids (PDB 1AOI); for a structure with several chains
or alternate locations, `pdbxyz` asks which to keep.

## 2. Protonation states

`pdbxyz` protonates the residues as at pH 7. To change one, edit the XYZ
file. For instance, to protonate the side chain of Glu 16 of ubiquitin:

1. add a hydrogen bonded to the oxygen that carries it (atom 266 here), with
   coordinates from a molecular editor (VMD Molefacture, Avogadro...): a new
   line `<new number>  H  x y z  166  266`, with the type 166 (Glutamic Acid
   HE2), and add the new atom to the bonds of atom 266;
2. change the types of the side chain from glutamate to glutamic acid:
   CB 153 → 159, CG 155 → 161, CD 157 → 163, the unprotonated O 158 → 164,
   the protonated O 158 → 165, HB 154 → 160, HG 156 → 162.

Then renumber the atoms consecutively, for instance with `xyzedit` (the
option that sorts or renumbers the atoms). Deprotonating a lysine or
protonating an aspartate works the same way, with the types of the
`.prm` file.

## 3. Crystal waters

`pdbxyz` drops the water molecules of the PDB file. To keep them:

1. split the PDB file into the protein and the waters (two PDB files, each
   with a `HEADER` line and an `END` line), and convert the protein with
   `pdbxyz`;
2. add the hydrogens to the waters, for instance with the `psfgen` plugin of
   VMD and the CHARMM topology of water, and convert the result with
   `pdbxyz`: the waters come out with their hydrogens but with atom type 0;
3. set their types, 349 for O and 350 for H (AMOEBA water of
   `amoebabio18.prm`):

   ```sh
   python3 set_water_types.py CRY.xyz CRY-typed.xyz --oxygen 349 --hydrogen 350
   ```

4. append them to the protein with `xyzedit` (the option that appends another
   XYZ file).

## 4. Ligands and nonstandard residues

A ligand (for instance the glycerol of PDB 3S8L), or a modified residue (the
2DM nucleotide of PDB 1S88), is converted on its own: put its atoms in a
separate PDB file, add its missing hydrogens with a molecular editor, convert
it with `pdbxyz`, and append it to the rest with `xyzedit`. For a residue
inside a chain, also connect it to its neighbours: add the bonds between its
first and last atoms and the atoms of the previous and next residues (and
remove the bonds that `pdbxyz` made across the gap), in the bond lists of
both atoms. Its atoms keep type 0 until it is parametrized, for instance
with Poltype for AMOEBA; then replace the 0 with the new types.

To build a ligand from two fragments, place them with a molecular editor
(in VMD, the mouse mode that moves one representation), delete the duplicate
atoms where they join, and save the result as one PDB file.

## 5. Solvate

1. Count the water molecules for a box: a cubic box of 60 Å holds
   216 000 Å³, which at 1 g/cm³ (0.0334 molecules/Å³) is 7224 molecules.
2. With a Tinker XYZ file of one water molecule, `xyzedit` (the option that
   creates and fills a periodic box) builds and relaxes a box of that many
   molecules.
3. `xyzedit` on the solute (the option that soaks the molecule in a box of
   solvent), with that box, places the solute in it and removes the
   overlapping waters.

Keep at least 10 Å between the solute and the edge of the box in every
direction, so that it does not interact with its periodic images (more than
the cutoffs of a usual setup, 9 Å for van der Waals and 7 Å for the real
space of Ewald). In large systems, check that no water was placed in a
hydrophobic core.

## 6. Neutralize

Ewald summation needs a neutral system. `analyze` with the option of the
electrostatic moments prints the total charge. If it is not zero, `xyzedit`
(the option that places monoatomic ions around a solute) adds ions: give the
first and last atoms of the solute, the atom type of the ion (352 for Na⁺ in
`amoebabio18.prm`) and their number. Check the charge again with `analyze`.

## Then

The prepared system needs a keyfile (see the other examples), a
minimization (`minimize`) and an equilibration before production; the
manual describes the files and the programs.
