# Absolute free energies with lambda-ABF

Lambda-ABF computes alchemical free energies by treating λ as a dynamical
variable (an extended Lagrangian coordinate, `lambdadyn`) and flattening the
free energy along it with adaptive biasing force, through Colvars. Three
examples from the lambda-ABF paper (Lagardère et al., J. Chem. Theory
Comput. 2024, https://doi.org/10.1021/acs.jctc.3c01249):

- `water-amoeba-example/`: the hydration free energy of water with AMOEBA;
- `water-tip3p-example/`: the same with TIP3P (CHARMM22 parameters);
- `sampl6-9-example/`: the absolute binding free energy of the ligand 9 of
  the SAMPL6 challenge (`cg9`) to the host cucurbit[8]uril (`cb8`), with
  AMOEBA, at 300 K.

Each directory keeps the parameter file of the published results.

| | |
|---|---|
| Shows | `lambdadyn`, `ligand`, soft-core van der Waals, Colvars `alchLambda` with ABF, a DBC restraint |
| Runs on | CPU and GPU, with Colvars (`--enable-colvars`, or a `-colvars` preset) |
| Size, time | 648 atoms (water), about 6400 atoms (cg9 in water, CB8-cg9 in water); 2 ns (water) to 10 ns (CB8) per leg |

## The legs

The decoupling of the ligand (`ligand` keyword: the water molecule, or
`cg9`) is split in two legs, each in its own directory:

- `ELEC`: λ from 1 to 0.5 switches off the charges and the polarization of
  the ligand (`lambda 1.0` at the start);
- `VDW`: λ from 0.5 to 0 switches off its van der Waals interactions, with a
  soft core (`vdw-annihilate`, `vdw-sc-exp`, `vdw-sc-alpha`; `lambda 0.5`).

The `.colvars` file of each leg defines λ (`alchLambda`) between its bounds
and the ABF bias on it.

## Run

With `BIN` the programs of a build with Colvars (as in
[`../../basics/watersmall`](../../basics/watersmall/README.md): the CPU
programs are then `dynamic_colvars_tcl.prod`, or
`dynamic_plumed_colvars_tcl.prod` with PLUMED too; the GPU ones
`dynamic_clv.fpa`), in each leg directory:

```sh
cd water-amoeba-example/ELEC
mpirun -np 4 $BIN/dynamic_colvars_tcl.prod watersmall 2000000 1.0 1.0 2 300.0    # 2 ns, NVT, 300 K
```

and the same in `VDW` (with BAOAB-RESPA1, `heavy-hydrogen` allows larger
steps), for `water-tip3p-example`, and for the legs of `sampl6-9-example`
(10 ns each, `cg9` in `solv/`, `cb8-cg9` in `complex/`). Each run writes the
free energy profile along λ in `<system>.pmf`.

## Free energies

- **Hydration of water** (both models): the electrostatic contribution is
  the difference of the PMF of the `ELEC` leg between λ = 1 and λ = 0.5,
  the van der Waals contribution that of the `VDW` leg between 0.5 and 0;
  their sum is the hydration free energy (water has no intramolecular
  non-bonded interactions to correct for).
- **Binding of cg9 to CB8**: the same two legs in the solvent (`solv/`,
  ΔG_solv,elec and ΔG_solv,vdw) and in the complex (`complex/`, ΔG_comp,elec
  and ΔG_comp,vdw). In the complex, the ligand is held by a distance to
  bound center (DBC) restraint; `DBC-gas/` computes the free energy of
  exchanging it, in the gas phase, for a harmonic restraint on the center
  of mass of the ligand: run 20 ns (20 000 000 steps of 1 fs; the
  `.colvars` file changes the restraint in 20 stages of 1 ns) with the
  output in `dyn.out`, then `python3 integrate.py` integrates the
  derivatives printed in `dyn.out` into ΔG_restr,DBC. Releasing the
  harmonic restraint on the center of mass (3.5 Å, 100 kcal/mol/Å²) gives
  ΔG_restr,COM = 1.2912 kcal/mol (from the `freefix` program of Tinker 8),
  which includes the 1 M standard state. Then

  ΔG_bind = (ΔG_comp,elec + ΔG_comp,vdw) − (ΔG_solv,elec + ΔG_solv,vdw) + ΔG_restr,DBC + ΔG_restr,COM

In `sampl6-9-example`, a second collective variable, the distance between
the Cl⁻ ion and the nitrogen of the ligand, has a λ-dependent restraint
(`script.tcl`) that keeps them apart at intermediate λ; it is specific to
this system.

The manual's free energy page describes lambda dynamics, lambda-ABF and the
keywords, and the paper gives the reference values.
