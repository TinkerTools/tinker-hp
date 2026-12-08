# Examples

Each directory holds the inputs of one or a few systems, a `README.md` (what
it shows, how to run it, what to expect) and, where it applies, the output
of the CPU code in `<system>.reference.log`. The keyfiles read the force
fields of [`../params`](../params) through relative paths: run the examples
where they are, or copy the whole `examples/` and `params/` directories
together.

| Example | Shows | Runs on |
|---|---|---|
| [`basics/watersmall`](basics/watersmall) | AMOEBA water box: `analyze`, `minimize`, `dynamic`, NVT and NPT | CPU, GPU |
| [`basics/dhfr`](basics/dhfr) | DHFR in water, the standard benchmark; RESPA at 2 fs | CPU, GPU |
| [`forcefields/amber`](forcefields/amber) | AMBER ff99 and ff99SB | CPU, GPU |
| [`forcefields/charmm`](forcefields/charmm) | CHARMM22 with CMAP | CPU, GPU |
| [`forcefields/amoeba-plus`](forcefields/amoeba-plus) | AMOEBA+ with charge transfer and charge flux | CPU, GPU |
| [`dynamics/respa`](dynamics/respa) | BAOAB-RESPA1 with a 6 fs outer step | CPU, GPU |
| [`dynamics/ice`](dynamics/ice) | triclinic cell, minimization, NPT at 3000 atm | CPU, GPU |
| [`free-energy/lambda-abf`](free-energy/lambda-abf) | lambda-ABF-OPES: hydration of water, host-guest binding | CPU, GPU (with Colvars) |
| [`sampling/plumed`](sampling/plumed) | PLUMED metadynamics of an ion pair | CPU, GPU (with PLUMED) |
| [`sampling/smd`](sampling/smd) | steered MD at constant velocity: benzene out of lysozyme | GPU |
| [`sampling/umbrella`](sampling/umbrella) | umbrella sampling and WHAM | CPU, GPU |
| [`quantum`](quantum) | nuclear quantum effects: RPMD, QTB, adQTB | CPU, GPU |
| [`deephp`](deephp) | Deep-HP: a machine learning potential, alone or embedded in AMOEBA; DMTS with a force-only model | GPU (with Deep-HP) |
| [`qmmm`](qmmm) | QM/MM with PySCF and polarizable embedding | CPU library (Python) |
| [`python`](python) | the `tinkerhp` Python package and its ASE calculator | CPU library, GPU library |
| [`preparation`](preparation) | from a PDB file to Tinker-HP inputs with Tinker 8 | Tinker 8 |

## Programs

The programs are in `cpu/source` for the CPU code, with the extension
`.prod` and the enabled interfaces in their name (for instance
`dynamic_colvars_tcl.prod`), and in `gpu/build/<preset>/bin` for the GPU
code, with the extension `.gpu` (double precision), `.fpa` or `.mixed`
(mixed precision). The READMEs write `$BIN/dynamic.prod`: use the program of
your build.

## Comparing with the references

`analyze <system> E` gives the same energies as the reference, within
1e-3 kcal/mol on the small systems (the water boxes, the fixed charge
examples) for the CPU code and the GPU code, in double or mixed precision
(`fpa`), with two exceptions:

- with a polarizable force field, the induced dipoles converge only to
  `polar-eps` (1e-6 in the examples), and the CPU and GPU codes use
  different solvers: on the larger systems (ubiquitin, ice II, DHFR) the
  energies differ by 0.005 to 0.02 kcal/mol. With `polar-eps 1e-9`, the CPU
  code and the GPU code in double precision give the energy of DHFR to
  1e-4 kcal/mol;
- AMOEBA+ in mixed precision differs by about 6e-2 kcal/mol.

Molecular dynamics trajectories diverge after a few hundred steps between
codes, precisions, numbers of processes or random seeds; the Langevin
integrators also depend on the number of processes through their random
numbers. Compare the first steps only for the same setup, and otherwise
averages over a run (temperature, density, energies).

`smoke.py` runs `analyze` on the smallest examples and compares them with
their references:

```sh
python3 examples/smoke.py --code cpu --bin cpu/source
python3 examples/smoke.py --code gpu --bin gpu/build/gpu-fpa/bin --precision fpa
```

## Benchmarks

Larger systems used to measure performance (COX-2 with AMOEBA and CHARMM,
DHFR with CHARMM, the water boxes puddle and pond, STMV with AMOEBA and
AMBER, from 23 558 to 1 066 624 atoms) are not in the repository: they are in the archive
`tinker-hp-benchmarks-v1.3.0.tar.gz` attached to the
[release](https://github.com/TinkerTools/tinker-hp/releases). The AMOEBA
DHFR ([`basics/dhfr`](basics/dhfr)) and ubiquitin
([`dynamics/respa`](dynamics/respa)) are benchmarks too.
