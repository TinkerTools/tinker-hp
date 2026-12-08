# Changelog

From 1.3.0 on, the versions follow `MAJOR.MINOR.PATCH`: `1.3.x` releases fix
bugs, `1.4.0` will add features. The sections follow
[Keep a Changelog](https://keepachangelog.com).

## [1.3.0] - 2026-12-05

The first release of the CPU and GPU codes together, in one repository with
a shared manual, parameters, examples and Python interface.

### Breaking changes

- **Parameter files.** `params/` now holds the parameter files of the Tinker 8
  package (TinkerTools/tinker, commit 8705068 of 2026-09-01), with the
  files that only Tinker-HP distributes (see `params/0README`), and both
  codes read the same files. Some atom types were renumbered in Tinker 8:
  most types of `amoeba09`, and the ions of `amoebabio18`, `amoebabio09`,
  `amoebanuc17`, `amoebapro13` and `oplsaal`. An `.xyz` file made for an
  earlier file still runs with the new one, with the wrong parameters on
  these atoms: convert it with `cpu/scripts/convert_types.py OLD.prm NEW.prm
  in.xyz out.xyz`. Some parameter values changed too, for instance the
  Urey-Bradley distance of the AMOEBA 2003 water (`water03`), which changes
  the energy of the water box of the examples by 0.77 kcal/mol. Files
  renamed as in Tinker 8: `mmff.prm` is `mmff94.prm`, `oplsaa.prm` is
  `oplsaa08.prm`; new files include `amber14sb`, `amber19sb`, `charmm36m`,
  `hippo19`, `water22`, `amoebabio-hfc23` and `amoebail22`.
- **Defaults.** The Bussi barostat (stochastic cell rescaling) is the default
  barostat; the CPU code uses velocity Verlet as its default integrator, as
  the GPU code. The GPU code stops on an unknown name of integrator,
  thermostat or barostat, the CPU code on an empty one, instead of falling
  back to a default.
- **Layout.** The CPU code is in `cpu/` (built with `./configure && make`,
  the release ships `configure`), the GPU code in `gpu/` (CMake presets), the
  Python interface in `python/`. Versions 1.0 to 1.2 are no longer in the
  tree (see the tag `v1.2-final`).

### Added

- **GPU code in the release**, with CMake presets for double and mixed
  precision (with or without fixed point accumulation), for each interface
  (Colvars, PLUMED, Deep-HP) and for the shared library of the Python
  interface.
- **Deep-HP**: machine learning potentials (FeNNol models, for instance
  ANI-2x) on the GPU, alone or embedded in a polarizable force field, with
  alchemical changes and distilled multiple time steps with two models
  (DMTS), including force-only models.
- **Python interface** (`python/`, `pip install -e python`): a `Simulation`
  object over the C interface `tinkerhp.h`, common to the CPU and GPU
  libraries; energies, forces, dynamics, alchemical changes, groups,
  replicas under MPI, RATTLE, and an ASE calculator.
- **QM/MM** through the Python interface: polarizable embedding in periodic
  boxes, with PySCF or gpu4pyscf, covalent boundaries (link atoms), lambda
  dynamics, and the Monte Carlo barostat.
- **Barostats and pressure control**: the Bussi barostat, semi-isotropic and
  anisotropic pressure control (`PRESSURE`), molecular Monte Carlo volume
  moves (`VOLUME-SCALE`).
- **Free energies**: lambda dynamics and lambda-ABF with Colvars, HIPPO
  lambda derivatives, the lambda derivative of the long-range van der Waals
  correction.
- **PLUMED**: a run stops when PLUMED asks for it (`COMMITTOR`), and the step
  is saved.
- **Polarization**: the sparse preconditioner of Tinker 8 for the
  conjugate gradient solver, on by default.
- **Force field terms** read as in current Tinker 8 files: torsion-torsion
  grids, dispersion scale factors and `DISP-CORRECTION`, the flat-bottom
  bond stretch `FLATBTM` on the CPU code, the Tinker 8 spelling of keywords.
- **Accelerated MD** and Gaussian accelerated MD on the GPU code.
- `cpu/scripts/convert_types.py` (see above), a manual (`doc/`, online and
  in PDF) and an `examples/` directory with reference outputs.

### Changed

- Faster parallel runs: smaller halos in the domain decomposition and in
  the fast steps of the RESPA and PIMD integrators, FFT grids fitted to the
  nodes and auto-tuned, neighbour lists without passes over the whole
  system, vectorized real space kernels.
- Molecules are wrapped into the box one by one, unless a collective
  variable needs a group of them together.
- PLUMED 2.10 is bundled for both codes, with Colvars 2026-09-10 and Tcl
  8.6.13 (`external/`).
- Tutorials reworked after the release, without code change: the READMEs of
  `examples/` walk through each input and its results, checked with 1.3.0; a
  system preparation tutorial (ubiquitin from the PDB), WHAM in the umbrella
  sampling example, lambda-ABF-OPES inputs, a QM/MM tutorial (the dipole of
  a quantum water in AMOEBA water, option `--dipole` of `qmmm_water.py`); the
  constant force SMD example was removed.

### Fixed

- Many fixes in both codes, among them: the torques of Z-Bisect and 3-Fold
  local frames, the reciprocal space virial and Ewald self torques, charge
  transfer damping for sites without an exponent, the RATTLE constraint
  virial with BAOAB and RESPA, Langevin piston with frozen axes, QTB and
  PIMD restarts and bead handling.

### Removed

- The trees of versions 1.0, 1.1, 1.1v and 1.2.
- The legacy Makefile build of the GPU code (the `-make` CMake presets use
  Makefiles).
- The generated Doxygen pages of the previous repository; the manual in
  `doc/` replaces them.

## Earlier versions

These versions are in the tree of the tag `v1.2-final`.

- **GPU code** (public snapshots tagged 2021.03 to 2023.07): Tinker-HP on
  one or several NVIDIA GPUs, in double and mixed precision. Adjoua et al.,
  J. Chem. Theory Comput. 17, 2034-2053 (2021).
- **1.2** (2019): the truncated conjugate gradient (TCG) polarization
  solvers; three-level RESPA1 integrators (`respa1`, `baoabrespa1`) with
  hydrogen mass repartitioning; the Langevin piston barostat; steered
  molecular dynamics (`CVSMD`, `CFSMD`); a parallel `bar` program; faster
  neighbour lists and RATTLE; an autotools build.
- **1.1v** (2019): the version vectorized for AVX-512. Jolly et al., LiveCoMS
  1, 10409 (2019).
- **1.1** (2018) and **1.0** (2018): the massively parallel CPU code with
  AMOEBA and classical force fields. Lagardère et al., Chem. Sci. 9, 956-972
  (2018).
