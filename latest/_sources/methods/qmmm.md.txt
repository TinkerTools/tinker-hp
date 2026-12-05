---
owner: Louis Lagardère
status: reviewed
---

# QM/MM

{avail}`qmmm`

A region of the system, the QM region, can be described by quantum
chemistry (Hartree-Fock or DFT) embedded in the force field of the rest: an
active site, a reacting molecule in solvent, a metal ion, or a chromophore
whose electronic structure depends on its environment. Tinker-HP moves all
the atoms and computes the force field; the QM code computes the electrons
of the QM region in the field of its surroundings. QM/MM runs through the
{doc}`../getting-started/python` of Tinker-HP: a Python script sets up the
`Simulation`, designates the QM atoms and attaches a QM engine, PySCF
{cite:p}`Sun2020` by default; the integrators, the minimizer and every
energy of Tinker-HP then include the QM and QM-MM terms.

## Requirements

- The CPU code built with `--enable-python` ({doc}`../getting-started/install`),
  which gives the library `libtinkerhp.so` of the `tinkerhp` Python package.
- Python with NumPy, and PySCF 2.11 or later (tested with 2.14), the first
  version with `pyscf.qmmm.pbc`, which periodic boxes need. The extra
  `[qmmm]` of the package installs them
  ({doc}`../getting-started/python`):

  ```sh
  python3 -m venv ~/venvs/qmmm
  source ~/venvs/qmmm/bin/activate
  pip install -e "python[qmmm]"          # tinkerhp, numpy and pyscf
  ```

Import PySCF before Tinker-HP in the scripts (as `tinkerhp.qmmm.pyscf_engine`
does in the example below), so that the libraries of PySCF load first.

## A first run

The example `examples/qmmm/qmmm_water.py` treats the first water molecule of
`watersmall.xyz` with PySCF and the 215 others with AMOEBA (`water03`), with
polarizable embedding in the periodic box, in the NVT ensemble (velocity
Verlet and the Bussi thermostat):

```sh
cd examples/qmmm
python3 qmmm_water.py                            # 20 steps of 0.5 fs, HF/6-31G*, 300 K
python3 qmmm_water.py --steps 100 --xc b3lyp     # DFT
python3 qmmm_water.py --basis 6-31g --rcut 5     # smaller basis and near region
mpirun -np 4 python3 qmmm_water.py               # MM part on 4 processes
```

It prints, every `--print` steps (1 by default), the step, the time (ps),
the potential (QM + QM-MM + MM), kinetic and total energies (kcal/mol), the
temperature and the geometry of the QM water (O-H lengths in Å, H-O-H angle
in degrees). Every `--write` steps (5 by default) it appends a frame, with
the box, to the extended XYZ file `qmmm_water_traj.xyz`, which VMD, OVITO or
ASE read. Its core is:

```python
from tinkerhp.qmmm.pyscf_engine import PySCFEngine   # PySCF first
from tinkerhp import Simulation
from tinkerhp.qmmm import QMMM

sim = Simulation(xyz="watersmall.xyz", key="qmmm_water.key", prm="../params/water03.prm")
sim.set_ensemble("NVT"); sim.set_integrator("verlet")
sim.set_temperature(300.0); sim.set_timestep(0.5)
sim.set_qm_atoms([1, 2, 3])          # before initialize(); atoms from 1
sim.initialize()
sim.set_polar_prediction(False)      # see the settings below

qmmm = QMMM(sim, PySCFEngine(basis="6-31g*"), rcut=6.0)
qmmm.attach()                        # every energy now includes QM/MM
sim.step(20)
```

`set_qm_atoms` takes the QM atoms by their number in the `.xyz` file and
must come before `initialize()`; `QMMM` connects the QM engine to the
simulation, `rcut` being the radius (Å) of the MM sites the QM region sees
exactly in a periodic box; `attach()` makes every later energy,
minimization and dynamics step include the QM part.

## Choosing the QM region and the settings

Each step solves the QM problem from scratch, at a cost that grows steeply
with the number of atoms and basis functions: keep the QM region as small as
the chemistry allows. It should hold the atoms whose electrons do what a
force field cannot describe (bonds that form or break, a metal centre, an
unusual or excited molecule), and leave the solvent and the rest of a
protein to the force field. Whole molecules are simplest; a region that cuts
a molecule (a side chain) needs link atoms ({ref}`qmmm-covalent`).

| Setting | Recommended | Why |
|---|---|---|
| Time step | 0.5 fs | the QM hydrogens vibrate fast |
| Integrator | `verlet` or `baoab` | multiple time step integrators are not supported |
| Ensemble | NVE, NVT, or NPT with the Monte Carlo barostat | QM/MM computes no virial, which the other barostats need |
| `rcut` | 6 Å or more, below half the box | radius of the near sites, seen exactly |
| {kw}`POLAR-EPS` (AMOEBA) | `1e-7` | the MM dipoles are solved again at each SCF iteration |
| `sim.set_polar_prediction(False)` | after `initialize()` | the dipoles of the previous step are a poor guess once the QM field changes |
| `PySCFEngine` | `xc=None` (Hartree-Fock) for tests, a functional (`"b3lyp"`, any PySCF name) for production; `6-31g` for tests, `6-31g*` (default) as a compromise | |

Check the conservation of the total energy in an NVE run before production:
it needs a tightly converged SCF (the default `conv_tol` 1e-10 of
`PySCFEngine`) and, with AMOEBA, tightly converged dipoles.

## Energy

The partition is additive:

$$
E = E_{\mathrm{QM}}[\rho] + E^{\mathrm{elec}}_{\mathrm{QM-MM}}[\rho] + E_{\mathrm{MM}}
+ E^{\mathrm{vdW}}_{\mathrm{QM-MM}} + E^{\mathrm{bonded}}_{\mathrm{QM-MM}}
$$ (qmmm-energy)

where $E_{\mathrm{QM}}[\rho]$ is the energy of the QM region (electrons of
density $\rho$ and nuclei), $E_{\mathrm{MM}}$ the force field energy of the
MM atoms among themselves, and the van der Waals and bonded QM-MM terms
those of the force field. Tinker-HP removes the charges, multipoles and
polarizabilities of the QM atoms and the interactions within the QM region.
The QM code minimizes the whole energy over $\rho$, so that the electrons
polarize in the field of the MM sites. The embedding follows from the force
field; nothing selects it.

**Electrostatic embedding** (fixed charges, AMOEBA without polarization).
Each MM site $j$ at $\mathbf{R}_j$ interacts with the potential
$\phi_{\mathrm{QM}}$ of the QM nuclei (charges $Z_A$) and electrons through
its charge $q_j$ and, with AMOEBA, its dipole $\boldsymbol{\mu}_j$ and
quadrupole $\boldsymbol{\Theta}_j$:

$$
E^{\mathrm{elec}}_{\mathrm{QM-MM}} = \sum_{j \in \mathrm{MM}} \Bigl[ q_j\, \phi_{\mathrm{QM}}(\mathbf{R}_j)
+ \boldsymbol{\mu}_j \cdot \nabla\phi_{\mathrm{QM}}(\mathbf{R}_j)
+ \tfrac13\, \boldsymbol{\Theta}_j : \nabla\nabla\phi_{\mathrm{QM}}(\mathbf{R}_j) \Bigr],
\qquad
\phi_{\mathrm{QM}}(\mathbf{R}) = \sum_{A \in \mathrm{QM}} \frac{Z_A}{|\mathbf{R} - \mathbf{R}_A|}
- \int \frac{\rho(\mathbf{r})}{|\mathbf{R} - \mathbf{r}|}\, d\mathbf{r}
$$ (qmmm-elec)

written $\sum_j M_j \cdot V_{\mathrm{QM}}(\mathbf{R}_j)$ below, with the
moments $M = (q, \boldsymbol{\mu}, \boldsymbol{\Theta})$ and
$V = (\phi, \nabla\phi, \nabla\nabla\phi)$. The QM region sees the MM
moments scaled so that the QM-MM electrostatics use the conversion factor of
the force field ({kw}`ELECTRIC`), like the MM-MM ones.

**Polarizable embedding** (AMOEBA with polarization). The induced dipoles
of the MM sites ({doc}`../potential/polarization`) also respond to the
field of the QM region, $\mathbf{E}^{\mathrm{QM}}_j = -\nabla\phi_{\mathrm{QM}}(\mathbf{R}_j)$:

$$
\boldsymbol{\mu}_j = \alpha_j \Bigl[ \mathbf{E}^{\mathrm{perm}}_j + \mathbf{E}^{\mathrm{QM}}_j[\rho]
+ \sum_{k \ne j} \mathbf{T}_{jk}\, \boldsymbol{\mu}_k \Bigr],
\qquad
E_{\mathrm{pol}} = -\tfrac12 \sum_{j \in \mathrm{MM}} \boldsymbol{\mu}^{(d)}_j \cdot
\bigl( \mathbf{E}^{\mathrm{perm}}_j + \mathbf{E}^{\mathrm{QM}}_j[\rho] \bigr)
$$ (qmmm-pol)

and $E_{\mathrm{pol}}$ is added to {eq}`qmmm-energy`. The density and the
dipoles are solved together, the dipoles at each SCF iteration; the QM
Hamiltonian contains the potential of the dipoles
$(\boldsymbol{\mu}^{(d)} + \boldsymbol{\mu}^{(p)})/2$. The energy is
variational in the density and the dipoles, so the gradient needs no
response terms.

## Periodic systems

Without Ewald summation ({kw}`EWALD-ALPHA` 0 and {kw}`PEWALD-ALPHA` 0, in a
large box), the QM region sees every MM site directly. With periodic
boundaries, each MM site gets a weight $w_j$ from its distance to the centre
$\mathbf{R}_c$ of the QM region (the mean position of its atoms):

$$
w_j = s(|\mathbf{R}_j - \mathbf{R}_c|), \qquad
s(r) = \begin{cases}
1 & r \le r_{\mathrm{cut}} - \delta \\
1 - x^3 (10 - 15x + 6x^2), \quad x = (r - r_{\mathrm{cut}} + \delta)/\delta
& r_{\mathrm{cut}} - \delta < r < r_{\mathrm{cut}} \\
0 & r \ge r_{\mathrm{cut}}
\end{cases}
$$ (qmmm-switch)

with $\delta$ the width `switch` of the switching shell (1 Å by default, 0
for a sharp cutoff). With `cutoff="atoms"`, the distance is taken to every
QM atom: $w_j = 1 - \prod_A \bigl(1 - s(|\mathbf{R}_j - \mathbf{R}_A|)\bigr)$.
The sites with $w_j > 0$ are **near sites**, seen directly at their minimum
image; the rest of each site, the other sites and the periodic images of the
QM region act through Ewald sums on atomic multipoles
$M_A = (q_A, \boldsymbol{\mu}_A, \boldsymbol{\Theta}_A)$ of the QM region
(charge including the nucleus, dipole and quadrupole at each nucleus, which
depend on $\rho$ and are updated at each SCF iteration):

$$
E^{\mathrm{elec}}_{\mathrm{QM-MM}} = \sum_j w_j\, M_j \cdot V_{\mathrm{QM}}(\mathbf{R}_j)
+ \sum_{A \in \mathrm{QM}} V^{\mathrm{far}}_A \cdot M_A[\rho]
+ \tfrac12\, M[\rho] \cdot H \cdot M[\rho]
$$ (qmmm-far)

where $V^{\mathrm{far}}_A$ is the potential (and its first and second
derivatives) at QM atom $A$ of all the MM sites and their images, computed
by the PME of Tinker-HP, minus the part $w_j$ counted directly, and $H$ the
interaction of the QM multipoles with their periodic images. Each MM site is
thus counted once, and a site that crosses `rcut` changes neither the energy
nor the forces abruptly. With polarizable embedding, the field of the QM
region at the MM sites is split in the same way: $w_j$ times the exact
field, plus the PME field of the QM multipoles.

A larger `rcut` treats more of the coupling exactly, at a higher cost; it
must stay below half the box (with `cutoff="atoms"`, `rcut` plus the extent
of the QM region). Periodic QM/MM requires an orthorhombic box and a
neutral, closed-shell QM region.

(qmmm-covalent)=
## Covalent boundaries

By default the QM region must be made of whole molecules. With
`sim.set_qm_atoms(atoms, covalent=True)` (an argument of `set_qm_atoms`, not
of `QMMM`), bonds may cross its boundary: each bond Q1-M1 from a QM atom
to an MM atom gets a **link atom**, a hydrogen placed on the bond,

$$
\mathbf{r}_L = \mathbf{r}_{Q1} + g\,(\mathbf{r}_{M1} - \mathbf{r}_{Q1}),
\qquad g = \frac{d(\mathrm{Q1{-}H})}{r_0(\mathrm{Q1{-}M1})}
$$ (qmmm-link)

with $d$ a standard X-H length and $r_0$ the equilibrium length of the
force field. The QM engine sees the link atoms as QM atoms; their forces go
to Q1 and M1. The QM region does not see M1: its charge is spread over its MM
neighbours M2, its dipole and quadrupole are dropped and its induced dipole
is not coupled to the QM region (the MM-MM interactions keep the force field
values). In periodic runs, M1 and M2 must be near sites outside the
switching shell.

## Options

`QMMM(sim, engine, ...)`:

| Option | Meaning |
|---|---|
| `rcut` | radius of the near sites (Å), required for periodic runs |
| `switch` | width $\delta$ of the switching shell inside `rcut` (Å, default 1.0; 0 is a sharp cutoff) |
| `cutoff` | `"center"` (default) or `"atoms"`: where `rcut` is measured from |
| `far` | `"tinker"` (default, PME) or `"numpy"` (exact Ewald sums, slow reference) |
| `links` | `{(q1, m1): dict(g=..., element=...)}` to override link atoms |

`attach()` makes the energies, gradients, `minimize()` and `step()` of
Tinker-HP include QM/MM; `detach()` goes back to the force field alone;
`energy()` and `energy_and_gradient()` evaluate the QM/MM energy (kcal/mol)
and gradient (kcal/mol/Å) directly.

`PySCFEngine`:

| Option | Meaning |
|---|---|
| `basis` | basis set (default `6-31g*`) |
| `xc` | exchange-correlation functional, or `None` for Hartree-Fock; a suffix such as `-d3bj` adds the dispersion correction |
| `charge`, `spin` | charge and spin of the QM region (periodic runs need a neutral, closed-shell QM region) |
| `ecp` | effective core potentials |
| `disp` | empirical dispersion (`d3bj`, `d3zero`, `d3bjatm`, `d4`) |
| `density_fit` | density fitting, `True` or the name of an auxiliary basis |
| `conv_tol` | SCF convergence (default 1e-10) |

`Gpu4PySCFEngine` (`tinkerhp.qmmm.gpu4pyscf_engine`) takes the same options,
plus `device` (the CUDA device, the current one by default) and
`memory_pool` (keep the GPU memory in the CuPy pool, `True` by default),
and runs the SCF and its gradient on a GPU with gpu4pyscf. Other QM codes
can be plugged in through a subclass of `QMEngine`
(`tinkerhp.qmmm.engine`), which works in atomic units.

## Parallel runs

The script runs on every MPI process (`mpirun -np 4 python3 script.py`): the
QM engine runs on process 0 and its results are broadcast, while all the
processes share the MM part. The waiting processes spin on their cores, so
with several processes `PySCFEngine` gives PySCF the cores divided by the
number of processes, unless `OMP_NUM_THREADS` is set, in which case PySCF
keeps it. The QM part usually dominates: more processes help for a large MM
system, and for a small one a single process with all the threads is often
as fast.

## Free energies

The alchemical methods ({doc}`free-energy`) work with QM/MM when the mutated
atoms ({kw}`LIGAND`, {kw}`LAMBDADYN`) are MM atoms: a QM active site while a
ligand or an ion appears in the force field. The coupling is set with
`sim.set_lambda_components(vdw_lambda, elec_lambda, 1.0)`, and the
derivative `sim.get_lambda_derivatives()` (used by lambda dynamics and
Colvars) includes the QM-MM part. A mutated atom bonded to the QM region
(whose charge the link atoms redistribute) stops the derivative. At an
electrostatic $\lambda$ of exactly 0, the MM part of the derivative is 0:
use a small value such as 0.05 instead.

## Restrictions

- `set_qm_atoms` uses atom group 1 to switch off the interactions within the
  QM region: the key file cannot define groups ({doc}`../potential/groups`).
- The force field terms that the QM/MM coupling does not handle are refused:
  charge penetration (HIPPO), charge transfer and charge flux
  ({doc}`../potential/amoebaplus`), and polarization solvers other than
  {kw}`POLAR-ALG` 1 and 2 (no TCG, divide and conquer or short range
  polarization).
- Multiple time step integrators are refused. Of the barostats, only the
  Monte Carlo one is accepted: its moves need energies only, and it rejects
  without evaluation the trial boxes too small for `rcut`. The others need a
  virial, which QM/MM does not compute, and stop the run at the first
  energy.
- QM/MM is available in the CPU code only.

The run stops with a message on these errors:

| Message | Fix |
|---|---|
| `ImportError` for `pyscf.qmmm.pbc` | PySCF 2.11 or later |
| `no QM region: call sim.set_qm_atoms() before sim.initialize()` | call `set_qm_atoms` first |
| `the QM region must be made of whole molecules, it cuts the bond ...` | add the missing atoms, or `set_qm_atoms(atoms, covalent=True)` |
| `QM/MM uses the atom groups: remove the GROUP keywords` | remove the {kw}`GROUP` lines |
| `polarizable QM/MM needs polar-alg 1 or 2 ...` | {kw}`POLAR-ALG` 1 |
| `QM/MM only supports point charges and point multipoles ...` | a fixed charge force field or AMOEBA |
| `QM/MM does not support the RESPA integrator yet` | `verlet` or `baoab` with a 0.5 fs step |
| `periodic QM/MM needs the radius rcut (A) of the near MM sites` | pass `rcut` to `QMMM` |
| `rcut must be smaller than half the box` | a smaller `rcut` or a larger box |
| `the QM region does not fit within rcut of its centre` | a larger `rcut`, or `cutoff="atoms"` |
| `periodic QM/MM needs a neutral QM region` | a neutral QM region (include the counter-ion) |
| `periodic QM/MM needs a closed shell QM region` | `spin=0` |
| `QM/MM does not compute its virial: only the MONTECARLO barostat` | the Monte Carlo barostat, or NVT |
| `PySCF SCF did not converge` | check the charge and spin of the QM region and the geometry |
| `periodic QM/MM needs an orthorhombic box` | a rectangular box |
| `the boundary atoms (M1 and their neighbours) must be near sites ...` | a larger `rcut` |
| very slow under `mpirun` | `OMP_NUM_THREADS` set to the cores divided by the processes |

:::{dropdown} Implementation
- Python: `tinkerhp/qmmm/driver.py` (`QMMM`, near/far split, switch, link
  atoms), `engine.py` (`QMEngine` interface, atomic units, `share_cores`),
  `ewald.py` (far field reference and image matrix), `pyscf_engine.py`,
  `gpu4pyscf_engine.py`; the example `examples/qmmm/qmmm_water.py`.
- CPU library: `thp_set_qm_atoms`, `thp_qmmm_check_terms` and the QM/MM hook
  of the C interface (`c_api.f90`, `c_api_setup.f90`, `qmmm_far.f90`).
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
