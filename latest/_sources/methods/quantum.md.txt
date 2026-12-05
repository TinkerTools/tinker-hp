---
owner: Thomas Plé
status: reviewed
---

# Nuclear quantum effects (Quantum-HP)

Light nuclei, hydrogen above all, have quantum effects at room temperature
(zero-point energy, tunnelling) that change structures and thermodynamics.
Quantum-HP {cite:p}`Ple2023` includes them with two methods: path integral
molecular dynamics, exact for static properties but costing one force
evaluation per bead, and the adaptive quantum thermal bath, approximate but
at the cost of classical molecular dynamics. Both work with every force field
of the code, including polarizable ones and Deep-HP. For AMOEBA water, the
parameter files `qwater22-PI.prm` (path integrals) and `qwater22-QTB.prm`
(QTB) of the `params` directory are meant for simulations with nuclear
quantum effects.

## Path integral molecular dynamics

{avail}`pimd`

The quantum Boltzmann distribution of the nuclei is that of a classical ring
polymer: each atom is replaced by $P$ beads, consecutive beads being linked
by harmonic springs {cite:p}`Habershon2013`:

$$
H_P = \sum_{k=1}^{P} \left[\sum_i \frac{\mathbf{p}_{i,k}^2}{2 m_i}
+ \sum_i \frac12 m_i \omega_P^2
\left(\mathbf{r}_{i,k} - \mathbf{r}_{i,k+1}\right)^2
+ V(\mathbf{r}_{1,k}, \dots, \mathbf{r}_{N,k})\right],
\qquad \omega_P = \frac{P\, k_B T}{\hbar}
$$ (pimd-h)

with $\mathbf{r}_{i,P+1} = \mathbf{r}_{i,1}$, sampled at the temperature
$P\,T$ (equivalently, $H_P/P$ sampled at $T$). The `pimd` program samples it,
with the command line of `dynamic` ({doc}`../getting-started/programs`), the
`BAOAB` or `BAOABRESPA` integrator and, in NPT, the Langevin barostat;
RATTLE constraints are refused, and so are inactive atoms. The
results converge with the number of beads, to be checked for each system:
about 32 beads are typical for hydrogen at 300 K, more at lower temperature.
The printed temperature is computed from the quantum kinetic energy
(centroid virial estimator), much higher than the target temperature, which
is that of the centroid.

The internal modes of the ring polymer are thermostatted as in thermostatted
RPMD {cite:p}`Rossi2014`: the friction of the mode of frequency
$\omega_k$ is $\max(\gamma, \lambda\,\omega_k)$, with $\gamma$ the
{kw}`FRICTION` of the centroid and $\lambda$ = {kw}`LAMBDA_TRPMD`. Ring polymer contraction {cite:p}`Markland2008`
computes the expensive forces on fewer beads ({kw}`NBEADS_CTR`), and the
long-range forces can be computed on the centroid only
({kw}`CENTROID_LONGRANGE`).

By default, the trajectory of each bead is written to its own file
(`system_beads*.arc`); each can be analysed like a classical trajectory, and
the observables averaged over the beads.

```{keyword} NBEADS
:type: integer
:default: 1 (classical)
:avail: pimd
Number of beads $P$.
```

```{keyword} NBEADS_CTR
:type: integer
:default: 0 (no contraction)
:avail: pimd
Number of beads of the contracted ring polymer on which the forces are
computed.
```

```{keyword} CENTROID_LONGRANGE
:type: flag
:default: off
:avail: pimd
Computes the long-range forces on the centroid only.
```

```{keyword} POLAR_CENTROID
:type: flag
:default: off
:avail: pimd
With {kw}`CENTROID_LONGRANGE`, computes the whole polarization on the
centroid; otherwise the long-range polarization is computed on the centroid
and the short-range one on the beads (or contracted beads).
```

```{keyword} LAMBDA_TRPMD
:type: real
:default: 1.0
:avail: pimd
Friction of the internal modes, in units of the optimal TRPMD value: 1 is
optimally thermostatted RPMD, 0 is standard RPMD. It is twice the $\lambda$
of {cite:t}`Rossi2014` (1 corresponds to their 0.5). With the QTB thermostats
the friction of the internal modes is $\sqrt{\gamma^2 + (\lambda\,\omega_k)^2}$
and the default 0.2.
```

```{keyword} CAY_CORR
:type: flag
:default: off
:avail: pimd
Cayley modification of the free ring polymer propagation (BCOCB), which
allows larger time steps with many beads.
```

```{keyword} ADD_BUFFER_PI
:type: flag
:default: off
:avail: pimd
Enlarges the neighbour list buffer by the spread of the ring polymers, which
can exceed the default buffer at low temperature.
```

```{keyword} PI_START_ISOBARIC
:type: real
:default: -1 (from the start)
:units: ps
:avail: pimd
Time at which the barostat starts, to equilibrate the ring polymer in NVT
first, so that the pressure estimator is unbiased.
```

```{keyword} SAVE_BEADS
:type: ALL, RANDOM or ONE
:default: ALL
:avail: pimd
Trajectories written: every bead, one random bead per frame, or the first
bead.
```

```{keyword} PITIMER
:type: flag
:default: off
:avail: pimd
Prints the timings of the path integral steps.
```

```{citing} pimd
```

## Quantum thermal bath

{avail}`qtb`

The quantum thermal bath (QTB) {cite:p}`Dammak2009` is a Langevin dynamics
whose random force is coloured so that each vibrational mode of frequency
$\omega$ receives the energy of a quantum harmonic oscillator,

$$
\theta(\omega, T) = \hbar\omega\left[\frac12
+ \frac{1}{e^{\hbar\omega/k_B T} - 1}\right]
$$ (qtb-theta)

instead of $k_B T$. In anharmonic systems, energy leaks from the high
frequency modes (rich in zero-point energy) to the low frequency ones. The
adaptive QTB (adQTB) {cite:p}`Mangaud2019` corrects this leakage: it
measures, for each atom type and frequency, the deviation from the
fluctuation-dissipation theorem

$$
\Delta_{\mathrm{FDT}}(\omega) = \mathrm{Re}\, C_{vR}(\omega)
- m\, \gamma(\omega)\, C_{vv}(\omega)
$$ (adqtb-fdt)

between the velocity-random force and velocity-velocity correlation spectra,
and adapts the frequency-dependent friction $\gamma(\omega)$ until it
vanishes.

QTB and adQTB are thermostats ({kw}`THERMOSTAT` `QTB` or `ADQTB`) of the
`dynamic` program with the `BAOAB`, `BAOABRESPA` and `BAOABRESPA1`
integrators; with RATTLE, {kw}`REPLICAS` or a barostat other than
`LANGEVIN` the run stops. The spectra are computed over trajectory segments
of length {kw}`TSEG`. The friction, set by {kw}`FRICTION`, should be 10 to 20
ps⁻¹ (the default, 1 ps⁻¹, is meant for classical dynamics).

Output files: `QTB_spectra_*.out` (for each atom type: $m C_{vv}$,
$C_{vR}/\gamma$, $\Delta_{\mathrm{FDT}}$ and $\gamma$ against the frequency),
`gamma_restart.out` (the adapted frictions, read again when an adQTB run
restarts; the run stops if the file does not hold the frequencies up to
{kw}`OMEGACUT` of every atom type), `corr_pot.dat` and
`corr_fact_qtb_restart.out` (potential and kinetic energy corrections, the
first one rebuilt when {kw}`TSEG`, {kw}`FRICTION`, {kw}`OMEGACUT`, the
temperature or {kw}`NBEADS` change).

With the `pimd` program, the same thermostats give path integrals with a
quantum thermal bath (PI-QTB and adaptive PI-QTB), which converge with fewer
beads than the plain path integrals: the coloured noise acts on each normal
mode of the ring polymer, and the spectra are written for each mode
(`QTB_spectra_*_modeNNN.out`). The kinetic energy correction is then not
used ({kw}`CORR_FACT_QTB` is 1).

```{keyword} OMEGACUT
:type: real
:default: 15000
:units: cm⁻¹
:avail: qtb
Cutoff frequency of the spectra, beyond which the QTB noise is zero. With
QTB it must be below the Nyquist frequency $\pi/\Delta t$ of the innermost
time step; the run stops otherwise.
```

```{keyword} TSEG
:type: real
:default: 1.0
:units: ps
:avail: qtb
Length of the trajectory segments over which the noise is generated and the
spectra are computed.
```

```{keyword} SKIPSEG
:type: integer
:default: 3
:avail: qtb
Number of segments before the adaptation starts.
```

```{keyword} STARTSAVESPEC
:type: integer
:default: 25
:avail: qtb
Segment from which the spectra are averaged, after equilibration.
```

```{keyword} ADQTB_OPTIMIZER
:type: SIMPLE or RATIO
:default: SIMPLE
:avail: qtb
Adaptation method of $\gamma(\omega)$.
```

```{keyword} A_GAMMA
:type: real
:default: 0.5
:avail: qtb
Adaptation speed of the `SIMPLE` method.
```

```{keyword} ADQTB_TAU_AVG
:type: real
:default: 10 TSEG
:units: ps
:avail: qtb
Averaging time of the spectra in the `RATIO` method, which sets
$\gamma = \langle C_{vR}\rangle / \langle m\, C_{vv}\rangle$; before it,
$\gamma$ is mixed with its initial value.
```

```{keyword} ADQTB_TAU_ADAPT
:type: real
:default: -1 (off)
:units: ps
:avail: qtb
Averaging time: of $\Delta_{\mathrm{FDT}}$ for `SIMPLE` (an adaptation with
momentum), of $\gamma$ for `RATIO` (smoother but slower).
```

```{keyword} ADQTB_SMOOTH
:type: real
:default: -1 (off)
:units: cm⁻¹
:avail: qtb
Width of an exponential window that smooths the spectra in frequency.
```

```{keyword} ADQTB_MODIFIER
:type: atom type, method, parameter, smoothing
:default: none
:avail: qtb
Adaptation settings of one atom type (a negative value keeps the global
one). Types with few atoms, such as a solute in water, have noisier spectra
and need a slower adaptation than the solvent.
```

```{keyword} CORR_FACT_QTB
:type: real
:default: estimated during the run
:avail: qtb
Kinetic energy correction factor.
```

```{keyword} NO_CORR_POT
:type: flag
:default: off
:avail: qtb
Disables the potential energy correction.
```

```{keyword} REGISTER_SPECTRA
:type: flag
:default: off (on with adQTB, and with QTB when the kinetic energy correction is estimated)
:avail: qtb
Writes the spectra of the leakage diagnostic.
```

```{keyword} GAMMA_HISTORY
:type: flag
:default: off
:avail: qtb
With adQTB, appends $\gamma(\omega)$ to `gamma_history.out` at each
adaptation (large files for long runs).
```

```{keyword} QTB_VERBOSE
:type: flag
:default: off
:avail: qtb
Reports each refresh of the noise and adaptation of $\gamma$.
```

```{keyword} NOQTB
:type: flag
:default: off
:avail: qtb
White noise in the QTB machinery, that is classical dynamics (for tests).
```

```{keyword} QTB_BATCH_SIZE
:type: integer
:default: all local atoms
:avail: qtb-batch
Number of atoms whose coloured noise is generated at once on the GPU;
smaller batches need less memory.
```

```{citing} qtb
```

## Infrared spectra

{avail}`ir-spectra`

The infrared spectrum is computed during the dynamics from the total dipole
moment (of the charges or multipoles, and the induced dipoles), over segments
of {kw}`TSEG` up to {kw}`OMEGACUT`, and averaged from segment
{kw}`STARTSAVESPEC` on. `IR_spectra.out` holds the frequency (cm⁻¹), the
spectrum, and with {kw}`IR_DECONVOLUTION` the deconvoluted spectrum and its
reconvolution (otherwise copies of the spectrum).

```{keyword} IR_SPECTRA
:type: flag
:default: off
:avail: ir-spectra
Computes the infrared spectrum during the dynamics.
```

```{keyword} IR_LINEAR_DIPOLE
:type: flag
:default: off
:avail: ir-spectra
Uses the dipole of the atomic charges only, without the permanent atomic
dipoles and the induced dipoles.
```

```{keyword} IR_DECONVOLUTION
:type: flag
:default: off
:avail: ir-spectra
Removes the broadening due to the Langevin friction by deconvolution
{cite:p}`Rossi2018`.
```

```{keyword} NITER_DECONV
:type: integer
:default: 20
:avail: ir-spectra
Number of iterations of the deconvolution.
```

## Examples

The directory `examples/quantum` holds a box of water with the fixed charge q-SPC/Fw model, run in
`liquid_water/RPMD`, `liquid_water/QTB` and `liquid_water/adQTB`, and a
benzene molecule in AMOEBA water, in `solvated_benzene/RPMD` and
`solvated_benzene/adQTB` (see their `README`). The water runs use
`BAOABRESPA` with a 0.5 fs inner step and a friction of 20 ps⁻¹, in NVT at
300 K:

```sh
cd examples/quantum/liquid_water/RPMD   # 32 beads (NBEADS in watersmall.key)
mpirun -np 1 /path/to/pimd watersmall 10000 2 1 2 300
cd ../QTB                            # then ../adQTB, same command
mpirun -np 1 /path/to/dynamic watersmall 100000 2 1 2 300
```

- **RPMD.** The printed temperature, from the quantum kinetic energy, is
  about 900 to 1000 K; the centroid temperature is 300 K. The convergence is
  checked by changing {kw}`NBEADS` (1 bead is classical dynamics). The script
  `liquid_water/compute_rdf.py` (Python 3 and NumPy) computes the O-O, O-H
  and H-H radial distribution functions of the beads' trajectories into
  `gr.dat`:

  ```sh
  cat watersmall_beads*.arc > watersmall.arc
  python3 ../compute_rdf.py watersmall.arc
  ```

  to compare with `gr_32beads.ref` and the classical `gr_classical.ref`.
- **QTB.** Much faster, with a kinetic energy close to that of the path
  integrals and a slightly too high potential energy. Its radial
  distribution functions (`gr_QTB.ref`) have broader peaks than with the
  path integrals: the signature of zero-point energy leakage. The leakage is
  read in `QTB_spectra_*.out`: columns 2 and 3 are the velocity-velocity
  and velocity-random force spectra, and column 4 their difference
  $\Delta_{\mathrm{FDT}}$, which shows at which frequencies energy is
  missing or in excess. For water, a dip near 3600 cm⁻¹ shows the
  zero-point energy of the O-H stretch leaking to lower frequencies.
- **adQTB.** With {kw}`QTB_VERBOSE`, the run prints
  `Adapting gammar for adQTB` at each adaptation. `gamma_restart.out` holds
  the frictions of each atom type against the frequency: starting from
  20 ps⁻¹, they decrease at low frequency and increase at high frequency.
  Once they fluctuate around fixed values, $\Delta_{\mathrm{FDT}}$ (column 4
  of `QTB_spectra_*.out`) is close to 0, and the radial distribution
  functions (`gr_adQTB.ref`) are close to those of the path integrals. The
  reference spectra and frictions are in the `.ref` files of the directory.
- **Solvated benzene.** `benzenebox.key` uses the `RATIO` method, with
  averaging times set by {kw}`ADQTB_MODIFIER` for the water oxygen (type 36,
  10 ps) and hydrogen (type 37, 2 ps); the benzene types, with few atoms and
  noisier spectra, keep the default (10 {kw}`TSEG`, 5 ps). The key file also
  holds the `SIMPLE` settings, commented out.

## Free energies with path integrals

The GPU program `pibar` computes free energy differences between two states
simulated with path integrals, with the potential energy averaged over the
beads, in the two stages of `bar`. With a contracted ring polymer it also
writes the energies of the contracted beads (`.bar.ctr`), which the second
stage can use instead.

:::{dropdown} Implementation
- CPU: `pimd.f90`, `MOD_beads.f90`, `MOD_utilbaoabpi.f90` (path integral
  integration, contraction, centroid forces), `MOD_qtb.f90` (QTB and adQTB),
  `MOD_spectra.f90` (segments, spectra and infrared spectra).
- GPU: the same modules, with `QTB_BATCH_SIZE` and the `pibar` and
  `analyze_beads` programs.
:::

````{only} html
```{rubric} References
```

```{bibliography}
:filter: docname in docnames
```
````
