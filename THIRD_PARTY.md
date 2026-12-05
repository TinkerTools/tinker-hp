# Third-party software

Tinker-HP bundles the following libraries, in `external/` (shared by the CPU
and GPU codes) or in the tree of one code. Each keeps its own license; the
Tinker license ([`LICENSE`](LICENSE)) does not apply to them.

| Library | Version | Where | License | Upstream |
|---|---|---|---|---|
| PLUMED | 2.10.0-dev | `external/plumed2` | LGPL-3.0 (`external/plumed2/COPYING.LESSER`) | https://github.com/plumed/plumed2 |
| Colvars | 2026-09-10 (commit aeeb337) | `external/colvars` | LGPL-3.0 (`external/colvars/COPYING.LESSER`) | https://github.com/Colvars/colvars |
| Tcl | 8.6.13 | `external/tcl8.6.13` | Tcl/Tk license, BSD style (`external/tcl8.6.13/license.terms`) | https://www.tcl-lang.org |
| 2DECOMP&FFT | 1.5, modified | `cpu/2decomp_fft`, `gpu/2decomp_fft` | Copyright (C) 2009-2012 Ning Li, The Numerical Algorithms Group; see `README` in each copy | http://www.2decomp.org |
| doxygen-awesome-css | | `cpu/source/doxygen` | MIT (`cpu/source/doxygen/LICENSE`) | https://github.com/jothepro/doxygen-awesome-css |

Tinker-HP modifies 2DECOMP&FFT: the CPU copy is reduced to the parts it
uses, and the GPU copy adds OpenACC data management and a cuFFT backend.
The sources of PLUMED and Colvars are unmodified; PLUMED's top-level
Makefile is renamed `MakeInstall.mk` (the CPU build wraps it) and does not
build its regression tests, which are not bundled. Tcl is used only to build
`libtcl8.6` for Colvars scripting.

The parameter files of `params/` that come from the Tinker package are
covered by the Tinker license; `params/0README` lists their origin.

## Machine learning models

The FeNNol models of `gpu/ml_models`, used by Deep-HP, keep the license of
the model they come from:

| Model | What it is | License |
|---|---|---|
| `ani2x.fnx` | ANI-2x (Devereux et al., J. Chem. Theory Comput. 16, 4192 (2020)), converted from TorchANI | MIT, as TorchANI (https://github.com/aiqm/torchani) |
| `fennix-bio1M-dmts-forces.fnx` | force-only model distilled from FeNNix-Bio1(M), for the distilled multiple time step | Academic Software Licence of FeNNix-Bio1 (academic, non-commercial use; https://github.com/FeNNol-tools/FeNNol-PMC) |

FeNNix-Bio1(M) itself, used by `examples/deephp/water_dmts.key`, is not
distributed here: it is downloaded from FeNNol-PMC under the same licence.
