# The Python interface

Two scripts on the box of 216 AMOEBA water molecules of
[`../basics/watersmall`](../basics/watersmall/README.md), with the `tinkerhp`
package of `python/`:

- `first.py`: set up a `Simulation`, compute the energy, run 100 steps of
  NVT dynamics;
- `ase_optimize.py`: the same system as an ASE `Atoms` object with the
  Tinker-HP calculator, optimized with ASE's BFGS.

| | |
|---|---|
| Shows | `tinkerhp.Simulation`, the ASE calculator |
| Runs on | CPU library; GPU library (`platform="gpu"`) for `first.py` |
| Size, time | 648 atoms; seconds |

## Run

Build the CPU library and install the package (see the manual's Python
page), from the top of the repository:

```sh
(cd cpu && ./configure --enable-python && make)
pip install -e "python[ase]"
cd examples/python
python3 first.py
python3 ase_optimize.py
```

With the GPU library (a `gpu-*-shared` preset), pass `platform="gpu"` to
`Simulation` and give the library with `$TINKERHP_GPU_LIB` or `lib_path`.

## Expected results

`first.py` prints the potential energy of the box, -1932.3681 kcal/mol (the
same as `analyze` in [`../basics/watersmall`](../basics/watersmall/README.md)),
then the energy after 100 steps, which depends on the random initial
velocities. `ase_optimize.py` prints the energies in eV and the BFGS steps
until the largest force is below 0.05 eV/Å: from -83.80 eV to about
-114.38 eV in a few hundred steps (minutes).
