---
owner: Olivier Adjoua
status: reviewed
---

# Installation

Tinker-HP is distributed as source code. The repository holds the CPU code
in `cpu/` and the GPU code in `gpu/`, each with its own build system; both
produce the same programs ({doc}`programs`), which read the same input files.
They share the force field parameter files (`params/`), the bundled PLUMED,
Colvars and Tcl (`external/`), the Python interface (`python/`) and the
examples (`examples/`).

::::{tab-set}

:::{tab-item} CPU

**Requirements**

- A Fortran compiler (Intel `ifort`/`ifx`, `gfortran`, or NVIDIA
  `nvfortran`) and an MPI library implementing MPI 3, whose Fortran wrapper
  (`mpiifort`, `mpif90`) is in the `PATH`.
- BLAS: Intel MKL (with `$MKLROOT` set) or LAPACK (`$LAPACK`).
- An FFT library for the bundled 2DECOMP&FFT: MKL, FFTW3 (`$FFTW`), or the
  generic FFT.
- Python (2 or 3), needed by the build itself: `configure` stops without
  `python`, `python2` or `python3`.
- Optional: a C++17 compiler for Colvars; Python 3 with numpy for the
  Python interface.

**Build**

From `cpu/`:

```sh
./configure [options]
make -j 8
make install          # optional, into --prefix
```

After a change to `configure.ac` or a `Makefile.am`, regenerate the build
files with `autoreconf -fi` (GNU autotools) first.

The programs are built in `cpu/source`, with the extension `.prod` (or
`.debug` in a debug build) preceded by the enabled interfaces, for instance
`dynamic.prod` or `dynamic_colvars_tcl.prod`. Tcl is linked statically;
programs built with PLUMED find its library through a path into the build
tree, which must stay in place after `make install`.

**Options of `configure`**

| Option | Effect |
|---|---|
| `--prefix=<dir>` | installation directory |
| `--enable-fft-mkl`, `--enable-fft-fftw3`, `--enable-fft-fftw3_f03`, `--enable-fft-generic` | FFT interface of 2DECOMP&FFT |
| `--with-fftlib=<mkl, fftw3 or path>` | FFT library |
| `--with-blaslib=<mkl, lapack or path>` | BLAS library |
| `--enable-skylake`, `--enable-knl` | AVX-512 optimization for Skylake or Xeon Phi processors |
| `--enable-plumed` | PLUMED interface (builds the bundled PLUMED) |
| `--enable-libtorch` | PyTorch module of PLUMED (implies `--enable-plumed`) |
| `--enable-colvars` | Colvars interface (builds the bundled Colvars and Tcl) |
| `--enable-tcl` | Tcl library alone |
| `--enable-python` | position independent code and the library `cpu/lib/libtinkerhp.so` of the Python interface |
| `--enable-debug` | bounds checking, `implicit none`, warnings, no optimization |

Without these options, `configure` uses the generic FFT of 2DECOMP&FFT and
MKL for BLAS (`$MKLROOT` must then be set).

For example, with MKL for both FFT and BLAS:

```sh
./configure --enable-fft-mkl --with-fftlib=mkl --with-blaslib=mkl --enable-colvars
```

:::

:::{tab-item} GPU

**Requirements**

- Linux with an NVIDIA GPU and its driver (WSL2 works); the GPU code is built
  with CMake only for the GPU.
- The NVIDIA HPC SDK: `nvfortran`, `nvc++` and `nvcc` of the same toolchain,
  whose CUDA versions must match exactly (configure stops otherwise).
  Versions 22.9 to 24.5 are refused; 21.3 to 21.9 get a workaround flag
  automatically.
- A CUDA-aware MPI built with the HPC SDK, reached through its wrappers
  (`mpif90`, `mpicxx`, `mpicc`).
- CMake 3.31 or later, Ninja, and BLAS/LAPACK (for instance OpenBLAS).
- For Deep-HP: `uv`, which sets up the Python environment of `gpu/deep-hp/`
  (Python 3.12, JAX, FeNNol, CuPy, CFFI) for CUDA 12: Deep-HP needs an HPC
  SDK with CUDA 12 ({doc}`../potential/deephp`).

**Build**

The builds are described by CMake presets, named

```text
gpu[-all]-{double|fpa}[-colvars|-nn|-plumed][-make]
gpu-all-{double|fpa}-shared
```

with `double` or `fpa`
(mixed precision with fixed point accumulation), `-all` for every compute
capability instead of the local GPU's, one optional interface, and `-make`
for Makefiles instead of Ninja; the `-shared` presets build the shared
library of the Python interface ({doc}`python`). From `gpu/`:

```sh
cmake --preset gpu-fpa
cmake --build --preset gpu-fpa
```

The programs are written to `build/<preset>/bin`, named
`<program>[_nn][_plm][_clv]<suffix>` with the suffix `.gpu` (double
precision), `.fpa` (mixed with fixed point) or `.mixed` (mixed without
fixed point), for instance `dynamic.fpa` or `dynamic_clv.gpu`.

**Install** (optional: the programs run from the build directory)

```sh
cmake --install build/gpu-fpa
```

copies the programs to `bin/` under the install prefix and the libraries
to its `lib/` (`lib64` on some systems). The prefix is `gpu/` unless another one is given, with `--prefix <dir>` at install time
or `-DCMAKE_INSTALL_PREFIX=<dir>` at configuration; `TINKERHP_INSTALL_BINDIR`
changes the directory of the programs. The shared presets also install the
C header `include/tinkerhp.h`. With Deep-HP, the plugin is installed next to
the libraries, but the Python environment and the models are not: the
installed programs keep using the environment recorded at configuration.
Programs built with the shared presets or with Deep-HP find their libraries
in the library directory of their prefix, so give each of these builds its
own prefix.

**Main options** (cache variables, for a configuration by hand)

| Option | Values |
|---|---|
| `TINKERHP_PRECISION` | `DOUBLE` (default) or `MIXED` |
| `TINKERHP_ENABLE_FPA` | fixed point accumulation in mixed precision (default `ON`) |
| `TINKERHP_GPU_ARCHITECTURES` | `native` (default), `all`, or a list such as `"70;80"` |
| `TINKERHP_LINK_MODE` | `STATIC` or `SHARED` (the shared library of the Python interface) |
| `TINKERHP_ENABLE_PLUMED`, `TINKERHP_ENABLE_COLVARS`, `TINKERHP_ENABLE_NN` | interfaces (bundled PLUMED and Colvars, Deep-HP) |
| `TINKERHP_ENABLE_ORTHO_BOX_ONLY` | orthogonal boxes only (default `OFF`) |
| `TINKERHP_BINARY_SUFFIX`, `TINKERHP_INSTALL_BINDIR` | program names and install directory |

The FFTs use the generic backend of the bundled 2DECOMP&FFT. The bundled
PLUMED of `external/` is configured and built in a copy inside the build
directory. Each build writes a summary of its configuration in
`tinkerhp-build-report.txt`.

:::

::::

The force field parameter files are in `params/`, and example systems for
a first run in `examples/`: `examples/README.md` lists them, with what each
shows, the codes it runs on and the reference output to compare with.

## Precision of the GPU code

The GPU code is built in double or mixed precision:

- **double**: everything in double precision, like the CPU code;
- **mixed**: pairwise interactions in single precision, accumulations of
  energies, forces and virial and the integration in double precision, or,
  with fixed point accumulation (`fpa`, the default), in fixed point, which
  makes the sums deterministic and fast on GPUs without fast double
  precision.

Mixed precision with fixed point is the usual choice for production on
GPUs. Single point energies then differ slightly from those of the CPU code,
which matters when comparing them.
