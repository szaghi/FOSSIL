---
title: Installation
---

# Installation

::: tip Upgrading from 2.x
FOSSIL 3.0 changes the behaviour of some routines (remesh, decimate, ray queries, self-intersection resolution, ...):
see [Upgrading to 3.0](./upgrading-3).
:::

## Prerequisites

A Fortran 2003+ compliant compiler is required. The following compilers are known to work:

| Compiler | Minimum version |
|----------|----------------|
| GNU gfortran | 14.3+ on the 14 series, or ≥ 15.1 |
| Intel Fortran (ifort / ifx) | ≥ 16.x |
| NVIDIA HPC Fortran (nvfortran) | ≥ 26.9 (GPU device build only, see below) |

::: warning Older gfortran versions
gfortran **13.3 and 14.2** were reported to crash while building the test suite
(`internal compiler error: in matching_typebound_op`, on
`src/tests/fossil_test_sanitize_normals_strict.f90`, see
[issue #24](https://github.com/szaghi/FOSSIL/issues/24)). The trigger, an `associate`
whose selector is a type-bound operator expression (a gfortran bug, fixed in 14.3 and
15.2), has been removed from the test, which made 15.1 build again. 13.3 and 14.2 should
now build too, but they are not tested. Verified versions:

| gfortran | Result |
|----------|--------|
| 13.3, 14.2 | internal compiler error before the workaround; not retested |
| 14.3 | builds, all tests pass (`install.yml` on the runner) |
| 15.1, 15.2 | builds, all tests pass |
| 16.2 | builds, all tests pass (CI: the toolchain image `ghcr.io/szaghi/fortran-toolchains:gnu-16.2`) |
:::

The NVIDIA modes (`static-nvidia`, `tests-nvidia`) build the OpenACC GPU distance
path; `tests-nvidia` builds only the distance benchmark, not the full test suite.

FOSSIL is developed on GNU/Linux. Windows should work but is not officially tested.

## One-line install

```bash
curl -fsSL https://github.com/szaghi/FOSSIL/releases/latest/download/install.sh | bash
```

It installs the latest release into `~/.local` with the build system you choose among those FOSSIL ships
(`--build fobis|fpm`: a menu asks when you do not say), the compiler you name (`--fc`, `--gnu`, `--intel`,
`--nvidia`), one install per compiler (`lib/fossil/<compiler>-<version>/`, `include/fossil/<compiler>-<version>/`), and
makes it usable through pkg-config (`pkg-config --cflags --libs fossil`, with `PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig`).
The release carries FOSSIL's dependencies (BeFoR64, FACE, FLAP, FoXy, PENF, StringiFor, VTKFortran, VecFor). Pass
options after `bash -s --`, e.g. `... | bash -s -- --build fpm --prefix /opt/fossil`; `--help` lists them all,
`--uninstall` removes the install. The installer is FoBiS's
([One-line installer](https://szaghi.github.io/FoBiS/cookbook/installer)).

## Download

```bash
git clone https://github.com/szaghi/FOSSIL
cd FOSSIL
fobis fetch
```

FOSSIL's third-party dependencies are **not** git submodules. They are declared in the
`[dependencies]` section of `fobos` and fetched into `src/third_party/` by `fobis fetch`
(pinned in `src/third_party/fobos.lock`). `fobis fetch --update` re-fetches them. fpm users
need neither step: `fpm` resolves the same dependencies from `fpm.toml`.

### Third-Party Dependencies

Fetched into `src/third_party/`:

| Library | Purpose |
|---------|---------|
| [PENF](https://github.com/szaghi/PENF) | Portable numeric kind parameters (`I4P`, `R8P`, etc.) |
| [VecFor](https://github.com/szaghi/VecFor) | 3D vector type and operations (`vector_R8P`, unit vectors, rotation/mirror matrices) |
| [FLAP](https://github.com/szaghi/FLAP) | Fortran command-line argument parser (used by `fossilizer`) |
| [FACE](https://github.com/szaghi/FACE) | ANSI terminal color/style support |
| [BeFoR64](https://github.com/szaghi/BeFoR64) | Base64 encoding |
| [FoXy](https://github.com/szaghi/FoXy) | XML/XDMF support |
| [StringiFor](https://github.com/szaghi/StringiFor) | String utilities |
| [VTKFortran](https://github.com/szaghi/VTKFortran) | VTK file I/O |

## Build with FoBiS.py

[FoBiS.py](https://github.com/szaghi/FoBiS) is the primary build system. Install once with pip — the PyPI package name is `FoBiS.py`; the installed CLI binary is `fobis`:

```bash
pip install FoBiS.py
```

### List all build modes

```bash
fobis build --lmodes
```

Available modes:

| Mode | Description |
|------|-------------|
| `static-gnu` | Static library with gfortran (release) |
| `shared-gnu` | Shared library with gfortran (release) |
| `static-gnu-debug` | Static library with gfortran (debug + checks) |
| `shared-gnu-debug` | Shared library with gfortran (debug) |
| `tests-gnu` | Build all tests with gfortran (release) |
| `tests-gnu-openmp` | Build all tests with gfortran + OpenMP (`distance_many` threaded) |
| `tests-gnu-debug` | Build all tests with gfortran (debug) |
| `static-intel` | Static library with ifort (release) |
| `shared-intel` | Shared library with ifort (release) |
| `static-intel-debug` | Static library with ifort (debug) |
| `shared-intel-debug` | Shared library with ifort (debug) |
| `tests-intel` | Build all tests with ifort (release) |
| `tests-intel-debug` | Build all tests with ifort (debug) |
| `static-nvidia` | Static library with nvfortran + OpenACC (GPU, needs `--varset local_nvf`) |
| `tests-nvidia` | GPU distance benchmark only, with nvfortran + OpenACC (needs `--varset local_nvf`) |

### Build the library

```bash
# Static library (GNU gfortran)
fobis build --mode static-gnu

# Shared library (GNU gfortran)
fobis build --mode shared-gnu

# Static library (Intel Fortran)
fobis build --mode static-intel
```

The library is placed in `./static/` or `./shared/` respectively, with its module files in `mod/` under the same directory (e.g. `./static/mod/`).

### Build and run tests

```bash
fobis build --mode tests-gnu
./scripts/run_tests.sh
```

Compiled test executables are placed in `./exe/`. Each test prints `"Are all tests passed? T"` on success.

To run a single test:

```bash
./exe/fossil_test_clip
```

### Coverage and documentation

```bash
fobis rule --ex makecoverage   # build + run tests + gcov report
fobis rule --ex makedoc        # build formal API docs + VitePress site
```

## Build with fpm

```bash
fpm build --profile release
```

fpm resolves the dependencies declared in `fpm.toml`; no `fobis fetch` is needed.

FOSSIL ships no CMake or Make build files.

## Use FOSSIL in your project

As a FoBiS dependency, in the `fobos` of your project: FOSSIL's own dependencies first (`fobis fetch` is not
transitive), every one on its default branch:

```ini
[dependencies]
deps_dir   = src/third_party
BeFoR64    = https://github.com/szaghi/BeFoR64 :: branch=master
FACE       = https://github.com/szaghi/FACE :: branch=master
FLAP       = https://github.com/szaghi/FLAP :: branch=master
FoXy       = https://github.com/szaghi/FoXy :: branch=master
PENF       = https://github.com/szaghi/PENF :: branch=master
StringiFor = https://github.com/szaghi/StringiFor :: branch=master
VTKFortran = https://github.com/szaghi/VTKFortran :: branch=master
VecFor     = https://github.com/szaghi/VecFor :: branch=master
FOSSIL     = https://github.com/szaghi/FOSSIL :: branch=master
```

```bash
fobis fetch              # fetch and build the dependencies
fobis fetch --update     # re-fetch and rebuild them
```

As an fpm dependency, in your `fpm.toml` (fpm resolves FOSSIL's dependencies from its own `fpm.toml`):

```toml
[dependencies]
FOSSIL = { git = "https://github.com/szaghi/FOSSIL", branch = "master" }
```
