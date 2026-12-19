---
title: Installation
---

# Installation

SETH is a Fortran library (`libseth.a` or `libseth.so`, `use seth`). There are three ways to get it:

1. the one-line installer;
2. a build with FoBiS, from the sources or as a dependency of your project;
3. fpm, as a dependency of your project.

Then [run the tests](#running-the-tests) and the [Quick start](./quickstart).

## Requirements

| | Needed | Notes |
|---|---|---|
| **Fortran compiler** | gfortran 16.2, nvfortran 26.9, Intel ifx 2026.2 or LFortran 0.71 | The versions the test suite runs on, debug and optimised ([Verification](/verification/#running-it)); LFortran (its main at 0.71.0-165, the first to build SETH's tests) optimised only, with `--fast --no-fast-math`, its suite about 18 times slower than gfortran's. Older versions are not tested. |
| **Operating system** | Linux, or another POSIX system | Developed and tested on Linux. |
| **Windows** | through [WSL 2](https://learn.microsoft.com/windows/wsl/) | WSL runs Linux, and SETH with it. Native Windows toolchains are not tested. |
| **Build system** | [FoBiS](https://github.com/szaghi/FoBiS) 3.8+ or [fpm](https://fpm.fortran-lang.org) | No CMake or make build is shipped. |
| **Dependencies** | none to install | [PENF](https://github.com/szaghi/PENF) (the kinds) for the library; [SELAH](https://github.com/szaghi/SELAH) (the time integrators) and [FUNDAL](https://github.com/szaghi/FUNDAL) (SELAH's memory layer) for the tests and the documentation examples; [RUTH](https://github.com/szaghi/RUTH) (the Riemann solvers, the characteristic eigenvectors and the exact Riemann solution) and [AMOS](https://github.com/szaghi/AMOS) (the analytical, manufactured and Clenshaw reference solutions) for the tests. `fobis fetch` clones all five into `src/third_party/`; fpm fetches them itself. |

Optional tools:

| To... | You need |
|---|---|
| run the kernels on an NVIDIA GPU (OpenACC, OpenMP offload) | an NVIDIA GPU and nvfortran 26.9 |
| run them on an AMD GPU (OpenMP offload) | amdflang (ROCm): the modes exist, they have not been run yet ([#9](https://github.com/szaghi/SETH/issues/9)) |
| build these docs | [Node.js](https://nodejs.org) (`fobis rule --ex makedoc`) |
| regenerate the figures and animations | Python 3 with numpy and matplotlib (`docs/scripts/`, `scripts/run_vv.sh`) |

<SethRuns />

## One-line install

```bash
curl -fsSL https://github.com/szaghi/SETH/releases/latest/download/install.sh | bash
```

This downloads the latest release, builds the library and installs it under `~/.local`, one directory per compiler.
The release tarball carries its dependencies, so no `fobis fetch` and no clone is needed; FoBiS, when it is missing, is
installed in a private virtual environment under the prefix (it needs python3 3.11 or later).

| Installed in the prefix | What |
|---|---|
| `lib/seth/<compiler>-<version>/` | the library: `libseth.a` (FoBiS), `libSETH.a` (fpm) |
| `include/seth/<compiler>-<version>/` | the modules (`use seth`); fpm puts them in `include/` |
| `lib/pkgconfig/seth-<compiler>-<version>.pc` | the flags of that compiler's install |
| `lib/pkgconfig/seth.pc` | a copy of the latest install's |

Compile and link your program through pkg-config:

```bash
export PKG_CONFIG_PATH=~/.local/lib/pkgconfig
gfortran my_program.F90 $(pkg-config --cflags --libs seth) -o my_program
```

The options go after `bash -s --`, e.g. `| bash -s -- --build fpm --prefix /opt/seth`:

- **Build:** `--build fobis` (the library mode of the compiler: `static-gnu`, `static-intel` or `static-nvf`) or
  `--build fpm`. With no `--build` a menu on the terminal asks, fobis by default; with no terminal it is fobis.
- **Compiler:** `--fc FC` (default `$FC`, else gfortran), or `--gnu`, `--intel`, `--nvidia` for gfortran, ifx and
  nvfortran. Each release is installed and checked with gfortran by its release workflow.
- **Where and what:** `--prefix DIR` (default `~/.local`), `--tag vX.Y.Z` (another release), `--source DIR` (a local
  clone instead of a release).
- **Other:** `--dry-run` (check, build nothing), `--uninstall` (remove what it installed), `--keep`, `--verbose`.

`--help` lists them all. The script is `scripts/install.sh` of the repository, rendered by `fobis scaffold`.

## With FoBiS

### Build from the sources

```bash
git clone https://github.com/szaghi/SETH && cd SETH
fobis fetch                      # PENF, FUNDAL, SELAH, RUTH, AMOS
fobis build --mode static-gnu    # lib/gnu/static/libseth.a
```

The modules are in `lib/gnu/static/mod/`. Compile your program against them and the library:

```bash
gfortran -I SETH/lib/gnu/static/mod my_program.F90 SETH/lib/gnu/static/libseth.a -o my_program
```

The library modes compile `seth.F90` and PENF only: FUNDAL, SELAH, RUTH and AMOS serve the tests. Every test mode adds
FUNDAL's include directory (SELAH's kernels include `fundal.H`) and `-DFUNDAL_NO_MPI`, and compiles RUTH's and AMOS's
libraries from their sources with the mode's compiler and kind (RUTH stops the build if its kind and PENF's differ).

### Build modes

`fobis build --lmodes` lists every mode; `fobis build --mode <mode>` builds one. The suffixes name the compiler
(`-gnu` gfortran, `-nvf` nvfortran, `-intel` ifx, `-amd` amdflang), `-r4` single precision (`R_P` = `R4P`, the library
`libseth_r4`), `-oac` OpenACC and `-omp` OpenMP offload.

| Mode | Builds |
|---|---|
| `static-gnu`, `shared-gnu` | the library with gfortran, optimised: `lib/gnu/static/libseth.a`, `lib/gnu/shared/libseth.so` |
| `static-nvf`, `shared-nvf` | the library with nvfortran: `lib/nvf/{static,shared}/` |
| `static-intel`, `shared-intel` | the library with ifx: `lib/intel/{static,shared}/` |
| `static-gnu-r4`, `shared-gnu-r4`, `static-nvf-r4`, `shared-nvf-r4`, `static-intel-r4`, `shared-intel-r4` | the single-precision library `libseth_r4.{a,so}` in `lib/<compiler>/{static,shared}-r4/` |
| `tests-gnu`, `tests-nvf`, `tests-intel` | the 45 test programs, optimised, in `exe/` |
| `tests-gnu-debug`, `tests-nvf-debug`, `tests-intel-debug` | the 45 test programs with every runtime check on |
| `tests-lfortran` | the 45 test programs, LFortran with `--fast --no-fast-math` (its optimiser: it ignores `-O`), all passing with LFortran 0.71 in about 55 min (gfortran: 3 min); in CI on demand only (the LFortran workflow, run by hand), evaluated, not enforced |
| `tests-gnu-coverage` | the test programs with coverage instrumentation (`fobis rule --ex makecoverage`) |
| `tests-gnu-r4`, `tests-gnu-debug-r4`, `tests-nvf-r4`, `tests-intel-r4` | the 42 single-precision test programs in `exe-r4/` (ADAM's R8P code and the comparisons with it left out) |
| `tests-nvf-oac` | the 45 test programs with OpenACC, on the GPU of compute capability `$GPU_CC` |
| `tests-nvf-oac-lto` | the same with ADAM's device build, `-fast -gpu=$GPU_CC,lto` (kernels inlined into their callers' loops); `--varset nofma` turns off FMA contraction ([issue #8](https://github.com/szaghi/SETH/issues/8)) |
| `tests-nvf-oac-r4` | the 42 single-precision test programs with OpenACC, in `exe-r4/` |
| `tests-nvf-omp` | the 42 test programs with OpenMP offload (ADAM's copies left out: their declare-target tables do not compile for a device); run with `OMP_TARGET_OFFLOAD=MANDATORY` |
| `tests-amd`, `tests-amd-omp` | the test programs with amdflang, on the host and with OpenMP offload to the AMD GPU `$GPU_ARCH`; not run yet ([#9](https://github.com/szaghi/SETH/issues/9)) |
| `bench-gnu`, `bench-nvf`, `bench-nvf-oac` | the kernel benchmark `exe-bench/seth_bench_weno`, one CPU core or the GPU ([Performance](./performance)) |
| `bench-arrays-gnu`, `bench-arrays-nvf`, `bench-arrays-nvf-oac` | `seth_bench_device_arrays`: automatic arrays and run-time loop extents in device kernels |
| `bench-kinds-gnu`, `bench-kinds-nvf-oac`, `bench-gnu-r4`, `bench-nvf-oac-r4` | `seth_bench_kinds`: the kernels in double and in single precision ([Precision](./precision)) |
| `static-selah-gnu`, `static-selah-nvf`, `static-selah-nvf-r4` | SELAH's static library from `src/third_party/SELAH`: the time integrator of the documentation examples and of the OpenACC tests |
| `static-ruth-gnu` | RUTH's static library from `src/third_party/RUTH`: the exact Riemann solution of tutorial chapter 7 |
| `example-t11-nvf-oac` | the program of [tutorial 11](/tutorial/11-gpu), `t11_gpu`, with OpenACC |

The GPU modes take the target from a varset: `--varset cc80|cc89|cc90` for NVIDIA (cc89 by default; `iac`: cc80 with
CUDA 12.9), `--varset gfx90a|gfx942|gfx950` for AMD (gfx942 by default).

### As a FoBiS dependency

Declare SETH in the `fobos` of your project, then `fobis fetch && fobis build`:

```ini
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master
SETH     = https://github.com/szaghi/SETH :: branch=main
```

PENF is SETH's own dependency and must be declared too: `fobis fetch` does not fetch the dependencies of a
dependency. Both are cloned as sources and scanned with yours; only the modules your targets use are compiled.

## With fpm

In your project's `fpm.toml`:

```toml
[dependencies]
SETH = { git = "https://github.com/szaghi/SETH", branch = "main" }
```

`use seth` in your sources; `fpm build` fetches SETH and PENF and compiles them with your project. In a clone of SETH,
`fpm build` builds the library alone.

## Running the tests

From the repository root, after `fobis fetch`:

```bash
fobis build --mode tests-gnu && bash scripts/run_tests.sh                       # 45/45 passed
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # 42/42 passed
```

`scripts/run_tests.sh` runs every program of `exe/` (or of `--exe-dir`) and prints `PASS` or `FAIL` for each, then
the count. On a GPU, `fobis build --mode tests-nvf-oac` runs the same 45 programs with the kernels on the device;
`tests-nvf-omp` builds 42, run with `OMP_TARGET_OFFLOAD=MANDATORY bash scripts/run_tests.sh`.

```bash
fobis rule --ex makecoverage-analysis   # coverage into docs/public/coverage.json, then scripts/check_docs.py
```

What the programs check: [Test programs](/verification/unit-tests).

## Documentation examples

The example programs of the documentation are in `docs/examples/src/`.
`bash scripts/docs_examples.sh` builds the library, compiles each program against it, runs it, and regenerates the
code, output and data the pages include; CI fails when they drift from the committed ones.
