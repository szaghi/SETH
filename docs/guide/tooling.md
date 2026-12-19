---
title: Tooling
---

# Tooling

The build modes of `fobos` and the scripts of the repository, each with what it is for.

## Build modes

`fobis build --mode <mode>`; `fobis build --lmodes` lists them.

| Modes | What they build |
|---|---|
| `static-gnu`, `static-nvf`, `static-intel` | the static library, `lib/<compiler>/static/libseth.a`, gfortran, nvfortran, ifx, optimised |
| `shared-gnu`, `shared-nvf`, `shared-intel` | the shared library, `libseth.so` |
| `static-gnu-r4`, `static-nvf-r4`, `static-intel-r4`, `shared-gnu-r4`, `shared-nvf-r4`, `shared-intel-r4` | the same in single precision, `R_P = R4P` ([Precision](./precision)) |
| `example-t11-nvf-oac` | tutorial chapter 11 on the GPU (`exe-gpu/t11_gpu`): nvfortran with OpenACC on `$GPU_CC`, SELAH and FUNDAL in their device build (`-DDEV_OAC -DCOMPILER_NVF`) |
| `static-selah-gnu` | [SELAH](https://szaghi.github.io/SELAH/)'s library from `src/third_party/SELAH`, gfortran: the time integrator of the docs examples, linked by `scripts/docs_examples.sh` after `libseth.a` |
| `static-ruth-gnu` | [RUTH](https://github.com/szaghi/RUTH)'s library from `src/third_party/RUTH`, gfortran: the exact Riemann solution of tutorial chapter 7, linked by `scripts/docs_examples.sh` after `libselah.a` |
| `tests-gnu`, `tests-nvf`, `tests-intel` | the test programs, optimised, into `exe/` |
| `tests-gnu-debug`, `tests-nvf-debug`, `tests-intel-debug` | the test programs with every runtime check |
| `tests-lfortran` | the test programs, LFortran with `--fast --no-fast-math` (in CI on demand only, by the LFortran workflow; evaluated, not enforced) |
| `tests-gnu-coverage` | the test programs instrumented for coverage (`fobis rule --ex makecoverage-analysis`) |
| `tests-nvf-oac` | the test programs with OpenACC, on the GPU of compute capability `$GPU_CC` (`--varset cc80`, `cc89`, `cc90`); the programs that step with SELAH, host programs, link SELAH built for the host (`static-selah-nvf`) |
| `tests-nvf-omp` | the test programs with OpenMP offload (nvfortran `-mp=gpu`) to the GPU `$GPU_CC`, into `exe/`; the device tests run the OpenMP twins of their OpenACC loops; run with `OMP_TARGET_OFFLOAD=MANDATORY`; leaves out the three comparisons with ADAM (`template-omp-tests`) |
| `tests-amd`, `tests-amd-omp` | the test programs with amdflang (ROCm), into `exe/`: on the host, and with OpenMP offload to the AMD GPU `$GPU_ARCH` (`--varset gfx90a`, `gfx942`, `gfx950`; default `gfx942`), where the device tests run the OpenMP twins of their OpenACC loops; not yet compiled by the maintainers (no amdflang on their machines, [#7](https://github.com/szaghi/SETH/issues/7)) |
| `static-selah-nvf`, `static-selah-nvf-r4` | SELAH's library from `src/third_party/SELAH`, nvfortran, host (no `-acc`), into `lib/nvf/`: built by `tests-nvf-oac` and `tests-nvf-oac-r4` (FoBiS `dependon`); under `-acc` SELAH's directives need its device build, whose registers are device memory, and those programs' fields are host memory |
| `tests-gnu-r4`, `tests-gnu-debug-r4`, `tests-nvf-r4`, `tests-nvf-oac-r4`, `tests-intel-r4` | the test programs in single precision, into `exe-r4/` |
| `bench-nvf-oac`, `bench-nvf`, `bench-gnu` | the kernel benchmark against ADAM's former kernels, on the GPU or one CPU core ([Performance](./performance)) |
| `bench-arrays-nvf-oac`, `bench-arrays-nvf`, `bench-arrays-gnu` | the benchmark of the device-kernel rules: automatic arrays and loop extents |
| `bench-kinds-nvf-oac`, `bench-kinds-gnu` | the kernels' benchmark in `R_P` (double precision), the reference of the single-precision comparison |
| `bench-nvf-oac-r4`, `bench-gnu-r4` | the same in single precision |

## Scripts

| Script | What it does |
|---|---|
| `scripts/run_tests.sh` | runs the test programs of `exe/` (`--exe-dir exe-r4`: the single-precision build) |
| `scripts/run_vv.sh` | runs the verification cases in report mode and regenerates the documentation's data, tables, figures and animations |
| `scripts/docs_examples.sh` | builds and runs the documentation's example programs, regenerating the code and output the pages include, and the data the tutorial and cookbook figures are drawn from: a program declares each file it writes with a `!data FILE` line, kept as `docs/examples/data/<program>/FILE` (plain text columns, a few significant digits; a declared file no run wrote fails the script) |
| `scripts/check_docs.py` | checks that the documentation covers the code and names nothing the code does not have |
| `scripts/check_landing.py` | checks the two landing pages, `README.md` and `docs/index.md`, against the common elements of the family's landing pages (the same file in every project): their order, the README hero equal to the docs features, the links to the site, no history of the project |
| `scripts/check_papers.py` | checks SETH's tables and constants against the papers they come from, in exact arithmetic |
| `scripts/check_literals.py` | finds the kind-sensitive real literals outside `seth_kind_parameters` |
| `scripts/gen_weno_js_tables.py` | generates `seth_weno_js_tables` from ADAM's WENO initialisers (an ADAM commit before ba37c4cb, which deleted them) |
| `scripts/gen_weno_js_ldl.py` | generates `seth_weno_js_ldl_tables`, the WENO-JS smoothness indicators as sums of squares: the exact LDL^T of `seth_weno_js_tables`' `WENO<N>_JS_D`, checked in rational arithmetic (`--check`: the file on disk is up to date) |
| `scripts/seth_tables_exact.py` | the exact-arithmetic helpers the generators share (`ldl()`) |
| `scripts/gen_z_teno_tables.py` | generates `seth_z_teno_tables`, the descriptors of WENO-Z, TENO and the linear schemes |
| `scripts/gen_nonpoly_tables.py` | generates `seth_nonpoly_tables`, the constants of the non-polynomial schemes |
| `scripts/gen_weno6_tables.py` | generates `seth_point_weno6_tables`, the weights of `seth_weno6_point`, from their definition, and checks them against ADAM's seam tables; also `seth_point_weno6_cases.INC`, the same weights written out by `t4` for the kernel (`--check`: both files on disk are up to date) |
| `scripts/mutation_test.py` | mutation testing: does every planted defect make some test fail? ([C6](/verification/contracts/mutation)) |
| `scripts/bench_compare.py` | compares runs of the benchmark with a recorded baseline |
| `scripts/compute-coverage.sh` | the coverage percentage of a coverage build |
| `scripts/install.sh` | the one-line installer: downloads a release (or takes a local tree, `--source`), builds it with FoBiS or fpm, installs it with a pkg-config file |
| `scripts/release.sh` | bumps the version, updates the changelog, commits and tags |
| `scripts/og_card.py` | draws `docs/public/og.png`, the site's Open Graph card (the preview social sites show for a link, and the GitHub social preview), from the hero, the description and the theme accent (`--check`: the file on disk is up to date) |
| `scripts/ci/matrix.sh` | the project's pipeline on one toolchain, for the CI matrix |
| `scripts/ci/evaluate.sh` | the evaluation of a family not enforced (`NONBLOCKING_FAMILIES` of `matrix.sh`: LFortran, run on demand by `.github/workflows/lfortran.yml`): the same build and suite, judged against its known-failures list, reported, always exit 0 |
| `scripts/ci/lfortran-known-failures.txt` | LFortran's known failures (`name  category  note`), read by `evaluate.sh`; its header names the LFortran version it was last judged on and why the list holds what it holds |
| `docs/scripts/make_doc_figures.py` | draws the verification figures and writes the result tables from the report data |
| `docs/scripts/make_doc_animations.py` | renders the verification animations |
| `docs/scripts/make_convention_figures.py` | draws the figures and the animation of [Conventions](./conventions) |
| `docs/scripts/make_performance_figures.py` | draws the figures of [Performance](./performance) |
| `docs/scripts/make_tutorial_figures.py` | draws the tutorial's figures and its two animations from the data the chapters' programs write (`docs/examples/data`), light and dark |
| `docs/scripts/make_cookbook_figures.py` | draws the cookbook's figures from the recipes' data and the committed benchmark runs, light and dark |
| `docs/scripts/figure_theme.py` | the light and dark styles of the figures |
| `docs/scripts/seth_palette.py` | the colours of the figures and animations |
