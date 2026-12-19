---
title: About SETH
---

<script setup>
import { withBase } from 'vitepress'
</script>

<div class="seth-about-hero">
  <div class="seth-about-name">SETH</div>
  <p class="seth-about-tagline">High-order non-oscillatory reconstruction and interpolation for HPC, in modern Fortran:
  one pure kernel per scheme, the same call on the CPU and on the GPU.</p>
</div>

# About SETH

SETH (**S**moothness-weighted **E**NO, **T**ENO and **H**ybrids) reconstructs and interpolates with the weighted
essentially non-oscillatory family of schemes: WENO, TENO and the hybrids built on them. Each scheme is one `pure`
kernel that computes the two states at one face; you call it inside your own loops, on the host or on a GPU, with no
setup and nothing to copy to the device. It is made for three jobs:

<div class="seth-uses">
  <div class="seth-use">
    <img class="light-only" :src="withBase('/icons/use-face.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/use-face-dark.svg')" alt="" />
    <h3>Reconstruct at a face</h3>
    <p>The values around a face in, the states left and right of it out: WENO, TENO and their variants, every
    kernel with the same shape.</p>
    <a href="../tutorial/01-face">Tutorial 1: one face by hand →</a>
  </div>
  <div class="seth-use">
    <img class="light-only" :src="withBase('/icons/use-hybrid.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/use-hybrid-dark.svg')" alt="" />
    <h3>Build a hybrid</h3>
    <p>A sensor flags the faces near a jump: a central flux where the data are smooth, a WENO or TENO state where
    they are not.</p>
    <a href="../tutorial/09-hybrid">Tutorial 9: a hybrid →</a>
  </div>
  <div class="seth-use">
    <img class="light-only" :src="withBase('/icons/use-gpu.svg')" alt="" /><img class="dark-only" :src="withBase('/icons/use-gpu-dark.svg')" alt="" />
    <h3>Run it on a GPU</h3>
    <p>Every kernel is pure, an OpenACC routine and an OpenMP declare target: the call goes inside your device loop
    as it is.</p>
    <a href="../tutorial/11-gpu">Tutorial 11: on the GPU →</a>
  </div>
</div>

Every kernel has the same shape: two stencils in, two states out. Pick a scheme below: the stencil it reads, its name
and its call follow.

<SethScheme />

SETH computes the space part of a solver, one face at a time, and nothing else: the fields, the projection, the
Riemann solver and the time step stay yours.

<SethSolver />

## What it has

- **WENO-JS** 1/3/5/7/9, **WENO-Z** 3/5/7/9, **centred WENO** 4/6/8, and **TENO** 5 to 8 with the optimised, the
  AZ and the adaptive-cutoff variants: reconstruction from cell averages and interpolation from point values.
- **Non-polynomial TENO**: the DR and THINC overrides, stencil targeting and the Gaussian-RBF scheme.
- **The pieces of a hybrid**: the linear schemes, four smoothness sensors, the KEEP-PE central fluxes and the Ducros
  shock sensors.
- **Limiters**: the monotonicity-preserving bound, and the positivity-preserving flux limiter for the Euler equations.
- **Double or single precision**, chosen at build time; gfortran, nvfortran and ifx (LFortran in double precision); CPU and GPU (OpenACC, verified on
  the device; the kernels also carry `!$omp declare target`, and the tests build with OpenMP offload).

Every public name, family by family: the [feature map](/reference/).

## Why

SETH succeeds WenOOF, whose run-time polymorphism in the inner loops cost too much on HPC hardware: a deferred type-bound
procedure dispatched at every face is a call the compiler cannot inline, and an interpolator built of polymorphic
allocatable components is state to create, to keep and to copy to a GPU. SETH takes the opposite path:

- **one pure kernel per scheme:** the scheme is chosen by the name you call, at compile time; there is no object, no
  setup and no dispatch where the cells are swept;
- **coefficients as compile-time constants:** derived in exact rational arithmetic, checked against the papers and
  re-checked as compiled ([C3](/verification/contracts/tables)); nothing to allocate, nothing to copy to the device;
- **the same source on the host and the device:** a kernel is a sequential routine of OpenACC and a declare-target
  of OpenMP, so your loop decides where it runs ([Performance](./performance)).

In the Genesis story Seth is the son of Adam who carries the line on after Abel: here WenOOF is Abel.

## What it is not

SETH is deliberately scoped to the face:

- **No grid.** It knows offsets from a face, not coordinates, cells or blocks: you gather the stencil and store the
  states.
- **No time integration.** The verification programs take their Runge–Kutta schemes from
  [SELAH](https://github.com/szaghi/SELAH); your solver takes its own.
- **No Riemann solver, no characteristic projection.** Projecting the stencil onto the face's characteristic basis
  and turning the two states into a flux are the caller's: SETH reconstructs whatever you pass it.
- **Not a solver.** The Euler, Burgers and advection codes of the tutorial and the verification are harnesses that
  exercise the kernels, not a product.

## Where to start

| If you want to | Read |
|---|---|
| build it and see one kernel work | [Installation](./installation), then the [Quick start](./quickstart) |
| know the shape of every call: offsets, stencils, mirrors | [Conventions](./conventions) |
| see what it produces | the [Gallery](./gallery): every figure and animation of these pages |
| learn to use the kernels, from one face to the Euler equations on a GPU | the [Tutorial](/tutorial/), in order |
| solve one task | the [Cookbook](/cookbook/) |
| look up a kernel, its arguments, its constants | the [Reference](/reference/), and formal's [API](/api/) |
| understand a scheme | [Schemes](./schemes) |
| know how far to trust it | [Verification](/verification/): every claim measured, every case a program |

The pages follow one another in that order: the *Next* link at the foot of each page reads the documentation
straight through. Releases and their changes are in the [changelog](./changelog).

## Authors

- Stefano Zaghi: [@szaghi](https://github.com/szaghi)
- Giacomo Rossi: [@giacrossi](https://github.com/giacrossi), co-author of the GPU WENO machinery SETH grew from
- Claude (Anthropic): AI pair programmer

Contributions are welcome: see the [Contributing](./contributing) page.

## License

SETH is available under your choice of the GNU GPL v3 (`GPL-3.0-or-later`), BSD 2-Clause (`BSD-2-Clause`), BSD
3-Clause (`BSD-3-Clause`) or MIT (`MIT`) license. Its dependencies PENF, FUNDAL, SELAH and RUTH are offered under the
same four. The licence texts, and where the figures of these pages come from: [License](./license).

© [Stefano Zaghi](https://github.com/szaghi)
