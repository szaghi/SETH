---
layout: home

hero:
  name: SETH
  text: WENO and TENO kernels, one pure function each, on every CPU and GPU
  tagline: "Smoothness-weighted ENO, TENO and Hybrids: High-order non-oscillatory reconstruction and interpolation for HPC, in modern Fortran: one pure, device-callable kernel per scheme, coefficients as compile-time constants, no dynamic dispatch where the cells are swept."
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: SETH (Smoothness-weighted ENO, TENO and Hybrids), the Riemann fan opened like a folding fan on a crackle-glazed tile
  actions:
    - theme: brand
      text: Quick start
      link: /guide/quickstart
    - theme: alt
      text: Tutorial
      link: /tutorial/
    - theme: alt
      text: Cookbook
      link: /cookbook/
    - theme: alt
      text: Reference
      link: /reference/
    - theme: alt
      text: API
      link: /api/
    - theme: alt
      text: Verification
      link: /verification/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/SETH

features:
  - icon:
      light: /icons/schemes.svg
      dark: /icons/schemes-dark.svg
      width: 44
      height: 44
    title: Every scheme, one kernel each
    details: WENO-JS 1/3/5/7/9, WENO-Z 3/5/7/9, TENO5, TENO5-opt, TENO5-AZ, TENO5-A, TENO6, TENO6-opt, NENO6, TENO8 and TENO8-A, for reconstruction from cell averages and interpolation from point values; the centred WENO4/6/8-C; the WENO-6 interpolation at an off-node point (the fill and restriction of a 2:1 AMR seam); the non-polynomial TENO (DR and THINC overrides, stencil targeting, Gaussian RBF); and the pieces of a hybrid (linear schemes, sensors, central fluxes).
    link: /reference/
    linkText: Feature map
  - icon:
      light: /icons/hpc.svg
      dark: /icons/hpc-dark.svg
      width: 44
      height: 44
    title: Called from inside your loops
    details: Every kernel is pure, acc routine seq and omp declare target; the coefficients are compile-time constants, so nothing is set up or copied to the device. On an RTX 4070, WENO-5 reconstructs a face in 0.97 ns and WENO-7 in 1.76 ns, in double precision.
    link: /guide/performance
    linkText: Performance
  - icon:
      light: /icons/weights.svg
      dark: /icons/weights-dark.svg
      width: 44
      height: 44
    title: Exact coefficients
    details: The WENO-Z and TENO coefficients are derived in exact rational arithmetic, cross-checked against the papers and re-verified as compiled.
    link: /verification/contracts/tables
    linkText: Tables
  - icon:
      light: /icons/smoothness.svg
      dark: /icons/smoothness-dark.svg
      width: 44
      height: 44
    title: Positivity near vacuum
    details: seth_positivity_euler, the flux limiter of Hu, Adams & Shu (2013) for the Euler equations in 1-D to 3-D. The blending factor in closed form, the largest that keeps density and pressure above their floors, on the host and on the GPU.
    link: /reference/limiters#positivity-limiter
    linkText: Positivity limiter
  - icon:
      light: /icons/verification.svg
      dark: /icons/verification-dark.svg
      width: 44
      height: 44
    title: Verification you can read
    details: Forty-five programs, also the test suite. Orders at a point, at critical points and over whole domains, invariances, golden values, Sod, Lax, 123, Shu–Osher and the blast wave, Burgers against its exact solution, spectral properties, the non-polynomial schemes in 1-D and 2-D, and 3-D sharp-IB sensors, KEEP-PE fluxes and hybrids; figures and animations on every case page.
    link: /verification/
    linkText: Verification
  - icon:
      light: /icons/cpu-gpu.svg
      dark: /icons/cpu-gpu-dark.svg
      width: 44
      height: 44
    title: Four compilers, CPU and GPU
    details: gfortran, nvfortran and ifx, debug and optimised, and LFortran; plus the OpenACC build on the GPU; built with FoBiS or fpm. Mutation runs caught all 76 planted defects they ran (November 2026).
    link: /guide/installation
    linkText: Installation
---

<script setup>
import { withBase } from 'vitepress'
import { VPTeamMembers } from 'vitepress/theme-without-fonts'

const authors = [
  {
    avatar: 'https://github.com/szaghi.png',
    name: 'Stefano Zaghi',
    title: 'Chief Yak Shaver & Serial Library Resurrector',
    desc: 'Decreed one pure kernel per scheme, then had to write every one of them.',
    links: [{ icon: 'github', link: 'https://github.com/szaghi' }],
  },
  {
    avatar: 'https://github.com/giacrossi.png',
    name: 'Giacomo Rossi',
    title: 'High Priest of the GPU & Exorcist of Data Races',
    desc: 'Co-author of the GPU WENO machinery: every !$acc routine seq in here answers to him.',
    links: [{ icon: 'github', link: 'https://github.com/giacrossi' }],
  },
  {
    avatar: withBase('/avatars/claude.svg'),
    name: 'Claude',
    org: 'Anthropic',
    orgLink: 'https://claude.ai',
    title: 'Omniscient Code Oracle & Tireless Rubber Duck',
    desc: "AI pair programmer, responsible for deriving coefficients in exact rational arithmetic and for running mutants all night so humans don't have to.",
  },
]
</script>

<div class="seth-home">

## Pick a scheme

<p class="seth-lead">Every SETH kernel has the same shape: the cells around a face in, the two states at the face out.
Pick a scheme: the stencil it reads, its name and its call follow.</p>

<SethScheme />

## Quick start

<p class="seth-lead">Build the library and run the verification programs, or pull SETH into your own project.</p>

::: code-group

```bash [Build and test]
git clone https://github.com/szaghi/SETH && cd SETH
fobis fetch                                                   # PENF; FUNDAL, SELAH, RUTH and AMOS for the tests
fobis build --mode static-gnu                                 # lib/gnu/static/libseth.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the 45 test programs
```

```bash [One-line install]
# the latest release: built with FoBiS (or fpm), installed under ~/.local with a pkg-config file
curl -fsSL https://github.com/szaghi/SETH/releases/latest/download/install.sh | bash
```

```ini [FoBiS dependency]
# fobos of your project; then: fobis fetch && fobis build
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master   # SETH's own dependency: fobis fetch is not transitive
SETH     = https://github.com/szaghi/SETH :: branch=main
```

```toml [fpm dependency]
# fpm.toml of your project
[dependencies]
SETH = { git = "https://github.com/szaghi/SETH", branch = "main" }
```

:::

<p class="seth-lead">The two states at the face i+1/2, from the values around it (cells by offset from the face: 0 left, 1 right):</p>

```fortran
use seth
real(R_P) :: vp(-2:3), vm(-2:3), rp, rm

call seth_weno5_js(vp, vm, SETH_WENO_JS_EPS, 1._R_P, rp, rm)   ! WENO-JS 5: rp left, rm right
call seth_teno5(vp, vm, SETH_TENO_EPS, SETH_TENO5_CT, rp, rm)  ! TENO5
```

<p class="seth-lead">The <a href="./tutorial/">tutorial</a> goes from this face to the Euler equations on a GPU;
the <a href="./cookbook/">cookbook</a> has short recipes for specific tasks (choose a scheme, flag the shocks, time a
kernel on a GPU); the <a href="./reference/">reference</a> lists every kernel, its arguments and its constants; the
<a href="./guide/installation">installation page</a> has the installer's options, the build modes and the
compilers.</p>

## Gallery

<p class="seth-lead">What the kernels produce, every figure a SETH run: a few of them here, all of them in the
<a href="./guide/gallery">gallery</a>, each card opening the page that explains it.</p>

<div class="seth-gallery">

[![Sod shock tube, 200 cells, t = 0.2](/verification/sod.png)<strong>Sod shock tube</strong><span>density, velocity and pressure against the exact solution</span>](/verification/shocks/sod)

<figure class="seth-cast">
<video class="light-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/advection-light.png" aria-label="The composite profile advected over four periods"><source src="/verification/casts/advection-light.webm" type="video/webm"><source src="/verification/casts/advection-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/advection-dark.png" aria-label="The composite profile advected over four periods"><source src="/verification/casts/advection-dark.webm" type="video/webm"><source src="/verification/casts/advection-dark.mp4" type="video/mp4"></video>
<figcaption><a href="./verification/shocks/advection"><strong>Advection</strong><span>Gaussian, square, triangle and ellipse over four periods</span></a></figcaption>
</figure>

[![Shu–Osher, 400 cells, t = 1.8](/verification/shu-osher.png)<strong>Shu–Osher</strong><span>entropy waves behind a Mach 3 shock against a fine reference</span>](/verification/shocks/shu-osher)

[![Woodward–Colella blast, 400 cells, t = 0.038](/verification/blast.png)<strong>Blast waves</strong><span>Woodward and Colella's two blast waves after their collision</span>](/verification/shocks/blast)

<figure class="seth-cast">
<video class="light-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/blast-light.png" aria-label="Woodward–Colella blast waves, density"><source src="/verification/casts/blast-light.webm" type="video/webm"><source src="/verification/casts/blast-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline preload="none" poster="/verification/casts/blast-dark.png" aria-label="Woodward–Colella blast waves, density"><source src="/verification/casts/blast-dark.webm" type="video/webm"><source src="/verification/casts/blast-dark.mp4" type="video/mp4"></video>
<figcaption><a href="./verification/shocks/blast"><strong>The blast in time</strong><span>density from t = 0 to 0.038, positivity limiter on</span></a></figcaption>
</figure>

[![Sod and Lax at N = 100, the density across the contact: exact, TENO5, TENO5-DR, TENO5-THINC, TENO5-RBF+DR](/verification/nonpoly-contact.png)<strong>A sharper contact</strong><span>the non-polynomial TENO on Sod's and Lax's contacts</span>](/verification/nonpolynomial/dr)

[![Approximate dispersion relation](/verification/adr.png)<strong>Dispersion relation</strong><span>the modified wavenumber of every nonlinear scheme</span>](/verification/spectral/adr)

[![ns per face of SETH's kernels and of the reference kernels, on the RTX 4070 and on one CPU core with gfortran and nvfortran](/guide/perf-kernels.png)<strong>Kernel cost</strong><span>nanoseconds per face, on the GPU and on one CPU core</span>](/guide/performance)

</div>

<p class="seth-lead seth-gallery-more"><a href="./guide/gallery">The whole gallery →</a></p>

## Authors

</div>

<VPTeamMembers size="medium" :members="authors" />

<div class="seth-home">

## License

<p class="seth-lead">SETH is available under your choice of license.</p>

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](https://github.com/szaghi/SETH/blob/main/LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](https://github.com/szaghi/SETH/blob/main/LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](https://github.com/szaghi/SETH/blob/main/LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](https://github.com/szaghi/SETH/blob/main/LICENSE.mit.md) |

<p class="seth-lead">The dependencies' licences and where the figures come from: <a href="./guide/license">License</a>.
© <a href="https://github.com/szaghi">Stefano Zaghi</a></p>

</div>
