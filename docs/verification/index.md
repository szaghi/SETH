# V&V Executive Ledger

<SethTrust />

SETH's Verification & Validation documentation is organized around two orthogonal separations so every measurement can
be audited at first glance ([Methodology & V&V Scope](./methodology)):

1. **Oracle provenance — External `AMOS` Oracles vs Internal Suite:**
   - **[V&V: AMOS Oracles](./amos) (`AM1`, `AM2` / `H4`)** cross-verify SETH's 1-D/3-D reconstructions, interpolations,
     AMR 2:1 seam WENO-6, curved sharp-IB TENO-5 probes, 3-D $\mathrm{SO}(3)$ Ducros sensors, 3-D KEEP-PE fluxes, and
     hybrid solvers against an independent multi-physics reference library ([AMOS](https://github.com/szaghi/AMOS)),
     time integrator ([SELAH](https://szaghi.github.io/SELAH/)), and Riemann library ([RUTH](https://github.com/szaghi/RUTH)).
   - **V&V: Internal Suite (`A1`–`A5`, `S1`–`S7`, `F1`–`F2`, `H1`–`H3`, `NP1`–`NP9`)** verifies all 38 face kernels,
     sensors, central fluxes, and non-polynomial composites on standalone analytical waveforms, critical points,
     exact Riemann tubes, Burgers shock formation, and Fourier dispersion relations.
2. **V&V epistemology — Code Verification vs Solution Verification vs Validation vs Contracts:**
   - **Code Verification** measures exact discretization error $E(h) = \|u_h - u_{\mathrm{exact}}\|$, multi-grid
     least-squares order $\hat{p} \pm \sigma_{\hat{p}}$, asymptotic consistency $R_{\mathrm{asymp}} \to 1$, and clearance
     above $U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ (`vv_metrics.py`).
   - **Solution Verification** withholds $u_{\mathrm{exact}}$ and quantifies fine-grid shock-capturing discretization
     uncertainty via Roache's 4-grid Grid Convergence Index $\mathrm{GCI}_{21}$ ($F_s = 1.25$).
   - **Physical Validation** (comparing continuum turbulence/transport closures against experimental uncertainty
     $U_{\mathrm{exp}}$) belongs to full PDE solvers (`ADAM`), never to pure face operators ([scope matrix](./methodology)).
   - **[Software Contracts & Regression](./contracts/) (`C1`–`C7`)** enforce frozen `ADAM` bitwise parity, mirrors,
     dyadic scaling, exact rational tables, 14 336 golden values, host-vs-GPU bit parity, 72 / 72 mutation kill rate,
     and positivity bounds.

The same 45 Fortran programs in `src/tests/` (`bash scripts/run_tests.sh`, 42 in single precision) run the test suite
and, with `SETH_VV_DIR` set (`scripts/run_vv.sh`), generate every table and figure below via `docs/scripts/vv_metrics.py`
and `docs/scripts/make_doc_figures.py`. Time integration uses [SELAH](https://szaghi.github.io/SELAH/)'s `SCHEME_SSP_33`
in two-register Shu–Osher form.

## Quantitative Order & Uncertainty Dashboard

![Executive V&V ledger comparing observed minus design order and uncertainty across AMOS external oracles and internal verification families, alongside finest errors and Roache GCI against measurement floors](/verification/vv-ledger.png)

<!--@include: ./_tables/vv-ledger.md-->

<div class="seth-casts">
<figure class="seth-cast" style="--ar: 2.25">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/shu-osher-light.png" aria-label="Shu–Osher problem, density"><source src="/verification/casts/shu-osher-light.webm" type="video/webm"><source src="/verification/casts/shu-osher-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/shu-osher-dark.png" aria-label="Shu–Osher problem, density"><source src="/verification/casts/shu-osher-dark.webm" type="video/webm"><source src="/verification/casts/shu-osher-dark.mp4" type="video/mp4"></video>
<figcaption>Shu–Osher: a Mach 3 shock runs into entropy waves, 400 cells, WENO5-JS against TENO6 (splitting, characteristic variables). <a href="./shocks/shu-osher">Case S4</a>.</figcaption>
</figure>
<figure class="seth-cast" style="--ar: 2.25">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/blast-light.png" aria-label="Woodward–Colella blast waves, density"><source src="/verification/casts/blast-light.webm" type="video/webm"><source src="/verification/casts/blast-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/blast-dark.png" aria-label="Woodward–Colella blast waves, density"><source src="/verification/casts/blast-dark.webm" type="video/webm"><source src="/verification/casts/blast-dark.mp4" type="video/mp4"></video>
<figcaption>Woodward–Colella: two blast waves between walls collide, 400 cells, positivity limiter on. <a href="./shocks/blast">Case S5</a>.</figcaption>
</figure>
<figure class="seth-cast" style="--ar: 2.25">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/burgers-light.png" aria-label="Burgers equation, shock formation"><source src="/verification/casts/burgers-light.webm" type="video/webm"><source src="/verification/casts/burgers-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/burgers-dark.png" aria-label="Burgers equation, shock formation"><source src="/verification/casts/burgers-dark.webm" type="video/webm"><source src="/verification/casts/burgers-dark.mp4" type="video/mp4"></video>
<figcaption>Burgers: the shock forms from a sine and moves, against the exact solution, 80 cells. <a href="./shocks/burgers">Case S6</a>.</figcaption>
</figure>
<figure class="seth-cast" style="--ar: 2.25">
<video class="light-only" autoplay loop muted playsinline poster="/verification/casts/advection-light.png" aria-label="Composite profile advection"><source src="/verification/casts/advection-light.webm" type="video/webm"><source src="/verification/casts/advection-light.mp4" type="video/mp4"></video>
<video class="dark-only" autoplay loop muted playsinline poster="/verification/casts/advection-dark.png" aria-label="Composite profile advection"><source src="/verification/casts/advection-dark.webm" type="video/webm"><source src="/verification/casts/advection-dark.mp4" type="video/mp4"></video>
<figcaption>The Jiang–Shu composite profile over four periods, 200 cells: WENO5-JS, WENO-Z5, TENO5, TENO6. <a href="./shocks/advection">Case S7</a>.</figcaption>
</figure>
</div>

## What a user of the kernels should know

The findings that change how the kernels should be used, each documented on its page:

- The higher-order interpolations need a positivity safeguard near vacuum, and every interpolation on strong blast
  waves; on the Woodward–Colella blast so do WENO9-JS, WENO8-C and the WENO-Z (but Z3) and TENO reconstructions
  ([S3](./shocks/test123), [S5](./shocks/blast)). SETH provides one: `seth_positivity_euler`, the flux limiter of
  Hu, Adams & Shu ([Reference](/reference/limiters#positivity-limiter), [C7](./contracts/positivity)). The flux matters as much as
  the scheme: with Roe's flux splitting with entropy fix instead of global Lax–Friedrichs, WENO-Z5, TENO5-opt, TENO6,
  TENO6-opt, TENO6-NENO6 and TENO8 stay positive on the blast, TENO5 at its published cutoff still does not
  ([S5](./shocks/blast#the-flux-issue-5), [issue #5](https://github.com/szaghi/SETH/issues/5)).
- WENO-Z9 needs the exponent $p = 2$: with $p = 1$ it overshoots by 28% behind the Burgers shock and oscillates
  on the composite profile; with $p = 2$ it stays within the bounds of the other schemes, on the one-dimensional
  cases run here ([S6](./shocks/burgers); [issue #1](https://github.com/szaghi/SETH/issues/1)).
- With Lax–Friedrichs splitting, use $\alpha$ a little above $\max|f'|$. With $\alpha = \max|f'|$ exactly, the split
  flux has a second-order critical point where $|f'|$ peaks, and TENO falls to second order there
  ([S6](./shocks/burgers)).
- TENO6 is anti-dissipative in a narrow band near $\vartheta \approx 0.47\pi$ and leaves grid-scale packets behind a
  shock undamped ([F2](./spectral/adr), [S6](./shocks/burgers)).
- The centred WENO6-C and WENO8-C leave such packets too, without any anti-dissipation: their blend damps a small
  disturbance on a smooth flow at a rate that does not grow with the resolution. WENO8-C is not ENO for a jump in its
  two outer cells ([A5](./accuracy/centred-weno), [S6](./shocks/burgers)).
- The composite non-polynomial kernels (TENO5-DR, TENO5-THINC, TENO5-RBF+DR) read twelve cells, `-5..6`: a solver
  needs **6 ghost cells** and projects all twelve into the face's characteristic basis ([NP1](./nonpolynomial/flags),
  [Conventions](/guide/conventions)). TENO5's flags are rounding noise on flat data (any value in R4P, non-dyadic
  constants in R8P), on the far tails of a smooth profile and on a constant characteristic field: the detectors fire
  there, and move the state by about the round-off ($10^{-14}$ measured on the Gaussian pulse of Liang et al.'s
  Table 4 and on the Euler density wave, [NP4](./nonpolynomial/dr)). Activation counts in such regions mean nothing.
- The overrides change nothing on a gradient two cells wide or wider (bitwise TENO5's, E3). They keep the two jumps of
  an advected square wave at 4–5 cells together (DR; THINC 4–8) where TENO5 spreads them to 12–15 over ten periods
  (E2, [NP4](./nonpolynomial/dr)).
- They cost about three times TENO5 per face (DR 2.7–3.1, the complete RBF+DR scheme 2.8–3.2), THINC three and a
  half: the per-face kernels recompute the neighbours' flags, and on the GPU they slow down further where jumps are
  dense. The stored-mask pair (`seth_teno5_face_masks`, then `seth_teno5_dr_stored`, `seth_teno5_thinc_stored`,
  `seth_teno5_rbf_dr_stored`) stores each cell's flags once and pays under twice TENO5 at any density of jumps; the
  caller keeps the flag arrays and their halo, and each flag is computed in the basis of the face where it was stored,
  which changes the result on systems ([Reference](/reference/nonpolynomial#the-stored-mask-pair),
  [Performance](/guide/performance#the-non-polynomial-composites-issue-6)).
- The Gaussian-RBF kernels take $s = \alpha\Delta x$ from the caller, so their results depend on the length unit
  ([NP8](./nonpolynomial/units)); their linear scheme amplifies long waves, and the validated range is $s \le 0.12$.
  Beyond it the nonlinear scheme is far more anti-dissipative than the linear analysis predicts (22 times at
  $s = 0.15$, the $s$ of the paper's own Shu–Osher run), and the amplitude of a sine nearly triples in 100 periods at
  $s = 0.3$ ([NP6](./nonpolynomial/rbf)). Stencil targeting alone is safe: equal to linear5 on smooth data, never
  anti-dissipative, as robust as TENO5 behind the Burgers shock ([NP5](./nonpolynomial/targeting)).
- TENO5-DR halves TENO5's density error on the Sod and Lax tubes with flux splitting; on the Roe path its gain on Sod
  nearly vanishes ([NP4](./nonpolynomial/dr)). Whether a neighbour's flags are computed in the face's basis or in
  their own changes the result on systems, with neither better everywhere (experiment E1).
- In 2-D the DR and THINC overrides keep an oblique contact 2–3 cells wide against TENO5's 6, but leave ripples in
  smooth flow: behind the shock of configuration 3, 17–28 times TENO5's local extrema and up to 2.6 times its rms
  ripple, about $5\cdot10^{-4}$ in density ([NP9](./nonpolynomial/two-d)).

## External-Oracle Verification (`AMOS`)

Independent multi-physics verification against [AMOS](https://github.com/szaghi/AMOS), [SELAH](https://szaghi.github.io/SELAH/),
and [RUTH](https://github.com/szaghi/RUTH). [Pillar overview](./amos).

<div class="seth-gallery seth-catalog">

[![AM1 Clenshaw BL/MHD and AMR seam WENO6](/verification/amos-clenshaw.png)<strong>AM1 Clenshaw BL/MHD, GL4 Quadrature, AMR Seam & Dual-GPU</strong><span>all s ≥ 2 reconstructions and interpolations on Clenshaw supersonic BL and tearing MHD, GL4 O(h^8) ceiling vs Richardson GL4, 2:1 AMR seam WENO-6 orders 6/5/4, 30 720/30 720 bitwise GPU parity</span><em>AMOS · Code VV</em>](./amos-clenshaw)

[![AM2 3-D sensors, KEEP-PE and Becker shock](/verification/amos-keep3d.png)<strong>AM2 3-D Sensors, KEEP-PE, Euler Hybrid & Becker Shock (H4)</strong><span>curved sharp-IB wall-normal TENO-5 probes, 3-D SO(3) Ducros selectivity, 3-D KEEP-PE orders 2–8, 3-D Euler MMS hybrid, and 4-grid Becker shock Roache GCI</span><em>AMOS · Code & Solution VV</em>](./hybrids/amos3d)

</div>

## Internal Suite — Accuracy

The design order on smooth data, at critical points and over whole domains, for the reconstructions and the
interpolations, and inside a complete Euler solver. [Group page](./accuracy/).

<div class="seth-gallery seth-catalog">

[<strong>Order of accuracy at a point</strong><span>every scheme, both states, reconstruction and interpolation, on a generic smooth function (not exp)</span><em>physics</em>](./accuracy/order-of-accuracy)

[<strong>Critical points</strong><span>the orders the literature measures where $f' = 0$ or $f' = f'' = 0$: Henrick, Borges, Fu, Zhang</span><em>physics</em>](./accuracy/critical-points)

[![Whole-domain convergence](/verification/convergence.png)<strong>Whole-domain convergence</strong><span>$L_\infty$ over every node of Henrick's field, operator and interpolation, critical points included</span><em>physics</em>](./accuracy/convergence)

[![Euler order of accuracy](/verification/euler-order.png)<strong>Euler: order of accuracy</strong><span>a density wave through the complete 1-D Euler solver, both paths, the limiter inactive</span><em>physics</em>](./accuracy/euler-order)

[<strong>Centred WENO</strong><span>orders 4, 6, 8; as ENO as its upwind part but in WENO8-C's outer cells; ADAM's scheme with D1 fixed</span><em>physics, contract</em>](./accuracy/centred-weno)

</div>

## Shock capturing

Exact Riemann solutions, fine references, an exact Burgers solution with a moving shock, long-time advection of
discontinuous profiles, positivity. [Group page](./shocks/).

<div class="seth-gallery seth-catalog">

[![Sod shock tube](/verification/sod.png)<strong>Sod shock tube</strong><span>$L_1(\rho)$ against the exact solution, convergence to 1600 cells, the low-dissipation claims</span><em>physics</em>](./shocks/sod)

[![Lax shock tube](/verification/lax.png)<strong>Lax shock tube</strong><span>a strong contact behind a shock, against the exact solution</span><em>physics</em>](./shocks/lax)

[![123 problem](/verification/123.png)<strong>123 problem</strong><span>near vacuum: positivity with and without the limiter, every scheme and path</span><em>physics</em>](./shocks/test123)

[![Shu–Osher](/verification/shu-osher.png)<strong>Shu–Osher</strong><span>entropy waves behind a Mach 3 shock against a 16× finer reference</span><em>physics</em>](./shocks/shu-osher)

[![Woodward–Colella blast](/verification/blast.png)<strong>Woodward–Colella blast</strong><span>colliding blast waves: which schemes need the positivity limiter, and how often</span><em>physics</em>](./shocks/blast)

[![Burgers](/verification/burgers.png)<strong>Burgers equation</strong><span>exact solution before and after the shock: design order, the shock, the smooth region behind it</span><em>physics</em>](./shocks/burgers)

[![Composite advection](/verification/advection.png)<strong>Composite profile</strong><span>four periods of Gaussian, square, triangle and ellipse: dissipation and boundedness</span><em>physics</em>](./shocks/advection)

</div>

## Spectral properties

The modified wavenumber of every linear background and the approximate dispersion relation of every nonlinear
scheme. [Group page](./spectral/).

<div class="seth-gallery seth-catalog">

[![Linear spectra](/verification/spectral.png)<strong>Linear backgrounds</strong><span>no anti-dissipation, error slope $o + 1$, the resolution of Martín et al. (2006)</span><em>physics</em>](./spectral/linear-spectra)

[![ADR](/verification/adr.png)<strong>Approximate dispersion relation</strong><span>Pirozzoli's procedure on every nonlinear scheme: TENO equals its linear scheme where resolved</span><em>physics</em>](./spectral/adr)

</div>

## Hybrids

The pieces of a hybrid scheme: the sensors that choose the linear branch. [Group page](./hybrids/).

<div class="seth-gallery seth-catalog">

[<strong>Central fluxes</strong><span>KEEP-PE of order 2 to 8: kinetic energy and pressure equilibrium to round-off, ADAM's flux bitwise</span><em>physics, contract</em>](./hybrids/central)

[![Sensors](/verification/sensors.png)<strong>Sensors</strong><span>four published sensors on Li, Chen & Ren's static tests (0.64 and 2.06 reproduced), at critical points, on scaled data, in flows with shocks, and against Ducros</span><em>physics</em>](./hybrids/sensors)

[![3-D sensors & KEEP-PE](/verification/amos-keep3d.png)<strong>H4 3-D sensors & KEEP-PE (AMOS)</strong><span>curved sharp-IB TENO-5 rays, 3-D Ducros invariance and selectivity, 3-D KEEP-PE orders 2–8 and 3-D Euler MMS hybrid</span><em>physics, contract</em>](./hybrids/amos3d)

</div>

## Non-polynomial reconstructions

TENO5-THINC, TENO5-DR and the Gaussian-RBF TENO: flags, detectors, overrides, stencil targeting, the RBF fluxes and
their ablation, and a minimal 2-D harness ([issue #6](https://github.com/szaghi/SETH/issues/6)).
[Group page](./nonpolynomial/).

<div class="seth-gallery seth-catalog">

[![Flags](/verification/nonpoly-flags.png)<strong>NP1 Flags</strong><span>the 3-bit mask of TENO5's cutoff, Liang et al.'s Tables 1–3 digit for digit</span><em>property</em>](./nonpolynomial/flags)

[![Detectors](/verification/nonpoly-static.png)<strong>NP2 Detectors</strong><span>Eqs. 24, 32 and Takagi's Eq. 20 on every mask combination; the static tests (a)–(e)</span><em>property</em>](./nonpolynomial/detectors)

[![THINC](/verification/nonpoly-e2.png)<strong>NP3 THINC override</strong><span>bounded, conservative by quadrature, equal to a two-pass reference</span><em>property</em>](./nonpolynomial/thinc)

[![DR](/verification/nonpoly-contact.png)<strong>NP4 DR override</strong><span>Sod and Lax contacts, the Gaussian pulse of Table 4, the halo of 6 cells, E1–E3</span><em>property</em>](./nonpolynomial/dr)

[![Stencil targeting](/guide/conv-targeting.png)<strong>NP5 Stencil targeting</strong><span>order 5, order 4 beside a jump, the pair rows, the census of the masks</span><em>property</em>](./nonpolynomial/targeting)

[![Gaussian RBF](/verification/nonpoly-adr-rbf.png)<strong>NP6 Gaussian-RBF fluxes</strong><span>Eq. 29 on all six rows, the anti-dissipative band, the validated range of s</span><em>property</em>](./nonpolynomial/rbf)

[<strong>NP7 Ablation</strong><span>seven schemes on every 1-D case: which piece buys what</span><em>physics</em>](./nonpolynomial/ablation)

[![Length units](/verification/nonpoly-units.png)<strong>NP8 Length units</strong><span>TENO5 unit-free bit for bit, the RBF scheme not</span><em>property</em>](./nonpolynomial/units)

[![Two dimensions](/verification/nonpoly-2d-contact.png)<strong>NP9 Two dimensions</strong><span>oblique contact, Kelvin–Helmholtz, configuration 3: conservation, positivity, symmetry</span><em>physics, contract</em>](./nonpolynomial/two-d)

</div>

## Contracts

What must hold exactly, or bit for bit: equivalence with ADAM, invariances, the coefficient tables, the regression
baseline, the device, and the suite's own ability to catch defects. [Group page](./contracts/).

<div class="seth-gallery seth-catalog">

[<strong>Equivalence with ADAM</strong><span>WENO-JS bitwise equal to ADAM's former kernels on 1.4 M results; ADAM now calls SETH's</span><em>contract</em>](./contracts/adam-equivalence)

[<strong>Properties and invariances</strong><span>exactness, constants, translation, mirror, power-of-2 scaling, robustness, ENO across jumps</span><em>contract</em>](./contracts/properties)

[<strong>Coefficient tables</strong><span>derived in exact arithmetic, cross-checked against papers and ADAM, re-verified when compiled</span><em>contract</em>](./contracts/tables)

[<strong>Golden regression</strong><span>11776 values of every kernel on exact binary inputs; each version kept bitwise inside the next</span><em>contract</em>](./contracts/golden)

[<strong>Device</strong><span>every kernel in an OpenACC loop on the GPU against the host</span><em>contract</em>](./contracts/device)

[<strong>Mutation testing</strong><span>72 deliberate defects, each caught by at least one test</span><em>contract</em>](./contracts/mutation)

[<strong>Positivity limiter</strong><span>Hu, Adams & Shu's limiter as a SETH kernel: admissible, maximal, untouched where not needed</span><em>contract</em>](./contracts/positivity)

</div>

## What SETH verifies, and what ADAM verifies

SETH's harness is one-dimensional: it can verify a kernel, not a turbulent flow. The Ducros sensor, which reads the
vorticity, is inactive in one dimension, and a hybrid that looks good on Sod and Shu–Osher can still fail in
turbulence. The split:

| Verified in SETH | Verified in ADAM (FLUME, ADAM issue 119) |
|---|---|
| the kernels' coefficients, orders, properties and equivalence with ADAM's former code; host = device | the solver around them: Taylor–Green at $Re = 1600$, the channel, the boundary layer, shock/boundary-layer interaction |
| the identities and orders of the central fluxes (KEEP-PE); the sensors on analytic fields and on one-dimensional flows | the sensors and their thresholds in turbulence, against Ducros, with the flagged fraction and the flow statistics |
| the junction of a central and an upwind flux (J1) and conservation under random switching (J3), [H3](./hybrids/harness) | the calibration of a hybrid's threshold |
| the cost of each kernel and of a composite, at kernel level ([Performance](/guide/performance)) | the cost of a hybrid in the solver |

SETH claims only what its cases show: a statement about turbulence is ADAM's to make, on ADAM's flows. One finding
from reading ADAM belongs to ADAM, not to SETH: FLUME computes the WENO flux on every face and then overwrites the
smooth ones with the central flux (`overwrite_central_fluxes_dev`), a dissipation hybrid with no cost saving.
Skipping the WENO flux where the central one is used is a change of ADAM.

## Running it

The suite runs on gfortran 16.2, nvfortran 26.9 and ifx 2026.2, debug and optimised, and on the GPU; and on LFortran 0.71
(`tests-lfortran`, optimised, about 55 min against gfortran's 3; in CI on demand, by the LFortran workflow):

```bash
fobis build --mode tests-gnu && bash scripts/run_tests.sh   # the suite (the verification cases on their quick set)
scripts/run_vv.sh                                           # every scheme on the report grids: data, tables, figures
python3 scripts/mutation_test.py --mode tests-gnu           # does every planted defect make a test fail?
```

The list of all test programs, with what each asserts and the page that documents it, is on the
[unit tests](./unit-tests) page.
