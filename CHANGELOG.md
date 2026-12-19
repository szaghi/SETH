# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [0.3.1] — 2026-12-19
### Fixed
- **install**: The interface-2 installer, which installs the bundled release tarball


## [0.3.0] — 2026-12-19
### Added
- **nonpoly**: Generator of the non-polynomial constants, every one checked against the printed formula

- **nonpoly**: TENO5-DR and TENO5-THINC, self-contained per face, with their flags, detectors and overrides

- **nonpoly**: Stencil targeting, Gaussian-RBF TENO5 and Liang & Fu's complete scheme, with their verification

- **nonpoly**: The stored-mask variant as a kernel pair, beside the self-contained default

- **weno6**: ADAM's seam WENO-6 transfer as seth_weno6_point, bitwise with ADAM (#7 E2)

- **weno-js**: The _sym kernels, mirror-symmetric bit for bit (#8 1.2, 1.3)

- **descaling**: Mirror-invariant descalers for the _sym kernels (#8 1.4)

- **weno-js**: The indicators' LDL^T tables, generated and checked (#11)

- **weno-js**: The mirror-symmetric order as the default, _sym names deprecated aliases (#8) ⚠ BREAKING CHANGE

- **sensors**: Fu's detector on five samples along a line, seth_sensor_teno_5


### Changed
- **tests**: The report utilities in their own module, seth_vv_report


### Documentation
- **nonpoly**: Primary reads of Takagi 2022, Liang 2022 and Liang & Fu 2024 for the non-polynomial TENO schemes

- **api**: Design of the composite non-polynomial kernels, flags, detectors and overrides on a -5:6 footprint

- **verification**: The non-polynomial group, its eight planned cases, and the -5:6 footprint figure

- **landing**: README and the home page present SETH on its own, without ADAM

- **nonpoly**: The 2-D fields at N = 400: the overrides keep the contact sharp and leave ripples in smooth flow

- **notes**: The progress lines of step 4.3, the 2-D harness and its fields

- **examples**: Compiled documentation examples, and a Quick start that runs

- **api**: The generated API in the site, with the sources' comments, public modules only

- **reference**: A reference for every public name, with the feature map, in place of the API page

- **tutorial**: Chapters 1 to 4, from one face to a finite-volume solver, as programs that run

- **tutorial**: Chapters 5 to 8, TENO's cutoff, Burgers, the Euler equations, positivity

- **tutorial**: Chapters 9 to 11, a hybrid, non-polynomial TENO, the GPU

- **cookbook**: Seven recipes, five of them programs that run

- **site**: One sidebar in reading order, an About page that is current, the tooling named, the counts fixed

- **nonpoly**: Figures, animations and pages for every gate of issue #6, the ablation extended, the counts fixed

- **notes**: The completion table of m5-progress names its commits

- **nonpoly**: The stored-mask pair documented, the owner's decisions D9-D14 written into the pages

- **notes**: The step 2.6 table of m5-progress names its commits

- **nonpoly**: The owner accepts the stored-mask pair's nvfortran cost as recorded

- **verification**: The cases' time integrator is SELAH's

- **examples**: The tutorial's time step from SELAH, chapters 6 to 10 and the cookbook

- **examples**: The GPU chapter's time step is SELAH's, on device memory

- ADAM calls SETH, the ADAM copies in tests and bench are frozen history (#7 E3)

- **schemes**: What ADAM needs to use the non-polynomial TENO kernels (#6 4.2)

- **tutorial**: A figure or an animation in every chapter (#10 3.2)

- **cookbook**: A figure in every recipe (#10 3.3)

- **theme**: Foresight's page blocks in SETH's identity (#10 0.1)

- **infographics**: What SETH is, in six drawings (#10 0.2)

- **license**: The License page (#10 1.3)

- **about**: The About page after foresight's, the infographics placed (#10 1.1)

- **install**: Requirements, one-line install, the build modes (#10 1.2)

- **gallery**: Every figure and animation, by category (#10 1.4)

- **home**: A gallery and the infographic on the landing page (#10 2.1)

- **verification**: The sensors on three-dimensional turbulence, from ADAM (#4)

- **tutorial**: Chapter 7's exact solution from RUTH

- **og**: Add the Open Graph card and meta tags of the documentation site

- Name scripts/og_card.py on the tooling pages

- **fonts**: The family's fonts, IBM Plex Sans and IBM Plex Mono, self-hosted

- **og**: The Open Graph card in the family's fonts

- **landing**: The family's common landing elements

- **ci**: The LFortran mode and the non-blocking evaluation script

- **install**: The LFortran test mode's flags and run time

- Stale claims corrected, the A30 benchmark, LFortran as a supported compiler


### Fixed
- **weno6**: No table in device code, SETH builds with OpenMP offload (#9 D1)

- **infographics**: I5's "not a target" cells visible in both palettes

- **weno-js**: The smoothness indicators as sums of squares, no cancellation on large data (#11)

- **tests**: The _sym order check's tolerance per kind (#11)

- **docs**: The LDL^T tables' header reads as text in the API page (#11)

- **positivity**: The pressure root decides theta, not the sign at the density bound


### Performance
- **nonpoly**: Early exit on the downwind masks; E1, the cost of the composites and the stored-mask variant

- **nonpoly**: The cost of stencil targeting, the Gaussian-RBF kernel and Liang & Fu's complete scheme

- **nonpoly**: A constant loop extent in side_level; seth_nonpoly in the device-kernel audit

- **bench**: The non-polynomial pieces timed alone, the cost against the density of jumps, series 42

- **bench**: The stored-mask variants through the library pair, series 43, the device audit of the pair

- **bench**: SETH's benchmark on an A30, every WENO-JS width and the _wr and _interp_wr kernels (#7 E0)

- **weno-js**: The _sym kernels at the plain kernels' cost (#8 follow-up)

- **weno-js**: WENO-1 reads its own tables; the cost of #11 and #8 measured (#11)


## [0.2.0] — 2026-11-17
### Added
- **positivity**: Positivity-preserving flux limiter for the Euler equations

- **license**: Offer SETH under GPL-3.0, BSD-2, BSD-3 or MIT

- **teno**: TENO5-opt, its weights derived from Fu et al.'s optimisation

- **teno**: TENO5-AZ, the adaptive cutoff that vanishes on smooth data

- **teno**: TENO8, eight points on Liang & Fu's sixth-order background

- **teno**: TENO5-A and TENO8-A, the cutoff from a discontinuity sensor

- **descaling**: The affine-invariant descaler of Wang & Don

- **mp**: The monotonicity-preserving bound of Suresh & Huynh

- **linear**: The linear backgrounds as kernels, the smooth branch of a hybrid

- **sensors**: Four published smoothness sensors, checked on Li, Chen & Ren's tests

- **kep**: KEEP-PE central fluxes and the Ducros sensors, the hybrid's other half

- **kinds**: The single-precision literal set, and a lint for kind-sensitive literals

- **weno-c**: The centred WENO of orders 4, 6 and 8, ADAM's with its defect D1 fixed

- **sensors**: Fu's TENO detector with its regulariser explicit, and Fu's two values exported


### Changed
- **kinds**: The kernels compute in PENF's R_P, the build chooses the kind


### Documentation
- **positivity**: The positivity limiter in the API and the verification

- **mutation**: 25 of 25 mutants killed with the positivity limiter mutants

- **home**: Landing page with the README sections; fobis dependency

- **style**: New identity, Ōgi mark in the Neon Moegi palette

- **performance**: Device-kernel rules, measured; the limiter's limits

- **mutation**: Record of the run after the limiter rewrite

- **conventions**: Figures and an animation of the stencil convention

- **schemes**: The background of reconstruction, interpolation, hybrids

- **performance**: Figures of the benchmarks, drawn from their outputs

- **verification**: One verification page, reached from the guide too

- **figures**: The Neon Moegi palette in every figure and animation script

- **figures**: Re-render the figures and animations in the Neon Moegi palette

- **verification**: WENO-Z9 runs at p = 2, pages and tables redrawn

- **schemes**: The WENO-Z exponent per order, measured

- **blast**: What the published runs used, and what the TENO cutoff does

- **verification**: Tables, figures and animations regenerated with the new schemes

- **performance**: The cost of every kernel added after v0.1.0, GPU and CPU

- **notes**: What the TENO papers' Roe flux with entropy fix is, from the sources

- **blast**: The flux explains most of the published positivity, not all

- **sensors**: The sensor study, critical points to Ducros, and what each sensor does to a hybrid

- **sensors**: Recommend a sensor per background (decision D2)

- **api**: The single-precision build, its weights and its limits

- **tests**: The test suite per kind, and its R4P build

- **kinds**: What the single-precision build verifies, and what it changes

- **kinds**: The precision page, what single precision changes, where it stops, what it buys

- **weno-c**: The centred WENO in the guide and the verification catalog, A5, and what the flows show

- **verification**: What SETH verifies, and what ADAM verifies

- **notes**: Why the centred WENO pollutes Burgers' smooth region after the shock, phi traced

- **weno-c**: The cause of the centred WENO's packet behind the Burgers shock

- **notes**: The centred WENO's Burgers packet accepted as documented

- **weno-c**: WENO8-C kept as ported, for smooth data or with the positivity limiter

- **perf**: WENO4-C's budget miss accepted, the budget kept as frozen

- **sources**: Balsara & Shu, Huang, Liang & Fu and Fu's review read and checked; TENO-A's original dated 2019

- **sources**: The originals of TENO-A, the TENO detector, KEEP-PE and the Ducros sensor read; Fu's multi-D eps

- **teno**: SETH's TENO5-A is TENO-A in Tang's sense, not Fu, Hu & Adams's original scheme


### Fixed
- **docs**: Run the dev server with the es2022 target

- **docs**: Maths with absolute values broke the tables that held it

- **tests**: The device case of the MP bound, and the Ai tolerance under FMA

- **kernels**: Single-precision weights that do not overflow

- **tests**: A fixed inflow for Shu-Osher's hybrids, whose central branch drifted the transmissive inflow


### Performance
- **positivity**: No automatic arrays in the limiter (333x on the GPU)

- **bench**: SETH's kernels timed in R4P against R8P, on the RTX 4070 and one CPU core

- **weno-c**: Mutants and benchmark of the centred WENO, two cost budgets missed

- **weno-c**: One division per state in the centred WENO's blend (R8P)

- **weno-c**: The one-division blend measured, WENO6-C within its budget, WENO4-C still over


## [0.1.0] — 2026-11-15
### Added
- **weno-js**: WENO-1/3/5/7/9 reconstruction and interpolation kernels

- **tables**: WENO-Z and TENO scheme descriptors derived in exact arithmetic

- **wenoz**: WENO-Z3/5/7 reconstruction kernels

- **teno**: TENO5, TENO6 and TENO6-opt reconstruction kernels

- **bench**: OpenACC benchmark of SETH's WENO kernels against ADAM's

- **tables**: Interpolation descriptors for WENO-Z and TENO

- **kernels**: WENO-Z and TENO interpolation kernels


### Documentation
- **notes**: Audit of ADAM's WENO machinery and the SETH kernel API design

- **notes**: Sources of the WENO-Z and TENO formulas for M2

- **m2**: Document the WENO-Z and TENO kernels, add their fpm tests

- **notes**: M3 phase A benchmark results, SETH faster than ADAM on GPU

- **guide**: Conventions, schemes, API, verification, performance, sources

- **verification**: Regression, device, convergence, mutation testing

- **harness**: Figures and animations with the ADAM/FLUME figure harness

- **verification**: A verification section structured like FLUME's

- **verification**: Final gate evidence of the night

- **style**: Adopt the ADAM sumi identity; link the open issues


### Fixed
- **teno**: TENO6-opt is Fu et al.'s scheme; add WENO-Z9 and sourced C_T

- **z-teno**: Indicators as sums of squares, no NaN on constant data


## [0.0.1] — 2026-11-14
### Added
- Scaffold SETH, the WENO/TENO reconstruction library for HPC



