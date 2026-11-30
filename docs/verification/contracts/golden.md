# Golden regression

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C4 | Contracts | C | CPU (gfortran, nvfortran, ifx; debug and optimised) | no | `seth_test_golden` |

## Case and scope

The verification cases assert orders, properties and bounds. A change of a few ulp, or an error that grows inside its
bound, passes them. The golden test pins the values themselves.

## Setup

| Item | Value |
|---|---|
| Kernels | every scheme of the registry (WENO-Z also with $p = 2$), both states, and the weights ratios of WENO-JS |
| Stencils | 64, exact in binary (no libm, no random-number generator): 16 smooth cubics with dyadic coefficients, 20 jumps (every cell boundary, two shapes), 12 scaled ($2^{-498} … 2^{96}$), 16 rough from an integer LCG |
| File | `src/tests/golden/seth_golden_v11.txt`, 3584 lines of four values (R8P; `seth_golden_r4_v6.txt` in R4P), written once by a gfortran build (its compiler and options in the header) |
| Tolerance | states: $10^{-13}$ of the stencil's magnitude; weights ratios: $10^{-9}$ (they read the weights themselves, which move by about $w\,\delta IS/(\varepsilon + IS)$ when the indicators round differently) |
| Rule | a golden file is never edited; a deliberate change of results gets a new file and the test's default path |

## Results

Measured on 2026-11-15 (the final gate of the night):

| Build | Bitwise equal | Worst state difference (of the data) | Worst weights-ratio difference |
|---|---|---|---|
| gfortran debug (the writer), gfortran optimised | 8192 / 8192 | 0 | 0 |
| ifx debug | 8192 / 8192 | 0 | 0 |
| ifx optimised | 7359 / 8192 | $4.4\cdot10^{-16}$ | $2.2\cdot10^{-16}$ |
| nvfortran debug / optimised | 6862 / 6853 of 8192 | $1.1\cdot10^{-15}$ | $3.5\cdot10^{-10}$ |

## Findings

- v2 (2026-11-15) adds the six WENO-Z and TENO interpolations. Its lines for the schemes of v1 are identical to v1's,
  character for character, checked when v2 was written with the same build; v1 is kept. v3 to v6 add TENO5-opt,
  TENO5-AZ, TENO8, TENO5-A and TENO8-A the same way.
- v7 (2026-11-16) adds the centred WENO4/6/8-C, written by the optimised gfortran build: v6's 2368 lines, written by
  the debug build, are its first lines character for character, so the two builds agree bitwise on every older
  value. R4P: `seth_golden_r4_v2.txt` adds them to `seth_golden_r4_v1.txt` the same way.
- v8 (2026-11-17) adds TENO5-DR and TENO5-THINC, the composites of issue #6 read on the wide stencils `-5:6`; v9
  (2026-11-17) adds TENO5-ST, TENO5-RBF, TENO5-ST+DR and TENO5-RBF+DR, the RBF kernels with `rbf_dx` = 0.01
  ($s = 0.03$). v7's lines are v8's first lines and v8's 2691 lines are v9's first lines, character for character;
  R4P: `seth_golden_r4_v3.txt` and `seth_golden_r4_v4.txt` the same way.
- v10 (2026-11-29) adds the mirror-symmetric `_sym` WENO-JS kernels of [issue #8](https://github.com/szaghi/SETH/issues/8)
  (640 lines); v9's 2944 lines are its first lines, character for character; R4P: `seth_golden_r4_v5.txt` after
  `seth_golden_r4_v4.txt` the same way. The plain kernels' lines are unchanged.
- v11 (2026-11-30): every WENO-JS kernel evaluates its smoothness indicators as sums of squares
  ([issue #11](https://github.com/szaghi/SETH/issues/11)), a results change of every WENO-JS line and of the centred
  WENO-C (whose upwind part is WENO-JS); every other line is v10's, character for character. Against v10 (gfortran
  -O3): states within $4.6\cdot10^{-15}$ of their magnitude, weights ratios within $2.5\cdot10^{-9}$, WENO-1
  unchanged. R4P: `seth_golden_r4_v6.txt`, states within $4.4\cdot10^{-6}$ relative of `seth_golden_r4_v5.txt`, and
  ratios up to 1 apart where the expanded indicators' single-precision round-off had reached the weights.
- The inputs are exact in binary: an earlier version built them with libm and differed between gfortran -O0 and -O3
  before any kernel ran.
