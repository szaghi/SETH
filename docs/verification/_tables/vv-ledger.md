### External-Oracle Verification — `AMOS` (`AM1`, `AM2` / `H4`)

| ID | Case / Family | Regime | Norm | Grids | Design $p$ | Observed $\hat{p}$ & uncertainty | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ or $\mathrm{GCI}_{21}$ | Floor ($U_{\mathrm{ref}} + U_{\mathrm{ro}}$) | Status |
|---|---|---|---|---|---|---|---|---|---|---|
| AM1.1 | [Clenshaw supersonic BL ($M=2, 4$)](./amos-clenshaw) | Code VV (`R8P`, Clenshaw) | $\lvert e\rvert$ | 6 steps ($r=2$) | 3–9 | $\Delta\hat{p} = +0.02 \pm 0.01$ | $0.919$–$1.170$ | 1.778e-11 | 5.576e-13 | ALL PASS |
| AM1.2 | [Clenshaw $S=100$ tearing MHD sheet](./amos-clenshaw) | Code VV (`R8P`, Clenshaw) | $\lvert e\rvert$ | 6 steps ($r=2$) | 3–9 | $\Delta\hat{p} = +0.05 \pm 0.02$ | $0.819$–$1.130$ | 3.486e-12 | 2.420e-13 | ALL PASS |
| AM1.3 | [AMR 2:1 seam `seth_weno6_point`](./amos-clenshaw) | Code VV (`R8P`, Clenshaw) | $L_\infty$ | 4 grids ($r=2$) | 4, 5, 6 | $\Delta\hat{p} = +0.02 \pm 0.01$ | $0.994$–$1.035$ | 1.195e-10 | 2.420e-13 | 18 / 18 PASS |
| AM2.1 | [3-D KEEP-PE spatial divergence (5 ops)](./hybrids/amos3d) | Code VV (`R8P` + `SELAH`/`RUTH`) | $L_\infty$ | $8^3$–$64^3$ ($r=2$) | 2, 4, 6, 8 | $\Delta\hat{p} = -0.10 \pm 0.04$ | $0.803$–$0.991$ | 1.309e-07 | 4.550e-13 | 5 / 5 PASS |
| AM2.2 | [3-D Euler MMS KEEP-PE6 + TENO5 hybrid](./hybrids/amos3d) | Code VV (`R8P` + `SELAH`/`RUTH`) | $L_\infty$ | $12^3$–$48^3$ ($r=2$) | 6 | $\Delta\hat{p} = -0.14 \pm 0.08$ | $0.895$–$0.895$ | 2.936e-09 | 6.823e-13 | 3 / 3 PASS (0 bits) |
| AM2.3 | [3-D periodic upwind advection (4 schemes)](./hybrids/amos3d) | Code VV (`R8P` + `SELAH`/`RUTH`) | $L_\infty$ | $12^3$–$48^3$ ($r=2$) | 5, 6 | $\Delta\hat{p} = +0.01 \pm 0.05$ | $0.852$–$1.108$ | 1.158e-08 | 6.823e-13 | 4 / 4 PASS |
| AM2.4 | [Mach-2.5 Becker MHD shock (`seth_teno6`)](./hybrids/amos3d) | Solution VV (Roache GCI) | $L_1$ | 40, 80, 160, 320 ($r=2$) | ~1 (shock) | $\hat{p}_{\mathrm{sol}} = $ $0.76 \pm 0.02$ | $0.983$ | $\mathrm{GCI}_{21} = $ 0.008992 | 1.621e-13 | PASS (4.32x cov) |

### Internal Code & Solution Verification (`A1`–`A5`, `S1`–`S7`, `F1`–`F2`, `H1`–`H3`, `NP1`–`NP9`)

| ID | Case / Family | Regime | Norm | Grids | Design $p$ | Observed $\hat{p}$ & uncertainty | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ or $\mathrm{GCI}_{21}$ | Floor ($U_{\mathrm{ref}} + U_{\mathrm{ro}}$) | Status |
|---|---|---|---|---|---|---|---|---|---|---|
| A3 | [Whole-domain Henrick convergence (WENO-Z/TENO)](./accuracy/convergence) | Code VV (`R8P`, critical pts) | $L_\infty$ | $N = 20$–$640$ ($r=2$) | 5–9 | $\Delta\hat{p} = -0.02 \pm 0.03$ | $0.794$–$1.056$ | 1.002e-10 | 3.200e-11 | ALL PASS |
| A4 | [1-D Euler density-wave solver (both paths)](./accuracy/euler-order) | Code VV (`R8P` + `SELAH`/`RUTH`) | $L_1$ | $N = 20$–$320$ ($r=2$) | 5–9 | $\Delta\hat{p} = +0.00 \pm 0.00$ | $0.991$–$1.008$ | 6.458e-11 | 1.000e-11 | ALL PASS |
| S1 | [Sod shock tube (`teno6_interp` + HLLC)](./shocks/sod) | Solution VV (Roache GCI) | $L_1(\rho)$ | 200, 400, 800, 1600 ($r=2$) | ~1 (contact+shock) | $\hat{p}_{\mathrm{sol}} = $ $0.92 \pm 0.05$ | $1.050$ | $\mathrm{GCI}_{21} = $ 4.898e-04 | 2.274e-11 | PASS (1.43x cov) |

### Software Contracts & Regression Summary (`C1`–`C7`)

| ID | Contract / Regression gate | Program / Script | Criterion | Measured result |
|---|---|---|---|---|
| [C1](./contracts/adam-equivalence) | Frozen ADAM bitwise equivalence | `seth_adam_reference`, `seth_test_central_adam`, `seth_test_weno6_point_adam` | Bitwise match across WENO-JS, seam WENO-6, KEEP-PE6, Ducros | 3.1 M+ states, 0 differing bits |
| [C2](./contracts/properties) | Exactness, mirror, scaling & ENO | `seth_test_properties`, `seth_test_mirror` | Bitwise mirror & dyadic scaling; ENO across jumps; $v + C$ invariance | 0 failures across all builds |
| [C3](./contracts/tables) | Exact rational coefficient tables | `scripts/gen_*.py --check`, `seth_test_tables` | Exact rational derivation cross-checked against literature & compiled rows | 0 findings |
| [C4](./contracts/golden) | Pinned golden regression baselines | `seth_test_golden` | Bitwise/ULP match on deterministic binary stencils (`R8P` & `R4P`) | 14 336 pinned values, 0 failures |
| [C5](./contracts/device) | Host vs GPU bit/ULP parity (OpenACC & OpenMP) | `seth_test_device`, `seth_test_amos` | Bitwise under `--varset nofma`; $\le \text{TOL}$ under FMA | 30 720 / 30 720 bitwise (`nofma`) |
| [C6](./contracts/mutation) | Mutation-testing defect detection | `scripts/mutation_test.py` | 100 % planted-defect kill rate | 72 / 72 mutants killed |
| [C7](./contracts/positivity) | Hu–Adams–Shu Euler positivity limiter | `seth_test_positivity` | Admissible $\rho, p \ge 10^{-13}$, maximal $\theta$, inactive on smooth states | 0 failures (CPU & GPU) |
