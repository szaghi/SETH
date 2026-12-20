### Oracle provenance & reference uncertainty budget ($U_{\mathrm{ref}}$)

| AMOS oracle | Physics & representation | Reference floor $U_{\mathrm{ref}}$ | SETH case |
|---|---|---|---|
| `amos_ode_bl_state`, `amos_ode_bl_similarity` | Multi-panel Chebyshev Clenshaw compressible similarity BL ($M_\infty = 0.5, 2.0, 4.0$, Sutherland & power-law) | $2.0\cdot10^{-14}$ (Chebyshev ODE) | [AM1](./amos-clenshaw), [AM2](./hybrids/amos3d) |
| `amos_ode_mhd_state`, `amos_ode_mhd_primitive` | Multi-panel Chebyshev Clenshaw visco-resistive Becker MHD shocks ($M_f = 2.0, 2.2, 2.5$) & $S=100$ guide-field tearing | $2.0\cdot10^{-14}$ (Chebyshev ODE) | [AM1](./amos-clenshaw), [AM2](./hybrids/amos3d) |
| `amos_clenshaw_eval_unit`, `amos_clenshaw_cell_avg_1d` | Exact unit-panel Chebyshev polynomial $T_8$ & 4-pt Gauss–Legendre / 2-subcell Richardson quadrature | $2.2\cdot10^{-16}$ (`R8P`) | [AM1](./amos-clenshaw) |
| `amos_levelset_sphere`, `amos_levelset_ellipsoid`, `amos_mms_ns_ib` | 3-D curved sharp-IB compressible Navier–Stokes MMS (38-digit SymPy literals + exact 3-D Jacobians) | $2.2\cdot10^{-16}$ (`R8P`) | [AM1](./amos-clenshaw), [AM2](./hybrids/amos3d) |
| `amos_mms_ns_periodic_state`, `amos_mms_ns_periodic_source` | 3-D inviscid compressible Euler periodic MMS (`SELAH` stage-time forcing + `RUTH` 3-D HLLC) | $2.2\cdot10^{-16}$ (`R8P`) | [AM2](./hybrids/amos3d) |

### Fused `AMOS + SETH + RUTH` dual-GPU parity (`seth_test_amos`, $N = 2048$)

| Build mode | Execution path | Algebraic Clenshaw+SETH bitwise | Worst algebraic rel. diff | Worst 3-D IB/Ducros diff | Worst Euler positivity flux diff | Verdict |
|---|---|---|---|---|---|---|
| `tests-nvf-oac-lto --varset nofma` (`R8P`) | OpenACC device LTO (no FMA) | 30 720 / 30 720 (`0` bits) | $0$ | $4.4\cdot10^{-16}$ | $1.3\cdot10^{-15}$ | PASS |
| `tests-nvf-oac` (`R8P`, default FMA) | OpenACC device | 28 074 / 30 720 | $1.6\cdot10^{-14}$ | $4.3\cdot10^{-16}$ | $1.3\cdot10^{-15}$ | PASS |
| `tests-nvf-omp` (`OMP_TARGET_OFFLOAD=MANDATORY`) | OpenMP GPU target (`on_device = T`) | tested (`N=2048`) | $\le 1.6\cdot10^{-14}$ | $\le 5.0\cdot10^{-16}$ | $\le 1.5\cdot10^{-15}$ | PASS |
| `tests-nvf-oac-r4` (`R4P`) | OpenACC single precision | tested (`N=2048`) | $\le \text{TOL}_{\text{R4P}}$ | $\le \text{TOL}_{\text{R4P}}$ | $\le \text{TOL}_{\text{R4P}}$ | PASS |
