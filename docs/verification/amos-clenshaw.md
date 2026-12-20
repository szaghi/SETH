# AM1 Clenshaw BL/MHD, GL4 Quadrature, AMR Seam & Dual-GPU

| ID | Pillar | Regime | Oracle | Backends | Program |
|---|---|---|---|---|---|
| AM1 | AMOS Oracles | Code Verification + GPU Contract | `AMOS` Clenshaw similarity BL ($M_\infty=2, 4$), tearing & Becker MHD, curved-IB NS | CPU (`gfortran`, `nvfortran`, `ifx`, `LFortran`, `R4P`, `fpm`); GPU (`OpenACC` LTO `nofma`, `OpenMP target`) | `seth_test_amos` |

## Case and scope

Case **AM1** (`seth_test_amos`, [issue #14](https://github.com/szaghi/SETH/issues/14)) cross-verifies every face
reconstruction (`s >= 2`), face interpolation (`_interp`), AMR 2:1 fine/coarse seam interpolant (`seth_weno6_point`,
`seth_weno6_jumps`), and device-callable hybrid kernel against non-polynomial external profiles from
[AMOS](https://github.com/szaghi/AMOS):

1. **All `s >= 2` face reconstructions & `_interp` kernels on piecewise Chebyshev Clenshaw profiles (`6` dyadic steps,
   $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$):** compressible similarity boundary layers (`AMOS_BL_M2P0_SUTH_ADI` Mach 2.0
   Sutherland adiabatic, `AMOS_BL_M4P0_POW_ISO` Mach 4.0 power-law isothermal) and resistive guide-field MHD tearing
   (`AMOS_MHD_TEARING_S100_GUIDE`) under 2-subcell Richardson-extrapolated 4-point Gauss–Legendre cell averages
   ($O(h^{10})$), plus exact agreement between 3-D `amos_ode_mhd_cell_avg` / `amos_ode_bl_cell_avg` and 1-D GL4.
2. **Single-cell 4-point Gauss–Legendre $O(h^8)$ ceiling vs 2-subcell Richardson GL4:** on an exact degree-8 Chebyshev
   polynomial $T_8$ ($f^{(9)} \equiv 0$), `seth_linear9`'s spatial truncation vanishes identically so single-cell GL4
   (`amos_clenshaw_cell_avg_1d`) exposes the non-cancelling $c_8 h^8 f^{(8)}$ quadrature remainder at exact rate
   $\hat{p} = 8.00$, whereas 2-subcell Richardson GL4 cancels $c_8 h^8$ to machine round-off ($\le 64\,\varepsilon$).
3. **AMR 2:1 fine/coarse seam `seth_weno6_point` & `seth_weno6_jumps`:** design orders $6, 5, 4$ across all 18 off-node
   quarter/midpoint targets $t_4 \in \{3\dots 25\}\setminus 4\mathbb{Z}$ on `AMOS_BL_M4P0_POW_ISO` with zero false jump
   flags, and exact single-interval flagging plus non-oscillatory boundedness across an under-resolved Mach-2.5 Becker
   MHD shock (`AMOS_MHD_BECKER_MF2P5_POW`).
4. **Fused `AMOS + SETH + RUTH` dual-GPU parity ($N = 2048$):** purely algebraic Clenshaw + SETH loop (`30 720 / 30 720`
   bitwise identical, `0` differing bits under `tests-nvf-oac-lto --varset nofma`) and transcendental 3-D curved-IB +
   Ducros + `ruth_euler_llf` + `seth_positivity_euler` loop across OpenACC (`R8P`, `R4P`) and mandatory OpenMP GPU
   target offload (`OMP_TARGET_OFFLOAD=MANDATORY`, `on_device = T`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Clenshaw profiles | `AMOS_BL_M2P0_SUTH_ADI` & `AMOS_BL_M4P0_POW_ISO` ($y_f = 0.62$, $h_0 = 0.05$, 6 dyadic steps); `AMOS_MHD_TEARING_S100_GUIDE` ($x_f = 1.66$, $h_0 = 0.22$, 6 dyadic steps); $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$ | [`seth_test_amos.F90`](https://github.com/szaghi/SETH/blob/main/src/tests/seth_test_amos.F90) |
| GL4 vs Richardson | $T_8$ (`amos_clenshaw_eval_unit`, `amos_clenshaw_cell_avg_1d`) at $s = 0.23$, $h \in \{0.10, 0.05, 0.025\}$; Richardson extrapolation $(256 A_{h/2} - A_h)/255$ | `check_amos_orders` |
| AMR seam WENO-6 | `seth_weno6_point`, `seth_weno6_jumps` across 26 rays $y_0 \in [0.52, 0.72]$ on `AMOS_BL_M4P0_POW_ISO` ($h \in [0.005, 0.04]$) and coarse Becker shock ($h = 1.6$, intervals $1\dots 5$) | `check_amos_weno6_seam` |
| Dual-GPU loops | `fused_alg_seth` (`15` outputs $\times$ `2048` threads = `30 720` values, procedure-local `amos_default_params()`) and `fused_trn_seth` (`13` outputs $\times$ `2048` threads) | `seth_test_amos` |

## Program

```bash
./exe/seth_test_amos
SETH_VV_DIR=$PWD/exe/vv-data ./exe/seth_test_amos
bash scripts/run_vv.sh --only seth_test_amos
```

## Quantitative Measurements & Uncertainties

![AMOS Clenshaw boundary-layer and tearing MHD convergence with single-cell GL4 O(h^8) ceiling versus 2-subcell Richardson GL4, and AMR 2:1 seam seth_weno6_point orders 6, 5, 4](/verification/amos-clenshaw.png)

<!--@include: ./_tables/amos-clenshaw.md-->

## Findings

- **Every $s \ge 2$ face reconstruction and interpolation recovers its formal order on non-polynomial Chebyshev ODE
  profiles down to the stated $U_{\mathrm{ref}} = 2.0\cdot 10^{-14}$ Clenshaw floor.** Across Mach-2.0 Sutherland BL,
  Mach-4.0 power-law BL, and $S = 100$ tearing sheets, `WENO-Z5`, `TENO5`, `TENO6`, `WENO-Z7`, and `WENO6-C` sit within
  $\pm 0.05$ of design order with $R_{\mathrm{asymp}} \in [0.95, 1.03]$ (`TENO8` is Fu, Hu & Adams's 8-point
  spectrally optimized 6th-order background, $\hat{p} = 6.00 \pm 0.00$).
- **Partition-of-unity cell-average reconstructions expose single-cell 4-point Gauss–Legendre's $O(h^8)$ remainder on
  9th-order polynomials.** On $T_8$, `seth_linear9` + single-cell GL4 converges at $\hat{p} = 8.00$, whereas 2-subcell
  Richardson GL4 cancels $c_8 = (4!)^4/(9\,(8!)^3) \approx 5.62\cdot 10^{-10}$ to $4.4\cdot 10^{-16}$; on physical BL
  profiles where $f^{(9)} \ne 0$, $c_8$ is $1.4\cdot 10^6\times$ smaller than WENO-9's $1/1260$ truncation constant so
  single-cell GL4 also sustains 9th-order convergence.
- **AMR 2:1 seam `seth_weno6_point` achieves exact $\hat{p} = 5.98 \pm 0.01$ (`t4 = 14`), $5.02 \pm 0.00$ (`t4 = 11`),
  and $4.11 \pm 0.02$ (`t4 = 7`) on supersonic boundary layers**, while `seth_weno6_jumps` isolates coarse Becker MHD
  shocks to the single straddling interval with zero overshoot.
- **Fused `AMOS + SETH` algebraic kernels agree bit-for-bit (`30 720 / 30 720`, `0` differing bits) between host and GPU
  under `tests-nvf-oac-lto --varset nofma`**, including device-side default-initialized `type(amos_params_t)` structs.
