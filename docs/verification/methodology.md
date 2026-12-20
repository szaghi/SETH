# Methodology, Uncertainty & V&V Scope

SETH's assessment suite separates four distinct epistemological activities (Roache 1998; ASME V&V 20-2009; Oberkampf &
Roy 2010) and two distinct oracle provenances (**external [AMOS](https://github.com/szaghi/AMOS) truth** versus
**internal standalone tests**). No number in the V&V tables or figures is typed by hand: every entry is computed from
the report outputs of `scripts/run_vv.sh` by `docs/scripts/vv_metrics.py` and `docs/scripts/make_doc_figures.py`.

![Executive V&V ledger comparing observed minus design order and uncertainty across AMOS external oracles and internal verification families, alongside finest errors and Roache GCI against measurement floors](/verification/vv-ledger.png)

## Verification vs Validation scope matrix

| Activity | Question answered | Quantitative observable | Owned by SETH? |
|---|---|---|---|
| **Code Verification** | Does the compiled reconstruction, interpolation, central flux, or hybrid operator approximate the continuum operator at its formal asymptotic order $p$? | Exact discretization error $E(h) = \|u_h - u_{\mathrm{exact}}\|$, observed order $\hat{p} \pm \sigma_{\hat{p}}$, asymptotic ratio $R_{\mathrm{asymp}} \to 1$, clearance above $U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ | **Yes** — [AMOS Oracles](./amos) (`AM1`, `AM2` / `H4`) and Internal Suite (`A1`–`A5`, `F1`–`F2`, `H1`–`H3`, `NP1`–`NP9`) |
| **Solution Verification** | On a shock-capturing PDE evolution where $u_{\mathrm{exact}}$ is unknown (or withheld), what is the numerical discretization uncertainty of $u_h$ on the finest grid? | 4-grid self-convergence differences $\Delta_{43}, \Delta_{32}, \Delta_{21}$, self-observed order $\hat{p}_{\mathrm{sol}} \pm \sigma_{\hat{p}}$, Roache's Grid Convergence Index $\mathrm{GCI}_{21}$, non-tautological $R_{\mathrm{asymp}}$ | **Yes** — Mach-2.5 Becker MHD shock capture ([AM2](./hybrids/amos3d)) and Sod shock tube ([S1](./shocks/sod)) |
| **Physical Validation** | Does the continuum mathematical model (governing PDEs, turbulence/transport closures, boundary conditions) adequately represent physical reality? | Comparison of full-solver predictions + numerical uncertainty $U_{\mathrm{num}}$ against experimental uncertainty $U_{\mathrm{exp}}$ or independent DNS | **No (owned by full PDE solvers such as ADAM)** — SETH provides pure face reconstructions, interpolations, sensors, KEEP-PE fluxes, and positivity limiters, not turbulence models or physical boundary closures |
| **Software Contracts & Regression** | Do exact rational tables, mirrors, dyadic scalings, frozen ADAM parity, GPU kernels, and pinned baselines hold bit-for-bit or within strict ULP bounds? | Bitwise equality (`0` differing bits), ULP tolerances, ENO jump bounds, golden-value diffs, 100 % mutation kill rate | **Yes** — [Contracts](./contracts/) (`C1`–`C7`) |

> [!IMPORTANT]
> Comparing a WENO/TENO solver against Toro's exact Riemann wave, Burgers's exact implicit characteristic wave, a
> visco-resistive Becker MHD shock ODE, or a compressible similarity boundary layer is **Code / Solution Verification**,
> not **Validation**: both sides solve a mathematical PDE/ODE model with zero experimental uncertainty $U_{\mathrm{exp}}$.
> Turbulent channel, Taylor–Green, and shock/boundary-layer physical validation belongs at the `ADAM` solver layer.

## Dual-regime quantitative formulas (`vv_metrics.py`)

### 1. Code Verification (known reference truth $u_{\mathrm{exact}}$)

Given resolved grid spacings $h_1 > h_2 > \dots > h_m$ ($m \ge 3$) where the exact error $E_k = \|u_{h_k} - u_{\mathrm{exact}}\|$
exceeds the total measurement floor $U_{\mathrm{floor}}(h_k) = U_{\mathrm{ref}} + U_{\mathrm{ro}}(h_k)$:

1. **Observed order ($\hat{p}$) and order uncertainty ($\sigma_{\hat{p}}$):**
   Log-log ordinary least-squares slope across the finest resolved plateau $(\ln h_k, \ln E_k)_{k=1}^m$:
   $$\hat{p} = \frac{\sum_{k=1}^m (\ln h_k - \overline{\ln h})(\ln E_k - \overline{\ln E})}{\sum_{k=1}^m (\ln h_k - \overline{\ln h})^2}, \qquad \sigma_{\hat{p}} = \max\!\left(\mathrm{SE}_{\mathrm{OLS}},\, \tfrac{1}{2}\lvert \hat{p}_{m-1} - \hat{p}_{m-2}\rvert\right)$$
   where $\hat{p}_i = \ln(E_i / E_{i+1}) / \ln(h_i / h_{i+1})$ are the pairwise slopes and $\mathrm{SE}_{\mathrm{OLS}}$ is
   the standard error of the regression slope.
2. **Asymptotic-range consistency ratio ($R_{\mathrm{asymp}}$):**
   With finest refinement ratio $r_{21} = h_{m-1}/h_m$:
   $$R_{\mathrm{asymp}} = r_{21}^{\hat{p}_{m-2} - \hat{p}_{m-1}}$$
   In the asymptotic power-law regime $E(h) = C h^p$, $\hat{p}_{m-1} = \hat{p}_{m-2} = p$ and $R_{\mathrm{asymp}} = 1.000$.
3. **Measurement floor budget ($U_{\mathrm{floor}} = U_{\mathrm{ref}} + U_{\mathrm{ro}}$):**
   - **Oracle uncertainty $U_{\mathrm{ref}}$:** $2.2\cdot 10^{-16}$ for `R8P` closed-form fields and exact polynomials;
     $2.0\cdot 10^{-14}$ for piecewise Chebyshev Clenshaw ODE tables (`amos_ode_bl`, `amos_ode_mhd`).
   - **Quadrature & arithmetic round-off floor $U_{\mathrm{ro}}(h)$:** includes both IEEE floating-point cancellation
     ($O(\varepsilon/h)$ for flux differences) and cell-average quadrature truncation (single-cell 4-point Gauss–Legendre
     carries a non-cancelling $c_8 h^8 f^{(8)}$ ceiling under partition-of-unity reconstructions, eliminated to
     $\le 64\,\varepsilon$ by 2-subcell Richardson GL4 in [AM1](./amos-clenshaw)).

### 2. Solution Verification (Roache 1998 Grid Convergence Index, truth withheld)

On a 3-grid triplet $(h_3, h_2, h_1)$ with uniform ratio $r$, $\hat{p}_{\mathrm{sol}} = \ln(\Delta_{32}/\Delta_{21})/\ln r$
implies $r^{\hat{p}_{\mathrm{sol}}} \equiv \Delta_{32}/\Delta_{21}$, making $\mathrm{GCI}_{32}/(r^{\hat{p}_{\mathrm{sol}}}\mathrm{GCI}_{21}) \equiv 1$
an algebraic tautology. SETH therefore uses a **4-grid refinement sequence** $h_4 > h_3 > h_2 > h_1$ with uniform ratio
$r = h_4/h_3 = h_3/h_2 = h_2/h_1$. Let $R_{h\to 2h}$ denote exact conservative 2-to-1 cell-average coarsening and define
$$\Delta_{43} = \|R_{h_3\to h_4} u_{h_3} - u_{h_4}\|_1, \qquad \Delta_{32} = \|R_{h_2\to h_3} u_{h_2} - u_{h_3}\|_1, \qquad \Delta_{21} = \|R_{h_1\to h_2} u_{h_1} - u_{h_2}\|_1$$
without consulting $u_{\mathrm{exact}}$. This yields two independent self-convergence orders $\hat{p}_{32}$ and $\hat{p}_{21}$,
an order uncertainty $\sigma_{\hat{p}} = \lvert\hat{p}_{21} - \hat{p}_{32}\rvert/\sqrt{2}$, the fine-grid Roache
uncertainty, and a non-tautological asymptotic ratio:
$$\mathrm{GCI}_{21} = \frac{F_s\,\lvert\Delta_{21}\rvert}{r^{\hat{p}_{21}} - 1}, \qquad R_{\mathrm{asymp}} = \frac{\mathrm{GCI}_{32}}{r^{\hat{p}_{21}}\,\mathrm{GCI}_{21}} = r^{\hat{p}_{32} - \hat{p}_{21}}$$
with Roache's multi-grid safety factor $F_s = 1.25$. Where `AMOS` or `RUTH`'s exact Riemann solver also supplies
$u_{\mathrm{exact}}$ *a posteriori*, the tables report the **coverage ratio** $\mathrm{GCI}_{21} / E_{\mathrm{true}}(h_1)$
to verify directly that the reference-free uncertainty band brackets the true error ($\mathrm{GCI}_{21} / E_{\mathrm{true}} \ge 1$).
