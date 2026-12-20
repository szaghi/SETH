### Code Verification — 3-D KEEP-PE divergence, 3-D Euler MMS hybrid & 3-D advection (`R8P`)

| 3-D operator / run | Design $p$ | Grids | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ | Floor $U_{\mathrm{ref}} + U_{\mathrm{ro}}$ | 3-D contract |
|---|---|---|---|---|---|---|---|
| `seth_keep_pe2` (3-D divergence) | 2 | $8^3$, $16^3$, $32^3$, $64^3$ | $1.95 \pm 0.02$ | $0.991$ | 0.0108 | 4.550e-13 | KE 1.839e-19, PE 9.232e-16 |
| `seth_keep_pe4` (3-D divergence) | 4 | $8^3$, $16^3$, $32^3$, $64^3$ | $3.90 \pm 0.04$ | $0.978$ | 2.578e-05 | 4.550e-13 | KE 1.984e-18, PE 1.286e-15 |
| `seth_keep_pe6` (3-D divergence) | 6 | $8^3$, $16^3$, $32^3$, $64^3$ | $5.91 \pm 0.04$ | $0.948$ | 1.309e-07 | 4.550e-13 | KE 9.066e-18, PE 1.439e-15 |
| `seth_keep_pe8` (3-D divergence) | 8 | $8^3$, $16^3$, $32^3$, $64^3$ | $7.83 \pm 0.08$ | $0.894$ | 1.179e-09 | 4.550e-13 | KE 8.675e-18, PE 1.733e-15 |
| `seth_keep_pe8_opt` (3-D divergence) | 6 | $8^3$, $16^3$, $32^3$, $64^3$ | $5.71 \pm 0.16$ | $0.803$ | 1.133e-07 | 4.550e-13 | KE 2.397e-18, PE 1.550e-15 |
| 3-D Euler MMS: pure `seth_keep_pe6` | 6 | $12^3$, $24^3$, $48^3$ | $5.86 \pm 0.08$ | $0.895$ | 2.936e-09 | 6.823e-13 | 0 faces flagged, 0 differing bits |
| 3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_lcr`) | 6 | $12^3$, $24^3$, $48^3$ | $5.86 \pm 0.08$ | $0.895$ | 2.936e-09 | 6.823e-13 | 0 faces flagged, 0 differing bits |
| 3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_teno_eps` MD) | 6 | $12^3$, $24^3$, $48^3$ | $5.86 \pm 0.08$ | $0.895$ | 2.936e-09 | 6.823e-13 | 0 faces flagged, 0 differing bits |
| 3-D advection: `seth_weno5_js` | 5 | $12^3$, $24^3$, $48^3$ | $5.06 \pm 0.12$ | $0.852$ | 1.462e-07 | 6.823e-13 | 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_wenoz5` | 5 | $12^3$, $24^3$, $48^3$ | $5.28 \pm 0.07$ | $1.108$ | 1.193e-08 | 6.823e-13 | 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_teno5` | 5 | $12^3$, $24^3$, $48^3$ | $4.97 \pm 0.02$ | $0.976$ | 1.123e-08 | 6.823e-13 | 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_teno6` | 6 | $12^3$, $24^3$, $48^3$ | $5.96 \pm 0.03$ | $0.958$ | 4.945e-10 | 6.823e-13 | 3-D velocity $(1, 0.5, -0.5)$ |

### Solution Verification (Roache 1998 GCI) — Mach-2.5 Becker MHD shock-pair capture (`R8P`)

| Scheme | Grids ($N$) | Sol-VV $\hat{p}_{\mathrm{sol}} \pm \sigma_{\hat{p}}$ | $R_{\mathrm{asymp}}$ | Roache $\mathrm{GCI}_{21}$ | A-posteriori $E_{\mathrm{true}}(320)$ | $\mathrm{GCI}_{21} / E_{\mathrm{true}}$ | Floor $U_{\mathrm{ref}} + U_{\mathrm{ro}}$ |
|---|---|---|---|---|---|---|---|
| `seth_weno5_js` | 40, 80, 160, 320 ($r=2$) | $0.65 \pm 0.05$ | $0.953$ | 0.01356 | 0.005363 | 2.53x | 1.621e-13 |
| `seth_wenoz5` | 40, 80, 160, 320 ($r=2$) | $0.77 \pm 0.04$ | $0.958$ | 0.009124 | 0.002882 | 3.17x | 1.621e-13 |
| `seth_teno5` | 40, 80, 160, 320 ($r=2$) | $0.71 \pm 0.06$ | $0.946$ | 0.009928 | 0.002738 | 3.63x | 1.621e-13 |
| `seth_teno6` | 40, 80, 160, 320 ($r=2$) | $0.76 \pm 0.02$ | $0.983$ | 0.008992 | 0.002082 | 4.32x | 1.621e-13 |
