### Clenshaw boundary-layer & MHD tearing reconstructions (2-subcell Richardson GL4, `R8P`)

| AMOS profile | Scheme | Design $p$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ | Floor $U_{\mathrm{ref}} + U_{\mathrm{ro}}$ |
|---|---|---|---|---|---|---|
| $M_\infty=2.0$ Sutherland BL | WENO3-JS | 3 | $3.02 \pm 0.00$ | $1.004$ | 2.753e-08 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO5-JS | 5 | $5.02 \pm 0.01$ | $0.993$ | 2.362e-12 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO7-JS | 7 | $7.34 \pm 0.10$ | $1.148$ | 1.064e-10 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO9-JS | 9 | unresolved | — | 4.441e-16 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO-Z5 | 5 | $5.02 \pm 0.01$ | $1.010$ | 2.522e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO-Z7 | 7 | $7.21 \pm 0.01$ | $1.012$ | 1.023e-10 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO-Z9 | 9 | unresolved | — | 0 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | TENO5 | 5 | $5.02 \pm 0.01$ | $1.010$ | 2.522e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | TENO6 | 6 | $5.97 \pm 0.02$ | $0.976$ | 2.030e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | TENO8 | 6 | $5.90 \pm 0.06$ | $0.919$ | 1.783e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO6-C | 6 | $6.04 \pm 0.01$ | $1.008$ | 3.611e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO8-C | 8 | $7.89 \pm 0.07$ | $0.912$ | 1.714e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO5-JS interp. | 5 | $5.02 \pm 0.01$ | $0.993$ | 1.784e-12 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | WENO-Z5 interp. | 5 | $5.02 \pm 0.01$ | $1.010$ | 1.773e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | TENO5 interp. | 5 | $5.02 \pm 0.01$ | $1.010$ | 1.773e-11 | 5.339e-13 |
| $M_\infty=2.0$ Sutherland BL | TENO6 interp. | 6 | $5.98 \pm 0.01$ | $0.981$ | 1.388e-11 | 5.339e-13 |
| $M_\infty=4.0$ power-law BL | WENO3-JS | 3 | $3.01 \pm 0.01$ | $0.991$ | 3.622e-08 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO5-JS | 5 | $5.14 \pm 0.05$ | $1.070$ | 3.311e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO7-JS | 7 | $7.03 \pm 0.00$ | $0.994$ | 3.214e-11 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO9-JS | 9 | unresolved | — | 4.441e-16 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO-Z5 | 5 | $5.03 \pm 0.01$ | $1.016$ | 9.952e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO-Z7 | 7 | $6.92 \pm 0.04$ | $0.949$ | 2.900e-11 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO-Z9 | 9 | unresolved | — | 4.441e-16 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | TENO5 | 5 | $5.03 \pm 0.01$ | $1.016$ | 9.951e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | TENO6 | 6 | $6.00 \pm 0.00$ | $1.000$ | 9.796e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | TENO8 | 6 | $6.00 \pm 0.00$ | $1.000$ | 8.655e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO6-C | 6 | $6.02 \pm 0.01$ | $1.011$ | 1.122e-11 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO8-C | 8 | unresolved | — | 4.441e-16 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO5-JS interp. | 5 | $5.18 \pm 0.06$ | $1.085$ | 1.804e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | WENO-Z5 interp. | 5 | $5.03 \pm 0.01$ | $1.016$ | 6.994e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | TENO5 interp. | 5 | $5.03 \pm 0.01$ | $1.016$ | 6.994e-12 | 5.812e-13 |
| $M_\infty=4.0$ power-law BL | TENO6 interp. | 6 | $6.00 \pm 0.00$ | $1.000$ | 6.696e-12 | 5.812e-13 |
| $S=100$ tearing MHD sheet | WENO3-JS | 3 | $3.27 \pm 0.14$ | $0.819$ | 8.687e-08 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO5-JS | 5 | $5.19 \pm 0.11$ | $0.858$ | 7.541e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO7-JS | 7 | $6.97 \pm 0.04$ | $0.950$ | 1.941e-11 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO9-JS | 9 | unresolved | — | 5.551e-17 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO-Z5 | 5 | $5.05 \pm 0.01$ | $1.019$ | 5.691e-13 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO-Z7 | 7 | $7.10 \pm 0.02$ | $1.023$ | 1.108e-11 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO-Z9 | 9 | $10.49 \pm 0.13$ | $0.835$ | 5.035e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | TENO5 | 5 | $5.05 \pm 0.01$ | $1.016$ | 5.692e-13 | 2.420e-13 |
| $S=100$ tearing MHD sheet | TENO6 | 6 | $6.02 \pm 0.01$ | $1.019$ | 1.046e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | TENO8 | 6 | $6.08 \pm 0.04$ | $1.063$ | 9.318e-13 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO6-C | 6 | $6.06 \pm 0.08$ | $0.891$ | 8.842e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO8-C | 8 | $7.90 \pm 0.07$ | $0.908$ | 1.723e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO5-JS interp. | 5 | $5.19 \pm 0.11$ | $0.857$ | 5.848e-12 | 2.420e-13 |
| $S=100$ tearing MHD sheet | WENO-Z5 interp. | 5 | $5.05 \pm 0.01$ | $1.020$ | 4.000e-13 | 2.420e-13 |
| $S=100$ tearing MHD sheet | TENO5 interp. | 5 | $5.05 \pm 0.01$ | $1.018$ | 4.001e-13 | 2.420e-13 |
| $S=100$ tearing MHD sheet | TENO6 interp. | 6 | $6.02 \pm 0.01$ | $1.015$ | 7.150e-13 | 2.420e-13 |

### Single-cell 4-pt Gauss–Legendre $O(h^8)$ ceiling vs 2-subcell Richardson GL4

| Quadrature & scheme | Expected $p$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ | Floor $U_{\mathrm{floor}}$ |
|---|---|---|---|---|---|
| Degree-8 Chebyshev $T_8$, `seth_linear9` + single-cell 4-pt GL ($O(h^8)$ ceiling) | 8 | $8.00$ | — | 1.135e-13 | 8.140e-14 |
| Degree-8 Chebyshev $T_8$, `seth_linear9` + 2-subcell Richardson GL4 (exact) | exact ($\le 64\varepsilon$) | exact on $T_8$ | — | 4.441e-16 | 8.140e-14 |
| $M_\infty=2.0$ BL, `seth_weno9_js` + single-cell 4-pt GL ($c_8 \ll 1/1260$) | 9 | $9.57 \pm 0.05$ | $0.935$ | 6.084e-13 | 1.228e-13 |
| $M_\infty=2.0$ BL, `seth_wenoz9` + single-cell 4-pt GL ($c_8 \ll 1/1260$) | 9 | $9.55 \pm 0.28$ | $1.481$ | 3.877e-13 | 1.228e-13 |

### AMR 2:1 fine/coarse seam `seth_weno6_point` convergence ($M_\infty = 4.0$ Clenshaw BL)

| AMR seam target | Design $p$ | $\hat{p} \pm \sigma_{\hat{p}}$ | $R_{\mathrm{asymp}}$ | $E(h_{\mathrm{fine}})$ | Floor $U_{\mathrm{ref}} + U_{\mathrm{ro}}$ |
|---|---|---|---|---|---|
| `seth_weno6_point` $t_4 = 14$ (central midpoint $[x_3, x_4]$) | 6 | $5.98 \pm 0.01$ | $0.994$ | 2.500e-12 | 2.420e-13 |
| `seth_weno6_point` $t_4 = 11$ (quarter point $[x_2, x_3]$) | 5 | $5.02 \pm 0.00$ | $1.005$ | 1.195e-10 | 2.420e-13 |
| `seth_weno6_point` $t_4 = 7$ (outer quarter $[x_1, x_2]$) | 4 | $4.11 \pm 0.02$ | $1.035$ | 5.865e-09 | 2.420e-13 |
