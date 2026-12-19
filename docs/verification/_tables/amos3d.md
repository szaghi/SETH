| 3-D operator / run | Observed order | Finest $L_\infty$ error | 3-D contract |
|---|---|---|---|
| `seth_keep_pe2` (3-D divergence) | 1.99 | 0.0108 | KE 1.839e-19, PE 9.232e-16 |
| `seth_keep_pe4` (3-D divergence) | 3.98 | 2.578e-05 | KE 1.984e-18, PE 1.286e-15 |
| `seth_keep_pe6` | 5.95 | 1.309e-07 | KE 9.066e-18, PE 1.439e-15 |
| `seth_keep_pe8` (3-D divergence) | 7.91 | 1.179e-09 | KE 8.675e-18, PE 1.733e-15 |
| `seth_keep_pe8_opt` (3-D divergence) | 5.86 | 1.133e-07 | KE 2.397e-18, PE 1.550e-15 |
| 3-D Euler MMS: pure `seth_keep_pe6` | 5.94 | 2.936e-09 | 0 faces flagged, 0 differing bits vs pure KEEP-PE6 |
| 3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_lcr`) | 5.94 | 2.936e-09 | 0 faces flagged, 0 differing bits vs pure KEEP-PE6 |
| 3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_teno_eps` MD) | 5.94 | 2.936e-09 | 0 faces flagged, 0 differing bits vs pure KEEP-PE6 |
| 3-D advection: `seth_weno5_js` | 5.17 | 1.462e-07 | constant 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_wenoz5` | 5.20 | 1.193e-08 | constant 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_teno5` | 4.98 | 1.123e-08 | constant 3-D velocity $(1, 0.5, -0.5)$ |
| 3-D advection: `seth_teno6` | 5.99 | 4.945e-10 | constant 3-D velocity $(1, 0.5, -0.5)$ |
