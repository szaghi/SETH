# AM2 3-D sensors, KEEP-PE, hybrids & Becker shock GCI with AMOS

| ID | Pillar | Regime | Oracle | Backends | Program |
|---|---|---|---|---|---|
| AM2 (`H4`) | AMOS Oracles | Code Verification + Solution Verification (Roache GCI) | `AMOS` curved-IB NS, rotated 3-D BL, tearing & Becker MHD, 3-D Euler MMS + `SELAH` + `RUTH` | CPU (`gfortran`, `nvfortran`, `ifx`, `LFortran`), `R4P`, GPU (`OpenACC`, `OpenMP offload`) | `seth_vv_amos` |

## Case and scope

The hybrid pieces of [H1](./sensors), [H2](./central) and [H3](./harness) verified in **three dimensions** against
external reference fields from [AMOS](https://github.com/szaghi/AMOS) (Analytical, Manufactured and Orthogonal
Solutions), with time stepping from [SELAH](https://github.com/szaghi/SELAH) and Riemann fluxes and characteristic
eigensystems from [RUTH](https://github.com/szaghi/RUTH) ([issue #14](https://github.com/szaghi/SETH/issues/14)):

1. **Curved sharp immersed-boundary 5-point wall-normal probes (`seth_sensor_teno_5`):** Fibonacci rays sampled along
   outward unit normals $\mathbf n = \nabla\phi / \lvert\nabla\phi\rvert$ of `amos_levelset_sphere` and triaxial
   `amos_levelset_ellipsoid` in `amos_mms_ns_ib` (isothermal and adiabatic walls), rotated 3-D compressible similarity
   boundary layers (`amos_ode_bl`, $M_\infty \in \{0.5, 2.0, 4.0\}$) and rotated 3-D visco-resistive Becker MHD shocks
   (`amos_ode_mhd`, $M_f = 2.5$).
2. **3-D Ducros rotational invariance and shear-vs-shock selectivity (`seth_ducros`, `seth_ducros_compression`):**
   exact $\mathrm{SO}(3)$ frame invariance $\mathbf g' = \mathbf R\,\mathbf g_0\,\mathbf R^{\mathsf T}$, zero false
   alarms in 3-D supersonic boundary-layer shear and 3-D compressible tearing vorticity sheets, 100% capture of rotated
   3-D Becker MHD shock cores ($M_f \in \{2.0, 2.2, 2.5\}$), De Vanna's identity $\psi = \sqrt{\phi}$ in compression,
   and $\psi = 0$ in expansion.
3. **3-D KEEP-PE flux divergence, discrete identities and 3-D hybrid evolution:** spatial orders $2, 4, 6, 8, 6$ of
   `seth_keep_pe2`, `seth_keep_pe4`, `seth_keep_pe6`, `seth_keep_pe8` and `seth_keep_pe8_opt` on periodic 3-D grids,
   3-D discrete kinetic-energy conservation and 100:1 pressure equilibrium, sixth-order 3-D Euler MMS evolution of the
   `seth_keep_pe6` + `seth_teno5_interp` hybrid driven by `seth_sensor_lcr` and `seth_sensor_teno_eps`
   (`SETH_SENSOR_TENO_EPS_MD`), active shock-capturing 3-D spherical blast conservation and positivity, 3-D
   constant-velocity upwind advection (`seth_weno5_js`, `seth_wenoz5`, `seth_teno5`, `seth_teno6`), and **4-grid
   ($N \in \{40, 80, 160, 320\}$, $r = 2$) reference-free Solution Verification (Roache 1998 $\mathrm{GCI}_{21}$)** on
   Mach-2.5 visco-resistive Becker MHD shock-pair capture audited *a posteriori* against exact `AMOS` 4-pt GL cell
   averages.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Sharp-IB probes | 64 Fibonacci directions on sphere ($R = 0.35$) and triaxial ellipsoid $(0.42, 0.33, 0.26)$, $\mathbf x_k = \mathbf x_\Gamma + (k+1)\Delta n\,\mathbf n$ ($k = 0\dots4$), `seth_sensor_teno_5` at `SETH_SENSOR_TENO_CT`, `SETH_SENSOR_TENO_EPS_MD` | [`seth_vv_amos.F90`](https://github.com/szaghi/SETH/blob/main/src/tests/seth_vv_amos.F90) |
| 3-D Ducros | exact 3-D Jacobians of `amos_mms_ns_ib_primitive_grads` under 12 $\mathrm{SO}(3)$ rotations; finite-difference 3-D velocity gradients across rotated $M = 2, 4$ boundary layers, $S = 100$ guide-field tearing sheet and $M_f \in \{2.0, 2.2, 2.5\}$ Becker shocks | |
| 3-D KEEP-PE | periodic $[0, 1]^3$, $N \in \{8, 16, 32, 64\}$, $\nabla_h\cdot\mathbf F$ against exact analytical $\nabla\cdot\mathbf F_{\mathrm{Euler}}$ of `amos_mms_ns_periodic` ($\mu_0 = \zeta = 0$); $12^3$ random-field kinetic-energy and 100:1 density-contrast pressure-equilibrium checks | |
| 3-D Euler hybrid | `SELAH` `SCHEME_SSP_33` (`FORM_SHU_OSHER_2R`, stage time `t + st%stage_time(k)*dt`, $\Delta t \propto h^2$ so $O(\Delta t^3) = O(h^6)$), $N \in \{12, 24, 48\}$ to $t = 0.02$; smooth faces take `seth_keep_pe6`, flagged faces project into `RUTH`'s 3-D Roe eigenvectors (`ruth_euler_eigenvectors`), interpolate with `seth_teno5_interp`, evaluate `ruth_euler_hllc` and limit with `seth_positivity_euler` + `ruth_euler_llf` | |

## Program

```bash
./exe/seth_vv_amos                            # quick suite grids (< 2 s)
bash scripts/run_vv.sh --only seth_vv_amos    # report grids (N up to 64^3), data, table and figures
```

## Results

![Five-point wall-normal smoothness sensor seth_sensor_teno_5 across curved sharp-IB rays and Becker shocks, and 3-D rotated Ducros shear-vs-shock selectivity](/verification/amos-ib-sensors.png)

![3-D KEEP-PE spatial flux-divergence orders 2 to 8 and 3-D time-dependent Euler MMS hybrid and upwind advection convergence against AMOS](/verification/amos-keep3d.png)

<!--@include: ../_tables/amos3d.md-->

- **Wall-normal `seth_sensor_teno_5` probes:** 0 of 128 smooth curved-IB fluid rays flagged across spheres and triaxial
  ellipsoids (isothermal and adiabatic), 128 of 128 solid/fluid rays straddling $\phi = 0$ flagged, 0 of 60 rotated
  3-D boundary-layer rays ($M_\infty = 0.5, 2.0, 4.0$) flagged, 16 of 16 coarse shock-capturing Becker rays
  ($\Delta n = 1.2$) flagged, and 0 of 16 DNS-resolved viscous-shock rays ($\Delta n = 0.015$) flagged.
- **3-D Ducros sensors:** rotational invariance across 12 3-D Euler orientations holds to $4.4\cdot10^{-16}$,
  $\lvert\psi - \sqrt{\phi}\rvert \le 1.1\cdot10^{-16}$ in compression, $\psi = 0$ identically in expansion, 0 cells
  exceed $\psi_c = 0.2$ in 3-D supersonic boundary layers or tearing vorticity sheets, and 27 of 27 shock-core points
  across all three rotated Becker MHD shocks satisfy $\psi > 0.90$.
- **3-D Spherical blast junction:** on an active $12^3$ 3-D blast, the `seth_keep_pe6` + `seth_teno5_interp` +
  `ruth_euler_hllc` hybrid flags 15 648 of 84 240 face evaluations, preserves positivity in every cell, and conserves
  total 3-D mass, momentum and energy to $3.6\cdot10^{-16}$.

## Findings

- **Point-value split forms need no transverse face correction in 3-D.** Unlike finite-volume cell-average flux
  differences, Pirozzoli's locally conservative split form (`seth_keep_pe2` .. `seth_keep_pe8`) differentiates node
  values directly along each coordinate line: its 3-D sum $\nabla_h\cdot\mathbf F$ attains design orders
  $1.99, 3.98, 5.95, 7.91$ and $5.86$ (`seth_keep_pe8_opt`) on $N = 32 \to 64$ with kinetic energy conserved to
  $9\cdot10^{-18}$ and 100:1 pressure equilibrium held to $1.7\cdot10^{-15}$.
- **Ducros's denominator floor $\varepsilon$ must carry physical gradient-squared units.** Across a resistive tearing
  current sheet, vorticity $\boldsymbol\omega$ changes sign on the neutral plane $\xi = 0$ while compressible
  reconnection inflow leaves a small non-zero dilatation $\theta(0) \ne 0$: a bare $0/0$ guard ($10^{-8}$) produces a
  spurious unit spike right at the vorticity zero-crossing, whereas De Vanna's physical reference scale
  $\varepsilon \sim (u_{\mathrm{ref}}/L_{\mathrm{ref}})^2 \cdot 10^{-2}$ keeps the entire reconnection sheet quiet
  ($\psi < 0.02$) without dulling oblique MHD shocks ($\psi > 0.99$ in the core).
- **Both `seth_sensor_lcr` and `seth_sensor_teno_eps` (`SETH_SENSOR_TENO_EPS_MD`) stay completely silent on resolved
  3-D smooth Euler flow**, flagging 0 faces across all stages and directions and reproducing pure `seth_keep_pe6` bit
  for bit ($p_{\mathrm{obs}} = 5.94$ at $N = 24 \to 48$).
