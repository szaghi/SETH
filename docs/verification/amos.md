# AMOS External-Oracle Verification Suite

[AMOS](https://github.com/szaghi/AMOS) (*Analytical, Manufactured and Orthogonal Solutions*) supplies SETH with
external, independently verified multi-physics reference solutions that share zero code or derivation logic with
SETH's reconstruction, sensor, central-flux, or positivity kernels. All `AMOS` tests live in two dedicated programs
(`src/tests/seth_test_amos.F90` and `src/tests/seth_vv_amos.F90`), wired strictly as test-only dependencies alongside
[SELAH](https://github.com/szaghi/SELAH) and [RUTH](https://github.com/szaghi/RUTH) so `libseth.a` remains pure `PENF`
(`0` external solver objects, enforced by `scripts/check_separation.py`).

## Cases in the `AMOS` pillar

<div class="seth-gallery seth-catalog">

[![AM1 Clenshaw BL/MHD and AMR seam WENO6](/verification/amos-clenshaw.png)<strong>AM1 Clenshaw BL/MHD, GL4 Quadrature, AMR Seam & Dual-GPU</strong><span>all s ≥ 2 reconstructions and interpolations on Clenshaw supersonic BL and tearing MHD, GL4 O(h^8) ceiling vs Richardson GL4, 2:1 AMR seam WENO-6 orders 6/5/4, 30 720/30 720 bitwise GPU parity</span><em>Code VV · GPU contract</em>](./amos-clenshaw)

[![AM2 3-D sensors, KEEP-PE and Becker shock](/verification/amos-keep3d.png)<strong>AM2 3-D Sensors, KEEP-PE, Euler Hybrid & Becker Shock (H4)</strong><span>curved sharp-IB wall-normal TENO-5 probes, 3-D SO(3) Ducros selectivity, 3-D KEEP-PE orders 2–8, 3-D Euler MMS hybrid, and 4-grid Becker shock Roache GCI</span><em>Code & Solution VV</em>](./hybrids/amos3d)

</div>

## Oracle provenance, reference floors & dual-GPU parity

Every `AMOS` oracle carries an explicit reference uncertainty floor $U_{\mathrm{ref}}$ entering the total measurement
floor $U_{\mathrm{floor}}(h) = U_{\mathrm{ref}} + U_{\mathrm{ro}}(h)$ ([Methodology](./methodology)):

<!--@include: ./_tables/amos-overview.md-->

## Reproducing the `AMOS` suite

```bash
# AM1: Clenshaw BL/MHD orders, GL4 vs Richardson GL4, AMR seam WENO-6, and dual-GPU parity
fobis build --mode tests-gnu && ./exe/seth_test_amos
fobis build --mode tests-nvf-oac-lto --varset nofma && ./exe/seth_test_amos
fobis build --mode tests-nvf-omp && OMP_TARGET_OFFLOAD=MANDATORY ./exe/seth_test_amos

# AM2 (H4): 3-D sharp-IB TENO-5 probes, 3-D Ducros, 3-D KEEP-PE/hybrid & Becker shock Roache GCI
fobis build --mode tests-gnu && ./exe/seth_vv_amos

# Regenerate all AMOS report files, quantitative tables, and light/dark figures
bash scripts/run_vv.sh --only seth_test_amos --only seth_vv_amos
```
