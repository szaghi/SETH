# Device

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C5 | Contracts | C | GPU (nvfortran OpenACC, `tests-nvf-oac`; nvfortran OpenMP offload, `tests-nvf-omp`; amdflang OpenMP offload, `tests-amd-omp`, not yet run); host fallback elsewhere | no | `seth_test_device`, `seth_test_amos` |

## Case and scope

Every kernel is `pure`, `!$acc routine seq` and `!$omp declare target`, meant to run inside a client's device loop.
The test runs each one inside an `!$acc parallel loop` over 4096 deterministic stencils (smooth cubics, jumps, an
integer LCG), then the same loop on the host, and compares. Built without OpenACC the directives are ignored and the
comparison is trivial; built with `tests-nvf-oac` it is the device test. Every loop has an OpenMP twin
(`!$omp target teams distribute parallel do`, the same data clauses) for the OpenMP-offload builds `tests-nvf-omp`
(nvfortran `-mp=gpu`) and `tests-amd-omp` (amdflang, AMD GPUs; issues [#7](https://github.com/szaghi/SETH/issues/7)
E1 and [#9](https://github.com/szaghi/SETH/issues/9)); that build first prints whether a target region ran on the
device, since an OpenMP runtime with no usable device falls back to the host silently (`OMP_TARGET_OFFLOAD=MANDATORY`
makes it an error). The OpenMP-offload modes leave out the three comparisons with ADAM, host checks whose verbatim
copies of ADAM's routines keep ADAM's `declare target` over named-constant tables, which an offload compiler rejects
(as the R4P modes do): 41 programs, 41/41 on the RTX 4070 with nvfortran 26.9 (2026-12-19). `tests-amd-omp` not yet run: no amdflang on the maintainers' machines.

## Setup

| Item | Value |
|---|---|
| Cases | 74 cases: the 20 WENO-JS entry points, WENO-JS with the descaler called on the device, WENO-Z3/5/7/9, TENO5/6/6-opt/6-NENO6, the six WENO-Z and TENO interpolations (35, the v0.1.0 set); TENO5-opt, TENO5-AZ, TENO8, TENO5-A, TENO8-A, the affine-invariant descaler, the MP bound, the linear kernels, two sensors, the centred WENO4/6/8-C, Fu's sensor eps (36–50); the non-polynomial kernels of issue #6: the mask, TENO5-DR, TENO5-THINC, TENO5-ST, TENO5-RBF, TENO5-RBF+DR (51–56), the two detectors with $\zeta$ and the two overrides (57–59, each asserted to act on some stencils); the stored-mask pair, `seth_teno5_face_masks` and the three `*_stored` kernels with their masks computed on the device (60–63); `seth_weno6_point` at targets cycling through $t_4 = 3..25$ on both stencils' cells $-2..3$, with `seth_weno6_jumps`' flags (64, issue #7 E2); the ten `_wr` WENO-JS kernels called by their deprecated `_sym` aliases (65–74, issue #8: the aliases are renames of the plain kernels since its step 2.4, and these cases check that an alias carries `acc routine seq` / `omp declare target` into a device loop); the positivity limiter on 4096 cell pairs for `nv` = 3 and 5 ([C7](./positivity)), the low-order flux RUTH's Lax–Friedrichs computed on the host |
| Tolerance | states within $10^{-13}$ of the stencil's magnitude, weights ratios within $10^{-9}$ (the device and the host compile the kernel separately and contract multiply-adds differently: the tolerances of the golden test) |
| Run | `fobis build --mode tests-nvf-oac --varset cc89`, `CUDA_VISIBLE_DEVICES=1 ./exe/seth_test_device`, on an idle GPU |

## Results

On the WSL RTX 4070 (GPU 1), nvfortran 26.9, 2026-11-15: 35 of 35 within tolerance, 26 bitwise on all 4096 stencils,
worst state difference $7.9\cdot10^{-16}$ of the data (`notes/device-gpu1-2026-11-15.txt`). The whole suite also
passes in that build (25 of 25).

Case 64, `seth_weno6_point` and `seth_weno6_jumps` (issue #7, E2; same GPU and compiler, 2026-11-22): 3574 of 4096
values bitwise, worst difference $4.2\cdot10^{-16}$ of the data, every jump flag equal; the whole suite passes in that
build (42 of 42).

OpenMP offload, `tests-nvf-omp` (same GPU, nvfortran 26.9 `-mp=gpu`, `OMP_TARGET_OFFLOAD=MANDATORY`, 2026-11-29): the
first build of the library with OpenMP offload, after `seth_weno6_point` stopped reading its tables in device code
(issue #9). Target region on the device; the 74 cases within tolerance with the OpenACC build's bitwise counts
(`seth_weno6_point`: 3574 of 4096), the ten `_sym` kernels mirror-symmetric on the device; the whole suite passes in
that build (39 of 39).

Cases 65–74, the `_sym` WENO-JS kernels (issue #8; same GPU and compiler, 2026-11-29): 4096 of 4096 bitwise each. After
the cases, `mirror_case` runs each `_sym` kernel on the device on every stencil pair and on its mirror image
(vp' = mirror(vm), vm' = mirror(vp)): 0 mismatches of the swapped states and weights ratios, bit for bit, for all ten
(the symmetry rests on the device compiler emitting the same operations for both rows; it does).

After the fold of issue #8 (step 2.4, 2026-11-30; same GPU, nvfortran 26.9, `tests-nvf-oac --varset cc89`) the `_sym`
names are aliases of the plain kernels, renamed in `seth` with no wrapper. Cases 65–74 and `mirror_case` still call
them: they build, run in `!$acc parallel loop`, give 4096 of 4096 bitwise each against the host, and 0 mismatches of
4096 on the mirror, for all ten; the test passes. Since the mirror order is now every WENO-JS kernel's, the table below
holds for the plain names too.

### The kernels inlined: ADAM's build (issue #8, 2.2)

ADAM builds SETH's kernels with `-fast -gpu=<cc>,lto`: device link-time optimisation inlines a kernel into the loop that
calls it. In that build ADAM's MHD rotor still lost its symmetry on an A30 with the `_sym` kernels, and did not with
`-gpu=nofma -Mnofma`, a flag that changes ADAM's own arithmetic too. `tests-nvf-oac-lto` is that build of the suite
(`--varset nofma` adds the two flags), and `mirror_case` runs a face and its image as two iterations of one loop with
one call, as a client does:

| GPU | FMA contraction | Mirror mismatches, ten `_sym` kernels | Device test |
|---|---|---|---|
| RTX 4070 (cc89, CUDA 13.3) | on | 0 of 4096 each | passes |
| RTX 4070 | off (`nofma`) | 0 | passes |
| A30 (cc80, CUDA 12.9, medooza) | on | 0 | passes |
| A30 | off | 0 | passes |

nvfortran 26.9, 2026-11-30. On exact mirror inputs the kernels stay symmetric under the client's flags: the A30 flip
comes from inputs that already differ at a face and its image (the client's arithmetic before the kernel, contracted
differently with FMA), which no change in the kernel can remove.

### Fused cross-library offload with AMOS and RUTH (issue #14, 1.1)

`seth_test_amos` pairs SETH's reconstruction, AMR seam (`seth_weno6_point`), central (`seth_keep_pe6`), positivity
(`seth_positivity_euler` with RUTH's `ruth_euler_llf`), stencil (`seth_sensor_teno_5`) and Ducros (`seth_ducros`,
`seth_ducros_compression`) kernels inside the same `!$acc parallel loop` and `!$omp target teams distribute parallel do`
loops (`N = 2048`) as [AMOS](https://github.com/szaghi/AMOS)'s Clenshaw similarity boundary-layer, Becker MHD shock,
tearing eigenmode and 3-D level-set MMS evaluators, across two device subroutines each initialising procedure-local
`amos_params_t` records:

- under `tests-nvf-oac-lto --varset nofma` on the RTX 4070 (nvfortran 26.9), the purely algebraic Clenshaw + SETH loop
  matches the host with **0 differing bits** across all $2048 \times 15$ outputs;
- under `OMP_TARGET_OFFLOAD=MANDATORY` (`tests-nvf-omp`) and in single precision (`tests-nvf-oac-r4`, `tests-gnu-r4`),
  both the algebraic and transcendental fused loops execute on the GPU (`omp_is_initial_device() == .false.`) and agree
  with the host within `TOL_DEVICE_STATE` and `TOL_DEVICE_FLUX`.
