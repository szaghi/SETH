---
title: WENO-JS
---

# WENO-JS

Jiang and Shu's weighted ENO of order $2S-1$, for $S = 1$ to 5, extracted from ADAM, which replaced its own kernels
with these (ADAM issue 139); bitwise equal to ADAM's former kernels until their indicators became sums of squares
([issue #11](https://github.com/szaghi/SETH/issues/11), [C1](/verification/contracts/adam-equivalence)) and their right
state the mirror of the left one ([issue #8](https://github.com/szaghi/SETH/issues/8), below).
Module `seth_weno_js`; what the scheme is: [Schemes](/guide/schemes#weno-js-weno-1-3-5-7-9).

## Calls

```fortran
call seth_weno<N>_js          (vp, vm, eps, rmu, rp, rm)             ! N = 1, 3, 5, 7, 9
call seth_weno<N>_js_wr       (vp, vm, eps, rmu, rp, rm, wrp, wrm)
call seth_weno<N>_js_interp   (vp, vm, eps, rmu, rp, rm)
call seth_weno<N>_js_interp_wr(vp, vm, eps, rmu, rp, rm, wrp, wrm)
```

| Argument | Declaration | Meaning |
|---|---|---|
| `vp`, `vm` | `real(R_P), intent(in) :: v(1-S:S)`, $S = (N+1)/2$ | left- and right-biased values (cells $1-S..S-1$ read by `vp`, $2-S..S$ by `vm`) |
| `eps` | `real(R_P), intent(in)` | regulariser of the smoothness indicators: `SETH_WENO_JS_EPS` |
| `rmu` | `real(R_P), intent(in)` | inverse descaler of the indicators: `1` (Jiang–Shu), or a [descaler](#descalers) |
| `rp`, `rm` | `real(R_P), intent(out)` | left and right states at the face |
| `wrp`, `wrm` | `real(R_P), intent(out)` | weights ratios $\min_k \omega_k/d_k \in [0, 1]$: 1 on smooth data, toward 0 near a jump |

## The kernels

| Kernel | $S$ | Bounds | Order | Input |
|---|---|---|---|---|
| `seth_weno1_js` | 1 | `0:1` | 1 | cell averages |
| `seth_weno3_js` | 2 | `-1:2` | 3 | cell averages |
| `seth_weno5_js` | 3 | `-2:3` | 5 | cell averages |
| `seth_weno7_js` | 4 | `-3:4` | 7 | cell averages |
| `seth_weno9_js` | 5 | `-4:5` | 9 | cell averages |
| `seth_weno1_js_interp`, `seth_weno3_js_interp`, `seth_weno5_js_interp`, `seth_weno7_js_interp`, `seth_weno9_js_interp` | 1 to 5 | `1-S:S` | $2S-1$ | point values at the cell centres (Jiang, Shu & Zhang 2013) |
| `seth_weno1_js_wr`, `seth_weno3_js_wr`, `seth_weno5_js_wr`, `seth_weno7_js_wr`, `seth_weno9_js_wr` | 1 to 5 | `1-S:S` | $2S-1$ | as the plain kernel, also returning `wrp`, `wrm` |
| `seth_weno1_js_interp_wr`, `seth_weno3_js_interp_wr`, `seth_weno5_js_interp_wr`, `seth_weno7_js_interp_wr`, `seth_weno9_js_interp_wr` | 1 to 5 | `1-S:S` | $2S-1$ | as the interpolation kernel, also returning `wrp`, `wrm` |

WENO1 is the first-order upwind value (one candidate, weight 1): it is there to complete the family. API:
[`seth_weno_js`](/api/src/lib/seth_weno_js).

## Mirror symmetry

Every kernel evaluates the right state as the left one on the mirrored values
([issue #8](https://github.com/szaghi/SETH/issues/8)): it packs `vm` mirrored about the face, $v(1,m) = v_m(1-m)$, and
runs both rows with the left state's tables, in the same order. For the mirror image of a face, vp' = mirror(vm) and
vm' = mirror(vp) with mirror(v)(m) = v(1-m), the image gives the face's swapped states and weights ratios **bit for
bit** (`seth_test_mirror`, [C2](/verification/contracts/properties#mirror-symmetry-bit-for-bit)), so a client switching
on the ratio (`min_k w_k/d_k >= tau`) decides alike at a face and at its image. This holds for $r_\mu = 1$ and for any
$r_\mu$ that is itself equal at the face and at its image, as both [descalers](#descalers) are.

**Before the fold.** Until #8's step 2.4 the default kernels evaluated the right state on its own row of tables, in
ADAM's order: the image's candidates were summed in the reverse order, and its states and ratios differed from the
face's swapped ones by round-off, up to $10^{-8}$ relative on the ratios of WENO-5/7/9. The mirror order was then the
`_sym` twins' (D1 = A); the owner made it the default (D1 = B) once the ADAM parity test was retired and the cost
measured equal (one CPU core, gfortran -O3, `_interp_wr`: 15.7/15.7, 36.0/34.9, 58.1/57.3 ns per face, ADAM's order /
mirror order, WENO-5/7/9). The fold moved every right state by round-off and left every left state bitwise
(gfortran -O3: right states within $9\times10^{-15}$ relative, ratios within $1.2\times10^{-14}$; golden v12,
[C4](/verification/contracts/golden)).

**Deprecated aliases.** The twins' names remain for one release, exported by `seth` as aliases of the same procedures
(renames, no wrappers: an alias carries the kernel's `acc routine seq` and `omp declare target`, checked on the device
by `seth_test_device`); ADAM's `[weno] mirror` calls them. Call the plain names:

| Deprecated alias | Same procedure as |
|---|---|
| `seth_weno1_js_sym`, `seth_weno3_js_sym`, `seth_weno5_js_sym`, `seth_weno7_js_sym`, `seth_weno9_js_sym` | `seth_weno<N>_js` |
| `seth_weno1_js_wr_sym`, `seth_weno3_js_wr_sym`, `seth_weno5_js_wr_sym`, `seth_weno7_js_wr_sym`, `seth_weno9_js_wr_sym` | `seth_weno<N>_js_wr` |
| `seth_weno1_js_interp_sym`, `seth_weno3_js_interp_sym`, `seth_weno5_js_interp_sym`, `seth_weno7_js_interp_sym`, `seth_weno9_js_interp_sym` | `seth_weno<N>_js_interp` |
| `seth_weno1_js_interp_wr_sym`, `seth_weno3_js_interp_wr_sym`, `seth_weno5_js_interp_wr_sym`, `seth_weno7_js_interp_wr_sym`, `seth_weno9_js_interp_wr_sym` | `seth_weno<N>_js_interp_wr` |
| `seth_weno_descaling_sym`, `seth_weno_descaling_ai_sym` | `seth_weno_descaling`, `seth_weno_descaling_ai` |

## Smoothness indicators

Each candidate's indicator is Jiang and Shu's quadratic form in the stencil's values, $IS_k = \sum_{a,b} W_D(a,b,k)
\,u_a u_b$ with $u_a = v(k-a)$ (`WENO<N>_JS_D`, Balsara & Shu's integer forms for WENO7/9). The kernels evaluate it as
a sum of squares, the exact $LDL^T$ of that form (`seth_weno_js_ldl_tables`, generated and checked by
`scripts/gen_weno_js_ldl.py`):

$$ IS_k = \sum_{i=0}^{S-2} D_Q(i,k) \Big(\sum_{a=i}^{S-1} L(a,i,k)\, u_a\Big)^2, \qquad D_Q(i,k) > 0, $$

the form of the WENO-Z and TENO kernels ([issue #11](https://github.com/szaghi/SETH/issues/11)). Every term is
non-negative, and every inner sum annihilates constants, so the round-off grows with $|v|\,|\Delta v|$, not with
$|v|^2$: on data large compared with its variation (a pressure of $10^4$ varying by 1) the expanded form's round-off
reached the weights. `seth_test_cancellation` measures the indicators of $v + C$ against those of $v$
([C2](/verification/contracts/properties#indicators-of-v-c-cancellation)): $4\times10^{-4}$ relative at $C = 10^4$ with
the expanded form, $1.1\times10^{-10}$ with the sums of squares, and none negative where the expanded form gave
39 535 negative indicators at $C = 10^8$. WENO-1 has one candidate, whose weight is 1: its indicator is 0.

## Constants

| Constant | Value | Meaning |
|---|---|---|
| `SETH_WENO_JS_EPS` | $10^{-6}$ | ADAM's regulariser, absolute, on the indicators as the tables scale them |
| `WENO1_JS_D_SCALE`, `WENO3_JS_D_SCALE`, `WENO5_JS_D_SCALE` | 1 | the indicator of unit-slope data: these indicators are normalised |
| `WENO7_JS_D_SCALE` | 240 | WENO7 keeps Balsara & Shu's integer indicators |
| `WENO9_JS_D_SCALE` | 5040 | WENO9 likewise |

With the integer indicators of WENO7 and WENO9, the same `eps` is relatively smaller there: divide by the
`D_SCALE` to compare. The `D_SCALE` constants live in `seth_weno_js_tables` and are re-exported by `seth`.

## Descalers

```fortran
rmu = seth_weno_descaling(S, sigma, vp, vm)  ! sigma = 0: rmu = 1 exactly; sigma = 1: 1/mean|v| (Don et al. 2022)
rmu = seth_weno_descaling_ai(S, vp, vm)      ! affine invariant: 1/(mean deviation from the mean) (Wang & Don 2022)
```

| Argument | Declaration | Meaning |
|---|---|---|
| `S` | `integer(I4P), intent(in)` | candidates of the scheme, WENO-$(2S-1)$ |
| `sigma` | `real(R_P), intent(in)` | 0: Jiang–Shu weights; 1: scale-invariant weights |
| `vp`, `vm` | `real(R_P), intent(in) :: v(1-S:S)` | the face's two stencils, as passed to the kernel |
| result | `real(R_P)` | `rmu`, to pass to the kernel |

The indicators are quadratic in the data, and `eps` is absolute: without a descaler the weights depend on the
magnitude of the data. With $r_\mu = 1/\mu$ the indicators are those of the data divided by $\mu$:

- `seth_weno_descaling` ($\mu$ the mean $|v|$) makes the result scale bitwise under $v \to 2^k v$, but fails for a
  small fluctuation on a large offset (a pressure, a density): $\mu$ is then the offset and the scheme oscillates;
- `seth_weno_descaling_ai` ($\mu$ the mean deviation from the stencil's mean) ignores the offset too, up to the
  indicators' round-off times $\mu^{-2}$: with the sums of squares (issue #11) that round-off is linear in the
  offset, where the expanded form's was quadratic and defeated WENO7/9-JS;
- the recommended use for data with an offset: subtract the stencil's mean from `vp` and `vm`, call the kernel with
  `seth_weno_descaling_ai`, add the mean back to the states (Wang & Don's Remark 2). No overshoot with any compiler,
  for one more pass over the stencil.

The measurements: [Schemes](/guide/schemes#weno-js-weno-1-3-5-7-9). API: [`seth_descaling`](/api/src/lib/seth_descaling).

**Mirror invariant.** Both descalers take every sum over pairs $(v_p(m), v_m(1-m))$, which the mirror swaps, and the
mean of `vm` from cell $S$ down to $2-S$: a face and its mirror image get the same $r_\mu$ bit for bit
(`seth_test_mirror`), so the kernels stay mirror-symmetric with a descaler. Before the fold of issue #8 these were the
`_sym` twins (now [deprecated aliases](#mirror-symmetry)), and the default descalers summed in ADAM's order, where
$r_\mu$ differed at 33 % to 57 % of the faces of WENO-3 to WENO-9; the two orders differ by at most 3.8 ulps of the
mean $|v|$ (measured).
