# Properties and invariances

| ID | Group | Type | Backends | Figure | Programs |
|---|---|---|---|---|---|
| C2 | Contracts | C | CPU (gfortran, nvfortran, ifx; debug and optimised) | no | `seth_test_properties`, `seth_test_weno_js_eno`, `seth_test_wenoz`, `seth_test_teno`, `seth_test_registry`, `seth_test_mirror`, `seth_test_cancellation` |

## Case and scope

The invariances every scheme must have whatever its data, checked on every scheme of the registry (24: the
reconstructions and the interpolations), on random stencils from a fixed, printed seed (`SETH_TEST_SEED` overrides
it).

## Setup and results

| Property | Check | Tolerance |
|---|---|---|
| Exactness | polynomials of degree below the narrowest candidate are reproduced whatever the weights (cell averages for reconstructions, point values for interpolations) | 64 ε of the data |
| Constants | a constant stencil returns the constant | 16 ε |
| Translation | $R(v + c) = R(v) + c$ (the indicators are blind to constants) | $10^{-11}(\vert c\vert  + \max\vert v\vert )$ |
| Mirror | $v_m(m) = v_p(1-m)$ gives $r_m = r_p$ | bitwise for WENO-JS, WENO-Z and TENO; $10^{-11}$ for the centred WENO (its blend ties to rounding) |
| Power-of-2 scaling | $R(2^k v) = 2^k R(v)$ | bitwise for WENO-Z, TENO and scale-invariant WENO-JS; plain WENO-JS is asserted **not** scale invariant (its absolute ε) |
| Robustness | the zero stencil, and magnitudes from $10^{-200}$ to each scheme's limit, give finite states within the data's range ($10^{140}$; plain WENO-JS $10^{30}$, as $(\varepsilon + IS)^{w}$ overflows near $10^{38}$–$10^{77}$) | debug builds trap overflow, invalid, zero divide |
| ENO | a unit step at every cell boundary of the stencil, both orientations, stays in $[0, 1]$ | $10^{-6}$ (WENO-JS, WENO-Z: the crossing candidates keep weights of $O(\varepsilon^{w})$); $10^{-12}$ (TENO: they are cut) |
| Large jump | a step of $10^{30}$ stays finite and within $[0, 10^{30}]$ (TENO's normalised $\chi$ avoids $\gamma^6$ overflow) | round-off |
| Linear scheme | TENO on smooth data returns $\sum_k d_k q_k$ | 4 ε |
| Registry | every kernel dispatched, names unique, `_wr` kernels give the plain kernels' states bitwise, weights ratios in $[0, 1]$ | bitwise |

All hold for every scheme, the six WENO-Z and TENO interpolations included.

## Mirror symmetry, bit for bit

The mirror row above takes one stencil and its mirror as the two biases of one face. `seth_test_mirror` checks what a
mirror-symmetric problem needs at a face and at its image: with vp' = mirror(vm) and vm' = mirror(vp), mirror(v)(m)
= v(1-m), the image's left state and weights ratio must equal the face's right ones, and the other way round, bit for
bit. A client that switches on the weights ratio (ADAM's flux-correction sensor, `min_k w_k/d_k >= tau`) decides
differently at a face and its image when they differ: ADAM's MHD rotor lost its symmetry that way
([szaghi/adam#154](https://github.com/szaghi/adam/issues/154), [issue #8](https://github.com/szaghi/SETH/issues/8)).

Ramps $1 + 0.01m + a(x - 1/2)$ with $x$ uniform in $[0, 1)$, vp and vm drawn independently, $2.5\times10^5$ per
amplitude $a = 1, 10^{-3}, 10^{-6}, 10^{-9}$. Every kernel listed is checked: any mismatch fails the test.

| Kernels | Ratios that differ | States that differ |
|---|---|---|
| WENO-JS 1-9, reconstructions and interpolations | 0 | 0 |
| WENO-Z5, TENO5 and their interpolations (controls) | 0 | 0 |

0 mismatches in `tests-gnu` (gfortran 16.2 `-O3`), `tests-gnu-r4` (R4P) and `tests-nvf` (nvfortran 26.9); on the
device, `seth_test_device` checks the same symmetry for the ten `_wr` kernels in `tests-nvf-oac`
([C5](/verification/contracts/device)). The WENO-JS kernels pack the right-biased values mirrored and evaluate both
states with the left state's tables and order ([WENO-JS](/reference/weno-js#mirror-symmetry)), as WENO-Z and TENO
always did.

With a descaler ($r_\mu \ne 1$) the symmetry also needs $r_\mu$ equal at the face and at its image: both descalers
sum in an order the mirror maps onto itself ([WENO-JS, descalers](/reference/weno-js#descalers)). The WENO-JS kernels
with $r_\mu$ from each, the same $10^6$ stencils, checked:

| Descaler | $r_\mu$ differs | Ratios that differ | States that differ |
|---|---|---|---|
| `seth_weno_descaling` ($\sigma = 1$), `seth_weno_descaling_ai` | 0 | 0 | 0 |

**Before the fold** (issue #8 up to step 2.4, D1 = A, gfortran 16.2 `-O3`): the default WENO-JS kernels kept ADAM's
order, evaluating the right state on its own row of tables, so the image's candidates were summed in the reverse
order; the test reported them without failing, and checked the `_sym` twins, then at 0 as every kernel is now.

| Kernels (reported) | Ratios that differed | Largest relative difference (ratio) | States that differed |
|---|---|---|---|
| WENO-JS 1 | 0 | 0 | 0 |
| WENO-JS 3 | 0 % ($a = 10^{-9}$, the indicators below ε) to 75 % | $1.1\times10^{-10}$ | up to 38 % |
| WENO-JS 5, 7, 9 | 99.98 % to 100 % | $5.9\times10^{-9}$, $1.1\times10^{-8}$, $1.3\times10^{-8}$ | 73 % to 100 % |

In R4P the default WENO-5's ratios differed by up to 0.99 relative and its states by $5\times10^{-5}$: the
indicators' quadratic form cancelled in single precision. The default descalers summed in ADAM's order too; with them
the `_sym` kernels' $r_\mu$ differed at 33 % (WENO-3) to 51 % (WENO-9) of the faces (`seth_weno_descaling`,
$\sigma = 1$) and 39 % to 57 % (`seth_weno_descaling_ai`), their ratios at 28 % to 56 %, their states at 15 % to 38 %.
The `_sym` names are now [deprecated aliases](/reference/weno-js#mirror-symmetry) of the default kernels and descalers.

## Indicators of v + C: cancellation

A smoothness indicator does not see constants: $IS(v + C) = IS(v)$ exactly, and the states move by $C$.
`seth_test_cancellation` ([issue #11](https://github.com/szaghi/SETH/issues/11)) measures how far the WENO-JS kernels
are from it in floating point: 2000 smooth stencils ($\sin(0.3m + \varphi)$) and 2000 rough ones (uniform in
$[-1, 1)$), each with an offset $C$ applied exactly ($v' = (v + C) - C$, $w = v' + C$, so any difference is the
kernel's own round-off). The indicators come from the library's body compiled with a test switch (`SETH_IS`), whose
states are checked bitwise against the library kernels'.

The raw quadratic form $\sum_{a,b} W_D(a,b)\, u_a u_b$ adds terms of size $C^2$ whose difference is the indicator.
gfortran 16.2 `-O3`, the error $\max_k |IS_k(w) - IS_k(v')| / \sum_k IS_k(v')$ (worst width, both states):

| $C$ | $10^2$ | $10^4$ | $10^8$ |
|---|---|---|---|
| R8P, raw form | $3.6\times10^{-8}$ | $4.0\times10^{-4}$ | $4.3\times10^{4}$, 39 535 negative indicators |
| R4P ($C = 10, 10^2, 10^3$), raw form | $0.19$ | $19$ | $2.0\times10^{3}$, 27 261 negative |

Since issue #11 the kernels evaluate the indicators as sums of squares, the exact $LDL^T$ of the same forms
([WENO-JS](/reference/weno-js#smoothness-indicators)): each factor annihilates constants, so the round-off grows as
$|C|\,|\Delta v|$. The same stencils:

| $C$ | $10^2$ | $10^4$ | $10^8$ |
|---|---|---|---|
| R8P, sums of squares | $9.6\times10^{-13}$ | $1.1\times10^{-10}$ | $9.7\times10^{-7}$, none negative |
| R4P ($C = 10, 10^2, 10^3$), sums of squares | $8.8\times10^{-5}$ | $8.5\times10^{-4}$ | $6.3\times10^{-3}$, none negative |

The error is linear in $C$: at most $48.5\,\varepsilon(1 + |C|)$ in R8P and $70\,\varepsilon(1 + |C|)$ in R4P
(gfortran), asserted below $128\,\varepsilon(1 + |C|)$ (`CANCEL_TOL_IS`); the states move from $r(v) + C$ by at most
$16\,\varepsilon(1 + |C|)$, asserted below 64, where the expanded form's reached $1.7\times10^{9}$. WENO-3's
indicators are exact on these offsets (one factor, $v_1 - v_0$). Before step 1.3 the test asserted that it saw the
expanded form's defect (above $10^{-8}$ at $C = 10^4$ in R8P, $10^{-4}$ at $C = 10^2$ in R4P).
