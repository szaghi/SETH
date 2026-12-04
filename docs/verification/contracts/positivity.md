# Positivity limiter

| ID | Group | Type | Backends | Figure | Programs |
|---|---|---|---|---|---|
| C7 | Contracts | C | CPU (gfortran, nvfortran, ifx; debug and optimised), GPU | no | `seth_test_positivity`, `seth_test_device`; in use: `seth_vv_test123`, `seth_vv_blast` |

## Case and scope

`seth_positivity_euler` is the positivity-preserving flux limiter of Hu, Adams & Shu (2013) at one face ([Reference](/reference/limiters#positivity-limiter);
llm-wiki high-order-capturing-schemes `methods/positivity-preserving-flux-limiter.md`). It must return a flux whose
one-sided states are admissible, with the largest admissible blending factor, and leave admissible fluxes untouched.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Limited flux | $F = \theta F_{\rm high} + (1 - \theta)F_{\rm low}$, the one-sided states $q_l - \lambda F$, $q_r + \lambda F$ above the floors | [`seth_positivity.F90`](https://github.com/szaghi/SETH/blob/main/src/lib/seth_positivity.F90) |
| $\theta$ | closed form: a ratio for the density, the smallest root of $\rho E - \tfrac12\vert m\vert ^2 - \varepsilon_p\rho/(\gamma - 1)$ for the pressure (the admissible set is convex, so the admissible factors form an interval $[0, \theta^*]$). The roots decide, not the sign of the quadratic at the density bound, where $\rho = \varepsilon_\rho$ makes it a difference of numbers near zero (issue #12: trusting that sign returned $\theta = 0$ where $0.25$ is admissible) | `segment_bound` |
| Rounding guard | the one-sided states of the returned flux are re-checked; a state a few ulp below its floor lowers $\theta$ by relative steps $10^{-15}, 2\cdot10^{-15}, …$ | `seth_positivity_euler` |
| Layout | $q = (\rho, \rho u_1, …, \rho u_d, E)$, `nv` $= 3, 4, 5$; ideal gas | |
| Device rule | no local array sized by `nv` (dimension `SETH_POSITIVITY_NV_MAX` = 5, loops to `nv`): automatic arrays made the first version 333× slower on the GPU ([performance](/guide/performance#device-kernel-rules-arrays-and-loop-extents)) | |

## Setup

`seth_test_positivity` draws random cell pairs (fixed seed): densities and pressures log-uniform in $[10^{-8}, 1]$,
velocities up to 10 (near vacuum: kinetic energy far above the internal one), `nv` $= 3, 4, 5$. The low-order flux
is Lax–Friedrichs, [RUTH](https://github.com/szaghi/RUTH)'s `ruth_euler_llf_speeds` (through
[`seth_vv_ruth.F90`](https://github.com/szaghi/SETH/blob/main/src/tests/seth_vv_ruth.F90), issue #12), with the
maximal speed of the pair and $\lambda = 1/\alpha$ (CFL $\tfrac12$, the limit of Hu, Adams
& Shu); the high-order flux is that flux plus a random perturbation of up to $10\times$ the fluxes' magnitude.
Asserted, every check with the test's own admissibility function so that a defect of the library's cannot hide itself:

| Check | Tolerance |
|---|---|
| $\theta \in [0, 1]$ and $F = \theta F_{\rm high} + (1 - \theta)F_{\rm low}$ | round-off (measured 0) |
| the limited one-sided states admissible ($\rho, p \ge 10^{-13}$) | the round-off of the state as the test evaluates it (see below) |
| $\theta$ maximal: within `TOL_THETA` of the largest factor admissible beyond the round-off of the test's evaluation, found by 60 bisection steps | R8P $10^{-9}$, measured $\le 1.0\cdot10^{-14}$; R4P $10^{-4}$, measured $\le 3.1\cdot10^{-6}$ |
| $\theta = 1$ and $F = F_{\rm high}$ bitwise when $F_{\rm high}$ is admissible beyond round-off | bitwise |
| $\theta = 0$ and $F = F_{\rm low}$ when even $F_{\rm low}$ fails ($\lambda$ ten times too large) | bitwise |
| the Lax–Friedrichs flux admissible at CFL $\tfrac12$ (the premise, Hu, Adams & Shu eq. 13), $\rho, p \ge 0$ | the round-off of the state |
| `seth_euler_admissible` agrees with the test's own check | exact |
| issue #12's two pairs (`nv` = 3): maximal and admissible, as above | as above; the limiter before the fix fails them in R4P (gfortran, ifx, nvfortran, OpenACC) |

The kernel guarantees its floors on the one-sided states as it evaluates them. The test evaluates them again, and
with nvfortran `-fast` the two evaluations differ (a fused multiply-add) by $\epsilon(|q| + |\lambda f|)$; near vacuum
the pressure of the test's state then falls up to $8\cdot10^{-16}$ below the floor, and in one case of 60 000 (density
$10^{-7}$ at $|u| = 400$, next to a cell $10^9$ times denser) to $-10^{-12}$. The check allows that round-off
(`adm_ro`); the [Reference](/reference/limiters#positivity-limiter) says what it means for the choice of the floors.

Three checks compare a state on its floor, where that round-off decides the answer, and use the same allowance with
the other sign where an exact answer is required: maximality is measured against the largest factor whose states
are admissible *beyond* round-off, $\theta = 1$ is required only for a flux admissible beyond it, and the premise
(states exactly on the boundary at CFL $\tfrac12$) holds to it. Against the plain condition, in R4P, the same
evaluation repeated disagreed on about 1950 of 20 000 premises (nvfortran `-fast`), and maximality gaps of
$3.8\cdot10^{-3}$ (gfortran) appeared on a kernel that is maximal (issue #12). The R4P measurements: 21 seeds,
tests-gnu-r4, tests-gnu-debug-r4, tests-intel-r4, tests-nvf-r4 and tests-nvf-oac-r4, after the fix of `segment_bound`;
before it, the same seeds gave maximality gaps of $1.5\cdot10^{-3}$, $3.6\cdot10^{-2}$ and $0.25$ (`nv` = 3).

About 26 000 limited cases per run (8 300–9 100 per layout); seeds 1006 (default), 7, 99, 12345 checked.

`seth_test_device` runs the kernel inside an OpenACC loop on 4096 pairs per layout (`nv` = 3, 5) against the host:
$\theta$ and $F$ within $10^{-10}$ (the closed form's square root and the multiply-adds may round differently),
every device flux admissible (to the same round-off). On the WSL RTX 4070, 2026-11-15: worst difference $4.1\cdot10^{-14}$, 2228 and 1866 of
4096 bitwise.

## In use

The verification harness limits with the kernel ([Sod](../shocks/sod#models-and-numerics)). On the
[123 problem](../shocks/test123) and the [blast wave](../shocks/blast) every scheme, which without a limiter often loses
positivity, completes the run; on smooth flows ([Euler order](../accuracy/euler-order)) and on Sod and Lax the limiter
never acts (asserted).

## Mutation testing

Four mutants of the kernel (the pressure quadratic, the density bound, the pressure floor, a one-sided state) are
each caught ([C6](./mutation)).
