---
title: Single precision
---

# Single precision

SETH computes in one real kind per build, `R_P`. Write your code in `R_P` too, and the same source builds in either
precision:

<<< @/examples/snippets/cookbook_kinds-kinds.F90{fortran}

The documentation's examples are built in double precision:

<<< @/examples/output/cookbook-kinds.txt{text}

For single precision, build the library and your program with the `*-r4` modes, which define `_R_P_IS_R4P` for PENF
and SETH alike:

```bash
fobis build --mode static-gnu-r4      # also static-nvf-r4, static-intel-r4, shared-*-r4
```

What changes: `SETH_TENO_EPS` becomes $10^{-30}$ (the papers' $10^{-40}$ is not a normal R4P number); the weights are
computed as ratios to the smallest indicator, so they do not overflow; data with a large mean needs the descaler, and
a mean subtracted first for the affine-invariant one; schemes of order 6 or more reach R4P's round-off within the
first refinements of a smooth problem. What it costs and buys, measured: [Precision](/guide/precision).

![Speed-up of single over double precision per kernel, on an RTX 4070 and on one i9-13900KF core: 2 to 14 times on the GPU, about 1 on the CPU core](/cookbook/precision.png)

*What R4P buys, kernel by kernel ($t_{R8P}/t_{R4P}$, the medians of [Precision](/guide/precision)'s interleaved runs):
on a consumer GPU, whose double-precision rate is a small fraction of its single-precision one, 2 to 14 times; on a CPU
core, about nothing.*
