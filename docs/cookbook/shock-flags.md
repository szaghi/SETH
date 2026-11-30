---
title: Flag the shocks
---

# Flag the shocks

The `_wr` kernels of WENO-JS also return the weights ratios $\min_k \omega_k/d_k$ of the two states: near 1 where the
nonlinear weights are close to the linear ones, toward 0 where the scheme dropped a candidate. They cost nothing more
than the reconstruction, and flag the faces near a discontinuity: for a limiter, a hybrid's switch, or a refinement
criterion.

<<< @/examples/snippets/cookbook_schemes-flags.F90{fortran}

<<< @/examples/output/cookbook-flags.txt{text}

![A sine with a step on 40 cells and the weights ratios of WENO5-JS at every face, the flagged faces shaded](/cookbook/shock-flags.png)

*Top: the field. Bottom: the weights ratios of the two states; a face is flagged when the smaller is below 0.5. On the smooth sine they stay above 0.9.*

On a sine of 40 cells with a step, the faces whose stencils cross one of the two jumps are flagged, and no face of
the smooth sine. The threshold is yours; the ratios are continuous, so a blend can use them directly. The dedicated
sensors ([Sensors](/reference/sensors)) are cheaper when the nonlinear kernel is not called anyway.
