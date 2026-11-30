"""Exact-arithmetic helpers shared by SETH's table generators (gen_z_teno_tables.py, gen_weno_js_ldl.py)."""

from __future__ import annotations

import sys
from fractions import Fraction as Fr


def ldl(mat: list[list[Fr]]) -> tuple[list[list[Fr]], list[Fr]]:
    """Exact LDL^T of a symmetric positive semi-definite matrix: mat = L diag(D) L^T, L unit lower-triangular, D >= 0.

    The smoothness indicators are written as sum_i D_i (sum_a L[a][i] u_a)^2: a sum of non-negative terms, so beta >= 0
    in floating point by construction (the upper-triangular form cancels and can round to small negative values,
    which with eps = 1e-40 sends tau/(beta + eps) to -inf: NaN on constant data). A zero pivot (the indicators vanish
    on constants, so one pivot is zero) leaves its column of L zero.
    """
    w = len(mat)
    lo = [[Fr(0)] * w for _ in range(w)]
    d = [Fr(0)] * w
    for i in range(w):
        lo[i][i] = Fr(1)
        d[i] = mat[i][i] - sum(lo[i][j] ** 2 * d[j] for j in range(i))
        if d[i] < 0:
            sys.exit('LDL: negative pivot, the indicator is not positive semi-definite')
        for k in range(i + 1, w):
            num = mat[k][i] - sum(lo[k][j] * lo[i][j] * d[j] for j in range(i))
            if d[i] == 0:
                if num != 0:
                    sys.exit('LDL: zero pivot with a non-zero column')
                lo[k][i] = Fr(0)
            else:
                lo[k][i] = num / d[i]
    for a in range(w):  # exact check: L D L^T == mat
        for c in range(w):
            if sum(lo[a][i] * d[i] * lo[c][i] for i in range(w)) != mat[a][c]:
                sys.exit('LDL: reconstruction differs from the indicator matrix')
    return lo, d
