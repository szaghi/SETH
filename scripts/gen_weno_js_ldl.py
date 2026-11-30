#!/usr/bin/env python3
"""Generate src/lib/seth_weno_js_ldl_tables.F90: the WENO-JS smoothness indicators as sums of squares (issue #11).

The WENO-JS kernels evaluated each indicator as the raw quadratic form IS_k = sum_{a,b} WD(a,b,k) u_a u_b, u_a the
value of cell k-a: terms of size |u|^2 whose difference is the result, so the round-off grows as |u|^2, not as the
indicator. Here each candidate's form is factored exactly, IS_k = sum_i DQ(i,k) (sum_{a>=i} L(a,i,k) u_a)^2, an exact
LDL^T as the WENO-Z/TENO kernels use (seth_tables_exact.ldl): every term is non-negative, and every combination with a
positive pivot annihilates constants, so its round-off is linear in |u|.

The forms are read from this repository's src/lib/seth_weno_js_tables.F90 (WENO<N>_JS_D, exact rationals as written
there; WD(a,b,k) holds the coefficient of u_a u_b for a >= b), and checked in exact rational arithmetic before
anything is written (the script exits non-zero on any failure):

1. L diag(DQ) L^T reconstructs the symmetric matrix of WD's slice exactly (in ldl);
2. every pivot is >= 0; pivots 0..S-2 are > 0 and pivot S-1 is 0 (the constants are the null space), so the kernels
   sum i = 0..S-2 only and the last column of L is never read (WENO-1, one candidate whose weight is 1 whatever its
   indicator, has no term: IS = 0, where the raw form gave u_0^2);
3. every column of L with a positive pivot sums to 0: the combination annihilates constants;
4. the factored form equals the raw form on random rational stencils, every width and candidate.

Usage: gen_weno_js_ldl.py [--check] [output .F90]
  --check  regenerate in memory and compare with src/lib/seth_weno_js_ldl_tables.F90 (exit 1 on any difference).
"""

from __future__ import annotations

import importlib.util
import random
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.dont_write_bytecode = True  # importing the sibling module must not leave scripts/__pycache__ behind
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
_spec = importlib.util.spec_from_file_location('seth_tables_exact', HERE / 'seth_tables_exact.py')
_exact = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_exact)

SOURCE = ROOT / 'src/lib/seth_weno_js_tables.F90'
TARGET = ROOT / 'src/lib/seth_weno_js_ldl_tables.F90'
LITERAL = re.compile(r'(-?\d+)\._R_P(?:/(\d+)\._R_P)?')


def read_wd(text: str, order: int, s: int) -> list[list[list[Fr]]]:
    """WENO<order>_JS_D(0:S-1,0:S-1,0:S-1) as wd[k][a][b] (first index fastest in the reshape)."""
    m = re.search(rf'WENO{order}_JS_D\(0:{s - 1},0:{s - 1},0:{s - 1}\) = reshape\(\[(.*?)\], \[', text, re.S)
    if not m:
        sys.exit(f'WENO{order}_JS_D not found in {SOURCE}')
    vals = []
    body = ' '.join(line.split('!')[0] for line in m.group(1).split('\n'))
    for tok in body.replace('&', ' ').split(','):
        tok = tok.strip()
        if not tok:
            continue
        lm = LITERAL.fullmatch(tok)
        if not lm:
            sys.exit(f'WENO{order}_JS_D: not an exact rational literal: {tok}')
        vals.append(Fr(int(lm.group(1)), int(lm.group(2) or 1)))
    if len(vals) != s ** 3:
        sys.exit(f'WENO{order}_JS_D: {len(vals)} values, {s ** 3} expected')
    wd = [[[Fr(0)] * s for _ in range(s)] for _ in range(s)]
    n = 0
    for k in range(s):
        for b in range(s):
            for a in range(s):
                wd[k][a][b] = vals[n]
                n += 1
    return wd


def symmetric(wdk: list[list[Fr]]) -> list[list[Fr]]:
    """The symmetric matrix of the form sum_{a,b} wdk[a][b] u_a u_b."""
    s = len(wdk)
    return [[(wdk[a][b] + wdk[b][a]) / 2 for b in range(s)] for a in range(s)]


def fstr(x: Fr) -> str:
    """An exact R_P literal when numerator and denominator are exact in R4P too, else the correctly rounded value."""
    if abs(x.numerator) < 2 ** 24 and x.denominator < 2 ** 24:
        return f'{x.numerator}._R_P' if x.denominator == 1 else f'{x.numerator}._R_P/{x.denominator}._R_P'
    return f'{float(x):.16e}_R_P'


def farray(name: str, bounds: str, extents: str, values: list[str], doc: str) -> str:
    rows, row = [], []
    for v in values:  # pack the values by length: free-form lines stay within 132 columns
        if row and len('      ' + ', '.join(row + [v]) + ', &') > 120:
            rows.append(', '.join(row))
            row = []
        row.append(v)
    rows.append(', '.join(row))
    body = ', &\n      '.join(rows)
    return f'real(R_P), parameter :: {name}({bounds}) = reshape([ & !< {doc}\n      {body}], [{extents}])\n'


def factor(order: int, s: int, wd: list[list[list[Fr]]]) -> tuple[list, list]:
    """L[k][a][i], DQ[k][i] of every candidate, checked (module docstring, checks 2-4)."""
    rng = random.Random(order)
    ls, ds = [], []
    if s == 1:  # WENO-1: one candidate, whose weight is 1 whatever its indicator: IS = 0 (no term), L = 1, DQ = 0
        return [[[Fr(1)]]], [[Fr(0)]]
    for k in range(s):
        mat = symmetric(wd[k])
        lo, d = _exact.ldl(mat)  # check 1
        for i in range(s):
            if (i < s - 1 and d[i] <= 0) or (i == s - 1 and d[i] != 0):
                sys.exit(f'WENO{order} candidate {k}: pivot {i} = {d[i]} (expected > 0 below S-1, 0 at S-1)')
            if d[i] > 0 and sum(lo[a][i] for a in range(s)) != 0:
                sys.exit(f'WENO{order} candidate {k}: column {i} does not annihilate constants')
        for _ in range(20):
            u = [Fr(rng.randint(-10 ** 6, 10 ** 6), rng.randint(1, 10 ** 3)) for _ in range(s)]
            raw = sum(wd[k][a][b] * u[a] * u[b] for a in range(s) for b in range(s))
            fac = sum(d[i] * sum(lo[a][i] * u[a] for a in range(i, s)) ** 2 for i in range(s))
            if raw != fac:
                sys.exit(f'WENO{order} candidate {k}: factored form differs from the raw one')
        ls.append(lo)
        ds.append(d)
    return ls, ds


def generate() -> str:
    text = SOURCE.read_text()
    blocks, names = [], []
    for s in range(1, 6):
        order = 2 * s - 1
        ls, ds = factor(order, s, read_wd(text, order, s))
        lvals = [fstr(ls[k][a][i]) for k in range(s) for i in range(s) for a in range(s)]
        dvals = [fstr(ds[k][i]) for k in range(s) for i in range(s)]
        blocks.append(f'! WENO-{order} (S = {s})\n\n')
        blocks.append(farray(f'WENO{order}_JS_L', f'0:{s - 1},0:{s - 1},0:{s - 1}', f'{s},{s},{s}', lvals,
                             'IS_k = sum_i DQ(i,k) (sum_{a>=i} L(a,i,k) u_a)^2, u_a the value of cell k-a') + '\n')
        blocks.append(farray(f'WENO{order}_JS_DQ', f'0:{s - 1},0:{s - 1}', f'{s},{s}', dvals,
                             'pivots DQ(i,k) >= 0, DQ(S-1,k) = 0') + '\n')
        names += [f'WENO{order}_JS_L', f'WENO{order}_JS_DQ']
        print(f'  WENO-{order}: {s} candidates, L D L^T exact, pivots {[str(x) for x in ds[0]]} (candidate 0), '
              'constants annihilated, raw = factored on 20 random stencils each')
    header = '''!< SETH, WENO-JS smoothness indicators as sums of squares (generated: do not edit).
module seth_weno_js_ldl_tables
!< SETH, WENO-JS smoothness indicators as sums of squares (generated: do not edit).
!<
!< Generated by scripts/gen_weno_js_ldl.py from seth_weno_js_tables' `WENO<N>_JS_D` (issue #11): the exact LDL^T of
!< each candidate's quadratic form, checked in rational arithmetic (exact reconstruction, pivots >= 0, the last pivot
!< 0, every combination with a positive pivot annihilating constants). `IS_k = sum_{i=0..S-2} DQ(i,k) (sum_{a>=i}
!< L(a,i,k) u_a)^2` with u_a the value of cell k-a: non-negative by construction, its round-off linear in |u|.
use penf, only : R_P
implicit none
private
'''
    publics = ''.join(f'public :: {n}\n' for n in names)
    return header + publics + '\n' + ''.join(blocks) + 'endmodule seth_weno_js_ldl_tables\n'


def main() -> None:
    args = sys.argv[1:]
    check = '--check' in args
    args = [a for a in args if a != '--check']
    print('checks:')
    out = generate()
    if check:
        if TARGET.read_text() != out:
            sys.exit(f'{TARGET} differs from the regenerated tables')
        print(f'{TARGET.relative_to(ROOT)}: identical to the regenerated tables (5 widths)')
        return
    path = Path(args[0]) if args else TARGET
    path.write_text(out)
    print(f'{path}: 5 widths written')


if __name__ == '__main__':
    main()
