#!/usr/bin/env python3
"""Mutation testing of SETH's test suite: does every test-worthy defect make some test fail?

Each mutant changes one thing in a scratch copy of the tree (a coefficient of a generated table, a weight, a tau
coefficient, the TENO cutoff or power, the WENO-JS exponent, the mirroring, the descaler, the weights ratio, the use
of eps, the interpolation tables and their wiring, the positivity limiter), the tests are rebuilt (--force-compile)
and run with scripts/run_tests.sh, and the mutant is *killed* when at least one test fails. A surviving mutant is a
defect the suite cannot see: the report lists them.

Usage (from the repository root, with fobis and the compilers of the mode on PATH, PENF fetched):

    python3 scripts/mutation_test.py [--mode tests-gnu] [--workdir DIR] [--only NAME ...]

The working tree is never modified: the copy goes to --workdir (default: a new temporary directory). Exit status 0
when every mutant is killed, 1 otherwise.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

# (name, file, anchor, old, new): replace the first `old` after `anchor` (the anchor itself when old == anchor). Anchor
# in code, never in a comment: a mutated comment is an equivalent mutant (z-teno-mirror once survived that way).
MUTANTS = [
    ('js5-face-coefficient', 'src/lib/seth_weno_js_tables.F90', 'WENO5_JS_P(', '11._R_P/6._R_P', '11.000001_R_P/6._R_P'),
    ('js5-linear-weight', 'src/lib/seth_weno_js_tables.F90', 'WENO5_JS_A(', '0.1_R_P', '0.10001_R_P'),  # row 2 (#8 2.4)
    ('js7-indicator', 'src/lib/seth_weno_js_tables.F90', 'WENO7_JS_D(', '2107._R_P', '2108._R_P'),
    ('js3-interp-weight', 'src/lib/seth_weno_js_tables.F90', 'WENO3_JS_INTERP_A(', '1._R_P/4._R_P', '0.2501_R_P'),
    ('js-exponent-s3', 'src/lib/seth_weno_js_body.INC', 'case(3)', 'bp = b*(b*b)', 'bp = b*b'),
    ('js-mirror', 'src/lib/seth_weno_js_body.INC', 'v(1,m) = vm(1-m)', 'v(1,m) = vm(1-m)', 'v(1,m) = vm(m)'),
    ('js-eps-ignored', 'src/lib/seth_weno_js_body.INC', 'b = eps + ', 'b = eps + ', 'b = 1.e-6_R_P + '),
    ('js-weights-ratio', 'src/lib/seth_weno_js_body.INC', 'wr(f) = min(', 'wr(f) = min(', 'wr(f) = max('),
    ('descaling-ai-mean', 'src/lib/seth_descaling.F90', 'mu = mu + (abs(vp(m) - avp)', 'abs(vp(m) - avp)', 'abs(vp(m))'),
    ('mp-curvature', 'src/lib/seth_mp.F90', 'lc = c + 0.5_R_P*(c - b)', '(4._R_P/3._R_P)*m4m', '(1._R_P/3._R_P)*m4m'),
    ('mp-median', 'src/lib/seth_mp.F90', 'v = max(vmin, min(v, vmax))', 'v = max(vmin, min(v, vmax))', 'v = min(v, vmax)'),
    ('linear5-row', 'src/lib/seth_z_teno_tables.F90', 'LIN5_C(-2:2)', '47._R_P/60._R_P', '0.7834_R_P'),
    ('sensor-lcr-second-difference', 'src/lib/seth_sensors.F90', 'a = abs(rmu*(v(j) - v(j-1))) + abs(', 'abs(rmu*(v(j) - 2._R_P*v(j-1) + v(j-2)))', '0._R_P*v(j-2)'),
    ('sensor-teno-power', 'src/lib/seth_sensors.F90', 'g(k) = (g(k)*g(k))*(g(k)*g(k))*(g(k)*g(k))', 'g(k) = (g(k)*g(k))*(g(k)*g(k))*(g(k)*g(k))', 'g(k) = (g(k)*g(k))*(g(k)*g(k))'),
    ('kep-pressure-work', 'src/lib/seth_kep_body.INC', '0.5_R_P*(w(1+d,c)*w(5,r) + w(1+d,r)*w(5,c))', 'w(1+d,c)*w(5,r) + w(1+d,r)*w(5,c)', 'w(1+d,c)*w(5,c) + w(1+d,r)*w(5,r)'),
    ('kep-coefficient', 'src/lib/seth_kep.F90', 'A(NL) = [0.75_R_P', '-0.15_R_P', '-0.1501_R_P'),
    ('ducros-compression-sign', 'src/lib/seth_shock_sensors.F90', 'psi = max(-th/', 'psi = max(-th/', 'psi = max(th/'),
    ('descaling', 'src/lib/seth_descaling.F90', 'mu = mu + (abs(vp(m))', 'mu = mu + (abs(vp(m))',
     'mu = mu + (abs(vp(m+1))'),
    ('teno6-linear-weight', 'src/lib/seth_z_teno_tables.F90', 'TENO6_D(0:3)', '9._R_P/20._R_P', '0.451_R_P'),
    ('cen4-row', 'src/lib/seth_z_teno_tables.F90', 'CEN4_C(-1:2)', '7._R_P/12._R_P', '0.5834_R_P'),
    ('cen6-row', 'src/lib/seth_z_teno_tables.F90', 'CEN6_C(-2:3)', '37._R_P/60._R_P', '0.6167_R_P'),
    ('cen8-row', 'src/lib/seth_z_teno_tables.F90', 'CEN8_C(-3:4)', '29._R_P/840._R_P', '0.0346_R_P'),
    ('weno-c-blend-max', 'src/lib/seth_weno_c.F90', 'first = n1*d2 >= n2*d1', '>=', '<='),
    ('weno-c-blend-rmu', 'src/lib/seth_weno_c.F90', 'i0 = (rmu*(b - a))**2', '(rmu*(b - a))**2', '(b - a)**2'),
    ('weno-c-blend-first-pair', 'src/lib/seth_weno_c.F90', 'n1 = abs(i1 - i0)', 'abs(i1 - i0)', '0._R_P'),
    ('teno5-az-tau', 'src/lib/seth_z_teno_tables.F90', 'TENO5_AZ_TC(0:2)', '-2._R_P', '-1._R_P'),
    ('teno5-az-cutoff', 'src/lib/seth_z_teno_body.INC', 'min(ct, (tau*rmu)*rmu)', 'min(ct, (tau*rmu)*rmu)', 'ct'),
    ('teno8-linear-weight', 'src/lib/seth_z_teno_tables.F90', 'TENO8_D(0:5)', '0.4130855804023061_R_P', '0.4131855804023061_R_P'),
    ('teno8-tau', 'src/lib/seth_z_teno_tables.F90', 'TENO8_TC(0:5)', '-2._R_P/3._R_P', '-0.6_R_P'),
    ('teno-a-sensor-min', 'src/lib/seth_z_teno_body.INC', 'etamin = min(etamin, eta)', 'etamin = min(etamin, eta)', 'etamin = max(etamin, eta)'),
    ('teno-a-exponent', 'src/lib/seth_z_teno_body.INC', 'ct = POW10(', 'a1 - a2*(1._R_P - gg)', 'a1 - a2*gg'),
    ('teno5-opt-linear-weight', 'src/lib/seth_z_teno_tables.F90', 'TENO5_OPT_D(0:2)', '11._R_P/20._R_P', '0.5501_R_P'),
    ('teno6-tau', 'src/lib/seth_z_teno_tables.F90', 'TENO6_TC(0:3)', '-2._R_P/3._R_P', '-0.6_R_P'),
    ('teno6-indicator-pivot', 'src/lib/seth_z_teno_tables.F90', 'TENO6_DQ(0:3,0:3)', '4._R_P/3._R_P', '1.4_R_P'),
    ('wenoz5-tau', 'src/lib/seth_z_teno_tables.F90', 'WENOZ5_TC(0:2)', '1._R_P, 0._R_P, -1._R_P',
     '1._R_P, -1._R_P, 0._R_P'),
    ('z-exponent-p2', 'src/lib/seth_z_teno_body.INC', 'case(2)', 'x = x*x', 'x = x*x*x'),
    ('z-teno-mirror', 'src/lib/seth_z_teno_body.INC', 'do m=LO, UMAX\n            st(m) = vm', 'st(m) = vm(1-m)',
     'st(m) = vm(-m)'),
    ('teno-cutoff-10x', 'src/lib/seth_z_teno_body.INC', 'if (g(k)/x >= ct)', 'if (g(k)/x >= ct)',
     'if (g(k)/x >= 10._R_P*ct)'),
    ('teno-power-4', 'src/lib/seth_z_teno_body.INC', 'g(k) = (g(k)*g(k))*(g(k)*g(k))*(g(k)*g(k))',
     'g(k) = (g(k)*g(k))*(g(k)*g(k))*(g(k)*g(k))', 'g(k) = (g(k)*g(k))*(g(k)*g(k))'),
    ('teno-global-indicator-off', 'src/lib/seth_z_teno_body.INC', 'tau = tau + TG*betag', 'tau = tau + TG*betag',
     'tau = tau + 0._R_P*betag'),
    # the interpolations (2026-11-15): a weight, a face coefficient, and a kernel wired to the reconstruction tables
    ('teno6-interp-weight', 'src/lib/seth_z_teno_tables.F90', 'TENO6_INTERP_D(0:3)', '15._R_P/32._R_P', '0.469_R_P'),
    ('wenoz5-interp-coefficient', 'src/lib/seth_z_teno_tables.F90', 'WENOZ5_INTERP_P(0:2,0:2)', '15._R_P/8._R_P',
     '15.0001_R_P/8._R_P'),
    ('teno5-interp-uses-recon-p', 'src/lib/seth_teno.F90', 'seth_teno5_interp(vp', 'CP(0:MAXW-1,0:NC-1) = TENO5_INTERP_P',
     'CP(0:MAXW-1,0:NC-1) = TENO5_P'),
    # the positivity limiter (2026-11-15): the pressure quadratic, the density bound, the floor, a one-sided state
    ('positivity-pressure-quadratic', 'src/lib/seth_positivity.F90', 'qb = s0(1)*d(nv)',
     '- sd - kappa*d(1)', '+ sd - kappa*d(1)'),
    ('positivity-density-bound', 'src/lib/seth_positivity.F90', 'if (s1(1) < eps_rho) t =',
     't = (s0(1) - eps_rho)/(s0(1) - s1(1))', 't = 0.5_R_P*(s0(1) - eps_rho)/(s0(1) - s1(1))'),
    ('positivity-pressure-floor', 'src/lib/seth_positivity.F90', 'ok = (gamma - 1._R_P)*(q(nv)', '>= eps_p',
     '>= 0._R_P'),
    ('positivity-right-state', 'src/lib/seth_positivity.F90', 'b0(k) = qr(k) + lam*f_low(k)',
     'b0(k) = qr(k) + lam*f_low(k)', 'b0(k) = qr(k) - lam*f_low(k)'),
    # issue #6: the flag kernel (the bit weights of the mask, the cell's stencil read mirrored)
    ('teno5-mask-bit-weights', 'src/lib/seth_z_teno_body.INC', 'if (wgt(k) > 0._R_P) mk = mk + 2_I4P**k', '2_I4P**k', '2_I4P**(NC-1-k)'),
    ('teno5-mask-bit-values', 'src/lib/seth_z_teno_body.INC', 'if (wgt(k) > 0._R_P) mk = mk + 2_I4P**k', '2_I4P**k', '(k + 1_I4P)'),
    ('teno5-mask-stencil-mirror', 'src/lib/seth_z_teno_body.INC', 'st(m) = v(m)', 'st(m) = v(m)', 'st(m) = v(-m)'),
    # issue #6: the detectors (one mutant per term of Liang et al. 2022, Eqs. 24 and 32 and Takagi's Eq. 20, per branch of
    # zeta, Eq. 17, and the right state's masks)
    ('dr-c1-far-left', 'src/lib/seth_nonpoly.F90', 'c1 = (up(-3) .or. ', 'up(-3) .or. ', ''),
    ('dr-c1-centre', 'src/lib/seth_nonpoly.F90', 'c1 = (up(-3)', '.and. z(0) == 0 .and. (dn(1)', '.and. z(0) /= 2 .and. (dn(1)'),
    ('dr-c1-right', 'src/lib/seth_nonpoly.F90', 'c1 = (up(-3)', '(dn(1) .or. dn(2))', '(dn(1))'),
    ('dr-c2-left', 'src/lib/seth_nonpoly.F90', 'c2 = (up(-2)', '(up(-2) .or. up(-1))', '(up(-1))'),
    ('dr-c2-centre', 'src/lib/seth_nonpoly.F90', 'c2 = (up(-2)', 'z(0) == 1 .and. z(1) == -1)', 'z(0) == 1)'),
    ('dr-c2-right', 'src/lib/seth_nonpoly.F90', 'c2 = (up(-2)', ') .and. dn(2)', ')'),
    ('dr-l2-left', 'src/lib/seth_nonpoly.F90', 'if ((up(-2) .and. up(-1))', 'up(-2) .and. up(-1)', 'up(-2) .or. up(-1)'),
    ('dr-l2-right', 'src/lib/seth_nonpoly.F90', 'if ((up(-2) .and. up(-1))', 'dn(1) .and. dn(2)', 'dn(1) .or. dn(2)'),
    ('dr-l2-second-condition', 'src/lib/seth_nonpoly.F90', 'if ((up(-2) .and. up(-1))', 'z(0) == 1 .and. z(1) == -1 .and. dn(2)', '.false.'),
    ('dr-upwind-set', 'src/lib/seth_nonpoly.F90', 'up(c) = z(c) == 1 .or. z(c) == 2', 'up(c) = z(c) == 1 .or. z(c) == 2', 'up(c) = z(c) == 1'),
    ('dr-downwind-set', 'src/lib/seth_nonpoly.F90', 'dn(c) = z(c) == -1 .or. z(c) == 2', 'dn(c) = z(c) == -1 .or. z(c) == 2', 'dn(c) = z(c) == -1'),
    ('dr-right-state', 'src/lib/seth_nonpoly.F90', 'lm = dr_level(mm)', 'lm = dr_level(mm)', 'lm = dr_level(mp)'),
    ('zeta-both-cut', 'src/lib/seth_nonpoly.F90', 'if (d2 == 0 .and. d1 == 0) then', 'z = 2', 'z = 1'),
    ('zeta-downwind-cut', 'src/lib/seth_nonpoly.F90', 'elseif (d1 == 0 .and. d2 == 1) then', 'z = 1', 'z = 0'),
    ('zeta-upwind-cut', 'src/lib/seth_nonpoly.F90', 'elseif (d2 == 0 .and. d1 == 1) then', 'z = -1', 'z = 0'),
    ('zeta-none-cut', 'src/lib/seth_nonpoly.F90', 'elseif (d2 == 0 .and. d1 == 1) then', 'z = 0', 'z = 2'),
    ('thinc-upwind-range', 'src/lib/seth_nonpoly.F90', 'do c=-3, -1', 'do c=-3, -1', 'do c=-2, -1'),
    ('thinc-downwind-range', 'src/lib/seth_nonpoly.F90', 'do c=1, 3', 'do c=1, 3', 'do c=1, 2'),
    ('thinc-centre', 'src/lib/seth_nonpoly.F90', 'if (up .and. z(0) == 0 .and. dn) l = 1', ' .and. z(0) == 0', ''),
    ('thinc-right-state', 'src/lib/seth_nonpoly.F90', 'lm = thinc_level(mm)', 'lm = thinc_level(mm)', 'lm = thinc_level(mp)'),
    # issue #6: the overrides (the steepness levels, the guard, its sign and rmu, THINC's beta/2 and the mirror)
    ('dr-steepness-levels-swapped', 'src/lib/seth_nonpoly.F90', 'if (lp > 0) rp = dr_face(', 'merge(t2, t1, lp > 1)', 'merge(t1, t2, lp > 1)'),
    ('dr-guard-removed', 'src/lib/seth_nonpoly.F90', 'pure function dr_face(', '<= SETH_NONPOLY_GUARD', '<= -1._R_P'),
    ('dr-guard-sign', 'src/lib/seth_nonpoly.F90', 'pure function dr_face(', '(rmu*(fp1 - fi))*(rmu*(fi - fm1))', '-(rmu*(fp1 - fi))*(rmu*(fi - fm1))'),
    ('dr-guard-rmu', 'src/lib/seth_nonpoly.F90', 'pure function dr_face(', '(rmu*(fp1 - fi))*(rmu*(fi - fm1))', '(fp1 - fi)*(fi - fm1)'),
    ('thinc-guard-removed', 'src/lib/seth_nonpoly.F90', 'pure function thinc_face(', '<= SETH_NONPOLY_GUARD', '<= -1._R_P'),
    ('thinc-half-beta', 'src/lib/seth_nonpoly.F90', 'pure function thinc_face(', 't = tanh(0.5_R_P*beta)', 't = tanh(beta)'),
    ('thinc-right-state-mirror', 'src/lib/seth_nonpoly.F90', 'if (lm > 0) rm = thinc_face(', 'thinc_face(vm(2), vm(1), vm(0)', 'thinc_face(vm(0), vm(1), vm(2)'),
    ('dr-right-state-mirror', 'src/lib/seth_nonpoly.F90', 'if (lm > 0) rm = dr_face(', 'dr_face(vm(2), vm(1), vm(0)', 'dr_face(vm(-1), vm(0), vm(1)'),
    # issue #6: the early exit of the self-contained kernels (THINC's downwind range)
    ('early-exit-thinc-downwind', 'src/lib/seth_nonpoly.F90', 'if (c == 3 .and. .not.thinc) exit', 'if (c == 3 .and. .not.thinc) exit', 'if (c == 3) exit'),
    # issue #6 completion (2026-11-18): the bodies of the composites (the right state's mirrored data in seth_teno5_dr,
    # the RBF states of seth_teno5_rbf_dr) and a coefficient of the polynomial rows (NP_RBF_P, the pair (1,0,1))
    ('dr-composite-right-mirror', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_dr(', 'w(m) = vm(1-m)', 'w(m) = vm(m)'),
    ('rbf-dr-base-states', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_rbf_dr(', 'call seth_teno5_rbf(a, b, eps, ct, cr, s1, s2, rp, rm)', 'call seth_teno5(a, b, eps, ct, rp, rm)'),
    ('st-p-table', 'src/lib/seth_nonpoly_tables.F90', 'NP_RBF_P(-2:2,0:7)', '-5._R_P/12._R_P', '-5.000001_R_P/12._R_P'),
    # issue #6 step 2.6: the stored-mask pair (the mirror of pass 1, the detector and the base states of pass 2, the
    # right state's masks)
    ('stored-face-masks-mirror', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_face_masks(', 'w(m) = vm(1-m)', 'w(m) = vm(m)'),
    ('stored-thinc-detector', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_thinc_stored(', 'call seth_thinc_detect(mp, mm, lp, lm)', 'call seth_dr_detect(mp, mm, lp, lm)'),
    ('stored-rbf-dr-base-states', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_rbf_dr_stored(', 'call seth_teno5_rbf(vp, vm, eps, ct, cr, s1, s2, rp, rm)', 'call seth_teno5(vp, vm, eps, ct, rp, rm)'),
    ('stored-dr-right-masks', 'src/lib/seth_nonpoly.F90', 'pure subroutine seth_teno5_dr_stored(', 'call seth_dr_detect(mp, mm, lp, lm)', 'call seth_dr_detect(mp, mp, lp, lm)'),
    # issue #6: stencil targeting and the RBF fluxes (the row by mask, the sign of the s^2 rows, the sensor's c_r, its
    # node range and s2, a coefficient of the generated C rows)
    ('st-row-by-mask', 'src/lib/seth_z_teno_body.INC', 'r(side) = r(side) + ROWP(m,mr)*st(m)', 'ROWP(m,mr)', 'ROWP(m,7)'),
    ('rbf-c-sign', 'src/lib/seth_z_teno_body.INC', '(ROWP(m,mr) + sr*ROWC(m,mr))', '+ sr*ROWC', '- sr*ROWC'),
    ('rbf-sensor-cr', 'src/lib/seth_z_teno_body.INC', '! the sensor of Liang & Fu 2024', 'etamin/cr', 'etamin/(2._R_P*cr)'),
    ('rbf-sensor-nodes', 'src/lib/seth_z_teno_body.INC', '! the sensor of Liang & Fu 2024', 'do m=-1, 1', 'do m=0, 1'),
    ('rbf-s2-dropped', 'src/lib/seth_z_teno_body.INC', 'sr = s1 + s2*(1._R_P - gg)', 'sr = s1 + s2*(1._R_P - gg)', 'sr = s1'),
    ('rbf-c-table', 'src/lib/seth_nonpoly_tables.F90', '-5._R_P/4._R_P', '1._R_P/5._R_P', '1._R_P/4._R_P'),  # mask 7's row
]


def run(cmd: list[str], cwd: Path, timeout: int = 3600) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)


def failing_tests(work: Path, mode: str) -> tuple[bool, list[str]]:
    """Build the tests; return (built, names of the failing test programs)."""
    # --force-compile: FoBiS does not rebuild the dependents of a changed cpp #include (the kernels' .INC bodies), so
    # an incremental build would keep a stale mutant compiled in, or miss a new one
    b = run(['fobis', 'build', '--mode', mode, '--force-compile'], work)
    if b.returncode != 0 or 'Error' in b.stdout and 'error' in b.stdout.lower() and not (work / 'exe').exists():
        return False, []
    t = run(['bash', 'scripts/run_tests.sh'], work)
    # the report lines of run_tests.sh: '  FAIL  <name> (<reason>)' (a test's own 'FAILED: ...' messages are not)
    failed = [line.split()[1].split('/')[-1] for line in t.stdout.splitlines()
              if line.split()[:1] in (['FAIL'], ['XPASS'])]
    if t.returncode != 0 and not failed:
        failed = ['(run_tests.sh failed)']
    return True, failed


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--mode', default='tests-gnu')
    ap.add_argument('--workdir', type=Path)
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    repo = Path.cwd()
    work = args.workdir or Path(tempfile.mkdtemp(prefix='seth-mutants-'))
    if work.exists():
        shutil.rmtree(work)
    files = run(['git', 'ls-files'], repo).stdout.split() + run(['git', 'ls-files', '--others', '--exclude-standard'],
                                                                repo).stdout.split()
    for f in files:
        dst = work / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / f, dst)
    shutil.copytree(repo / 'src/third_party/PENF', work / 'src/third_party/PENF')
    built, failed = failing_tests(work, args.mode)
    if not built or failed:
        print(f'baseline is not green ({failed}): fix the suite first')
        return 1
    print(f'baseline green in {work}')
    survivors = []
    for name, rel, anchor, old, new in MUTANTS:
        if args.only and name not in args.only:
            continue
        path = work / rel
        original = path.read_text()
        i = original.find(anchor)
        j = original.find(old, i) if i >= 0 else -1
        if i < 0 or j < 0:
            print(f'{name:28s} NOT APPLIED (anchor or text not found)')
            survivors.append(name)
            continue
        path.write_text(original[:j] + new + original[j + len(old):])
        built, failed = failing_tests(work, args.mode)
        path.write_text(original)
        if not built:
            print(f'{name:28s} does not build (invalid mutant)')
            survivors.append(name)
        elif failed:
            print(f'{name:28s} killed by {", ".join(sorted(set(failed)))}')
        else:
            print(f'{name:28s} SURVIVED')
            survivors.append(name)
        sys.stdout.flush()
    print(f'{len(MUTANTS) - len(survivors)} of {len(MUTANTS)} mutants killed' if not args.only else 'done')
    if survivors:
        print('survivors: ' + ', '.join(survivors))
    return 0 if not survivors else 1


if __name__ == '__main__':
    sys.exit(main())
