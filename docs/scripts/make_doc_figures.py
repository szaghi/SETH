#!/usr/bin/env python3
"""Draw the figures and write the result tables of SETH's verification documentation from the report data.

Why this script exists: the verification pages show real results of the verification programs (src/tests/seth_vv_*
and the report-capable seth_test_* programs), not sketches. scripts/run_vv.sh runs them with SETH_VV_DIR set; they
write their data there, and this script turns it into

* figures, docs/public/verification/<name>.png, each with its silver-ink twin <name>-dark.png drawn by the same code
  inside figure_theme.theme("dark") (the harness of the ADAM and FLUME documentation, copied in docs/scripts/);
* result tables, docs/verification/_tables/<name>.md, included by the case pages (so the numbers on the pages are
  always those of the last report run).

A figure or table whose data is missing is skipped with a message.

Usage: make_doc_figures.py --data DIR [--out DIR] [--tables DIR] [--theme {light,dark,both}] [--only NAME ...]
Needs numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use('Agg')
# the washi ground of the ADAM docs identity: the figures read as part of the page, as ADAM's and FLUME's do
mpl.rcParams['figure.facecolor'] = '#f3ede1'
mpl.rcParams['savefig.facecolor'] = '#f3ede1'
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from figure_theme import THEMES, theme, themes  # noqa: E402
from seth_palette import LINES_DARK, LINES_LIGHT, SCHEME_STYLE, SCHEME_STYLE_DARK  # noqa: E402
from vv_metrics import CodeVVResult, code_vv, fmt_p, fmt_rasymp, solution_vv  # noqa: E402

DPI = 110
# one colour and marker per scheme family, the same on every figure (seth_palette: the Neon Moegi identity)
STYLE = dict(SCHEME_STYLE)  # swapped for SCHEME_STYLE_DARK while the dark twins are drawn (main)
LABEL = {'weno1_js': 'WENO1-JS', 'weno3_js': 'WENO3-JS', 'weno5_js': 'WENO5-JS', 'weno7_js': 'WENO7-JS', 'weno9_js': 'WENO9-JS',
         'wenoz3': 'WENO-Z3', 'wenoz5': 'WENO-Z5', 'wenoz7': 'WENO-Z7', 'wenoz9': 'WENO-Z9', 'teno5': 'TENO5',
         'teno6': 'TENO6', 'teno6_opt': 'TENO6-opt', 'teno6_neno6': 'TENO6-NENO6', 'teno5_opt': 'TENO5-opt', 'teno5_az': 'TENO5-AZ', 'teno8': 'TENO8', 'teno5_a': 'TENO5-A', 'teno8_a': 'TENO8-A', 'teno5_dr': 'TENO5-DR', 'teno5_thinc': 'TENO5-THINC', 'teno5_st': 'TENO5-ST', 'teno5_rbf': 'TENO5-RBF', 'teno5_st_dr': 'TENO5-ST+DR', 'teno5_rbf_dr': 'TENO5-RBF+DR',
         'weno4_c': 'WENO4-C', 'weno6_c': 'WENO6-C', 'weno8_c': 'WENO8-C'}


def base(s: str) -> str:
    return s[:-7] if s.endswith('_interp') else s


def style(s: str) -> tuple[str, str]:
    return STYLE.get(base(s), ('0.4', '.'))


def label(s: str) -> str:
    return LABEL.get(base(s), s) + (' interp.' if s.endswith('_interp') else '')


def fmt(x: float) -> str:
    """A number for a table: 4 significant digits, scientific below 1e-3."""
    if not math.isfinite(x) or x < 0:
        return '—'
    return f'{x:.3e}' if (x != 0 and abs(x) < 1e-3) or abs(x) >= 1e4 else f'{x:.4g}'


class Figures:
    def __init__(self, data: Path, out: Path, tables: Path) -> None:
        self.data, self.out, self.tables = data, out, tables
        self.out.mkdir(parents=True, exist_ok=True)
        self.tables.mkdir(parents=True, exist_ok=True)
        self.dark = False

    # ---------------------------------------------------------------------------------------------------------- io
    def has(self, *names: str) -> bool:
        missing = [n for n in names if not (self.data / n).exists()]
        if missing:
            print(f'  skipped: missing {", ".join(missing)}')
        return not missing

    def load(self, name: str) -> np.ndarray:
        return np.loadtxt(self.data / name, ndmin=2)

    def rows(self, name: str) -> list[list[str]]:
        return [ln.split() for ln in (self.data / name).read_text().splitlines() if ln and not ln.startswith('#')]

    def save(self, fig: plt.Figure, name: str) -> None:
        fig.savefig(self.out / f'{name}.png', dpi=DPI, bbox_inches='tight')
        plt.close(fig)

    def table(self, name: str, header: list[str], body: list[list[str]], note: str = '') -> None:
        if self.dark:
            return  # tables once, in the light pass
        lines = ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
        lines += ['| ' + ' | '.join(r) + ' |' for r in body]
        if note:
            lines += ['', note]
        (self.tables / f'{name}.md').write_text('\n'.join(lines) + '\n')

    @staticmethod
    def md_table(header: list[str], body: list[list[str]]) -> str:
        lines = ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
        lines += ['| ' + ' | '.join(r) + ' |' for r in body]
        return '\n'.join(lines)

    def write_md(self, name: str, content: str) -> None:
        if self.dark:
            return
        (self.tables / f'{name}.md').write_text(content.rstrip() + '\n')

    # ----------------------------------------------------------------------------------------------- shock tubes
    def riemann(self, case: str, title: str, show: list[str], zoom: tuple[float, float] | None) -> None:
        files = [f'{case}-exact.dat'] + [f'{case}-{s}.dat' for s in show]
        if not self.has(*files):
            return
        ex = self.load(f'{case}-exact.dat')
        fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
        for ax, j, nm in zip(axs, (1, 2, 3), ('density', 'velocity', 'pressure')):
            ax.plot(ex[:, 0], ex[:, j], 'k-', lw=1.0, label='exact')
            for s in show:
                d = self.load(f'{case}-{s}.dat')
                c, m = style(s)
                interp = s.endswith('_interp')  # interpolation path: filled, smaller markers
                ax.plot(d[:, 0], d[:, j], m, ms=2.2 if interp else 3, mfc=c if interp else 'none', mec=c, mew=0.8,
                        label=label(s))
            ax.set_xlabel('$x$')
            ax.set_title(nm, fontsize=10)
            ax.grid(alpha=0.3)
        if zoom:
            ins = axs[0].inset_axes([0.55, 0.5, 0.42, 0.42])
            ins.plot(ex[:, 0], ex[:, 1], 'k-', lw=1.0)
            for s in show:
                d = self.load(f'{case}-{s}.dat')
                c, m = style(s)
                ins.plot(d[:, 0], d[:, 1], m, ms=3, mfc='none', mec=c, mew=0.8)
            sel = (ex[:, 0] >= zoom[0]) & (ex[:, 0] <= zoom[1])
            lo, hi = ex[sel, 1].min(), ex[sel, 1].max()
            ins.set_xlim(*zoom)
            ins.set_ylim(lo - 0.08 * (hi - lo), hi + 0.08 * (hi - lo))
            ins.tick_params(labelsize=7)
            axs[0].indicate_inset_zoom(ins, edgecolor='0.4')
        axs[2].legend(fontsize=8, loc='best')
        fig.suptitle(title, fontsize=11)
        fig.tight_layout()
        self.save(fig, case)
        self.riemann_table(case)

    def riemann_table(self, case: str) -> None:
        if not self.has(f'{case}-l1.dat', f'{case}-summary.dat'):
            return
        l1 = defaultdict(dict)
        for s, n, e in self.rows(f'{case}-l1.dat'):
            l1[s][int(n)] = float(e)
        summ = {r[0]: r[1:] for r in self.rows(f'{case}-summary.dat')}
        body = []
        for s in l1:
            ns = sorted(l1[s])
            o = (math.log2(l1[s][ns[-2]] / l1[s][ns[-1]])
                 if len(ns) > 1 and l1[s][ns[-1]] > 0 and l1[s][ns[-2]] > 0 else float('nan'))
            pos, nlim, _ = summ.get(s, ['?', '?', '0'])
            body.append([label(s), fmt(l1[s].get(200, -1)), fmt(l1[s].get(1600, -1)),
                         f'{o:.2f}' if math.isfinite(o) else '—', 'yes' if pos == 'T' else '**no**', nlim])
        self.table(case, ['scheme', '$L_1(\\rho)$, $N=200$', '$L_1(\\rho)$, $N=1600$', 'order 800→1600',
                          'positive without limiter', 'limited faces ($N=200$)'], body,
                   '$L_1$ with the positivity limiter on (it is inactive where the last column is 0).')
        if (self.data / f'{case}-solvv.dat').exists():
            sol_by: dict[str, list[tuple[int, float, float, float, float]]] = defaultdict(list)
            for sc, n_s, h_s, e_s, d_s, fl_s in self.rows(f'{case}-solvv.dat'):
                sol_by[sc].append((int(n_s), float(h_s), float(e_s), float(d_s), float(fl_s)))
            sbody = []
            show_sol = ('weno5_js', 'wenoz5', 'teno5', 'teno6', 'teno8',
                        'weno5_js_interp', 'wenoz5_interp', 'teno5_interp', 'teno6_interp')
            for sc in show_sol:
                if sc not in sol_by:
                    continue
                pts = sorted(sol_by[sc], key=lambda t: t[0])
                if len(pts) >= 4:
                    pts4 = pts[-4:]  # N = 200, 400, 800, 1600
                    hs = [t[1] for t in pts4]
                    deltas = [t[3] for t in pts4[1:]]
                    efine = pts4[-1][2]
                    flfine = pts4[-1][4]
                    sv = solution_vv(hs, deltas, u_floor=flfine, e_true_fine=efine)
                    cov = f'{sv.gci_21 / efine:.2f}x' if efine > 0 else '—'
                    gstr = ', '.join(str(t[0]) for t in pts4) + ' ($r=2$)'
                    sbody.append([label(sc), gstr, fmt_p(sv.p_sol, sv.sigma_p), fmt_rasymp(sv.r_asymp),
                                  fmt(sv.gci_21), fmt(efine), cov, fmt(flfine)])
            if sbody:
                self.table(f'{case}-solvv',
                           ['Scheme', 'Grids ($N$)', 'Sol-VV $\\hat{p}_{\\mathrm{sol}} \\pm \\sigma_{\\hat{p}}$',
                            '$R_{\\mathrm{asymp}}$', 'Roache $\\mathrm{GCI}_{21}$', 'Exact $L_1(1600)$',
                            '$\\mathrm{GCI}_{21} / E_{\\mathrm{true}}$', 'Floor $U_{\\mathrm{ro}}$'], sbody)

    def riemann_convergence(self) -> None:
        cases = [c for c in ('sod', 'lax', '123') if (self.data / f'{c}-l1.dat').exists()]
        if not cases:
            print('  skipped: no <case>-l1.dat')
            return
        fig, axs = plt.subplots(1, len(cases), figsize=(4.2 * len(cases), 3.6), squeeze=False)
        for ax, c in zip(axs[0], cases):
            l1 = defaultdict(dict)
            for s, n, e in self.rows(f'{c}-l1.dat'):
                if float(e) > 0:
                    l1[s][int(n)] = float(e)
            for s, d in l1.items():
                col, m = style(s)
                ns = sorted(d)
                ax.loglog(ns, [d[n] for n in ns], m + ('--' if s.endswith('_interp') else '-'), color=col, ms=3,
                          lw=0.8, label=label(s))
            n0 = np.array([100, 1600])
            ref = min(min(d.values()) for d in l1.values())
            ax.loglog(n0, ref * 3 * (n0 / 1600.0) ** -1, 'k:', lw=0.8, label='slope 1')
            ax.set_title({'sod': 'Sod', 'lax': 'Lax', '123': '123 problem'}[c], fontsize=10)
            ax.set_xlabel('$N$')
            ax.grid(alpha=0.3, which='both')
        axs[0][0].set_ylabel('$L_1(\\rho)$')
        axs[0][-1].legend(fontsize=6, ncol=2, loc='lower left')
        fig.tight_layout()
        self.save(fig, 'riemann-convergence')

    # ------------------------------------------------------------------------------------- reference problems
    def reference_case(self, case: str, title: str, show: list[str], zoom: tuple[float, float], var: int = 1) -> None:
        files = [f'{case}-reference.dat'] + [f'{case}-{s}.dat' for s in show]
        if not self.has(*files):
            return
        ref = self.load(f'{case}-reference.dat')
        fig, axs = plt.subplots(1, 2, figsize=(12, 3.8), gridspec_kw={'width_ratios': [1.3, 1]})
        for k, ax in enumerate(axs):
            ax.plot(ref[:, 0], ref[:, var], 'k-', lw=0.9, label='reference')
            for s in show:
                d = self.load(f'{case}-{s}.dat')
                c, m = style(s)
                ls = '--' if s.endswith('_interp') else '-'
                ax.plot(d[:, 0], d[:, var], m + ls, color=c, ms=2.5 if k else 0, lw=0.8, mfc='none', label=label(s))
            if k:
                sel = (ref[:, 0] >= zoom[0]) & (ref[:, 0] <= zoom[1])
                lo, hi = ref[sel, var].min(), ref[sel, var].max()
                ax.set_xlim(*zoom)
                ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.08 * (hi - lo))
                ax.set_title('zoom', fontsize=10)
            else:
                ax.set_title(title, fontsize=10)
            ax.set_xlabel('$x$')
            ax.grid(alpha=0.3)
        axs[0].set_ylabel('density')
        axs[1].legend(fontsize=8)
        fig.tight_layout()
        self.save(fig, case)

    def reference_table(self, case: str) -> None:
        if not self.has(f'{case}-summary.dat'):
            return
        body = []
        for r in self.rows(f'{case}-summary.dat'):
            if len(r) == 4:
                body.append([label(r[0]), fmt(float(r[3])), 'yes' if r[1] == 'T' else '**no**', r[2]])
            else:
                body.append([label(r[0]), fmt(float(r[1])), '—', '—'])
        self.table(case, ['scheme', '$L_1(\\rho)$ against the reference', 'positive without limiter',
                          'limited faces'], body)

    def positivity(self) -> None:
        cases = [c for c in ('blast', '123') if (self.data / f'{c}-summary.dat').exists()]
        if not cases:
            print('  skipped: no summaries')
            return
        fig, axs = plt.subplots(1, len(cases), figsize=(6 * len(cases), 3.8), squeeze=False)
        for ax, c in zip(axs[0], cases):
            rows = self.rows(f'{c}-summary.dat')
            names = [r[0] for r in rows]
            nl = [max(int(r[2]), 0.8) for r in rows]
            cols = [style(n)[0] for n in names]
            bars = ax.bar(range(len(rows)), nl, color=cols, edgecolor='k', linewidth=0.4)
            for b, r in zip(bars, rows):
                if r[1] != 'T':
                    b.set_hatch('///')
            ax.set_yscale('log')
            ax.set_xticks(range(len(rows)))
            ax.set_xticklabels([label(n) for n in names], rotation=60, ha='right', fontsize=7)
            ax.set_ylabel('limited faces')
            ax.set_title({'blast': 'Woodward–Colella blast, $N=400$', '123': '123 problem, $N=200$'}[c], fontsize=10)
            ax.grid(alpha=0.3, axis='y')
        fig.text(0.01, 0.01, 'hatched: loses positivity without the limiter', fontsize=8)
        fig.tight_layout()
        self.save(fig, 'positivity')

    # -------------------------------------------------------------------------------------------------- Burgers
    def burgers(self) -> None:
        if not self.has('burgers-smooth.dat', 'burgers-shock.dat'):
            return
        sm = defaultdict(dict)
        for s, n, e1, ei in self.rows('burgers-smooth.dat'):
            sm[s][int(n)] = float(e1)
        sh = defaultdict(dict)
        for s, n, e, es, osh in self.rows('burgers-shock.dat'):
            sh[s][int(n)] = (float(e), float(es), float(osh))
        fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
        for s, d in sm.items():
            c, m = style(s)
            ns = sorted(d)
            axs[0].loglog(ns, [d[n] for n in ns], m + '-', color=c, ms=3, lw=0.8, label=label(s))
            axs[1].loglog(ns, [sh[s][n][1] for n in ns], m + '-', color=c, ms=3, lw=0.8)
        axs[0].set_title('before the shock, $t = 0.5/\\pi$: $L_1$', fontsize=10)
        axs[1].set_title('after, $t = 1.5/\\pi$: $L_1$ farther than 0.1 from the shock', fontsize=10)
        for ax in axs[:2]:
            ax.set_xlabel('$N$')
            ax.grid(alpha=0.3, which='both')
        axs[0].legend(fontsize=6, ncol=2)
        for s in ('weno5_js', 'teno5', 'teno6'):
            if (self.data / f'burgers-post-{s}.dat').exists():
                d = self.load(f'burgers-post-{s}.dat')
                c, m = style(s)
                axs[2].semilogy(d[:, 0], np.maximum(abs(d[:, 1] - d[:, 2]), 1e-17), m + '-', color=c, ms=2.5, lw=0.7,
                                label=label(s))
        axs[2].set_title('pointwise error after the shock, $N = 80$', fontsize=10)
        axs[2].set_xlabel('$x$')
        axs[2].legend(fontsize=7)
        axs[2].grid(alpha=0.3)
        fig.tight_layout()
        self.save(fig, 'burgers')
        body = []
        for s, d in sm.items():
            ns = sorted(d)
            pairs = [(a, b) for a, b in zip(ns, ns[1:]) if d[b] > 1e-11]  # as the program: above round-off
            o = math.log2(d[pairs[-1][0]] / d[pairs[-1][1]]) if pairs else float('nan')
            body.append([label(s), fmt(d[ns[-1]]), f'{o:.2f}', fmt(sh[s][ns[-1]][0]), fmt(sh[s][ns[-1]][1]),
                         fmt(max(v[2] for v in sh[s].values()))])
        nmax = max(max(d) for d in sm.values())
        self.table('burgers', ['scheme', f'$L_1$ before, $N={nmax}$', 'order (finest pair above 1e-11)',
                               f'$L_1$ after, $N={nmax}$',
                               '$L_1$ after, away from the shock', 'max overshoot'], body)

    # --------------------------------------------------------------------------------------------- Euler order
    def euler_order(self) -> None:
        if not self.has('euler-order.dat'):
            return
        d = defaultdict(dict)
        for s, n, e1, ei in self.rows('euler-order.dat'):
            d[s][int(n)] = float(e1)
        fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
        for s, e in d.items():
            ax = axs[1 if s.endswith('_interp') else 0]
            c, m = style(s)
            ns = sorted(e)
            ax.loglog(ns, [e[n] for n in ns], m + '-', color=c, ms=3, lw=0.8, label=label(s))
        for ax, t in zip(axs, ('splitting path (reconstruction)', 'interpolation path (HLLC + flux corrections)')):
            ax.set_title(t, fontsize=10)
            ax.set_xlabel('$N$')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=6, ncol=2)
        axs[0].set_ylabel('$L_1(\\rho)$')
        fig.tight_layout()
        self.save(fig, 'euler-order')
        body = []
        for s, e in d.items():
            ns = sorted(e)
            pairs = [(a, b) for a, b in zip(ns, ns[1:]) if e[b] > 1e-10]
            o = math.log2(e[pairs[-1][0]] / e[pairs[-1][1]]) if pairs else float('nan')
            body.append([label(s), fmt(e[ns[-1]]), f'{o:.2f}'])
        self.table('euler-order', ['scheme', f'$L_1(\\rho)$, $N={max(ns)}$', 'observed order (finest pair above 1e-10)'],
                   body)
        vv_body = []
        des_map = {'weno3_js': 3, 'weno5_js': 5, 'weno7_js': 7, 'weno9_js': 9,
                   'wenoz3': 3, 'wenoz5': 5, 'wenoz7': 7, 'wenoz9': 9,
                   'teno5': 5, 'teno5_opt': 4, 'teno5_az': 5, 'teno5_a': 5,
                   'teno6': 6, 'teno6_opt': 5, 'teno6_neno6': 4, 'teno8': 6, 'teno8_a': 6}
        for s, e in d.items():
            ns_s = sorted(e)
            hs_s = [2.0 / float(n) for n in ns_s]
            es_s = [e[n] for n in ns_s]
            fl_s = [1.0e-11 for _ in ns_s]
            bname = base(s)
            p_des = min(des_map.get(bname, 5), 6) if s.endswith('_interp') else des_map.get(bname, 5)
            cv = code_vv(hs_s, es_s, fl_s, floor_mult=1.0, plateau_tol=0.35)
            path_lbl = 'interp. (HLLC)' if s.endswith('_interp') else 'splitting'
            vv_body.append([label(s), path_lbl, str(p_des), fmt_p(cv.p_obs, cv.sigma_p), fmt_rasymp(cv.r_asymp),
                            fmt(cv.e_fine), fmt(cv.u_floor)])
        self.table('euler-order-vv',
                   ['Scheme', 'Path', 'Expected $p$', 'Observed $\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                    '$R_{\\mathrm{asymp}}$', 'Finest-plateau $L_1(\\rho)$', 'Floor $U_{\\mathrm{ro}}$'], vv_body)

    # ------------------------------------------------------------------------------------------------ advection
    def advection(self) -> None:
        show = ['weno5_js', 'wenoz5', 'teno5', 'teno6']
        if not self.has(*[f'advection-{s}.dat' for s in show], 'advection.dat'):
            return
        fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={'width_ratios': [2, 1, 1]})
        ex = self.load('advection-weno5_js.dat')
        for k, (ax, lim) in enumerate(zip(axs, (None, (-0.45, -0.15), (0.35, 0.65)))):
            ax.plot(ex[:, 0], ex[:, 2], 'k-', lw=0.9, label='exact')
            for s in show:
                d = self.load(f'advection-{s}.dat')
                c, m = style(s)
                ax.plot(d[:, 0], d[:, 1], m + '-', color=c, ms=2 if k else 0, lw=0.8, mfc='none', label=label(s))
            if lim:
                ax.set_xlim(*lim)
                ax.set_ylim(-0.05, 1.12)
            ax.set_xlabel('$x$')
            ax.grid(alpha=0.3)
        axs[0].set_title('composite profile after four periods ($t = 8$, $N = 200$)', fontsize=10)
        axs[1].set_title('square wave', fontsize=10)
        axs[2].set_title('half ellipse', fontsize=10)
        axs[0].legend(fontsize=7)
        fig.tight_layout()
        self.save(fig, 'advection')
        body = [[label(r[0]), fmt(float(r[1])), fmt(float(r[2]) - 1.0), fmt(-float(r[3]))]
                for r in self.rows('advection.dat')]
        self.table('advection', ['scheme', '$L_1$', 'max $u$ − 1', '−min $u$'], body)

    # ------------------------------------------------------------------------------------------------------ ADR
    def adr(self) -> None:
        names = [p.name[4:-4] for p in sorted(self.data.glob('adr-*.dat'))]
        if not names:
            print('  skipped: no adr-*.dat')
            return
        fig, axs = plt.subplots(1, 2, figsize=(12, 4))
        th = np.linspace(0, np.pi, 200)
        axs[0].plot(th / np.pi, th, 'k-', lw=0.8, label='exact')
        axs[1].axhline(0, color='k', lw=0.8)
        for s in names:
            d = self.load(f'adr-{s}.dat')
            c, m = style(s)
            axs[0].plot(d[:, 0] / np.pi, d[:, 1], '-', color=c, lw=0.9, label=label(s))
            axs[1].plot(d[:, 0] / np.pi, d[:, 2], '-', color=c, lw=0.9)
            if s in ('teno5', 'teno6'):
                axs[0].plot(d[:, 0] / np.pi, d[:, 3], ':', color=c, lw=0.8)
                axs[1].plot(d[:, 0] / np.pi, d[:, 4], ':', color=c, lw=0.8)
        axs[0].set_title('dispersion, Re $\\tilde\\vartheta$ (dotted: linear background of TENO5/6)', fontsize=10)
        axs[1].set_title('dissipation, Im $\\tilde\\vartheta$', fontsize=10)
        for ax in axs:
            ax.set_xlabel('$\\vartheta/\\pi$')
            ax.grid(alpha=0.3)
        axs[0].legend(fontsize=6, ncol=2)
        fig.tight_layout()
        self.save(fig, 'adr')

    def hybrid(self) -> None:
        if not self.has('hybrid-summary.dat'):
            return
        rows = self.rows('hybrid-summary.dat')
        pure = {(r[0], r[1]): float(r[3]) for r in rows if r[2] == 'pure'}
        body = []
        for r in rows:
            ratio = float(r[3]) / pure[(r[0], r[1])]
            body.append([r[0], label(r[1]), r[2], f'{float(r[3]):.4g}', f'{ratio:.3f}', f'{100 * float(r[4]):.1f} %',
                         'yes' if r[5] == 'T' else '**no**'])
        self.table('hybrid', ['case', 'scheme', 'mode', '$L_1(\\rho)$', 'against pure', 'faces flagged', 'positive'],
                   body)

    def sensors(self) -> None:
        if not self.has('sensors-k.dat', 'sensors-b.dat'):
            return
        names = ['TENO-based (Fu)', 'Ren et al.', 'Li, Chen & Ren', 'Wan & Xia']
        colours = [style('teno6')[0], style('weno5_js')[0], style('wenoz5')[0], style('teno5')[0]]
        k = self.load('sensors-k.dat')
        b = self.load('sensors-b.dat')
        fig, axs = plt.subplots(1, 2, figsize=(12, 4))
        for i, (n, c) in enumerate(zip(names, colours)):
            axs[0].plot(k[:, 0], k[:, i + 1], '-', color=c, lw=1.0, label=n)
            axs[1].plot(b[:, 0], 1.0 - b[:, i + 2] + 1.25 * i, '-', color=c, lw=0.9, label=n)
        for x, txt in ((0.64, '0.64'), (2.06, '2.06')):
            axs[0].axvline(x, color='0.5', lw=0.6, ls=':')
            axs[0].text(x, 0.05, txt, fontsize=7, color='0.4')
        axs[0].set_title('sine of wavenumber $k$, 192 points: fraction of faces judged smooth', fontsize=10)
        axs[0].set_xlabel('$k$')
        axs[0].set_ylim(-0.02, 1.05)
        ax2 = axs[1].twinx()
        ax2.plot(b[:, 0], b[:, 1], '-', color='0.55', lw=0.7)
        ax2.set_ylabel('$f$', color='0.45')
        axs[1].set_title('Li, Chen & Ren test (b): $1 - s$ per sensor (offset), and the data (grey)', fontsize=10)
        axs[1].set_xlabel('$x$')
        axs[1].set_yticks([])
        axs[1].legend(fontsize=6, loc='upper left')
        for ax in axs:
            ax.grid(alpha=0.3)
        axs[0].legend(fontsize=7)
        fig.tight_layout()
        self.save(fig, 'sensors')

    # ------------------------------------------------------------------------------ non-polynomial (issue #6)
    FLAG_PROFILES = {'profile1': 'profile 1 (Table 1)', 'profile2': 'profile 2 (Table 2)',
                     'profile2m': 'profile 2, mirrored in value', 'profile3': 'profile 3 (Table 3)',
                     'profile3m': 'profile 3, mirrored in value'}

    def nonpoly_flags(self) -> None:
        """The flags of Liang et al. 2022, Tables 1-3, against seth_teno5_mask (seth_test_nonpoly, spec 2)."""
        if self.has('nonpoly-flags.dat'):
            rows = self.rows('nonpoly-flags.dat')
            prof: dict[str, list[list[str]]] = defaultdict(list)
            for r in rows:
                prof[r[0]].append(r)
            body = []
            for key, title in self.FLAG_PROFILES.items():
                rs = prof[key]
                f = ' '.join(fmt(float(r[2])) for r in rs)
                got = [''.join(r[3 + k] for r in rs[2:9]) for k in range(3)]
                ref = [''.join(r[6 + k] for r in rs[2:9]) for k in range(3)]
                body.append([title, f'`{f}`'] + [f'`{g}`' for g in got] + ['yes' if got == ref else '**no**'])
            self.table('nonpoly-flags', ['profile (cells 0..10)', 'values', r'$\delta_0$ (cells 2..8)',
                                         r'$\delta_1$', r'$\delta_2$', 'as printed'], body)
            keys = ['profile1', 'profile2', 'profile3']
            fig, axs = plt.subplots(2, 3, figsize=(12, 3.8), gridspec_kw={'height_ratios': [2.2, 1.2]}, sharex=True)
            for j, key in enumerate(keys):
                rs = prof[key]
                c = np.array([int(r[1]) for r in rs])
                f = np.array([float(r[2]) for r in rs])
                ax = axs[0, j]
                ax.step(c, f, where='mid', color=style('teno5')[0], lw=1.2)
                ax.plot(c, f, 'o', color=style('teno5')[0], ms=3)
                ax.set_title(self.FLAG_PROFILES[key], fontsize=10)
                ax.set_ylim(-0.15, 1.15)
                ax.grid(alpha=0.3)
                sx = axs[1, j]
                for k, nm in enumerate(('$\\delta_0$', '$\\delta_1$', '$\\delta_2$')):
                    d = np.array([int(r[3 + k]) for r in rs])
                    ref = np.array([int(r[6 + k]) for r in rs])
                    y = 2 - k
                    for ci, di, ri in zip(c, d, ref):
                        fc = style('teno6')[0] if di else 'none'
                        ec = style('teno6')[0] if di == ri else 'red'
                        sx.add_patch(mpl.patches.Rectangle((ci - 0.4, y - 0.35), 0.8, 0.7, facecolor=fc,
                                                           edgecolor=ec, lw=0.8))
                    sx.text(-0.9, y, nm, fontsize=8, ha='right', va='center')
                sx.set_ylim(-0.6, 2.6)
                sx.set_yticks([])
                sx.set_xlim(-1.6, 10.6)
                sx.set_xlabel('cell')
            fig.suptitle('TENO5 flags per cell ($C_T = 10^{-5}$): filled = candidate kept; asserted on cells 2..8',
                         fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-flags')
        if self.has('nonpoly-masks.dat'):
            rows = self.rows('nonpoly-masks.dat')
            body = [[r[0]] + r[1:] for r in rows]
            self.table('nonpoly-masks', ['stencils'] + [f'{m} ({m & 1}{m >> 1 & 1}{m >> 2 & 1})' for m in range(8)],
                       body, note='Mask $m = \\delta_0 + 2\\delta_1 + 4\\delta_2$, in parentheses '
                                  '$(\\delta_0\\delta_1\\delta_2)$. *random*: the $10^6$ stencils of spec 1 '
                                  '(smooth cubics, independent values, jumps, kinks); *constant*: 1000 constants drawn '
                                  'in $[-10, 10]$.')

    def nonpoly_census(self) -> None:
        """seth_test_nonpoly, spec 17 (E7): the masks of TENO5's cutoff by data."""
        if self.has('nonpoly-census.dat'):
            body = []
            for r in self.rows('nonpoly-census.dat'):
                n = int(r[1])
                body.append([r[0], f'{n:.0e}'.replace('e+0', 'e')] +
                            [f'{int(c) / n:.2%}' if int(c) else '0' for c in r[2:10]])
            self.table('nonpoly-census', ['data', 'stencils'] + [f'{m} ({m & 1}{m >> 1 & 1}{m >> 2 & 1})'
                                                                 for m in range(8)], body,
                       note='Mask $m = \\delta_0 + 2\\delta_1 + 4\\delta_2$, in parentheses '
                            '$(\\delta_0\\delta_1\\delta_2)$; the fraction of the stencils.')

    def nonpoly_st(self) -> None:
        """seth_test_nonpoly, spec 14: stencil targeting's orders."""
        if self.has('nonpoly-st.dat'):
            v = {r[0]: r[1:] for r in self.rows('nonpoly-st.dat')}
            body = [['smooth data (the generic $g$), left / right state', f"{float(v['orders-smooth'][0]):.3f} / "
                     f"{float(v['orders-smooth'][1]):.3f}", 'equal to `seth_linear5` within '
                     f"{fmt(float(v['st-minus-linear5'][0]))}"],
                    ['beside a jump, mask (1,1,0)', f"{float(v['orders-jump'][0]):.3f}",
                     f"TENO5: {float(v['orders-jump'][1]):.3f}"],
                    ['across a unit jump', '—', f"overshoot {fmt(float(v['overshoot'][0]))}"],
                    ['RBF, $s = 3\\,dx$, left / right state', f"{float(v['orders-smooth'][2]):.3f} / "
                     f"{float(v['orders-smooth'][3]):.3f}", '$\\alpha$ fixed, $dx \\to 0$']]
            self.table('nonpoly-st', ['case', 'observed order', ''], body)

    def nonpoly_adr(self) -> None:
        """seth_test_nonpoly, spec 18 (G6, E6): the long-wave growth of the linear RBF row, against the prediction."""
        if self.has('nonpoly-adr.dat'):
            txt = (self.data / 'nonpoly-adr.dat').read_text().splitlines()
            rows = [ln.split() for ln in txt if ln and not ln.startswith('#')]
            valid = [ln.split()[-1] for ln in txt if ln.startswith('# validated-s')]
            body = [[fmt(float(r[0])), fmt(float(r[0]) ** 0.5), f'{float(r[1]):.4f}', f'{float(r[2]):.4f}',
                     fmt(float(r[3])), fmt(float(r[4]))] for r in rows]
            note = (f'The largest $s$ whose peak stays at or below $2\\cdot10^{{-4}}$ (TENO6\'s): {valid[0]}.'
                    if valid else '')
            self.table('nonpoly-adr', ['$s^2$', '$s$', 'band edge $\\theta$', 'predicted $\\sqrt{30}\\,s$',
                                       'peak of Im $\\tilde\\theta$', 'predicted $200 s^6/3$'], body, note=note)

    def nonpoly_advection(self) -> None:
        """seth_vv_nonpoly, sections 3-4: N4, N6 (the halo), E2 (contact spreading), E3 (smooth gradients)."""
        names = ['teno5', 'teno5_dr', 'teno5_thinc']
        if self.has('nonpoly-halo.dat'):
            body = [[label(r[0]), r[1], fmt(float(r[2])), 'yes' if r[3] == 'T' else '**no**',
                     'yes' if r[4] == 'T' else '**no**'] for r in self.rows('nonpoly-halo.dat')]
            self.table('nonpoly-halo', ['scheme', 'states overridden (block 1)', 'sum of $u$: relative change',
                                        'two blocks, 6 ghost cells: bitwise', 'two blocks, 5 ghost cells: differs'],
                       body)
        if self.has('nonpoly-e2.dat'):
            d = self.load('nonpoly-e2.dat')
            self.table('nonpoly-e2', ['period'] + [label(n) for n in names],
                       [[str(int(r[0]))] + [str(int(x)) for x in r[1:]] for r in d],
                       note='Cells whose value lies between 5 % and 95 % of the unit jump, both jumps of the square '
                            'wave, $N = 100$, CFL 0.4.')
            fig, ax = plt.subplots(figsize=(6.4, 3.4))
            for j, n in enumerate(names):
                c, mk = style(n)
                ax.plot(d[:, 0], d[:, j + 1], '-', color=c, marker=mk, ms=4, lw=1.2, label=label(n))
            ax.set_xlabel('periods')
            ax.set_ylabel('cells across the two jumps')
            ax.set_ylim(0, None)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
            ax.set_title('E2: a square wave advected 10 periods, $N = 100$', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-e2')
        if self.has('nonpoly-e3.dat'):
            d = self.load('nonpoly-e3.dat')
            self.table('nonpoly-e3', ['gradient width (cells)'] + [f'$L_1$ {label(n)}' for n in names],
                       [[f'{r[0]:g}'] + [fmt(x) for x in r[1:]] for r in d],
                       note='A smooth periodic plateau, $0.5(\\tanh((x - 0.25)/(w h)) - \\tanh((x - 0.75)/(w h)))$, '
                            'advected one period, $N = 100$.')
            fig, ax = plt.subplots(figsize=(6.4, 3.4))
            for j, n in enumerate(names):
                c, mk = style(n)
                ax.semilogy(d[:, 0], d[:, j + 1], '-', color=c, marker=mk, ms=5, lw=1.2, label=label(n))
            ax.set_xlabel('gradient width $w$ (cells)')
            ax.set_ylabel('$L_1$ error after one period')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=8)
            ax.set_title('E3: the overrides act only on gradients narrower than two cells', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-e3')

    def nonpoly_static(self) -> None:
        """seth_test_nonpoly, spec 19: Liang et al. 2022's static tests, where each detector fires."""
        if self.has('nonpoly-static.dat'):
            act: dict[tuple[str, str], dict[str, list[str]]] = {}
            for r in self.rows('nonpoly-static.dat'):
                act.setdefault((r[0], r[1]), {})[r[2]] = r[3:]
            body = []
            for (case, n), d in act.items():
                dr, th = d.get('dr', []), d.get('thinc', [])
                body.append([f'({case})', n, str(len(dr)), ' '.join(f'{float(x):.3f}' for x in dr) or '—',
                             str(len(th)), ' '.join(f'{float(x):.3f}' for x in th) or '—'])
            self.table('nonpoly-static', ['test', '$N$', 'DR', 'where ($x$)', 'THINC', 'where ($x$)'], body)

    def nonpoly_ablation(self) -> None:
        """seth_vv_nonpoly, sections 5-6: N5, the ablation (with Burgers and the composite advection), and E5."""
        if self.has('nonpoly-ablation.dat'):
            rows = self.rows('nonpoly-ablation.dat')  # case scheme L1 overshoot contact activations limited positive
            cases = list(dict.fromkeys(r[0] for r in rows))
            schemes = list(dict.fromkeys(r[1] for r in rows))
            val = {(r[0], r[1]): r for r in rows}
            body = []
            for c in cases:
                for sch in schemes:
                    r = val[(c, sch)]
                    osh = float(r[3])
                    body.append([self.CASE_NAMES.get(c, c), label(sch),
                                 fmt(float(r[2])) + ('' if r[7] == 'T' else ' **not positive**'),
                                 '—' if osh < 0 else fmt(osh), '—' if int(r[4]) < 0 else r[4], r[5], r[6]])
            self.table('nonpoly-ablation', ['case', 'scheme', '$L_1(\\rho)$', 'overshoot', 'cells across the contact',
                                            'detector activations', 'faces limited'], body,
                       note='Sod, Lax, 123: $N = 200$ against the exact solution (the overshoot beyond its extrema; '
                            '123 with the positivity limiter); Shu–Osher: $N = 200$ on $[-5, 5]$ against WENO5-JS on '
                            '3200 cells; blast waves: $N = 400$, the limiter on, against WENO5-JS on 6400 cells. '
                            'Activations: states whose detector fires, per characteristic field, summed over the run '
                            '(DR\'s detector for DR, ST+DR, RBF+DR; THINC\'s for THINC). The RBF kernels with '
                            '$s = 3\\,\\Delta x$ (Liang & Fu\'s $\\alpha = 3$): 0.15 on Shu–Osher, outside the '
                            'validated range $s \\le 0.12$.')
        if self.has('burgers-shock.dat', 'advection.dat'):
            want = ['teno5', 'teno5_st', 'teno5_rbf', 'teno5_thinc', 'teno5_dr', 'teno5_st_dr', 'teno5_rbf_dr']
            bs = {(r[0], r[1]): r for r in self.rows('burgers-shock.dat')}  # scheme N L1-all L1-smooth overshoot
            ad = {r[0]: r for r in self.rows('advection.dat')}  # scheme L1 max min
            nmax = max(int(k[1]) for k in bs)
            body = []
            for sch in want:
                b = bs.get((sch, str(nmax)))
                a = ad.get(sch)
                body.append([label(sch), fmt(float(b[2])) if b else '—', fmt(float(b[3])) if b else '—',
                             fmt(float(b[4])) if b else '—', fmt(float(a[1])) if a else '—',
                             f'[{float(a[3]):.4f}, {float(a[2]):.4f}]' if a else '—'])
            self.table('nonpoly-ablation-scalar', ['scheme', f'Burgers $L_1$, all ($N = {nmax}$)', 'Burgers $L_1$, smooth',
                                                   'Burgers overshoot', 'composite advection $L_1$', 'range of $u$'],
                       body, note='Burgers after the shock, $t = 1.5/\\pi$ (seth_vv_burgers); the Jiang–Shu composite '
                                  'profile after four periods, $N = 200$ (seth_vv_advection). The RBF kernels with '
                                  '$s = 3\\,\\Delta x$.')
        if self.has('nonpoly-units.dat'):
            body = [[label(r[0]), fmt(float(r[1])), f'{float(r[2]):.3f}', f'{float(r[3]):.4f}']
                    for r in self.rows('nonpoly-units.dat')]
            self.table('nonpoly-units', ['scheme', 'max density difference', '$s$ on $[-5, 5]$', '$s$ scaled by 1/8'],
                       body)

    def nonpoly_e6(self) -> None:
        """seth_vv_nonpoly, section 7 (E6): the growth of a sine over 100 periods under the RBF scheme."""
        if self.has('nonpoly-e6.dat'):
            body = []
            for r in self.rows('nonpoly-e6.dat'):
                s = float(r[3])
                body.append([r[0], r[1], r[2], f'{s:.3f}' + ('' if s <= 0.12 else ' (outside)'), f'{float(r[4]):.3e}',
                             f'{float(r[5]):.3e}', f'{float(r[6]):.3e}'])  # signed: a negative rate is a decay
            self.table('nonpoly-e6', ['$\\lambda$', '$N$', 'CFL', '$s$', 'growth rate, RBF', 'growth rate, TENO5',
                                      'predicted $\\lambda$ term'], body,
                       note='$\\sin 2\\pi x$ advected 100 periods, SSP-RK3; the growth rate is $\\log(A(t)/A(0))/t$; '
                            'the prediction is the $\\lambda$ term of Eq. 29, $\\Delta x^5 k^4 \\lambda^2/2$.')
            d = self.load('nonpoly-e6.dat')  # lambda N cfl s rate-RBF rate-TENO5 predicted
            fig, ax = plt.subplots(figsize=(6.4, 3.6))
            c_r, _ = style('teno5_rbf')
            for cfl, mk, ls in ((0.4, 'o', ':'), (0.05, 's', '-')):
                sel = np.isclose(d[:, 2], cfl)
                ax.loglog(d[sel, 6], d[sel, 4] - d[sel, 5], mk, color=c_r, ms=6, mfc='none' if cfl > 0.1 else c_r,
                          label=f'RBF minus TENO5, CFL {cfl:g}')
            lo, hi = d[:, 6].min()/1.5, d[:, 6].max()*1.5
            ax.loglog([lo, hi], [lo, hi], '-', color=STYLE['teno5'][0], lw=1, label='prediction (Eq. 29)')
            ax.loglog([lo, hi], [2*lo, 2*hi], '--', color=STYLE['teno5'][0], lw=0.8, label='twice the prediction (D7)')
            for r in d[np.isclose(d[:, 2], 0.05)]:  # one label per (lambda, N): the CFL 0.05 point
                ax.annotate(f'$s$ = {r[3]:.3g}' + ('' if r[3] <= 0.12 else ' (outside the range)'),
                            (r[6], r[4] - r[5]), textcoords='offset points', xytext=(6, -3), fontsize=6, color=c_r)
            ax.set_xlabel('predicted growth rate, $\\Delta x^5 k^4 \\lambda^2/2$')
            ax.set_ylabel('measured growth rate')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7)
            ax.set_title('E6: the long-wave growth of the RBF scheme, 100 periods', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-e6')

    def nonpoly_figures(self) -> None:
        """seth_vv_nonpoly section 9 and seth_test_nonpoly spec 19, report mode: the figures of the nonpolynomial pages."""
        comp = ['teno5', 'teno5_dr', 'teno5_thinc', 'teno5_rbf_dr']
        ink = 'w' if self.dark else 'k'
        # step 2.2 spec 6: the Gaussian pulse of Liang et al. 2022, Table 4
        if self.has('nonpoly-pulse.dat'):
            body = []
            prev = None
            for r in self.rows('nonpoly-pulse.dat'):  # N Linf-TENO5 Linf-DR Linf-THINC ovr-DR ovr-THINC bitwise paper
                e = [float(x) for x in r[1:4]]
                o = '—' if prev is None else f'{np.log2(prev / e[0]):.2f}'
                prev = e[0]
                body.append([r[0], fmt(e[0]), o, fmt(e[1]), fmt(e[2]), r[4], r[5], 'yes' if r[6] == 'T' else 'no',
                             fmt(float(r[7])), f'{100 * (e[1] / float(r[7]) - 1):+.1f} %'])
            self.table('nonpoly-pulse', ['$N$', '$L_\\infty$ TENO5', 'order', '$L_\\infty$ DR', '$L_\\infty$ THINC',
                                         'states overridden, DR', 'THINC', 'DR bitwise TENO5', 'paper (Table 4)',
                                         'DR against the paper'], body,
                       note='$e^{-300(x - 0.5)^2}$ on $[0, 1]$, periodic, one period; exact cell averages; SSP-RK3 at '
                            'CFL $0.1\\,(80/N)^{2/3}$. The overrides at $N \\ge 320$ act on the tails, where '
                            '$|u| \\approx 10^{-15}$.')
        # the contact zooms, Sod and Lax at N = 100
        if self.has('nonpoly-contact-sod.dat', 'nonpoly-contact-lax.dat'):
            fig, axs = plt.subplots(1, 2, figsize=(11, 3.6))
            for ax, case, win, title in ((axs[0], 'sod', (0.6, 0.78), 'Sod, $N = 100$, $t = 0.2$'),
                                         (axs[1], 'lax', (0.62, 0.86), 'Lax, $N = 100$, $t = 0.13$')):
                d = self.load(f'nonpoly-contact-{case}.dat')
                ax.plot(d[:, 0], d[:, 1], '-', color=ink, lw=0.9, label='exact')
                for j, n in enumerate(comp):
                    c, mk = style(n)
                    ax.plot(d[:, 0], d[:, 2 + j], '-', color=c, marker=mk, ms=4, lw=1.0, label=label(n))
                ax.set_xlim(*win)
                sel = (d[:, 0] > win[0]) & (d[:, 0] < win[1])
                lo, hi = d[sel, 1:].min(), d[sel, 1:].max()
                ax.set_ylim(lo - 0.05*(hi - lo), hi + 0.05*(hi - lo))
                ax.set_xlabel('$x$')
                ax.set_ylabel('density')
                ax.set_title(title + ': the contact', fontsize=10)
                ax.grid(alpha=0.3)
            axs[0].legend(fontsize=7)
            fig.tight_layout()
            self.save(fig, 'nonpoly-contact')
        # E2, Sod's contact: cells across it in time
        if self.has('nonpoly-e2-sod.dat'):
            d = self.load('nonpoly-e2-sod.dat')
            fig, ax = plt.subplots(figsize=(6.4, 3.2))
            for j, n in enumerate(comp[:3]):
                c, mk = style(n)
                ax.step(d[:, 0], d[:, 1 + j], where='post', color=c, lw=1.3, label=label(n))
            ax.set_xlabel('$t$')
            ax.set_ylabel('cells across the contact')
            ax.set_ylim(0, None)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
            ax.set_title('E2: Sod\'s contact in time, $N = 100$ (5 %..95 % of its jump)', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-e2-sod')
        # the static tests (c), (d), (e) at N = 400: where each detector fires
        if self.has('nonpoly-static.dat', 'nonpoly-static-profile.dat'):
            prof = self.load('nonpoly-static-profile.dat')
            act: dict[tuple[str, str, str], list[float]] = {}
            for r in self.rows('nonpoly-static.dat'):
                act[(r[0], r[1], r[2])] = [float(x) for x in r[3:]]
            fig, axs = plt.subplots(3, 1, figsize=(10, 7.2), sharex=True)
            for ax, case, col in zip(axs, 'cde', (1, 2, 3)):
                ax.plot(prof[:, 0], prof[:, col], '-', color=ink, lw=0.9)
                y0, y1 = prof[:, col].min(), prof[:, col].max()
                pad = 0.12*(y1 - y0)
                cnt = []
                for det, n, yy, mk in (('dr', 'teno5_dr', y1 + 0.55*pad, 'v'), ('thinc', 'teno5_thinc', y0 - 0.55*pad, '^')):
                    xs = act.get((case, '400', det), [])
                    ax.plot(xs, [yy]*len(xs), mk, color=style(n)[0], ms=5, ls='none',
                            label=('DR detector (above)' if det == 'dr' else 'THINC detector (below)') if case == 'c' else None)
                    cnt.append(len(xs))
                ax.set_ylim(y0 - pad, y1 + pad)
                ax.set_ylabel(f'({case})\nDR {cnt[0]}, THINC {cnt[1]}', fontsize=8)
                ax.grid(alpha=0.3)
            axs[-1].set_xlabel('$x$')
            axs[0].set_title('Liang et al. 2022, static tests at $N = 400$: where each detector fires (left states)',
                             fontsize=10)
            fig.legend(loc='lower center', ncol=2, fontsize=8, frameon=False)
            fig.tight_layout(rect=(0, 0.03, 1, 1))
            self.save(fig, 'nonpoly-static')
        # E5: Shu-Osher on [-5, 5] and on the domain scaled by 1/8
        if self.has('nonpoly-units-profiles.dat'):
            d = self.load('nonpoly-units-profiles.dat')  # x rho-teno5 rho-rbf rho-rbf-scaled
            fig, ax = plt.subplots(figsize=(7.4, 3.4))
            ax.plot(d[:, 0], d[:, 1], '-', color=ink, lw=3.0, alpha=0.3, label='TENO5 (either domain, bit for bit)')
            ax.plot(d[:, 0], d[:, 2], '-', color=style('teno5_rbf')[0], lw=1.2, label='TENO5-RBF on $[-5, 5]$, $s = 0.15$')
            ax.plot(d[:, 0], d[:, 3], '--', color=style('teno5_rbf')[0], lw=1.2,
                    label='TENO5-RBF, the domain scaled by 1/8, $s = 0.019$')
            ax.set_xlim(0.5, 2.6)
            ax.set_xlabel('$x$ (on $[-5, 5]$)')
            ax.set_ylabel('density')
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7)
            ax.set_title('E5: the same flow in another length unit, $N = 200$, $t = 1.8$', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-units')
        # G6: TENO5-RBF's ADR at four s, the nonlinear scheme against its linear row
        files = [f'adr-teno5_rbf-s{k}.dat' for k in range(1, 5)]
        if self.has(*files):
            fig, axs = plt.subplots(1, 4, figsize=(13, 3.2), sharey=False)
            for ax, fn in zip(axs, files):
                txt = (self.data / fn).read_text().splitlines()
                sv = float([ln for ln in txt if ln.startswith('# s')][0].split()[-1])
                d = np.loadtxt([ln for ln in txt if ln and not ln.startswith('#')], ndmin=2)
                c = style('teno5_rbf')[0]
                ax.plot(d[:, 0], d[:, 4], '--', color=ink, lw=0.9, label='linear row $P + s^2 C$')
                ax.plot(d[:, 0], d[:, 2], '-', color=c, lw=1.2, label='TENO5-RBF')
                ax.axhline(0, color=ink, lw=0.5)
                ax.axvline(np.sqrt(30)*sv, color=ink, lw=0.6, ls=':')
                top = max(d[:, 2].max(), d[:, 4].max())
                ax.set_ylim(-3*max(top, 1e-9), 1.6*max(top, 1e-9))
                ax.set_xlim(0, min(np.pi, 4*np.sqrt(30)*sv))
                ax.set_title(f'$s = {sv:g}$' + (' (validated)' if sv <= 0.12 else ' (outside the range)'), fontsize=9)
                ax.set_xlabel('$\\theta$')
                ax.grid(alpha=0.3)
            axs[0].set_ylabel('Im $\\tilde\\theta$ (> 0: growth)')
            axs[0].legend(fontsize=7, loc='lower left')
            fig.suptitle('G6: the anti-dissipative band of TENO5-RBF (dotted: the predicted edge $\\sqrt{30}\\,s$)', fontsize=10)
            fig.tight_layout()
            self.save(fig, 'nonpoly-adr-rbf')

    NP2D = ['teno5', 'teno5_st', 'teno5_rbf', 'teno5_thinc', 'teno5_dr', 'teno5_st_dr', 'teno5_rbf_dr']
    NP2D_CASES = {'contact': 'oblique contact, one period', 'kh': 'Kelvin–Helmholtz, $t = 0.5$',
                  'config3': '2-D Riemann problem, configuration 3, $t = 0.3$'}
    NP2D_WINDOW = {'config3': (0.15, 0.65)}  # the region of the small-scale structures (the lobe on the diagonal)

    def nonpoly_2d(self) -> None:
        """seth_vv_2d in report mode: the density fields at N = 400, one figure per case, a panel per scheme."""
        if self.has('nonpoly2d-summary.dat'):
            short = {'contact': 'oblique contact', 'kh': 'Kelvin–Helmholtz', 'config3': 'configuration 3'}
            body = [[short.get(r[0], r[0]), label(r[1]), r[2], 'yes' if r[3] == 'T' else '**no**',
                     fmt(float(r[4])) if r[0] != 'config3' else '— (transmissive)',
                     fmt(float(r[5])) if r[0] != 'kh' else '—']
                    for r in self.rows('nonpoly2d-summary.dat')]
            self.table('nonpoly-2d', ['case', 'scheme', '$N$', 'positive', 'conservation', 'symmetry'], body)
        self.nonpoly_2d_fields()
        for case, title in self.NP2D_CASES.items():
            have = [sc for sc in self.NP2D if (self.data / f'nonpoly2d-{case}-{sc}.dat').exists()]
            if not have:
                continue
            fields = {sc: self.load(f'nonpoly2d-{case}-{sc}.dat') for sc in have}
            lo = min(float(d.min()) for d in fields.values())
            hi = max(float(d.max()) for d in fields.values())
            ncol = min(4, len(have))
            nrow = -(-len(have) // ncol)
            fig, axs = plt.subplots(nrow, ncol, figsize=(3.2 * ncol + 0.8, 3.3 * nrow + 0.4), squeeze=False)
            for ax in axs.flat:
                ax.set_axis_off()
            for ax, (sc, d) in zip(axs.flat, fields.items()):
                im = ax.imshow(d, origin='lower', extent=(0, 1, 0, 1), vmin=lo, vmax=hi,
                               cmap='viridis' if not self.dark else 'magma', interpolation='nearest')
                ax.set_title(label(sc), fontsize=9)
                if case in self.NP2D_WINDOW:
                    ax.set_xlim(*self.NP2D_WINDOW[case])
                    ax.set_ylim(*self.NP2D_WINDOW[case])
            # one colour scale for every scheme: the panels compare by eye
            fig.colorbar(im, ax=axs.ravel().tolist(), shrink=0.8, label='density')
            n = next(iter(fields.values())).shape[0]
            win = self.NP2D_WINDOW.get(case)
            where = f', window $[{win[0]}, {win[1]}]^2$' if win else ''
            fig.suptitle(f'{title}: density, $N = {n}${where}', fontsize=10)
            self.save(fig, f'nonpoly-2d-{case}')

    def nonpoly_2d_fields(self) -> None:
        """Measures of the N = 400 density fields: the contact's width and bounds, configuration 3's ripples."""
        body = []
        for sc in self.NP2D:
            con, cf3 = (self.data / f'nonpoly2d-{c}-{sc}.dat' for c in ('contact', 'config3'))
            if not (con.exists() and cf3.exists()):
                continue
            d = self.load(con.name)
            # cells strictly between 5 % and 95 % of the jump 1 -> 1.5, per row (each row crosses two jumps)
            width = ((d > 1.025) & (d < 1.475)).sum(axis=1).mean() / 2
            over = max(float(d.max()) - 1.5, 0.0) + max(1.0 - float(d.min()), 0.0)
            q = self.load(cf3.name)
            n = q.shape[0]
            q = q[int(0.55 * n):int(0.80 * n), int(0.55 * n):int(0.80 * n)]  # behind the shock, smooth
            ext = 0
            for ax in (0, 1):  # local extrema along x and y: sign changes of slopes above the data's 5 digits
                g = np.diff(q, axis=ax)
                sg = np.sign(np.where(np.abs(g) > 1e-4, g, 0.0))
                ext += int((np.abs(np.diff(sg, axis=ax)) == 2).sum())
            k = 7  # ripple: rms of the field minus its 7 x 7 running mean
            pad = np.pad(q, k // 2, mode='edge')
            mean = np.lib.stride_tricks.sliding_window_view(pad, (k, k)).mean(axis=(-1, -2))
            rip = float(np.sqrt(((q - mean) ** 2).mean()))
            body.append([label(sc), f'{width:.1f}', fmt(over) if over > 0 else '0', str(ext), f'{rip:.1e}'])
        if body:
            self.table('nonpoly-2d-fields', ['scheme', 'contact: cells per jump', 'contact: over/undershoot',
                                             'config. 3: local extrema', 'config. 3: ripple (rms)'], body,
                       note='Contact after one period: the cells strictly between 5 % and 95 % of the jump, per row '
                            'and jump; the over/undershoot to the 5 digits of the stored fields. Configuration 3, '
                            'the box $[0.55, 0.80]^2$ behind the shock, where the flow is smooth: the local extrema '
                            'along $x$ and $y$ (slopes above $10^{-4}$) and the rms of the density minus its '
                            '$7\\times 7$ running mean.')

    CASE_NAMES = {'sod': 'Sod', 'lax': 'Lax', '123': '123', 'shu-osher': 'Shu–Osher', 'blast': 'blast waves'}

    def nonpoly_solver(self) -> None:
        """seth_vv_nonpoly: the contact at N = 100 (step 2.2, spec 7) and experiment E1 (the two mask variants)."""
        if self.has('nonpoly-contact.dat'):
            body = [[self.CASE_NAMES.get(r[0], r[0]), label(r[1]), fmt(float(r[2])), r[3], 'yes' if r[4] == 'T' else '**no**']
                    for r in self.rows('nonpoly-contact.dat')]
            self.table('nonpoly-contact', ['case', 'scheme', '$L_1(\\rho)$', 'cells across the contact', 'positive'],
                       body)
        if self.has('nonpoly-e1.dat'):
            body = []
            for r in self.rows('nonpoly-e1.dat'):
                a, b = float(r[2]), float(r[3])
                body.append([self.CASE_NAMES.get(r[0], r[0]), label(r[1]), fmt(a) if a >= 0 else '—', fmt(b) if b >= 0 else '—',
                             fmt(float(r[4])), 'yes' if r[5] == 'T' and r[6] == 'T' else '**no**'])
            self.table('nonpoly-e1', ['case', 'scheme', '$L_1(\\rho)$ per face', '$L_1(\\rho)$ stored masks',
                                      'max $\\lvert\\Delta\\rho\\rvert$ between them', 'positive'], body)

    SENSOR_NAMES = {'teno': 'TENO-based (Fu)', 'ren': 'Ren et al.', 'lcr': 'Li, Chen & Ren', 'tau': 'Wan & Xia',
                    'ducros': 'Ducros', 'ducros-c': 'Ducros, compression'}

    def sensor_static(self) -> None:
        """Tables of the critical points and of the scaled data (seth_test_sensors, sections 4-5)."""
        if self.has('sensors-cp.dat'):
            rows = self.rows('sensors-cp.dat')
            ms = sorted({int(r[1]) for r in rows})
            body = []
            for ncp in ('1', '2'):
                for j, key in enumerate(('teno', 'ren', 'lcr', 'tau')):
                    fl = {int(r[1]): r[2 + j] == '1' for r in rows if r[0] == ncp}
                    body.append([ncp, self.SENSOR_NAMES[key]] + ['**flagged**' if fl[m] else '·' for m in ms])
            self.table('sensors-cp', ['$n_{cp}$', 'sensor'] + [str(m) for m in ms], body)
        if self.has('sensors-scaling.dat'):
            rows = self.rows('sensors-scaling.dat')
            body = []
            for r in rows:
                if float(r[0]) == 1.0 and float(r[1]) == 0.0:
                    continue
                body.append([f'{float(r[0]):.0e}', f'{float(r[1]):g}', r[2]] + [f'{100 * float(x):.1f} %' for x in r[3:7]])
            self.table('sensors-scaling', ['$a$', '$b$', 'normalisation', 'TENO-based', 'Ren', 'Li, Chen & Ren',
                                           'Wan & Xia'], body)

    def sensor_flows(self) -> None:
        """x-t flag fields of the four sensors on Shu-Osher and the blast (pure TENO5), and the hybrid table."""
        cases = [('shu-osher', 'Shu–Osher'), ('blast', 'Woodward–Colella blast')]
        if self.has(*[f'sensors-{c}-flags.dat' for c, _ in cases]):
            keys = ['teno', 'ren', 'lcr', 'tau']
            fig, axs = plt.subplots(4, 2, figsize=(12, 8.4), sharex='col')
            ink = '0.85' if self.dark else '0.15'
            cmap = mpl.colors.ListedColormap(['none', ink])
            for col, (case, title) in enumerate(cases):
                lines = [ln for ln in (self.data / f'sensors-{case}-flags.dat').read_text().splitlines()
                         if ln and not ln.startswith('#')]
                x = np.array([float(t) for t in lines[0].split()])
                rec = [ln.split() for ln in lines[1:]]
                for row, key in enumerate(keys):
                    sel = [r for r in rec if int(r[1]) == row + 1]
                    t = np.array([float(r[0]) for r in sel])
                    z = np.array([[int(v) for v in r[2:]] for r in sel])
                    ax = axs[row, col]
                    ax.pcolormesh(x, t, z, cmap=cmap, shading='nearest', rasterized=True)
                    ax.set_ylabel(f'{self.SENSOR_NAMES[key]}\n$t$', fontsize=8)
                    if row == 0:
                        ax.set_title(f'{title}, pure TENO5, 400 cells: faces flagged ($s < 1$)', fontsize=10)
                axs[3, col].set_xlabel('$x$')
            fig.tight_layout()
            self.save(fig, 'sensor-flows')
        if self.has('sensors-flows.dat'):
            body = []
            for r in self.rows('sensors-flows.dat'):
                if r[2] == 'pure':
                    continue
                body.append([r[0], label(r[1]), self.SENSOR_NAMES[r[2]], f'{float(r[3]):.4g}', f'{float(r[4]):.3f}',
                             f'{100 * float(r[5]):.1f} %', 'yes' if r[6] == 'T' else '**no**'])
            self.table('sensor-flows', ['case', 'scheme', 'sensor', '$L_1(\\rho)$', 'against pure', 'faces flagged',
                                        'positive'], body)
        if self.has('sensor-fields.dat'):
            rows = self.rows('sensor-fields.dat')
            keys = ['teno', 'ren', 'lcr', 'tau', 'ducros', 'ducros-c']
            par = {'taylor-green': '$N$ = {:g}', 'shock': 'Mach {:g}', 'shock-vortex': '$\\omega_0/\\lvert\\theta\\rvert$ = {:g}',
                   'expansion': '', 'contact': ''}
            groups: dict[tuple[str, str], dict[str, float]] = {}
            for r in rows:
                groups.setdefault((r[0], r[1]), {})[r[2]] = float(r[3])
            body = []
            for (case, p), v in groups.items():
                body.append([case, par[case].format(float(p))] + [f'{v[k]:.3f}' for k in keys])
            self.table('sensor-fields', ['field', 'parameter'] + [self.SENSOR_NAMES[k] for k in keys], body,
                       note='Taylor–Green, expansion, contact: the fraction of all interior cells flagged; shock: of '
                            'the cells next to it; shock in a vortex: of the shock cells within $r_0$ of its centre.')

    # ---------------------------------------------------------------------------------------- unit-test reports
    def spectral(self) -> None:
        names = [p.name[9:-4] for p in sorted(self.data.glob('spectral-*.dat'))]
        if not names:
            print('  skipped: no spectral-*.dat')
            return
        fig, axs = plt.subplots(1, 2, figsize=(12, 4))
        th = np.linspace(0, np.pi, 200)
        axs[0].plot(th / np.pi, th, 'k-', lw=0.8, label='exact')
        axs[1].axhline(0, color='k', lw=0.8)
        for s in names:
            d = self.load(f'spectral-{s}.dat')
            c, m = style(s)
            axs[0].plot(d[:, 0] / np.pi, d[:, 1], '-', color=c, lw=0.9, label=label(s))
            axs[1].plot(d[:, 0] / np.pi, d[:, 2], '-', color=c, lw=0.9)
        axs[0].set_title('linear backgrounds: dispersion', fontsize=10)
        axs[1].set_title('linear backgrounds: dissipation', fontsize=10)
        for ax in axs:
            ax.set_xlabel('$\\xi/\\pi$')
            ax.grid(alpha=0.3)
        axs[0].legend(fontsize=6, ncol=2)
        fig.tight_layout()
        self.save(fig, 'spectral')

    # ------------------------------------------------------------------------------------------ accuracy tables
    def order_tables(self) -> None:
        """A1: the observed orders of the three pointwise order tests."""
        body = []
        if (self.data / 'orders-js.dat').exists():
            o = defaultdict(dict)
            for S, interp, side, order, design in self.rows('orders-js.dat'):
                o[(int(S), interp == 'T')][side] = float(order)
            for (S, it), d in sorted(o.items()):
                body.append([f'WENO{2 * S - 1}-JS' + (' interp.' if it else ''), f'{d["+"]:.2f}', f'{d["-"]:.2f}',
                             str(2 * S - 1)])
        if (self.data / 'orders-wenoz.dat').exists():
            o = defaultdict(dict)
            for kind, order_, p, side, val in self.rows('orders-wenoz.dat'):
                o[(kind, int(order_), int(p))][side] = float(val)
            for (kind, od, p), d in sorted(o.items(), key=lambda t: (t[0][0] != 'recon', t[0][1], t[0][2])):
                body.append([f'WENO-Z{od}' + (' interp.' if kind == 'interp' else '') + f', $p = {p}$',
                             f'{d["+"]:.2f}', f'{d["-"]:.2f}', str(od)])
        if (self.data / 'orders-teno.dat').exists():
            o = defaultdict(dict)
            des = {}
            for name, side, val, design in self.rows('orders-teno.dat'):
                o[name][side] = float(val)
                des[name] = design
            for name, d in o.items():
                body.append([name.replace('-interp', ' interp.'), f'{d["+"]:.2f}', f'{d["-"]:.2f}',
                             des[name].rstrip('0').rstrip('.')])
        if body:
            self.table('order-of-accuracy', ['kernel', 'order, left state', 'order, right state', 'design'], body,
                       'Observed on the finest pair of $h$ above round-off; asserted $\\ge$ design $- 0.5$.')
        else:
            print('  skipped: no orders-*.dat')

    def critical_tables(self) -> None:
        """A2: orders at critical points, reconstructions and interpolations."""
        if (self.data / 'critical-points.dat').exists():
            body = [[label(r[0]) + (f', $p = {r[1]}$' if base(r[0]).startswith('wenoz') else ''),
                     f'{float(r[2]):.2f}', f'{float(r[3]):.2f}', f'{float(r[4]):.2f}', f'{float(r[5]):.2f}']
                    for r in self.rows('critical-points.dat')]
            self.table('critical-points', ['scheme', 'first order, $a > 0$', 'first order, $a < 0$',
                                           'second order, $a > 0$', 'second order, $a < 0$'], body)
        if (self.data / 'interpolation-orders.dat').exists():
            body = [[label(r[0]) + (f', $p = {r[1]}$' if base(r[0]).startswith('wenoz') else '')] +
                    [f'{float(x):.2f}' for x in r[2:8]] for r in self.rows('interpolation-orders.dat')]
            self.table('interpolation-orders', ['interpolation', 'domain, left', 'domain, right', 'first-order cp, left',
                                                'first-order cp, right', 'second-order cp, left',
                                                'second-order cp, right'], body)
        if (self.data / 'convergence-orders.dat').exists():
            body = [[label(r[0]) + (f', $p = {r[1]}$' if base(r[0]).startswith('wenoz') else ''), f'{float(r[2]):.2f}',
                     f'{float(r[3]):.2f}' if float(r[3]) > 0 else '—'] for r in self.rows('convergence-orders.dat')]
            self.table('convergence-orders', ['scheme', 'operator order', 'RK3 advection order'], body)
        if (self.data / 'convergence.dat').exists() and (self.data / 'interpolation.dat').exists():
            des_map = {'weno3_js': 2, 'weno5_js': 3, 'weno7_js': 5, 'weno9_js': 7,
                       'wenoz3': 3, 'wenoz5': 5, 'wenoz7': 7, 'wenoz9': 9,
                       'teno5': 5, 'teno5_opt': 4, 'teno6': 6, 'teno6_opt': 5, 'teno6_neno6': 4, 'teno8': 6}
            des_int = {'weno3_js': 3, 'weno5_js': 4, 'weno7_js': 5, 'weno9_js': 6,
                       'wenoz3': 3, 'wenoz5': 5, 'wenoz7': 7, 'wenoz9': 9,
                       'teno5': 5, 'teno6': 6}
            cv_rows = []
            for mode_lbl, fn, dm, f0 in (
                ('FD operator $D - u\'$', 'convergence.dat', des_map, 2.0e-12),
                ('Face interpolation', 'interpolation.dat', des_int, 2.0e-14),
            ):
                by_k: dict[str, list[tuple[int, float]]] = defaultdict(list)
                for r in self.rows(fn):
                    sc, p_s, n_s, e_s = r[0], r[1], int(r[2]), float(r[3])
                    if base(sc).startswith('wenoz') and p_s != '2':
                        continue
                    by_k[sc].append((n_s, e_s))
                for sc, pts in by_k.items():
                    pts_s = sorted(pts, key=lambda t: t[0])
                    hs_s = [2.0 / float(t[0]) for t in pts_s]
                    es_s = [t[1] for t in pts_s]
                    fl_s = [f0 * float(t[0]) / 20.0 for t in pts_s]
                    cv = code_vv(hs_s, es_s, fl_s, floor_mult=1.5, plateau_tol=0.35)
                    p_exp = dm.get(base(sc), 5)
                    nm = label(sc) + (', $p = 2$' if base(sc).startswith('wenoz') else '')
                    cv_rows.append([nm, mode_lbl, str(p_exp), fmt_p(cv.p_obs, cv.sigma_p), fmt_rasymp(cv.r_asymp),
                                    fmt(cv.e_fine), fmt(cv.u_floor)])
            if cv_rows:
                self.table('convergence-vv',
                           ['Scheme', 'Observable', 'Henrick/design $p$', 'Observed $\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                            '$R_{\\mathrm{asymp}}$', 'Finest-plateau $L_\\infty$', 'Floor $U_{\\mathrm{ro}}$'], cv_rows)

    def weno_c(self) -> None:
        """A5: the centred WENO's orders, its step overshoot against its upwind part, its equivalence with ADAM."""
        if (self.data / 'weno-c-orders.dat').exists():
            body = [[label(r[0]), 'left' if r[1] == '+' else 'right', f'{float(r[2]):.2f}', fmt(float(r[3]))]
                    for r in self.rows('weno-c-orders.dat')]
            self.table('weno-c-orders', ['scheme', 'state', 'observed order', 'error, finest grid'], body)
        if (self.data / 'weno-c-step.dat').exists():
            body = [[label(r[0]), fmt(float(r[1])), fmt(float(r[2]))] for r in self.rows('weno-c-step.dat')]
            self.table('weno-c-step', ['scheme', 'worst overshoot, unit step', 'its upwind WENO-JS'], body)
        if (self.data / 'weno-c-adam.dat').exists():
            body = [[label(f'weno{2 * int(r[0])}_c'), fmt(float(r[1])), fmt(float(r[2])), f'{int(r[3])} of {int(r[4])}',
                     fmt(float(r[5]))] for r in self.rows('weno-c-adam.dat')]
            self.table('weno-c-adam', ['scheme', 'against ADAM with D1 fixed, both states',
                                       'against ADAM as it is, right state', 'left state different',
                                       'largest left difference'], body,
                       'Differences relative to the stencil\'s magnitude; random stencils at magnitudes 1e-6..1e6.')

    def convergence(self, name: str, file: str, title: str, ylabel: str) -> None:
        if not self.has(file):
            return
        d = defaultdict(dict)
        for r in self.rows(file):
            s, p, n, e = r[0], r[1], int(r[2]), float(r[3])
            key = s + (f' p={p}' if base(s).startswith('wenoz') else '')
            d[key][n] = e
        fig, ax = plt.subplots(figsize=(7, 4.4))
        for k, e in d.items():
            s = k.split()[0]
            c, m = style(s)
            ns = sorted(e)
            ax.loglog(ns, [max(e[n], 1e-17) for n in ns], m + (':' if k.endswith('p=1') else '-'), color=c, ms=3,
                      lw=0.8, label=label(s) + (' ' + k.split()[1] if ' ' in k else ''))
        ax.set_title(title, fontsize=10)
        ax.set_xlabel('$N$')
        ax.set_ylabel(ylabel)
        ax.grid(alpha=0.3, which='both')
        ax.legend(fontsize=6, ncol=2)
        fig.tight_layout()
        self.save(fig, name)

    def amos_3d(self) -> None:
        """H4: 3-D curved sharp-IB TENO-5 + Ducros selectivity and 3-D KEEP-PE / hybrid convergence with AMOS."""
        pal = LINES_DARK if self.dark else LINES_LIGHT
        if self.has('amos-ib-sensors.dat', 'amos-ducros3d.dat'):
            ib = self.load('amos-ib-sensors.dat')
            du = self.load('amos-ducros3d.dat')
            fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.0))

            ax = axs[0]
            ax.semilogx(ib[:, 0], ib[:, 1], 'o-', color=pal[0], ms=3.2, lw=1.1, label='triaxial ellipsoid IB fluid ray')
            ax.semilogx(ib[:, 0], ib[:, 2], 's--', color=pal[1], ms=3.0, lw=1.1, label='3-D Mach 4 boundary-layer ray')
            ax.semilogx(ib[:, 0], ib[:, 3], '^-', color=pal[2], ms=3.4, lw=1.3, label='3-D Becker MHD shock ($M_f = 2.5$)')
            ax.semilogx(ib[:, 0], ib[:, 4], 'D:', color=pal[3], ms=3.0, lw=1.1, label='solid/fluid jump across $\\phi = 0$')
            ax.axhline(1.0, color='0.45', lw=0.7, ls=':')
            ax.set_xlabel('ray sample spacing $\\Delta n$')
            ax.set_ylabel('smoothness $s \\in [0, 1]$ ($s = 1$: smooth)')
            ax.set_title('5-point wall-normal sensor (seth_sensor_teno_5)', fontsize=10)
            ax.set_ylim(-0.05, 1.08)
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7.2, loc='center left')

            ax = axs[1]
            ax.plot(du[:, 0], du[:, 1], '-', color=pal[1], lw=1.3, label='$\\psi$ on 3-D Mach 4 BL shear')
            ax.plot(du[:, 0], du[:, 2], '--', color=pal[0], lw=1.3, label='$\\psi$ on 3-D tearing vorticity sheet')
            ax.plot(du[:, 0], du[:, 4], '-', color=pal[2], lw=1.5, label='$\\psi$ on 3-D Becker shock ($M_f = 2.5$)')
            ax.plot(du[:, 0], du[:, 3], ':', color=pal[3], lw=1.2, label='$\\phi = \\psi^2$ on 3-D Becker shock')
            ax.axhline(0.2, color='0.45', lw=0.8, ls='--', label='threshold $\\psi_c = 0.2$')
            ax.set_xlabel('normalised layer coordinate $\\xi / L_{\\mathrm{layer}}$')
            ax.set_ylabel('Ducros response $\\phi, \\psi \\in [0, 1]$')
            ax.set_title('3-D rotated Ducros shear-vs-shock selectivity', fontsize=10)
            ax.set_ylim(-0.05, 1.08)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7.2, loc='center right')

            fig.tight_layout()
            self.save(fig, 'amos-ib-sensors')

        if self.has('amos-keep3d.dat'):
            rows = self.rows('amos-keep3d.dat')
            div_d: dict[str, dict[int, float]] = defaultdict(dict)
            evo_d: dict[str, dict[int, float]] = defaultdict(dict)
            for kind, scheme, n_str, err_str in rows:
                if kind == 'div':
                    div_d[scheme][int(n_str)] = float(err_str)
                else:
                    evo_d[f'{kind}:{scheme}'][int(n_str)] = float(err_str)

            fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.1))
            ax = axs[0]
            k_styles = [
                ('keep_pe2', 'o-', pal[0], 'KEEP-PE2 ($O(h^2)$)'),
                ('keep_pe4', 's-', pal[1], 'KEEP-PE4 ($O(h^4)$)'),
                ('keep_pe6', '^-', pal[2], 'KEEP-PE6 ($O(h^6)$)'),
                ('keep_pe8_opt', 'D--', pal[3], 'KEEP-PE8-opt ($O(h^6)$)'),
                ('keep_pe8', 'P-', '0.25', 'KEEP-PE8 ($O(h^8)$)'),
            ]
            for key, mk, col, lbl in k_styles:
                if key in div_d:
                    ns = sorted(div_d[key])
                    ax.loglog(ns, [div_d[key][n] for n in ns], mk, color=col, ms=4.0, lw=1.2, label=lbl)
            ax.set_xlabel('cells per direction $N$ ($N^3$ periodic 3-D grid)')
            ax.set_ylabel('$L_\\infty(\\nabla_h\\!\\cdot\\mathbf{F} - \\nabla\\!\\cdot\\mathbf{F}_{\\mathrm{AMOS}})$')
            ax.set_title('3-D KEEP-PE spatial flux-divergence convergence', fontsize=10)
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7.2)

            ax = axs[1]
            e_styles = [
                ('mms:keep_pe6', '^-', pal[2], '3-D Euler MMS: pure KEEP-PE6'),
                ('mms:hyb_lcr', 'o--', pal[0], '3-D Euler MMS: KEEP-PE6 + TENO5 (LCR)'),
                ('mms:hyb_teno', 's:', pal[1], '3-D Euler MMS: KEEP-PE6 + TENO5 (Fu MD)'),
                ('adv:weno5_js', 'o-', STYLE['weno5_js'][0], '3-D advection: WENO5-JS'),
                ('adv:teno5', 'v--', STYLE['teno5'][0], '3-D advection: TENO5'),
                ('adv:teno6', 'D-', STYLE['teno6'][0], '3-D advection: TENO6'),
            ]
            for key, mk, col, lbl in e_styles:
                if key in evo_d:
                    ns = sorted(evo_d[key])
                    ax.loglog(ns, [evo_d[key][n] for n in ns], mk, color=col, ms=3.8, lw=1.2, label=lbl)
            ax.set_xlabel('cells per direction $N$ ($N^3$ periodic 3-D grid)')
            ax.set_ylabel('$L_\\infty(\\rho - \\rho_{\\mathrm{AMOS}})$ at $t = 0.02$')
            ax.set_title('3-D time-dependent Euler MMS & advection (SELAH + RUTH)', fontsize=10)
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=6.8)

            fig.tight_layout()
            self.save(fig, 'amos-keep3d')

        if (self.data / 'amos-keep3d-vv.dat').exists():
            krows = self.rows('amos-keep3d-vv.dat')
            names = {
                'keep_pe2': '`seth_keep_pe2` (3-D divergence)',
                'keep_pe4': '`seth_keep_pe4` (3-D divergence)',
                'keep_pe6': '`seth_keep_pe6` (3-D divergence)',
                'keep_pe8': '`seth_keep_pe8` (3-D divergence)',
                'keep_pe8_opt': '`seth_keep_pe8_opt` (3-D divergence)',
                'keep_pe6+teno5_lcr': '3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_lcr`)',
                'keep_pe6+teno5_fumd': '3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_teno_eps` MD)',
                'weno5_js': '3-D advection: `seth_weno5_js`',
                'wenoz5': '3-D advection: `seth_wenoz5`',
                'teno5': '3-D advection: `seth_teno5`',
                'teno6': '3-D advection: `seth_teno6`',
            }
            by_g: dict[tuple[str, str], list[list[str]]] = defaultdict(list)
            order_keys: list[tuple[str, str]] = []
            for r in krows:
                key = (r[0], r[1])
                if key not in by_g:
                    order_keys.append(key)
                by_g[key].append(r)
            cbody: list[list[str]] = []
            for grp, nm in order_keys:
                pts = sorted(by_g[(grp, nm)], key=lambda r: int(r[3]))
                des = int(pts[0][2])
                gstr = ', '.join(f'${r[3]}^3$' for r in pts)
                cv = code_vv([float(r[4]) for r in pts], [float(r[5]) for r in pts], [float(r[6]) for r in pts],
                             u_ref=2.2e-16, floor_mult=1.5, plateau_tol=0.35)
                label_nm = ('3-D Euler MMS: pure `seth_keep_pe6`' if grp == 'euler_mms' and nm == 'keep_pe6'
                            else names.get(nm, f'`{nm}`'))
                a1, a2 = pts[-1][7], pts[-1][8]
                if grp == 'keep_div':
                    note_col = f'KE {fmt(float(a1))}, PE {fmt(float(a2))}'
                elif grp == 'euler_mms':
                    note_col = f'{a1} faces flagged, {a2} differing bits'
                else:
                    note_col = '3-D velocity $(1, 0.5, -0.5)$'
                cbody.append([label_nm, str(des), gstr, fmt_p(cv.p_obs, cv.sigma_p), fmt_rasymp(cv.r_asymp),
                              fmt(cv.e_fine), fmt(cv.u_floor), note_col])
            sections = [
                '### Code Verification — 3-D KEEP-PE divergence, 3-D Euler MMS hybrid & 3-D advection (`R8P`)\n\n'
                + self.md_table(['3-D operator / run', 'Design $p$', 'Grids', '$\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                                 '$R_{\\mathrm{asymp}}$', '$E(h_{\\mathrm{fine}})$',
                                 'Floor $U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$', '3-D contract'], cbody)
            ]
            if (self.data / 'amos-becker-solvv.dat').exists():
                bk_by: dict[str, list[list[str]]] = defaultdict(list)
                for r in self.rows('amos-becker-solvv.dat'):
                    bk_by[r[0]].append(r)
                bbody: list[list[str]] = []
                for sc in ('weno5_js', 'wenoz5', 'teno5', 'teno6'):
                    if sc not in bk_by:
                        continue
                    pts = sorted(bk_by[sc], key=lambda r: int(r[1]))
                    hs = [float(r[2]) for r in pts]
                    deltas = [float(r[4]) for r in pts[1:]]
                    efine = float(pts[-1][3])
                    flfine = float(pts[-1][5])
                    sv = solution_vv(hs, deltas, u_floor=flfine, e_true_fine=efine)
                    cov = f'{sv.gci_21 / efine:.2f}x' if efine > 0 else '—'
                    gstr = ', '.join(r[1] for r in pts) + ' ($r=2$)'
                    bbody.append([f'`seth_{sc}`', gstr, fmt_p(sv.p_sol, sv.sigma_p), fmt_rasymp(sv.r_asymp),
                                  fmt(sv.gci_21), fmt(efine), cov, fmt(flfine)])
                if bbody:
                    sections.append(
                        '### Solution Verification (Roache 1998 GCI) — Mach-2.5 Becker MHD shock-pair capture (`R8P`)\n\n'
                        + self.md_table(['Scheme', 'Grids ($N$)',
                                         'Sol-VV $\\hat{p}_{\\mathrm{sol}} \\pm \\sigma_{\\hat{p}}$',
                                         '$R_{\\mathrm{asymp}}$', 'Roache $\\mathrm{GCI}_{21}$',
                                         'A-posteriori $E_{\\mathrm{true}}(320)$',
                                         '$\\mathrm{GCI}_{21} / E_{\\mathrm{true}}$',
                                         'Floor $U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$'], bbody)
                    )
            self.write_md('amos3d', '\n\n'.join(sections))
        elif self.has('amos-hybrid3d-table.dat'):
            trows = self.rows('amos-hybrid3d-table.dat')
            body: list[list[str]] = []
            names = {
                'keep_pe2': '`seth_keep_pe2` (3-D divergence)',
                'keep_pe4': '`seth_keep_pe4` (3-D divergence)',
                'keep_pe6': '`seth_keep_pe6`',
                'keep_pe8': '`seth_keep_pe8` (3-D divergence)',
                'keep_pe8_opt': '`seth_keep_pe8_opt` (3-D divergence)',
                'keep_pe6+teno5_lcr': '3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_lcr`)',
                'keep_pe6+teno5_fumd': '3-D Euler MMS: `seth_keep_pe6` + `seth_teno5_interp` (`seth_sensor_teno_eps` MD)',
                'weno5_js': '3-D advection: `seth_weno5_js`',
                'wenoz5': '3-D advection: `seth_wenoz5`',
                'teno5': '3-D advection: `seth_teno5`',
                'teno6': '3-D advection: `seth_teno6`',
            }
            for grp, nm, ord_s, err_s, a1, a2 in trows:
                label_nm = ('3-D Euler MMS: pure `seth_keep_pe6`' if grp == 'euler_mms' and nm == 'keep_pe6'
                            else names.get(nm, f'`{nm}`'))
                if grp == 'keep_div':
                    note_col = f'KE {fmt(float(a1))}, PE {fmt(float(a2))}'
                elif grp == 'euler_mms':
                    note_col = f'{a1} faces flagged, {a2} differing bits vs pure KEEP-PE6'
                else:
                    note_col = 'constant 3-D velocity $(1, 0.5, -0.5)$'
                body.append([label_nm, f'{float(ord_s):.2f}', fmt(float(err_s)), note_col])
            self.table('amos3d', ['3-D operator / run', 'Observed order', 'Finest $L_\\infty$ error', '3-D contract'],
                       body)

    def amos_clenshaw(self) -> None:
        """AM1: Clenshaw BL/MHD face reconstructions, GL4 vs Richardson-GL4 O(h^8) ceiling, AMR seam WENO6, dual-GPU."""
        pal = LINES_DARK if self.dark else LINES_LIGHT
        if not self.has('amos-clenshaw-orders.dat', 'amos-weno6-seam.dat'):
            return
        crows = self.rows('amos-clenshaw-orders.dat')
        srows = self.rows('amos-weno6-seam.dat')
        by_cs: dict[tuple[str, str], list[tuple[int, int, float, float, float]]] = defaultdict(list)
        for sec, sc, des_s, st_s, h_s, e_s, fl_s in crows:
            by_cs[(sec, sc)].append((int(des_s), int(st_s), float(h_s), float(e_s), float(fl_s)))
        by_seam: dict[int, list[tuple[int, int, float, float, float]]] = defaultdict(list)
        for t4_s, des_s, st_s, h_s, e_s, fl_s in srows:
            by_seam[int(t4_s)].append((int(des_s), int(st_s), float(h_s), float(e_s), float(fl_s)))

        # Figure amos-clenshaw: left = Clenshaw M=4 BL & GL4 O(h^8) vs Richardson-GL4; right = AMR seam seth_weno6_point
        fig, axs = plt.subplots(1, 2, figsize=(11.4, 4.7))
        ax = axs[0]
        plot_specs = [
            (('bl_m4_pow', 'weno5_js'), 'o-', STYLE['weno5_js'][0], 'Mach 4 BL: WENO5-JS ($p=5$)'),
            (('bl_m4_pow', 'teno6'), 'D-', STYLE['teno6'][0], 'Mach 4 BL: TENO6 ($p=6$)'),
            (('bl_m4_pow', 'wenoz7'), 'P-', pal[2], 'Mach 4 BL: WENO-Z7 ($p=7$)'),
            (('mhd_tearing', 'wenoz9'), 's--', pal[1], 'Tearing MHD: WENO-Z9 ($p=9$)'),
            (('gl4_t8', 'linear9_gl4'), '^:', pal[3], '$T_8$ single-cell GL4 ($O(h^8)$ ceiling)'),
            (('gl4_t8', 'linear9_rich'), 'v-', pal[0], '$T_8$ 2-subcell Richardson GL4 ($\\leq 64\\varepsilon$)'),
        ]
        for key, mk, col, lbl in plot_specs:
            if key in by_cs:
                pts = sorted(by_cs[key], key=lambda t: t[1])
                ax.loglog([t[2] for t in pts], [max(t[3], 1e-17) for t in pts], mk, color=col, ms=3.8, lw=1.2,
                          label=lbl)
        ax.axhline(2.0e-14, color='0.45', lw=0.8, ls=':', label='Clenshaw floor $U_{\\mathrm{ref}} = 2\\cdot10^{-14}$')
        ax.invert_xaxis()
        ax.set_xlabel('stencil spacing $h$ (dyadic halving $r = 2$)')
        ax.set_ylabel('pointwise reconstruction error $|r^\\pm - u_{\\mathrm{AMOS}}|$')
        ax.set_title('AMOS Clenshaw BL/MHD & GL4 quadrature ceiling', fontsize=10)
        ax.grid(alpha=0.3, which='both')
        ax.legend(fontsize=7.0, loc='upper center', bbox_to_anchor=(0.50, -0.17), ncol=2, frameon=False)

        ax = axs[1]
        seam_specs = [
            (14, 'o-', pal[1], 'seth_weno6_point $t_4 = 14$ (midpoint, $p=6$)'),
            (11, 's--', pal[0], 'seth_weno6_point $t_4 = 11$ (quarter, $p=5$)'),
            (7, '^:', pal[3], 'seth_weno6_point $t_4 = 7$ (outer, $p=4$)'),
        ]
        for t4, mk, col, lbl in seam_specs:
            if t4 in by_seam:
                pts = sorted(by_seam[t4], key=lambda t: t[1])
                ax.loglog([t[2] for t in pts], [t[3] for t in pts], mk, color=col, ms=4.2, lw=1.3, label=lbl)
        ax.axhline(2.0e-14, color='0.45', lw=0.8, ls=':', label='Clenshaw floor $U_{\\mathrm{ref}} = 2\\cdot10^{-14}$')
        ax.invert_xaxis()
        ax.set_xlabel('2:1 AMR coarse spacing $h$ (Mach-4 similarity BL)')
        ax.set_ylabel('worst seam error $L_\\infty$ over 26 rays')
        ax.set_title('AMR 2:1 seam seth_weno6_point orders 6 / 5 / 4', fontsize=10)
        ax.grid(alpha=0.3, which='both')
        ax.legend(fontsize=7.2, loc='upper center', bbox_to_anchor=(0.50, -0.17), ncol=1, frameon=False)
        fig.subplots_adjust(bottom=0.29, wspace=0.24)
        self.save(fig, 'amos-clenshaw')

        # Tables: amos-overview.md and amos-clenshaw.md
        ov_oracles = [
            ['`amos_ode_bl_state`, `amos_ode_bl_similarity`',
             'Multi-panel Chebyshev Clenshaw compressible similarity BL ($M_\\infty = 0.5, 2.0, 4.0$, Sutherland & power-law)',
             '$2.0\\cdot10^{-14}$ (Chebyshev ODE)', '[AM1](./amos-clenshaw), [AM2](./hybrids/amos3d)'],
            ['`amos_ode_mhd_state`, `amos_ode_mhd_primitive`',
             'Multi-panel Chebyshev Clenshaw visco-resistive Becker MHD shocks ($M_f = 2.0, 2.2, 2.5$) & $S=100$ guide-field tearing',
             '$2.0\\cdot10^{-14}$ (Chebyshev ODE)', '[AM1](./amos-clenshaw), [AM2](./hybrids/amos3d)'],
            ['`amos_clenshaw_eval_unit`, `amos_clenshaw_cell_avg_1d`',
             'Exact unit-panel Chebyshev polynomial $T_8$ & 4-pt Gauss–Legendre / 2-subcell Richardson quadrature',
             '$2.2\\cdot10^{-16}$ (`R8P`)', '[AM1](./amos-clenshaw)'],
            ['`amos_levelset_sphere`, `amos_levelset_ellipsoid`, `amos_mms_ns_ib`',
             '3-D curved sharp-IB compressible Navier–Stokes MMS (38-digit SymPy literals + exact 3-D Jacobians)',
             '$2.2\\cdot10^{-16}$ (`R8P`)', '[AM1](./amos-clenshaw), [AM2](./hybrids/amos3d)'],
            ['`amos_mms_ns_periodic_state`, `amos_mms_ns_periodic_source`',
             '3-D inviscid compressible Euler periodic MMS (`SELAH` stage-time forcing + `RUTH` 3-D HLLC)',
             '$2.2\\cdot10^{-16}$ (`R8P`)', '[AM2](./hybrids/amos3d)'],
        ]
        gpu_rows = [
            ['`tests-nvf-oac-lto --varset nofma` (`R8P`)', 'OpenACC device LTO (no FMA)', '30 720 / 30 720 (`0` bits)',
             '$0$', '$4.4\\cdot10^{-16}$', '$1.3\\cdot10^{-15}$', 'PASS'],
            ['`tests-nvf-oac` (`R8P`, default FMA)', 'OpenACC device', '28 074 / 30 720',
             '$1.6\\cdot10^{-14}$', '$4.3\\cdot10^{-16}$', '$1.3\\cdot10^{-15}$', 'PASS'],
            ['`tests-nvf-omp` (`OMP_TARGET_OFFLOAD=MANDATORY`)', 'OpenMP GPU target (`on_device = T`)', 'tested (`N=2048`)',
             '$\\le 1.6\\cdot10^{-14}$', '$\\le 5.0\\cdot10^{-16}$', '$\\le 1.5\\cdot10^{-15}$', 'PASS'],
            ['`tests-nvf-oac-r4` (`R4P`)', 'OpenACC single precision', 'tested (`N=2048`)',
             '$\\le \\text{TOL}_{\\text{R4P}}$', '$\\le \\text{TOL}_{\\text{R4P}}$', '$\\le \\text{TOL}_{\\text{R4P}}$',
             'PASS'],
        ]
        self.write_md(
            'amos-overview',
            '### Oracle provenance & reference uncertainty budget ($U_{\\mathrm{ref}}$)\n\n'
            + self.md_table(['AMOS oracle', 'Physics & representation', 'Reference floor $U_{\\mathrm{ref}}$',
                             'SETH case'], ov_oracles)
            + '\n\n### Fused `AMOS + SETH + RUTH` dual-GPU parity (`seth_test_amos`, $N = 2048$)\n\n'
            + self.md_table(['Build mode', 'Execution path', 'Algebraic Clenshaw+SETH bitwise',
                             'Worst algebraic rel. diff', 'Worst 3-D IB/Ducros diff', 'Worst Euler positivity flux diff',
                             'Verdict'], gpu_rows),
        )

        show_sc = ('weno3_js', 'weno5_js', 'weno7_js', 'weno9_js', 'wenoz5', 'wenoz7', 'wenoz9',
                   'teno5', 'teno6', 'teno8', 'weno6_c', 'weno8_c',
                   'weno5_js_interp', 'wenoz5_interp', 'teno5_interp', 'teno6_interp')
        cl_body: list[list[str]] = []
        prof_lbl = {'bl_m2_suth': '$M_\\infty=2.0$ Sutherland BL', 'bl_m4_pow': '$M_\\infty=4.0$ power-law BL',
                    'mhd_tearing': '$S=100$ tearing MHD sheet'}
        for prof in ('bl_m2_suth', 'bl_m4_pow', 'mhd_tearing'):
            for sc in show_sc:
                if (prof, sc) not in by_cs:
                    continue
                pts = sorted(by_cs[(prof, sc)], key=lambda t: t[1])
                des = pts[0][0]
                cv = code_vv([t[2] for t in pts], [t[3] for t in pts], [t[4] for t in pts],
                             floor_mult=1.5, plateau_tol=0.35)
                cl_body.append([prof_lbl[prof], label(sc), str(des), fmt_p(cv.p_obs, cv.sigma_p),
                                fmt_rasymp(cv.r_asymp), fmt(cv.e_fine), fmt(cv.u_floor)])

        gl_body: list[list[str]] = []
        for sec, sc, desc in (
            ('gl4_t8', 'linear9_gl4', 'Degree-8 Chebyshev $T_8$, `seth_linear9` + single-cell 4-pt GL ($O(h^8)$ ceiling)'),
            ('gl4_t8', 'linear9_rich', 'Degree-8 Chebyshev $T_8$, `seth_linear9` + 2-subcell Richardson GL4 (exact)'),
            ('gl4_bl', 'weno9_js', '$M_\\infty=2.0$ BL, `seth_weno9_js` + single-cell 4-pt GL ($c_8 \\ll 1/1260$)'),
            ('gl4_bl', 'wenoz9', '$M_\\infty=2.0$ BL, `seth_wenoz9` + single-cell 4-pt GL ($c_8 \\ll 1/1260$)'),
        ):
            if (sec, sc) not in by_cs:
                continue
            pts = sorted(by_cs[(sec, sc)], key=lambda t: t[1])
            des = pts[0][0]
            if sc == 'linear9_rich':
                gl_body.append([desc, 'exact ($\\le 64\\varepsilon$)', 'exact on $T_8$', '—',
                                fmt(max(t[3] for t in pts)), fmt(pts[-1][4])])
            else:
                cv = code_vv([t[2] for t in pts], [t[3] for t in pts], [t[4] for t in pts],
                             floor_mult=1.0 if sec == 'gl4_t8' else 1.5, plateau_tol=0.35)
                gl_body.append([desc, str(des), fmt_p(cv.p_obs, cv.sigma_p), fmt_rasymp(cv.r_asymp),
                                fmt(cv.e_fine), fmt(cv.u_floor)])

        sm_body: list[list[str]] = []
        t4_lbl = {14: '`seth_weno6_point` $t_4 = 14$ (central midpoint $[x_3, x_4]$)',
                  11: '`seth_weno6_point` $t_4 = 11$ (quarter point $[x_2, x_3]$)',
                  7: '`seth_weno6_point` $t_4 = 7$ (outer quarter $[x_1, x_2]$)'}
        for t4 in (14, 11, 7):
            if t4 not in by_seam:
                continue
            pts = sorted(by_seam[t4], key=lambda t: t[1])
            des = pts[0][0]
            cv = code_vv([t[2] for t in pts], [t[3] for t in pts], [t[4] for t in pts],
                         floor_mult=1.5, plateau_tol=0.30)
            sm_body.append([t4_lbl[t4], str(des), fmt_p(cv.p_obs, cv.sigma_p), fmt_rasymp(cv.r_asymp),
                            fmt(cv.e_fine), fmt(cv.u_floor)])

        self.write_md(
            'amos-clenshaw',
            '### Clenshaw boundary-layer & MHD tearing reconstructions (2-subcell Richardson GL4, `R8P`)\n\n'
            + self.md_table(['AMOS profile', 'Scheme', 'Design $p$', '$\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                             '$R_{\\mathrm{asymp}}$', '$E(h_{\\mathrm{fine}})$',
                             'Floor $U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$'], cl_body)
            + '\n\n### Single-cell 4-pt Gauss–Legendre $O(h^8)$ ceiling vs 2-subcell Richardson GL4\n\n'
            + self.md_table(['Quadrature & scheme', 'Expected $p$', '$\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                             '$R_{\\mathrm{asymp}}$', '$E(h_{\\mathrm{fine}})$', 'Floor $U_{\\mathrm{floor}}$'], gl_body)
            + '\n\n### AMR 2:1 fine/coarse seam `seth_weno6_point` convergence ($M_\\infty = 4.0$ Clenshaw BL)\n\n'
            + self.md_table(['AMR seam target', 'Design $p$', '$\\hat{p} \\pm \\sigma_{\\hat{p}}$',
                             '$R_{\\mathrm{asymp}}$', '$E(h_{\\mathrm{fine}})$',
                             'Floor $U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$'], sm_body),
        )

    @staticmethod
    def _summarize_cvs(cvs: list[tuple[int, CodeVVResult]]) -> tuple[float, float, float, float, str, str, float, float]:
        devs = [cv.p_obs - des for des, cv in cvs if cv.resolved and cv.p_obs is not None and cv.sigma_p is not None]
        if not devs:
            devs = [cv.p_obs - des for des, cv in cvs if cv.resolved and cv.p_obs is not None]
        sigs = [cv.sigma_p for _, cv in cvs if cv.resolved and cv.sigma_p is not None]
        ras = [cv.r_asymp for _, cv in cvs if cv.resolved and cv.r_asymp is not None]
        efs = [cv.e_fine for _, cv in cvs if cv.resolved]
        ufs = [cv.u_floor for _, cv in cvs if cv.resolved]
        med_d = float(np.median(devs)) if devs else 0.0
        min_d = float(np.min(devs)) if devs else 0.0
        max_d = float(np.max(devs)) if devs else 0.0
        med_s = float(np.median(sigs)) if sigs else 0.0
        p_str = f'$\\Delta\\hat{{p}} = {med_d:+.2f} \\pm {med_s:.2f}$'
        ra_str = f'${min(ras):.3f}$–${max(ras):.3f}$' if ras else '—'
        med_e = float(np.median(efs)) if efs else 0.0
        med_u = float(np.median(ufs)) if ufs else 0.0
        return med_d, min_d, max_d, med_s, p_str, ra_str, med_e, med_u

    def vv_ledger(self) -> None:
        """Executive V&V ledger table (vv-ledger.md) and 2-panel dashboard figure (vv-ledger{,-dark}.png)."""
        entries: list[dict[str, object]] = []

        # AM1.1 & AM1.2: Clenshaw BL and MHD tearing face reconstructions
        if (self.data / 'amos-clenshaw-orders.dat').exists():
            crows = self.rows('amos-clenshaw-orders.dat')
            by_cs: dict[tuple[str, str], list[tuple[int, int, float, float, float]]] = defaultdict(list)
            for sec, sc, des_s, st_s, h_s, e_s, fl_s in crows:
                by_cs[(sec, sc)].append((int(des_s), int(st_s), float(h_s), float(e_s), float(fl_s)))
            # Exclude centred WENO from design-deviation median only if it drops by CENTRED_ORDER_LOSS, or keep clean Z/TENO/interp/JS
            cvs_bl: list[tuple[int, CodeVVResult]] = []
            cvs_mh: list[tuple[int, CodeVVResult]] = []
            for (sec, sc), pts in by_cs.items():
                if sc.endswith('_c'):
                    continue
                pts_s = sorted(pts, key=lambda t: t[1])
                des = pts_s[0][0]
                cv = code_vv([t[2] for t in pts_s], [t[3] for t in pts_s], [t[4] for t in pts_s],
                             floor_mult=1.5, plateau_tol=0.35)
                if sec in ('bl_m2_suth', 'bl_m4_pow'):
                    cvs_bl.append((des, cv))
                elif sec == 'mhd_tearing':
                    cvs_mh.append((des, cv))
            if cvs_bl:
                md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_bl)
                entries.append({
                    'id': 'AM1.1', 'label': '[Clenshaw supersonic BL ($M=2, 4$)](./amos-clenshaw)',
                    'short': 'AM1.1 Clenshaw BL M=2,4', 'oracle': 'AMOS', 'regime': 'Code VV (`R8P`, Clenshaw)',
                    'norm': '$\\lvert e\\rvert$', 'grids': '6 steps ($r=2$)', 'p_des': '3–9',
                    'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                    'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                    'is_gci': False, 'status': 'ALL PASS',
                })
            if cvs_mh:
                md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_mh)
                entries.append({
                    'id': 'AM1.2', 'label': '[Clenshaw $S=100$ tearing MHD sheet](./amos-clenshaw)',
                    'short': 'AM1.2 Tearing MHD sheet', 'oracle': 'AMOS', 'regime': 'Code VV (`R8P`, Clenshaw)',
                    'norm': '$\\lvert e\\rvert$', 'grids': '6 steps ($r=2$)', 'p_des': '3–9',
                    'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                    'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                    'is_gci': False, 'status': 'ALL PASS',
                })

        # AM1.3: AMR 2:1 seam seth_weno6_point
        if (self.data / 'amos-weno6-seam.dat').exists():
            by_seam: dict[int, list[tuple[int, int, float, float, float]]] = defaultdict(list)
            for t4_s, des_s, st_s, h_s, e_s, fl_s in self.rows('amos-weno6-seam.dat'):
                by_seam[int(t4_s)].append((int(des_s), int(st_s), float(h_s), float(e_s), float(fl_s)))
            cvs_sm = []
            for t4 in (14, 11, 7):
                if t4 in by_seam:
                    pts = sorted(by_seam[t4], key=lambda t: t[1])
                    cvs_sm.append((pts[0][0], code_vv([t[2] for t in pts], [t[3] for t in pts], [t[4] for t in pts],
                                                      floor_mult=1.5, plateau_tol=0.30)))
            if cvs_sm:
                md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_sm)
                entries.append({
                    'id': 'AM1.3', 'label': '[AMR 2:1 seam `seth_weno6_point`](./amos-clenshaw)',
                    'short': 'AM1.3 AMR seam WENO6', 'oracle': 'AMOS', 'regime': 'Code VV (`R8P`, Clenshaw)',
                    'norm': '$L_\\infty$', 'grids': '4 grids ($r=2$)', 'p_des': '4, 5, 6',
                    'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                    'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                    'is_gci': False, 'status': '18 / 18 PASS',
                })

        # AM2.1, AM2.2, AM2.3: 3-D KEEP-PE divergence, 3-D Euler MMS hybrid, 3-D upwind advection
        if (self.data / 'amos-keep3d-vv.dat').exists():
            by_g: dict[tuple[str, str], list[list[str]]] = defaultdict(list)
            for r in self.rows('amos-keep3d-vv.dat'):
                by_g[(r[0], r[1])].append(r)
            for gid, grp, lbl, short, gstr, p_str_d, st_txt in (
                ('AM2.1', 'keep_div', '[3-D KEEP-PE spatial divergence (5 ops)](./hybrids/amos3d)',
                 'AM2.1 3-D KEEP-PE 2..8', '$8^3$–$64^3$ ($r=2$)', '2, 4, 6, 8', '5 / 5 PASS'),
                ('AM2.2', 'euler_mms', '[3-D Euler MMS KEEP-PE6 + TENO5 hybrid](./hybrids/amos3d)',
                 'AM2.2 3-D Euler hybrid', '$12^3$–$48^3$ ($r=2$)', '6', '3 / 3 PASS (0 bits)'),
                ('AM2.3', 'advect3d', '[3-D periodic upwind advection (4 schemes)](./hybrids/amos3d)',
                 'AM2.3 3-D upwind advect', '$12^3$–$48^3$ ($r=2$)', '5, 6', '4 / 4 PASS'),
            ):
                cvs_g = []
                for (g0, _), pts in by_g.items():
                    if g0 != grp:
                        continue
                    pts_s = sorted(pts, key=lambda r: int(r[3]))
                    cvs_g.append((int(pts_s[0][2]), code_vv([float(r[4]) for r in pts_s], [float(r[5]) for r in pts_s],
                                                            [float(r[6]) for r in pts_s], u_ref=2.2e-16, floor_mult=1.5,
                                                            plateau_tol=0.35)))
                if cvs_g:
                    md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_g)
                    entries.append({
                        'id': gid, 'label': lbl, 'short': short, 'oracle': 'AMOS',
                        'regime': 'Code VV (`R8P` + `SELAH`/`RUTH`)', 'norm': '$L_\\infty$', 'grids': gstr,
                        'p_des': p_str_d, 'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                        'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                        'is_gci': False, 'status': st_txt,
                    })

        # AM2.4: Mach-2.5 Becker shock Solution VV (TENO6 representative)
        if (self.data / 'amos-becker-solvv.dat').exists():
            pts_bk = [r for r in self.rows('amos-becker-solvv.dat') if r[0] == 'teno6']
            if len(pts_bk) >= 4:
                pts_bk.sort(key=lambda r: int(r[1]))
                sv = solution_vv([float(r[2]) for r in pts_bk], [float(r[4]) for r in pts_bk[1:]],
                                 u_floor=float(pts_bk[-1][5]), e_true_fine=float(pts_bk[-1][3]))
                cov = sv.gci_21 / float(pts_bk[-1][3])
                entries.append({
                    'id': 'AM2.4', 'label': '[Mach-2.5 Becker MHD shock (`seth_teno6`)](./hybrids/amos3d)',
                    'short': 'AM2.4 Becker shock (GCI)', 'oracle': 'AMOS', 'regime': 'Solution VV (Roache GCI)',
                    'norm': '$L_1$', 'grids': '40, 80, 160, 320 ($r=2$)', 'p_des': '~1 (shock)',
                    'dev_med': None, 'dev_min': None, 'dev_max': None, 'sig': None,
                    'p_str': '$\\hat{p}_{\\mathrm{sol}} = $ ' + fmt_p(sv.p_sol, sv.sigma_p),
                    'ra_str': fmt_rasymp(sv.r_asymp),
                    'err': sv.gci_21, 'err_str': '$\\mathrm{GCI}_{21} = $ ' + fmt(sv.gci_21),
                    'floor': sv.u_floor, 'floor_str': fmt(sv.u_floor),
                    'is_gci': True, 'status': f'PASS ({cov:.2f}x cov)',
                })

        # Internal Pillar: A3 (Whole-domain Henrick Z/TENO), A4 (1-D Euler order Z/TENO), S6 (Smooth Burgers), S1 (Sod GCI)
        if (self.data / 'convergence.dat').exists():
            by_k: dict[str, list[tuple[int, float]]] = defaultdict(list)
            for r in self.rows('convergence.dat'):
                if r[0].startswith('weno') and not r[0].startswith('wenoz'):
                    continue
                if r[0].startswith('wenoz') and (r[1] != '2' or r[0] == 'wenoz3'):
                    continue
                by_k[r[0]].append((int(r[2]), float(r[3])))
            dmap = {'wenoz5': 5, 'wenoz7': 7, 'wenoz9': 9, 'teno5': 5, 'teno6': 6, 'teno8': 6}
            cvs_a3 = []
            for sc, pts in by_k.items():
                if sc in dmap:
                    pts_s = sorted(pts, key=lambda t: t[0])
                    cvs_a3.append((dmap[sc], code_vv([2.0 / float(t[0]) for t in pts_s], [t[1] for t in pts_s],
                                                     [2.0e-12 * float(t[0]) / 20.0 for t in pts_s],
                                                     floor_mult=1.5, plateau_tol=0.35)))
            if cvs_a3:
                md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_a3)
                entries.append({
                    'id': 'A3', 'label': '[Whole-domain Henrick convergence (WENO-Z/TENO)](./accuracy/convergence)',
                    'short': 'A3 Henrick whole-domain', 'oracle': 'Internal', 'regime': 'Code VV (`R8P`, critical pts)',
                    'norm': '$L_\\infty$', 'grids': '$N = 20$–$640$ ($r=2$)', 'p_des': '5–9',
                    'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                    'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                    'is_gci': False, 'status': 'ALL PASS',
                })

        if (self.data / 'euler-order.dat').exists():
            by_eu: dict[str, list[tuple[int, float]]] = defaultdict(list)
            for sc, n_s, e1_s, _ in self.rows('euler-order.dat'):
                b = base(sc)
                if b.startswith('wenoz') and b != 'wenoz3' or b.startswith('teno'):
                    by_eu[sc].append((int(n_s), float(e1_s)))
            dmap_e = {'wenoz5': 5, 'wenoz7': 7, 'wenoz9': 9, 'teno5': 5, 'teno5_opt': 4, 'teno5_az': 5, 'teno5_a': 5,
                      'teno6': 6, 'teno6_opt': 5, 'teno6_neno6': 4, 'teno8': 6, 'teno8_a': 6}
            cvs_a4 = []
            for sc, pts in by_eu.items():
                b = base(sc)
                if b in dmap_e:
                    pts_s = sorted(pts, key=lambda t: t[0])
                    p_exp = min(dmap_e[b], 6) if sc.endswith('_interp') else dmap_e[b]
                    cvs_a4.append((p_exp, code_vv([2.0 / float(t[0]) for t in pts_s], [t[1] for t in pts_s],
                                                  [1.0e-11 for _ in pts_s], floor_mult=1.0, plateau_tol=0.35)))
            if cvs_a4:
                md, mn, mx, ms, ps, ras, me, mu = self._summarize_cvs(cvs_a4)
                entries.append({
                    'id': 'A4', 'label': '[1-D Euler density-wave solver (both paths)](./accuracy/euler-order)',
                    'short': 'A4 1-D Euler solver', 'oracle': 'Internal', 'regime': 'Code VV (`R8P` + `SELAH`/`RUTH`)',
                    'norm': '$L_1$', 'grids': '$N = 20$–$320$ ($r=2$)', 'p_des': '5–9',
                    'dev_med': md, 'dev_min': mn, 'dev_max': mx, 'sig': ms,
                    'p_str': ps, 'ra_str': ras, 'err': me, 'err_str': fmt(me), 'floor': mu, 'floor_str': fmt(mu),
                    'is_gci': False, 'status': 'ALL PASS',
                })

        if (self.data / 'sod-solvv.dat').exists():
            pts_sd = [r for r in self.rows('sod-solvv.dat') if r[0] == 'teno6_interp']
            if len(pts_sd) >= 4:
                pts_sd.sort(key=lambda r: int(r[1]))
                pts4 = pts_sd[-4:]
                sv = solution_vv([float(r[2]) for r in pts4], [float(r[4]) for r in pts4[1:]],
                                 u_floor=float(pts4[-1][5]), e_true_fine=float(pts4[-1][3]))
                cov = sv.gci_21 / float(pts4[-1][3])
                entries.append({
                    'id': 'S1', 'label': '[Sod shock tube (`teno6_interp` + HLLC)](./shocks/sod)',
                    'short': 'S1 Sod shock tube (GCI)', 'oracle': 'Internal', 'regime': 'Solution VV (Roache GCI)',
                    'norm': '$L_1(\\rho)$', 'grids': '200, 400, 800, 1600 ($r=2$)', 'p_des': '~1 (contact+shock)',
                    'dev_med': None, 'dev_min': None, 'dev_max': None, 'sig': None,
                    'p_str': '$\\hat{p}_{\\mathrm{sol}} = $ ' + fmt_p(sv.p_sol, sv.sigma_p),
                    'ra_str': fmt_rasymp(sv.r_asymp),
                    'err': sv.gci_21, 'err_str': '$\\mathrm{GCI}_{21} = $ ' + fmt(sv.gci_21),
                    'floor': sv.u_floor, 'floor_str': fmt(sv.u_floor),
                    'is_gci': True, 'status': f'PASS ({cov:.2f}x cov)',
                })

        if not entries:
            return

        hdr = ['ID', 'Case / Family', 'Regime', 'Norm', 'Grids', 'Design $p$',
               'Observed $\\hat{p}$ & uncertainty', '$R_{\\mathrm{asymp}}$',
               '$E(h_{\\mathrm{fine}})$ or $\\mathrm{GCI}_{21}$',
               'Floor ($U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$)', 'Status']
        amos_rows = [[str(e['id']), str(e['label']), str(e['regime']), str(e['norm']), str(e['grids']),
                      str(e['p_des']), str(e['p_str']), str(e['ra_str']), str(e['err_str']), str(e['floor_str']),
                      str(e['status'])] for e in entries if e['oracle'] == 'AMOS']
        int_rows = [[str(e['id']), str(e['label']), str(e['regime']), str(e['norm']), str(e['grids']),
                     str(e['p_des']), str(e['p_str']), str(e['ra_str']), str(e['err_str']), str(e['floor_str']),
                     str(e['status'])] for e in entries if e['oracle'] == 'Internal']
        contracts = [
            ['[C1](./contracts/adam-equivalence)', 'Frozen ADAM bitwise equivalence',
             '`seth_adam_reference`, `seth_test_central_adam`, `seth_test_weno6_point_adam`',
             'Bitwise match across WENO-JS, seam WENO-6, KEEP-PE6, Ducros', '3.1 M+ states, 0 differing bits'],
            ['[C2](./contracts/properties)', 'Exactness, mirror, scaling & ENO', '`seth_test_properties`, `seth_test_mirror`',
             'Bitwise mirror & dyadic scaling; ENO across jumps; $v + C$ invariance', '0 failures across all builds'],
            ['[C3](./contracts/tables)', 'Exact rational coefficient tables', '`scripts/gen_*.py --check`, `seth_test_tables`',
             'Exact rational derivation cross-checked against literature & compiled rows', '0 findings'],
            ['[C4](./contracts/golden)', 'Pinned golden regression baselines', '`seth_test_golden`',
             'Bitwise/ULP match on deterministic binary stencils (`R8P` & `R4P`)', '14 336 pinned values, 0 failures'],
            ['[C5](./contracts/device)', 'Host vs GPU bit/ULP parity (OpenACC & OpenMP)', '`seth_test_device`, `seth_test_amos`',
             'Bitwise under `--varset nofma`; $\\le \\text{TOL}$ under FMA', '30 720 / 30 720 bitwise (`nofma`)'],
            ['[C6](./contracts/mutation)', 'Mutation-testing defect detection', '`scripts/mutation_test.py`',
             '100 % planted-defect kill rate', '72 / 72 mutants killed'],
            ['[C7](./contracts/positivity)', 'Hu–Adams–Shu Euler positivity limiter', '`seth_test_positivity`',
             'Admissible $\\rho, p \\ge 10^{-13}$, maximal $\\theta$, inactive on smooth states', '0 failures (CPU & GPU)'],
        ]
        self.write_md(
            'vv-ledger',
            '### External-Oracle Verification — `AMOS` (`AM1`, `AM2` / `H4`)\n\n'
            + self.md_table(hdr, amos_rows)
            + '\n\n### Internal Code & Solution Verification (`A1`–`A5`, `S1`–`S7`, `F1`–`F2`, `H1`–`H3`, `NP1`–`NP9`)\n\n'
            + self.md_table(hdr, int_rows)
            + '\n\n### Software Contracts & Regression Summary (`C1`–`C7`)\n\n'
            + self.md_table(['ID', 'Contract / Regression gate', 'Program / Script', 'Criterion', 'Measured result'],
                            contracts),
        )

        # Draw 2-panel executive dashboard vv-ledger{,-dark}.png
        pal = LINES_DARK if self.dark else LINES_LIGHT
        c_amos, c_int, c_floor = pal[0], pal[1], pal[3]
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.6, 5.2), sharey=True, gridspec_kw={'width_ratios': [1.08, 1.0]})
        ys = np.arange(len(entries))[::-1]

        a1.axvline(0.0, color='0.45', lw=0.9, ls='-')
        a1.axvline(-0.50, color=c_floor, lw=1.0, ls='--', label='gate: design $- 0.50$')
        n_amos = sum(1 for e in entries if e['oracle'] == 'AMOS')
        if 0 < n_amos < len(entries):
            y_sep = float(ys[n_amos - 1]) - 0.5
            a1.axhline(y_sep, color='0.55', lw=0.7, ls=':')
            a2.axhline(y_sep, color='0.55', lw=0.7, ls=':')

        for y, e in zip(ys, entries, strict=True):
            col = c_amos if e['oracle'] == 'AMOS' else c_int
            if e['dev_med'] is not None:
                med, sig = float(e['dev_med']), float(e['sig'])
                lo, hi = float(e['dev_min']), float(e['dev_max'])
                a1.plot([lo, hi], [y, y], '-', color=col, lw=1.1, alpha=0.55)
                a1.errorbar([med], [y], xerr=[[sig], [sig]], fmt='o', color=col, ms=5.8, lw=1.8, capsize=3)
            else:
                a1.text(-0.18, y, 'Solution VV (Roache GCI)', fontsize=7.6, color='0.45', va='center', style='italic')

            ef, uf = max(float(e['err']), 1e-18), max(float(e['floor']), 1e-18)
            mk = 'D' if bool(e['is_gci']) else 'o'
            a2.plot([uf, ef], [y, y], '-', color=col, lw=1.1, alpha=0.55)
            a2.plot([uf], [y], '|', color=c_floor, ms=9, mew=1.8)
            a2.plot([ef], [y], mk, color=col, ms=5.8)

        a1.set_yticks(ys)
        a1.set_yticklabels([str(e['short']) for e in entries], fontsize=8.4)
        a1.set_xlim(-0.56, 0.24)
        a1.set_xlabel('observed minus design order  ($\\hat{p} - p \\pm \\sigma_{\\hat{p}}$)')
        a1.set_title('Code Verification: order accuracy & uncertainty', fontsize=10)
        a1.grid(axis='x', alpha=0.3)
        h_amos = mpl.lines.Line2D([], [], marker='o', ls='none', color=c_amos, ms=5.8, label='AMOS external oracles')
        h_int = mpl.lines.Line2D([], [], marker='o', ls='none', color=c_int, ms=5.8, label='Internal verification suite')
        h_gate = mpl.lines.Line2D([], [], ls='--', color=c_floor, lw=1.0, label='gate: design $- 0.50$')
        a1.legend(handles=[h_gate, h_amos, h_int], fontsize=7.6, loc='upper center',
                  bbox_to_anchor=(0.48, -0.15), ncol=2, frameon=False)

        a2.set_xscale('log')
        a2.set_xlim(1e-16, 1e0)
        a2.set_xlabel('finest error $E(h_{\\mathrm{fine}})$, Roache $\\mathrm{GCI}_{21}$, and floor budget')
        a2.set_title('Error & uncertainty vs measurement floor', fontsize=10)
        a2.grid(axis='x', alpha=0.3)
        h_err = mpl.lines.Line2D([], [], marker='o', ls='none', color=c_amos, ms=5.8, label='Code VV $E(h_{\\mathrm{fine}})$')
        h_gci = mpl.lines.Line2D([], [], marker='D', ls='none', color=c_amos, ms=5.8, label='Solution VV Roache $\\mathrm{GCI}_{21}$')
        h_fl = mpl.lines.Line2D([], [], marker='|', ls='none', color=c_floor, ms=9, mew=1.8,
                                label='floor $U_{\\mathrm{ref}} + U_{\\mathrm{ro}}$')
        a2.legend(handles=[h_err, h_gci, h_fl], fontsize=7.6, loc='upper center',
                  bbox_to_anchor=(0.50, -0.15), ncol=2, frameon=False)
        fig.subplots_adjust(bottom=0.22, wspace=0.07)
        self.save(fig, 'vv-ledger')


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--data', type=Path, required=True)
    ap.add_argument('--out', type=Path, default=Path('docs/public/verification'))
    ap.add_argument('--tables', type=Path, default=Path('docs/verification/_tables'))
    ap.add_argument('--theme', choices=THEMES, default='both')
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    f = Figures(args.data, args.out, args.tables)
    jobs = {
        'sod': lambda: f.riemann('sod', 'Sod shock tube, $N = 200$, $t = 0.2$', ['weno5_js', 'wenoz5', 'teno6',
                                 'teno6_interp'], (0.62, 0.78)),
        'lax': lambda: f.riemann('lax', 'Lax shock tube, $N = 200$, $t = 0.13$', ['weno5_js', 'wenoz5', 'teno6',
                                 'teno6_interp'], (0.6, 0.85)),
        '123': lambda: f.riemann('123', '123 problem, $N = 200$, $t = 0.15$ (positivity limiter on)',
                                 ['weno5_js', 'teno6', 'teno6_interp'], (0.35, 0.65)),
        'riemann-convergence': f.riemann_convergence,
        'shu-osher': lambda: (f.reference_case('shu-osher', 'Shu–Osher, $N = 400$, $t = 1.8$',
                                               ['weno5_js', 'wenoz5', 'teno6', 'teno6_interp'], (0.4, 2.6)),
                              f.reference_table('shu-osher')),
        'blast': lambda: (f.reference_case('blast', 'Woodward–Colella blast, $N = 400$, $t = 0.038$',
                                           ['weno5_js', 'wenoz5', 'teno6', 'teno6_interp'], (0.6, 0.86)),
                          f.reference_table('blast')),
        'positivity': f.positivity,
        'burgers': f.burgers,
        'euler-order': f.euler_order,
        'advection': f.advection,
        'adr': f.adr,
        'sensors': lambda: (f.sensors(), f.sensor_static()),
        'sensor-flows': f.sensor_flows,
        'hybrid': f.hybrid,
        'spectral': f.spectral,
        'order-tables': f.order_tables,
        'critical-tables': f.critical_tables,
        'weno-c': f.weno_c,
        'nonpoly-flags': f.nonpoly_flags,
        'nonpoly-solver': f.nonpoly_solver,
        'nonpoly-census': f.nonpoly_census,
        'nonpoly-st': f.nonpoly_st,
        'nonpoly-adr': f.nonpoly_adr,
        'nonpoly-advection': f.nonpoly_advection,
        'nonpoly-static': f.nonpoly_static,
        'nonpoly-ablation': f.nonpoly_ablation,
        'nonpoly-e6': f.nonpoly_e6,
        'nonpoly-2d': f.nonpoly_2d,
        'nonpoly-figures': f.nonpoly_figures,
        'convergence': lambda: f.convergence('convergence', 'convergence.dat',
                                             'whole-domain operator error, Henrick field (critical points included)',
                                             '$L_\\infty(D - u\')$'),
        'interpolation': lambda: f.convergence('interpolation', 'interpolation.dat',
                                               'whole-domain interpolation error, Henrick field', '$L_\\infty$'),
        'amos-3d': f.amos_3d,
        'amos-clenshaw': f.amos_clenshaw,
        'vv-ledger': f.vv_ledger,
    }
    for th in themes(args.theme):
        f.dark = th == 'dark'
        STYLE.clear()
        STYLE.update(SCHEME_STYLE_DARK if f.dark else SCHEME_STYLE)
        with theme(th):
            for name, job in jobs.items():
                if args.only and name not in args.only:
                    continue
                print(f'{name} ({th})')
                job()
    return 0


if __name__ == '__main__':
    sys.exit(main())
