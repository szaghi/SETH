#!/usr/bin/env python3
"""Draw the figures of SETH's cookbook (docs/cookbook/*.md) from the data of its programs and the benchmarks.

Why this script exists: a recipe shows what its own program computes (docs/examples/src/cookbook_*.F90 write their
data under docs/examples/data/<program>/, the `!data` marker of scripts/docs_examples.sh), and the choice of a scheme
is drawn from measurements, not typed in. Each figure is written with its silver-ink twin <name>-dark.png, drawn by the
same code inside figure_theme.theme("dark"); the styles are make_tutorial_figures.py's.

Writes, into --out (default docs/public/cookbook):

    choose.png        the schemes by cost against resolution: ns per face on the RTX 4070 (seth_bench_weno, series 31,
                      notes/m4-bench-data/31-weno-c-1div-gpu-new-run-*.txt, the median of the 4 runs) against the
                      resolved band of the linear background (the largest xi/pi below which the dispersion error
                      |Re xi~ - xi|/xi stays under 1 %, the F1 criterion of seth_test_spectral). The background's face
                      coefficients are the maximum-order row on the scheme's stencil, which is what the max-order
                      linear weights give (TENO6's TENO6_D included: the six-cell central row); the script checks the
                      0.35 and 0.42 that seth_test_spectral asserts for the 5th- and 7th-order backgrounds. Schemes
                      whose background is not a max-order row (the optimised TENO5/6, TENO8, the centred WENO, the
                      non-polynomial composites) are left out.
    point-values.png  cookbook_schemes/interp.txt: reconstruction against interpolation from point values
    shock-flags.png   cookbook_schemes/flags-{cells,faces}.txt: the weights ratios of WENO5-JS and the flagged faces
    mp-bound.png      cookbook_schemes/mp.txt: linear9 across a step and its MP-bounded states
    central.png       cookbook_euler/keep.txt: the density wave after one period with seth_keep_pe6
    precision.png     what R4P buys: S = t(R8P) / t(R4P) per kernel of seth_bench_kinds, on the RTX 4070 and on one
                      i9-13900KF core (notes/bench-kinds/{rtx4070-nvf-oac,i9-13900kf-core-gnu}/{r8p,r4p}/run-*.txt,
                      the medians over the interleaved runs, parsed by notes/bench-kinds/speedup.py)

Usage, from the repository root:

    .night/current/venv/bin/python docs/scripts/make_cookbook_figures.py [--data docs/examples/data]
        [--out docs/public/cookbook] [--theme {light,dark,both}] [--only NAME ...]

The PNGs are deterministic (no timestamp, no software version in their metadata). Needs numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_tutorial_figures as T  # noqa: E402  (the rcParams, the styles and the helpers of the tutorial's figures)
from figure_theme import THEMES, theme, themes  # noqa: E402

plt = T.plt
ROOT = T.ROOT


def background(lo: int, hi: int) -> tuple[np.ndarray, np.ndarray]:
    """The maximum-order face row on cells lo..hi (unit cells, cell 0 left of the face at x = 1/2): offsets, c_m."""
    m = np.arange(lo, hi + 1)
    k = np.arange(m.size)
    # the cell averages of x^k must give the face value (1/2)^k
    a = (((m[None, :] + 0.5) ** (k[:, None] + 1)) - ((m[None, :] - 0.5) ** (k[:, None] + 1))) / (k[:, None] + 1)
    return m, np.linalg.solve(a, 0.5 ** k)


def resolution(lo: int, hi: int) -> float:
    """The resolved band, xi/pi: the first xi from 0 at which |Re xi~ - xi|/xi reaches 1 % (seth_test_spectral, F1)."""
    m, c = background(lo, hi)
    xi = np.linspace(1e-4, np.pi, 20001)
    xit = -1j * (c[None, :] * np.exp(1j * np.outer(xi, m))).sum(1) * (1 - np.exp(-1j * xi))
    bad = np.abs(xit.real - xi) / xi >= 0.01
    return float(xi[np.argmax(bad)] / np.pi) if bad.any() else 1.0


# the stencil of each scheme's linear background (cells relative to the face's left cell)
STENCIL = {'weno3_js': (-1, 1), 'linear5': (-2, 2), 'weno5_js': (-2, 2), 'wenoz5': (-2, 2), 'teno5': (-2, 2),
           'linear7': (-3, 3), 'weno7_js': (-3, 3), 'teno6': (-2, 3)}


class Cookbook:
    def __init__(self, data: Path, out: Path) -> None:
        self.data, self.out = data, out

    def choose(self) -> None:
        r5, r7 = resolution(-2, 2), resolution(-3, 3)
        if abs(r5 - 0.35) > 0.01 or abs(r7 - 0.42) > 0.01:
            raise RuntimeError(f'resolution {r5:.3f}, {r7:.3f}: not the 0.35, 0.42 seth_test_spectral asserts')
        gpu = T.bench_median(T.BENCH_GPU)
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        place = {  # label offsets in points, so that the schemes on one background do not overlap
            'linear5': (8, -3), 'linear7': (8, -3), 'weno3_js': (8, -3), 'weno5_js': (-8, -12), 'wenoz5': (-8, 2),
            'teno5': (-8, -3), 'weno7_js': (8, -3), 'teno6': (8, -3)}
        for s, (lo, hi) in STENCIL.items():
            x, y = resolution(lo, hi), gpu[T.BENCH_NAME[s]]
            lin = s.startswith('linear')
            ax.plot([x], [y], T.mark(s), color=T.col(s), ms=11 if s == 'wenoz5' else 8 if lin else 7, mew=1.6,
                    mfc='none' if s == 'wenoz5' else T.col(s), zorder=4 if s == 'wenoz5' else 3)
            dx, dy = place[s]
            ax.annotate(f'{T.LABEL[s]}  {y:.2g}', (x, y), xytext=(dx, dy), textcoords='offset points',
                        ha='left' if dx > 0 else 'right', fontsize=8, color=T.col(s) if not lin else '0.3')
        ax.set_yscale('log')
        ax.set_ylim(0.06, 4.5)
        ax.set_xlim(0.2, 0.5)
        ax.set_xlabel('resolved band of the linear background, $\\xi/\\pi$ (dispersion error < 1 %)')
        ax.set_ylabel('ns per face, RTX 4070, FP64')
        ax.grid(alpha=0.25, which='both')
        ax.text(0.205, 0.075, 'linear rows: the cost floor (a hybrid pays them where smooth)', fontsize=7.5,
                color='0.3')
        ax.text(0.495, 3.9, "TENO6's background is the six-cell central row:\nthe 5th-order band, without its dissipation",
                fontsize=7.5, color='0.3', ha='right', va='top')
        fig.tight_layout()
        T.save(fig, self.out, 'choose')

    def point_values(self) -> None:
        d = T.load(self.data / 'cookbook_schemes/interp.txt')
        x = d[:, 0]
        xs = np.linspace(0, 1, 400)
        fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.0), sharex=True, gridspec_kw={'height_ratios': [1.2, 1]})
        ca, cb = T.ACCENT['a'], T.ACCENT['b']
        axs[0].plot(xs, np.sin(2 * np.pi * xs), '-', color=T.EXACT, lw=0.8, label='exact $\\sin 2\\pi x$')
        axs[0].plot(x, d[:, 2], 'o', color=ca, ms=4, mfc='none', label='reconstruction kernel on point values')
        axs[0].plot(x, d[:, 3], 's', color=cb, ms=3.5, label='interpolation kernel (_interp)')
        axs[0].set_ylabel('face value')
        axs[0].legend(fontsize=7, loc='upper right')
        axs[1].plot(x, (d[:, 2] - d[:, 1]) * 1e3, 'o-', color=ca, ms=3.5, lw=1.0, mfc='none')
        axs[1].plot(x, (d[:, 3] - d[:, 1]) * 1e3, 's-', color=cb, ms=3, lw=1.0)
        axs[1].axhline(0, color='k', lw=0.6)
        axs[1].set_ylabel('error ($\\times 10^{-3}$)')
        axs[1].set_xlabel('x (faces, h = 0.05)')
        for ax in axs:
            ax.grid(alpha=0.25)
        axs[1].set_xlim(0, 1)
        fig.tight_layout()
        T.save(fig, self.out, 'point-values')

    def shock_flags(self) -> None:
        c = T.load(self.data / 'cookbook_schemes/flags-cells.txt')
        f = T.load(self.data / 'cookbook_schemes/flags-faces.txt')
        h = c[1, 0] - c[0, 0]
        flagged = f[f[:, 3] > 0, 0]
        fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.0), sharex=True, gridspec_kw={'height_ratios': [1, 1]})
        ax = axs[0]
        ax.stairs(c[:, 1], np.r_[c[:, 0] - 0.5 * h, c[-1, 0] + 0.5 * h], color='k', lw=1.0, label='cell averages')
        ax.set_ylabel('u')
        ax = axs[1]
        ax.plot(f[:, 0], f[:, 1], 'o', color=T.ACCENT['left'], ms=4, label='$w_r$ of $r_p$')
        ax.plot(f[:, 0], f[:, 2], 's', color=T.ACCENT['right'], ms=3.5, mfc='none', label='$w_r$ of $r_m$')
        ax.axhline(0.5, color='k', lw=0.7, ls=':')
        ax.text(0.62, 0.53, 'flag: min($w_r$) < 0.5', fontsize=7.5)
        ax.set_ylabel('weights ratio')
        ax.set_ylim(-0.08, 1.12)
        ax.set_xlabel(f'x: {flagged.size} of {f.shape[0]} faces flagged (shaded)')
        ax.legend(fontsize=7, loc='lower right', ncol=2)
        for ax in axs:
            for xf in flagged:
                ax.axvspan(xf - 0.3 * h, xf + 0.3 * h, color='0.82', lw=0, zorder=0)
            ax.grid(alpha=0.25)
        axs[1].set_xlim(-0.5 * h, 1 + 0.5 * h)
        fig.tight_layout()
        T.save(fig, self.out, 'shock-flags')

    def mp_bound(self) -> None:
        d = T.load(self.data / 'cookbook_schemes/mp.txt')
        s = d[:, 0]
        ca, cb = T.ACCENT['left'], T.ACCENT['right']
        fig, ax = plt.subplots(figsize=(7.2, 3.3))
        ax.axhspan(0, 1, color='0.9', lw=0, zorder=0)
        ax.plot(s, d[:, 1], 'o-', color=ca, ms=4.5, lw=1.0, label='linear9, $r_p$')
        ax.plot(s, d[:, 2], 's-', color=cb, ms=4, lw=1.0, label='linear9, $r_m$')
        ax.plot(s, d[:, 3], 'o--', color=ca, ms=7, lw=0.9, mfc='none', label='bounded, $r_p$')
        ax.plot(s, d[:, 4], 's--', color=cb, ms=7, lw=0.9, mfc='none', label='bounded, $r_m$')
        worst = np.max(np.maximum(d[:, 1:3] - 1, -d[:, 1:3]))
        ax.text(4.25, -0.25, f'linear9 leaves [0, 1] by up to {worst:.0%} of the jump; the bounded states never do',
                fontsize=7.5, ha='right')
        ax.set_xlabel('position of the step: between cell $k$ and $k+1$ (the face between cells 0 and 1)')
        ax.set_ylabel('state at the face')
        ax.set_ylim(-0.3, 1.3)
        ax.set_xticks(s)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7, loc='center left', bbox_to_anchor=(0.0, 0.62))
        fig.tight_layout()
        T.save(fig, self.out, 'mp-bound')

    def central(self) -> None:
        d = T.load(self.data / 'cookbook_euler/keep.txt')
        x = d[:, 0]
        fig, ax = plt.subplots(figsize=(7.2, 3.1))
        ax.plot(x, d[:, 1], '-', color=T.EXACT, lw=0.9, label='density, initial')
        ax.plot(x, d[:, 2], 'o', color=T.ACCENT['a'], ms=3.5, mfc='none', label='density, after one period')
        ax.plot(x, d[:, 3], '-', color=T.ACCENT['b'], lw=1.6, label='velocity')
        ax.plot(x, d[:, 4], '--', color=T.col('teno5'), lw=1.4, label='pressure')
        ax.set_xlabel('x (64 cells)')
        ax.set_xlim(0, 1)
        ax.set_ylim(0.35, 1.75)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7, ncol=4, loc='upper center')
        fig.tight_layout()
        T.save(fig, self.out, 'central')

    def precision(self) -> None:
        gpu = kinds_speedup(ROOT / 'notes/bench-kinds/rtx4070-nvf-oac')
        cpu = kinds_speedup(ROOT / 'notes/bench-kinds/i9-13900kf-core-gnu')
        names = [k for k in gpu if k in cpu]
        labels = [k.removeprefix('SETH').strip() for k in names]
        y = np.arange(len(names))
        fig, ax = plt.subplots(figsize=(7.2, 0.32 * len(names) + 1.2))
        ax.barh(y - 0.19, [gpu[k] for k in names], height=0.36, color=T.ACCENT['a'], label='RTX 4070 (OpenACC)')
        ax.barh(y + 0.19, [cpu[k] for k in names], height=0.36, color=T.ACCENT['b'], label='i9-13900KF, one core')
        ax.axvline(1.0, color='0.3', lw=0.8)
        ax.set_yticks(y, labels, fontsize=7.5)
        ax.invert_yaxis()
        ax.set_xlabel('speed-up of R4P over R8P, $t_{R8P}/t_{R4P}$ (median of the interleaved runs)')
        ax.grid(axis='x', alpha=0.25)
        ax.legend(fontsize=7, loc='lower right')
        fig.tight_layout()
        T.save(fig, self.out, 'precision')


def kinds_speedup(directory: Path) -> dict[str, float]:
    """S = median t(R8P) / median t(R4P) per kernel, from the runs speedup.py reads (its parser, its check)."""
    sys.path.insert(0, str(ROOT / 'notes/bench-kinds'))
    import speedup  # noqa: PLC0415  (notes/bench-kinds/speedup.py: the parser of the committed runs)
    r8, r4 = speedup.load(directory / 'r8p'), speedup.load(directory / 'r4p')
    return {k: float(np.median([r[k] for r in r8]) / np.median([r[k] for r in r4])) for k in r8[0] if k in r4[0]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--data', type=Path, default=ROOT / 'docs/examples/data')
    ap.add_argument('--out', type=Path, default=ROOT / 'docs/public/cookbook')
    ap.add_argument('--theme', choices=THEMES, default='both')
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    cb = Cookbook(args.data, args.out)
    jobs = {'choose': cb.choose, 'point-values': cb.point_values, 'shock-flags': cb.shock_flags,
            'mp-bound': cb.mp_bound, 'central': cb.central, 'precision': cb.precision}
    for th in themes(args.theme):
        T.set_palette(th == 'dark')
        with theme(th):
            for name, job in jobs.items():
                if args.only and name not in args.only:
                    continue
                print(f'{name} ({th})')
                job()
    return 0


if __name__ == '__main__':
    sys.exit(main())
