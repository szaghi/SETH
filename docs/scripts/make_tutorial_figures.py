#!/usr/bin/env python3
"""Draw the figures and the animations of SETH's tutorial (docs/tutorial/NN-*.md) from the data of its programs.

Why this script exists: every chapter's program (docs/examples/src/tNN_*.F90) writes the data its chapter discusses
(the `!data` marker of scripts/docs_examples.sh, files under docs/examples/data/<program>/), and this script turns
them into one figure per chapter, so that a figure always shows what the chapter's own code computes. Chapter 11's
program prints no timings: its figure reads the raw outputs of the kernel benchmark instead (notes/m4-bench-data/).

Writes, into --out (default docs/public/tutorial), each figure with its silver-ink twin <name>-dark.png, drawn by the
same code inside figure_theme.theme("dark") (the docs show the twin in the dark theme):

    t01-face.png        the six cells of one face, smooth and across a step, and the four states (WENO5-JS, linear5)
    t02-line.png        the left states of WENO5-JS, WENO-Z5, TENO5 on 20 cells of a sine, and their errors
    t03-advection.png   one period of advection: exact, WENO5-JS, TENO5, linear5, and the edge of the square wave
    t04-weights.png     overshoot and weights ratio of the scaled step, Jiang-Shu (rmu = 1) against the descaler
    t05-teno.png        TENO5's flags on the four fields of the chapter, and TENO5's states against linear5's
    t06-burgers.png     Burgers at t = 0.5: WENO5-JS, WENO-Z7, TENO5, linear5, and the shock
    t07-euler.png       Sod: density, velocity, pressure, characteristic against component-wise splitting
    t08-positivity.png  the blast waves with and without the positivity limiter
    t09-hybrid.png      the hybrid after one period, and the faces where it calls TENO5
    t10-nonpoly.png     the square wave after one period: TENO5, TENO5-DR, TENO5-THINC, TENO5-RBF+DR
    t11-gpu.png         ns per face of six kernels, one CPU core against the GPU (seth_bench_weno, series 31)

and, into <out>/casts, two animations, each <name>-{light,dark}.{webm,mp4,png} (the png the poster, the last frame;
make_doc_animations.animate, the verification casts' renderer):

    t03-advection       the 21 frames of t03_advection/frames.txt, with the exact solution
    t06-burgers         the 21 frames of t06_burgers/frames.txt

Usage, from the repository root:

    .night/current/venv/bin/python docs/scripts/make_tutorial_figures.py [--data docs/examples/data]
        [--out docs/public/tutorial] [--theme {light,dark,both}] [--only NAME ...] [--no-casts]

NAME is a figure's name without .png (t01-face, ...) or a cast's (cast-t03-advection, cast-t06-burgers). The output
is deterministic: no timestamp and no software version in the PNGs' metadata, and the casts encoded bit-exact (ffmpeg
+bitexact: no random segment UID in the webm), so a rerun on one machine writes the same bytes. Needs numpy,
matplotlib, and ffmpeg for the casts (skipped with a message without it).
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use('Agg')
mpl.rcParams['figure.facecolor'] = '#f3ede1'
mpl.rcParams['savefig.facecolor'] = '#f3ede1'
mpl.rcParams['font.size'] = 9
mpl.rcParams['legend.fontsize'] = 8
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import seth_palette as P  # noqa: E402
from figure_theme import THEMES, theme, themes  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
M4 = ROOT / 'notes/m4-bench-data'
DPI = 110
META = {'Software': None}  # no matplotlib version in the PNG: the bytes depend on the drawing only
EXACT, LINEAR = 'k', '0.5'  # neutral greys: figure_theme maps them onto the silver-ink ladder
STYLE = dict(P.SCHEME_STYLE)  # swapped for SCHEME_STYLE_DARK while the dark twins are drawn
ACCENT = {'left': P.LEFT, 'right': P.RIGHT, 'a': P.BLUE, 'b': P.MOEGI}
LABEL = {'weno5_js': 'WENO5-JS', 'wenoz5': 'WENO-Z5', 'wenoz7': 'WENO-Z7', 'teno5': 'TENO5', 'teno6': 'TENO6',
         'weno7_js': 'WENO7-JS', 'weno3_js': 'WENO3-JS', 'linear5': 'linear5', 'linear7': 'linear7',
         'teno5_dr': 'TENO5-DR', 'teno5_thinc': 'TENO5-THINC', 'teno5_rbf_dr': 'TENO5-RBF+DR'}


def set_palette(dark: bool) -> None:
    """The scheme and accent colours of a theme (seth_palette's validated light or dark lines)."""
    STYLE.clear()
    STYLE.update(P.SCHEME_STYLE_DARK if dark else P.SCHEME_STYLE)
    ACCENT.update({'left': P.LEFT_D, 'right': P.RIGHT_D, 'a': P.BLUE_D, 'b': P.MOEGI_D} if dark else
                  {'left': P.LEFT, 'right': P.RIGHT, 'a': P.BLUE, 'b': P.MOEGI})


def col(s: str) -> str:
    return LINEAR if s.startswith('linear') else STYLE[s][0]


def mark(s: str) -> str:
    return 'x' if s.startswith('linear') else STYLE[s][1]


def load(path: Path) -> np.ndarray:
    return np.loadtxt(path, ndmin=2)


def save(fig: plt.Figure, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f'{name}.png', dpi=DPI, bbox_inches='tight', metadata=META)
    plt.close(fig)


def bench_table(path: Path) -> dict[str, float]:
    """The ns-per-face column of a seth_bench_weno output, by variant name (whitespace collapsed)."""
    row = re.compile(r'^(?P<name>\S.*?)\s+(?P<med>[\d.]+)\s+(?P<min>[\d.]+)\s+(?P<ns>[\d.]+)\s+(?P<ratio>[\d.]+)\s*$')
    out: dict[str, float] = {}
    for line in path.read_text().splitlines():
        m = row.match(line)
        if m and not line.lstrip().startswith(('variant', 'faces')):
            out[' '.join(m['name'].split())] = float(m['ns'])
    return out


def bench_median(pattern: str) -> dict[str, float]:
    """The median over the runs matching pattern (in notes/m4-bench-data) of each variant's ns per face."""
    runs = [bench_table(p) for p in sorted(M4.glob(pattern))]
    if not runs:
        raise FileNotFoundError(f'no benchmark run {M4 / pattern}')
    return {k: float(np.median([r[k] for r in runs])) for k in runs[0]}


# the benchmark's variant names (series 31: the 1-division centred WENO, the committed kernels), GPU and CPU
BENCH_GPU, BENCH_CPU = '31-weno-c-1div-gpu-new-run-*.txt', '31-weno-c-1div-cpu-gnu-new-run-*.txt'
BENCH_NAME = {'linear5': 'SETH linear5', 'linear7': 'SETH linear7', 'weno3_js': 'SETH weno3_js',
              'weno5_js': 'SETH weno5_js', 'wenoz5': 'SETH wenoz5 (p=1)', 'teno5': 'SETH teno5 (C_T=1e-5)',
              'weno7_js': 'SETH weno7_js', 'teno6': 'SETH teno6 (C_T=1e-7)'}


# ------------------------------------------------------------------------------------------------------ figures
class Tutorial:
    def __init__(self, data: Path, out: Path) -> None:
        self.data, self.out = data, out

    def t01_face(self) -> None:
        d = load(self.data / 't01_face/stencil.txt')
        rows = [ln.split() for ln in (self.data / 't01_face/states.txt').read_text().splitlines()
                if ln and not ln.startswith('#')]
        st = {r[0]: [float(v) for v in r[1:]] for r in rows}
        m, xc = d[:, 0], d[:, 1]
        h, xf = xc[1] - xc[0], 0.5 * (xc[2] + xc[3])
        exact = float(re.search(r'([-\d.]+)\s*$', (self.data / 't01_face/states.txt').read_text().splitlines()[0])[1])
        fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2))
        for ax, (key, title, field) in zip(axs, (('smooth', 'cell averages of $\\sin 2\\pi x$', d[:, 2]),
                                                 ('step', 'a step between cells 1 and 2', d[:, 3]))):
            ax.bar(xc, field, width=h, color='0.86', edgecolor='0.35', lw=0.6, label='cell averages')
            for mm, x in zip(m, xc):
                ax.text(x, 0.03 if key == 'step' else field.min() * 0.25, f'{int(mm)}', ha='center', fontsize=8,
                        color='0.3')
            ax.axvline(xf, color='k', lw=0.9, ls=':')
            s = st[key]
            dx = 0.18 * h
            ax.plot([xf - dx], [s[0]], 'o', color=col('weno5_js'), ms=6, label='WENO5-JS', zorder=4)
            ax.plot([xf + dx], [s[1]], 'o', color=col('weno5_js'), ms=6, zorder=4)
            ax.plot([xf - dx], [s[2]], 'D', mfc='none', mec=LINEAR, mew=1.3, ms=6, label='linear5', zorder=4)
            ax.plot([xf + dx], [s[3]], 'D', mfc='none', mec=LINEAR, mew=1.3, ms=6, zorder=4)
            top = max(field.max(), max(s[:4]))
            ax.text(xf - dx, top * 1.07, '$r_p$', ha='right', fontsize=9, color=ACCENT['left'])
            ax.text(xf + dx, top * 1.07, '$r_m$', ha='left', fontsize=9, color=ACCENT['right'])
            if key == 'smooth':
                ax.axhline(exact, color='k', lw=0.7, ls='--', label='exact at the face')
            # the stencils: rp reads cells -2..2, rm cells -1..3
            lo = -0.30 if key == 'step' else -0.22
            for j, (a, b, c, lab) in enumerate(((-2, 2, ACCENT['left'], '$r_p$: cells $-2..2$'),
                                                (-1, 3, ACCENT['right'], '$r_m$: cells $-1..3$'))):
                y = lo + 0.1 * j
                ax.plot([xc[0] + (a + 2) * h - 0.45 * h, xc[0] + (b + 2) * h + 0.45 * h], [y, y], '-', color=c, lw=2.2,
                        solid_capstyle='butt')
                ax.text(xc[-1] + 0.6 * h, y, lab, va='center', fontsize=7.5, color=c)
            ax.set_ylim(lo - 0.08, top * 1.18)
            ax.set_xlim(xc[0] - 0.6 * h, xc[-1] + 3.4 * h)
            ax.set_xticks(xc, [f'{x:.2f}' for x in xc], fontsize=7)
            ax.set_xlabel('x (the face at the dotted line)')
            ax.set_title(title, fontsize=9)
            ax.grid(axis='y', alpha=0.25)
        h1, l1 = axs[0].get_legend_handles_labels()
        axs[1].legend(h1, l1, loc='center right', fontsize=7, frameon=True)
        fig.tight_layout()
        save(fig, self.out, 't01-face')

    def t02_line(self) -> None:
        c = load(self.data / 't02_line/cells.txt')
        f = load(self.data / 't02_line/faces.txt')
        h = c[1, 0] - c[0, 0]
        xs = np.linspace(0, 1, 400)
        fig, axs = plt.subplots(2, 1, figsize=(7.4, 4.4), sharex=True, gridspec_kw={'height_ratios': [1.3, 1]})
        ax = axs[0]
        ax.stairs(c[:, 1], np.r_[c[:, 0] - 0.5 * h, c[-1, 0] + 0.5 * h], color='0.55', lw=0.9,
                  label='cell averages')
        ax.plot(xs, np.sin(2 * np.pi * xs), '-', color=EXACT, lw=0.8, label='exact $\\sin 2\\pi x$')
        for j, s in enumerate(('weno5_js', 'wenoz5', 'teno5')):
            ax.plot(f[:, 0], f[:, 2 + 2 * j], mark(s), color=col(s), ms=4, mfc='none', label=f'{LABEL[s]}, $r_p$')
        ax.set_ylabel('u')
        ax.legend(fontsize=7, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.2), frameon=False)
        ax.grid(alpha=0.25)
        ax = axs[1]
        for j, s in enumerate(('weno5_js', 'wenoz5', 'teno5')):
            ax.plot(f[:, 0], (f[:, 2 + 2 * j] - f[:, 1]) * 1e4, '-', marker=mark(s), color=col(s), ms=3.5, lw=0.9,
                    label=LABEL[s])
        ax.axhline(0, color='k', lw=0.6)
        ax.set_ylabel('$r_p$ − exact  ($\\times 10^{-4}$)')
        ax.set_xlabel('x (faces of 20 cells)')
        ax.grid(alpha=0.25)
        ax.set_xlim(0, 1)
        fig.tight_layout()
        save(fig, self.out, 't02-line')

    def t03_advection(self) -> None:
        d = load(self.data / 't03_advection/period.txt')
        x = d[:, 0]
        fig, axs = plt.subplots(1, 2, figsize=(7.8, 3.2), gridspec_kw={'width_ratios': [2.1, 1]})
        for ax in axs:
            ax.plot(x, d[:, 1], '-', color=EXACT, lw=0.9, label='exact')
            for j, s in enumerate(('weno5_js', 'teno5', 'linear5')):
                ax.plot(x, d[:, 2 + j], '--' if s == 'linear5' else '-', color=col(s), lw=1.1, label=LABEL[s])
            ax.grid(alpha=0.25)
            ax.set_xlabel('x')
        axs[0].set_ylabel('u after one period')
        axs[0].set_xlim(0, 1)
        axs[0].legend(fontsize=7, loc='upper right')
        axs[0].axvspan(0.36, 0.44, color='0.85', lw=0)
        axs[1].set_xlim(0.36, 0.44)
        axs[1].set_ylim(-0.12, 1.12)
        axs[1].set_title('the edge at x = 0.4', fontsize=9)
        fig.tight_layout()
        save(fig, self.out, 't03-advection')

    def t04_weights(self) -> None:
        d = load(self.data / 't04_weights/scale.txt')
        fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.0), sharex=True)
        for ax, (c1, c2, ylab) in zip(axs, ((1, 2, 'overshoot of $r_m$ / jump'), (3, 4, 'weights ratio $w_r$'))):
            ax.semilogx(d[:, 0], d[:, c1], 'o-', color=ACCENT['a'], ms=3.5, lw=1.0, label='rmu = 1 (Jiang & Shu)')
            ax.semilogx(d[:, 0], d[:, c2], 's--', color=ACCENT['b'], ms=3.5, lw=1.0, mfc='none',
                        label='rmu from seth_weno_descaling')
            ax.set_xlabel('scale of the step')
            ax.set_ylabel(ylab)
            ax.grid(alpha=0.25)
            ax.axvspan(d[:, 0].min(), 1e-3, color='0.9', lw=0)
        axs[0].axhline(0.18333, color='k', lw=0.6, ls=':')
        axs[0].text(2e-8, 0.172, 'linear5: 0.183', fontsize=7, va='top')
        axs[1].set_ylim(-0.05, 1.08)
        axs[0].legend(fontsize=7, loc='center right')
        axs[1].text(1.5e-8, 0.5, 'scale$^2 \\lesssim \\varepsilon$:\nweights → linear', fontsize=7, va='center')
        fig.tight_layout()
        save(fig, self.out, 't04-weights')

    def t05_teno(self) -> None:
        c = load(self.data / 't05_teno/fields.txt')
        f = load(self.data / 't05_teno/faces.txt')
        h = c[1, 0] - c[0, 0]
        edges = np.r_[c[:, 0] - 0.5 * h, c[-1, 0] + 0.5 * h]
        titles = ('sine, 16 cells per wave', 'sine, 4 cells per wave', 'Gaussian, $\\sigma$ = 2.6 cells', 'two steps')
        fig, axs = plt.subplots(2, 2, figsize=(7.8, 4.6), sharex=True)
        for k, ax in enumerate(axs.flat):
            flag, tn, ln = f[:, 1 + 3 * k], f[:, 2 + 3 * k], f[:, 3 + 3 * k]
            ax.stairs(c[:, 1 + k], edges, color='0.6', lw=0.8, label='cell averages')
            ax.plot(f[:, 0], ln, 'x', color=LINEAR, ms=3.5, label='linear5 $r_p$')
            ax.plot(f[:, 0], tn, '.', color=col('teno5'), ms=4.5, label='TENO5 $r_p$')
            lo, hi = min(c[:, 1 + k].min(), ln.min()), max(c[:, 1 + k].max(), ln.max())
            pad = 0.12 * (hi - lo)
            sel = flag > 0
            ax.plot(f[sel, 0], np.full(sel.sum(), lo - pad), '|', color=col('teno5'), ms=7, mew=1.2,
                    label='flagged face')
            ax.set_ylim(lo - 2 * pad, hi + pad)
            ax.set_title(f'{titles[k]}: {int(sel.sum())} flagged', fontsize=8.5)
            ax.grid(alpha=0.25)
            ax.set_xlim(0, 1)
        for ax in axs[1]:
            ax.set_xlabel('x (64 cells)')
        fig.legend(*axs[0, 0].get_legend_handles_labels(), loc='upper center', ncol=4, fontsize=7, frameon=False,
                   bbox_to_anchor=(0.5, 1.04))
        fig.tight_layout()
        save(fig, self.out, 't05-teno')

    def t06_burgers(self) -> None:
        d = load(self.data / 't06_burgers/solution.txt')
        x = d[:, 0]
        names = ('weno5_js', 'wenoz7', 'teno5', 'linear5')
        fig, axs = plt.subplots(1, 2, figsize=(7.8, 3.2), gridspec_kw={'width_ratios': [2.1, 1]})
        for ax in axs:
            for j, s in enumerate(names):
                ax.plot(x, d[:, 1 + j], '--' if s == 'linear5' else '-', marker=None if ax is axs[0] else mark(s),
                        ms=3, mfc='none', color=col(s), lw=1.0, label=LABEL[s])
            ax.grid(alpha=0.25)
            ax.set_xlabel('x')
        xs = x[np.argmin(np.diff(d[:, 3]))]
        axs[0].set_ylabel('u at t = 0.5')
        axs[0].set_xlim(0, 1)
        axs[0].legend(fontsize=7, loc='lower left')
        axs[0].axvspan(xs - 0.06, xs + 0.07, color='0.85', lw=0)
        axs[1].set_xlim(xs - 0.06, xs + 0.07)
        axs[1].set_title('the shock', fontsize=9)
        fig.tight_layout()
        save(fig, self.out, 't06-burgers')

    def t07_euler(self) -> None:
        d = load(self.data / 't07_euler/sod.txt')
        x = d[:, 0]
        ustar = 0.92745  # the program's printed u* (docs/examples/output/t07_euler.txt)
        fig, axs = plt.subplots(2, 2, figsize=(7.8, 4.8))
        ca, cb = ACCENT['a'], ACCENT['b']
        axs[0, 0].plot(x, d[:, 1], '-', color=EXACT, lw=0.9, label='exact')
        for ax, jc, jm, lab in ((axs[0, 0], 2, 5, 'density'), (axs[0, 1], 3, 6, 'velocity'),
                                (axs[1, 0], 4, 7, 'pressure'), (axs[1, 1], 3, 6, 'velocity on the $u^*$ plateau')):
            ax.plot(x, d[:, jc], '-', color=ca, lw=1.1, label='characteristic')
            ax.plot(x, d[:, jm], '--', color=cb, lw=1.1, label='component-wise')
            ax.set_title(lab, fontsize=9)
            ax.grid(alpha=0.25)
            ax.set_xlim(0, 1)
        for ax in axs[1]:
            ax.set_xlabel('x')
        axs[0, 0].legend(fontsize=7, loc='lower left')
        for ax in (axs[0, 1], axs[1, 1]):
            ax.axhline(ustar, color='k', lw=0.6, ls=':')
        axs[0, 1].axvspan(0.55, 0.9, color='0.88', lw=0)
        axs[1, 1].set_xlim(0.55, 0.9)
        axs[1, 1].set_ylim(ustar - 0.004, ustar + 0.008)
        axs[1, 1].text(0.895, ustar + 0.0003, '$u^*$ = 0.92745 (exact)', fontsize=7, ha='right', va='bottom')
        fig.tight_layout()
        save(fig, self.out, 't07-euler')

    def t08_positivity(self) -> None:
        path = self.data / 't08_positivity/blast.txt'
        d = load(path)
        tfail = float(re.search(r't =\s*([\d.]+)', path.read_text().splitlines()[0])[1])
        x = d[:, 0]
        ca, cb = ACCENT['a'], ACCENT['b']
        fig, axs = plt.subplots(1, 3, figsize=(8.6, 3.0))
        axs[0].plot(x, d[:, 1], '-', color=ca, lw=1.1, label='without the limiter')
        axs[0].plot(x, d[:, 3], '--', color=cb, lw=1.1, label='with it')
        axs[0].set_title(f'density, t = {tfail:.5f}', fontsize=9)
        axs[1].semilogy(x, d[:, 2], '-', color=ca, lw=1.1)
        axs[1].semilogy(x, d[:, 4], '--', color=cb, lw=1.1)
        axs[1].set_title(f'pressure, t = {tfail:.5f}', fontsize=9)
        axs[2].plot(x, d[:, 5], '--', color=cb, lw=1.1)
        axs[2].set_title('density, t = 0.038: with it only', fontsize=9)
        for ax in axs:
            ax.set_xlabel('x')
            ax.grid(alpha=0.25)
            ax.set_xlim(0, 1)
        fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=2, fontsize=7.5, frameon=False,
                   bbox_to_anchor=(0.5, 1.07))
        fig.tight_layout()
        save(fig, self.out, 't08-positivity')

    def t09_hybrid(self) -> None:
        d = load(self.data / 't09_hybrid/solution.txt')
        s = load(self.data / 't09_hybrid/sensor.txt')
        fig, axs = plt.subplots(2, 1, figsize=(7.6, 3.8), sharex=True, gridspec_kw={'height_ratios': [3, 1]})
        ax = axs[0]
        ax.plot(d[:, 0], d[:, 1], '-', color=EXACT, lw=0.9, label='exact')
        ax.plot(d[:, 0], d[:, 3], '--', color=LINEAR, lw=1.0, label='linear5')
        ax.plot(d[:, 0], d[:, 2], '-', color=col('teno5'), lw=1.0, label='TENO5')
        ax.plot(d[:, 0], d[:, 4], '-', color=ACCENT['b'], lw=1.3, label='hybrid')
        ax.set_ylabel('u after one period')
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7, ncol=4, loc='upper right')
        ax = axs[1]
        for j, (cc, lab) in enumerate(((3, 'initial'), (6, 'after one period'))):
            sel = s[:, cc] == 0
            ax.plot(s[sel, 0], np.full(sel.sum(), 1 - j), '|', color=col('teno5'), ms=9, mew=1.3)
            ax.text(-0.01, 1 - j, f'{lab}: {int(sel.sum())}', ha='right', va='center', fontsize=7)
        ax.set_ylim(-0.7, 1.7)
        ax.set_yticks([])
        ax.set_xlim(0, 1)
        ax.set_xlabel('x: the faces where the hybrid calls TENO5')
        fig.tight_layout()
        save(fig, self.out, 't09-hybrid')

    def t10_nonpoly(self) -> None:
        d = load(self.data / 't10_nonpoly/solution.txt')
        x = d[:, 0]
        names = ('teno5', 'teno5_dr', 'teno5_thinc', 'teno5_rbf_dr')
        fig, axs = plt.subplots(1, 2, figsize=(7.8, 3.2), gridspec_kw={'width_ratios': [1.6, 1]})
        for ax in axs:
            ax.plot(x, d[:, 1], '-', color=EXACT, lw=0.9, drawstyle='steps-mid', label='exact')
            for j, s in enumerate(names):
                ax.plot(x, d[:, 2 + j], '-', marker=None if ax is axs[0] else mark(s), ms=3.5, mfc='none',
                        color=col(s), lw=1.0, label=LABEL[s])
            ax.grid(alpha=0.25)
            ax.set_xlabel('x')
        axs[0].set_ylabel('u after one period')
        axs[0].set_xlim(0, 1)
        axs[0].legend(fontsize=7, loc='center', bbox_to_anchor=(0.5, 0.45))
        axs[0].axvspan(0.72, 0.78, color='0.85', lw=0)
        axs[1].set_xlim(0.72, 0.78)
        axs[1].set_title('the jump at x = 0.75', fontsize=9)
        fig.tight_layout()
        save(fig, self.out, 't10-nonpoly')

    def t11_gpu(self) -> None:
        gpu, cpu = bench_median(BENCH_GPU), bench_median(BENCH_CPU)
        names = ('linear5', 'weno5_js', 'wenoz5', 'teno5', 'weno7_js', 'teno6')
        y = np.arange(len(names))[::-1]
        g = np.array([gpu[BENCH_NAME[s]] for s in names])
        c = np.array([cpu[BENCH_NAME[s]] for s in names])
        fig, ax = plt.subplots(figsize=(7.2, 3.2))
        ax.barh(y + 0.19, c, 0.36, color='0.78', edgecolor='k', lw=0.4, label='one i9-13900KF core, gfortran')
        ax.barh(y - 0.19, g, 0.36, color=ACCENT['a'], edgecolor='k', lw=0.4, label='RTX 4070, nvfortran -acc')
        for yy, cc, gg in zip(y, c, g):
            ax.text(cc * 1.08, yy + 0.19, f'{cc:.3g}', va='center', fontsize=7)
            ax.text(gg * 1.08, yy - 0.19, f'{gg:.2g}   ({cc / gg:.0f}x)', va='center', fontsize=7)
        ax.set_xscale('log')
        ax.set_xlim(0.05, 600)
        ax.set_yticks(y, [LABEL[s] for s in names])
        ax.set_xlabel('ns per face, double precision ($2^{24}$ faces, median of the runs)')
        ax.grid(axis='x', alpha=0.25)
        ax.legend(fontsize=7, loc='upper right')
        fig.tight_layout()
        save(fig, self.out, 't11-gpu')


# ------------------------------------------------------------------------------------------------------- casts
def read_frames(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """x, the frame times, and the frames as [scheme, frame, cell] of a tNN/frames.txt file."""
    head = path.read_text().splitlines()[0]
    t = np.array(head.split(':', 1)[1].split(), float)
    d = load(path)
    nt = t.size
    ns = (d.shape[1] - 1) // nt
    return d[:, 0], t, d[:, 1:].T.reshape(ns, nt, -1)


def casts(data: Path, out: Path, only: list[str] | None) -> None:
    """The two tutorial animations, through make_doc_animations.animate (both themes, webm + mp4 + poster)."""
    if shutil.which('ffmpeg') is None:
        print('casts: skipped, ffmpeg not found')
        return
    import make_doc_animations as A  # noqa: PLC0415  (imported here: only the casts need it)

    fps, width = 8, 720
    if not only or 'cast-t03-advection' in only:
        x, t, fr = read_frames(data / 't03_advection/frames.txt')
        exact0 = load(data / 't03_advection/period.txt')[:, 1]  # after one period = the initial profile
        h = x[1] - x[0]
        lab = (('WENO5-JS', 1, '-'), ('TENO5', 3, '-'), ('linear5', None, '--'))

        def draw_adv(fig, f: int, th) -> None:  # noqa: ANN001
            ax = fig.add_axes([0.08, 0.2, 0.9, 0.76])
            ax.plot(x, np.roll(exact0, int(round(t[f] / h))), '-', color=th.lines[0], lw=1.0, label='exact')
            for k, (name, slot, ls) in enumerate(lab):
                ax.plot(x, fr[k, f], ls, color=th.mesh if slot is None else th.lines[slot], lw=1.1, label=name)
            ax.set_xlim(0, 1)
            ax.set_ylim(-0.15, 1.2)
            ax.set_ylabel('u')
            ax.grid(alpha=0.25)
            ax.legend(loc='upper right', fontsize=8, ncol=4)
            fig.text(0.08, 0.04, f't = {t[f]:.2f} (one period: t = 1), 200 cells', fontsize=9, color=th.text)

        print('cast t03-advection')
        A.animate('t03-advection', t.size, draw_adv, out / 'casts', fps, width, (7.2, 3.2),
                  bitexact=True)
    if not only or 'cast-t06-burgers' in only:
        x, t, fr = read_frames(data / 't06_burgers/frames.txt')
        lab = (('WENO5-JS', 1, '-'), ('WENO-Z7', 2, '-'), ('TENO5', 3, '-'), ('linear5', None, '--'))

        def draw_bur(fig, f: int, th) -> None:  # noqa: ANN001
            ax = fig.add_axes([0.08, 0.2, 0.9, 0.76])
            for k, (name, slot, ls) in enumerate(lab):
                ax.plot(x, fr[k, f], ls, color=th.mesh if slot is None else th.lines[slot], lw=1.1, label=name)
            ax.set_xlim(0, 1)
            ax.set_ylim(-0.75, 1.75)
            ax.set_ylabel('u')
            ax.grid(alpha=0.25)
            ax.legend(loc='upper right', fontsize=8, ncol=4)
            fig.text(0.08, 0.04, f't = {t[f]:.3f} (the shock forms at t = 0.159), 100 cells', fontsize=9,
                     color=th.text)

        print('cast t06-burgers')
        A.animate('t06-burgers', t.size, draw_bur, out / 'casts', fps, width, (7.2, 3.2),
                  bitexact=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--data', type=Path, default=ROOT / 'docs/examples/data')
    ap.add_argument('--out', type=Path, default=ROOT / 'docs/public/tutorial')
    ap.add_argument('--theme', choices=THEMES, default='both')
    ap.add_argument('--only', nargs='*')
    ap.add_argument('--no-casts', action='store_true')
    args = ap.parse_args()
    tut = Tutorial(args.data, args.out)
    jobs = {'t01-face': tut.t01_face, 't02-line': tut.t02_line, 't03-advection': tut.t03_advection,
            't04-weights': tut.t04_weights, 't05-teno': tut.t05_teno, 't06-burgers': tut.t06_burgers,
            't07-euler': tut.t07_euler, 't08-positivity': tut.t08_positivity, 't09-hybrid': tut.t09_hybrid,
            't10-nonpoly': tut.t10_nonpoly, 't11-gpu': tut.t11_gpu}
    for th in themes(args.theme):
        set_palette(th == 'dark')
        with theme(th):
            for name, job in jobs.items():
                if args.only and name not in args.only:
                    continue
                print(f'{name} ({th})')
                job()
    set_palette(False)
    if not args.no_casts:
        casts(args.data, args.out, args.only)
    return 0


if __name__ == '__main__':
    sys.exit(main())
