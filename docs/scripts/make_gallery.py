#!/usr/bin/env python3
"""Write the Gallery page (docs/guide/gallery.md) from the figures and animations of docs/public.

Usage: make_gallery.py [--check]

Every light figure (``<name>.png`` without ``-dark``) and every animation (``casts/<name>-light.webm``) of docs/public
is one card of the page, outside the icons, the logos, the avatars and the favicons. A card links the page that shows
the item: of the pages using it, the first that is not a catalogue (``index.md``), lives in the same section as the
file, and comes first in the sidebar. The card's category is the section of that page, its title the page's title,
its caption the alt text of the figure (an animation: its ``aria-label``, else its ``figcaption``) on that page.
Within a category the cards follow the sidebar, then their order on the page. The dark twins are not listed: the
theme swaps them in (``-dark.png``, ``-dark.webm``).

``--check`` writes nothing: it fails when an item of docs/public is shown on no page, when the page does not hold every
item exactly once, or when the page differs from the one this script would write.
"""

from __future__ import annotations

import argparse
import html
import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / 'scripts'))
from check_docs import slug as anchor_of  # noqa: E402  (VitePress's slugify, as the anchor check computes it)
DOCS = ROOT / 'docs'
PUBLIC = DOCS / 'public'
PAGE = DOCS / 'guide' / 'gallery.md'
CONFIG = DOCS / '.vitepress' / 'config.mts'

SKIP_DIRS = {'icons', 'avatars'}
SKIP_PAGES = {DOCS / 'index.md', PAGE}
SKIP_PARTS = {'api', 'node_modules', '.vitepress', 'public', 'examples', '_scratch'}
# section headings every case or chapter has: they add nothing to the card's title (the link keeps the anchor)
GENERIC = {'Results', 'Running it', 'Findings'}

# (category, the page sections it gathers, its one-line introduction), in the order of the page
CATEGORIES: list[tuple[str, tuple[str, ...], str]] = [
    ('V&V Ledger & AMOS Oracles', ('verification/methodology', 'verification/amos', 'verification/amos-clenshaw'),
     'Executive order-accuracy and Roache GCI dashboard, and multi-physics external-oracle verification against AMOS.'),
    ('Accuracy', ('verification/accuracy',),
     'Orders of accuracy at a point, over whole domains and through the Euler solver.'),
    ('Shocks', ('verification/shocks',),
     'Shock tubes, Shu–Osher, the blast waves, Burgers and the composite profile, against exact or reference '
     'solutions.'),
    ('Spectral', ('verification/spectral',),
     'The modified wavenumber of the linear backgrounds and the dispersion relation of the nonlinear schemes.'),
    ('Hybrids', ('verification/hybrids',),
     'The smoothness sensors of a hybrid, on static data and in flows with shocks.'),
    ('Non-polynomial', ('verification/nonpolynomial',),
     'TENO5-DR, TENO5-THINC, stencil targeting and the Gaussian-RBF scheme, in 1-D and 2-D.'),
    ('Conventions', ('guide/conventions', 'guide/schemes'),
     'The shape of a call: the face, the two stencils, the mirror, the masks.'),
    ('Performance', ('guide/performance', 'guide/precision'),
     'Nanoseconds per face, on the GPU and on one CPU core.'),
    ('Tutorial', ('tutorial',),
     "Each chapter's figure, drawn from the data its own program writes."),
    ('Cookbook', ('cookbook',),
     "Each recipe's figure."),
]


class GalleryError(Exception):
    """An item of docs/public that the page cannot show."""


@dataclass(frozen=True)
class Item:
    """A figure or an animation, as one card of the page."""

    path: str        # the site path of the light file: /verification/sod.png, /verification/casts/blast
    cast: bool
    page: Path       # the page that shows it
    line: int        # where on that page
    title: str
    anchor: str      # the heading of the page section that shows it ('' at the top of the page)
    caption: str
    category: str
    rank: int        # the page's position in the sidebar


def site_pages() -> list[Path]:
    """The hand-written pages that can show an item."""
    found = [p for p in DOCS.rglob('*.md') if not SKIP_PARTS & set(p.relative_to(DOCS).parts)]
    return sorted(p for p in found if p not in SKIP_PAGES)


def link_of(page: Path) -> str:
    """The site path of a page: docs/guide/index.md -> /guide/, docs/cookbook/choose.md -> /cookbook/choose."""
    rel = page.relative_to(DOCS).with_suffix('').as_posix()
    return '/' + (rel[: -len('index')] if rel.endswith('index') else rel)


def sidebar_order() -> dict[str, int]:
    """The position of every page link in the sidebar of config.mts."""
    links = re.findall(r"link:\s*'(/[^']*)'", CONFIG.read_text(encoding='utf-8'))
    order: dict[str, int] = {}
    for link in links:
        order.setdefault(link if link.endswith('/') else link.rstrip('/'), len(order))
    return order


def title_of(text: str) -> str:
    m = re.search(r'^#\s+(.+?)\s*$', text, re.M) or re.search(r'^title:\s*(.+?)\s*$', text, re.M)
    return m.group(1) if m else ''


def section_of(text: str, line: int) -> str:
    """The last heading of level 2 or 3 above a line of a page, outside code fences ('' if none)."""
    heading, fence = '', False
    for row in text.splitlines()[: line - 1]:
        if row.startswith('```'):
            fence = not fence
        elif not fence and re.match(r'#{2,3}\s', row):
            heading = re.sub(r'^#{2,3}\s+', '', row).strip()
    return heading


def light_items() -> tuple[list[str], list[str]]:
    """The site paths of the light figures and of the animations (without their -light suffix) of docs/public."""
    figures, casts = [], []
    for f in sorted(PUBLIC.rglob('*.png')):
        rel = f.relative_to(PUBLIC)
        if len(rel.parts) == 1 or SKIP_DIRS & set(rel.parts) or 'casts' in rel.parts or f.stem.endswith('-dark'):
            continue
        figures.append('/' + rel.as_posix())
    for f in sorted(PUBLIC.rglob('casts/*-light.webm')):
        rel = f.relative_to(PUBLIC).as_posix()
        casts.append('/' + rel[: -len('-light.webm')])
    return figures, casts


def plain(text: str) -> str:
    """A caption as plain text: no tags, no math delimiters, one line."""
    text = re.sub(r'<[^>]+>', '', text).replace('$', '')
    return ' '.join(text.split())


def usages(path: str, cast: bool, texts: dict[Path, str]) -> list[tuple[Path, int, str]]:
    """Every (page, line, caption) where a page shows the item."""
    found = []
    for page, text in texts.items():
        if cast:
            for m in re.finditer(r'<figure\b[^>]*>.*?</figure>', text, re.S):
                block = m.group(0)
                if f'{path}-light.webm' not in block:
                    continue
                label = re.search(r'aria-label="([^"]+)"', block)
                figcap = re.search(r'<figcaption>(.*?)</figcaption>', block, re.S)
                caption = label.group(1) if label else plain(figcap.group(1)) if figcap else ''
                found.append((page, text.count('\n', 0, m.start()) + 1, plain(caption)))
        else:
            for m in re.finditer(r'!\[([^\]]*(?:\[[^\]]*\][^\]]*)*)\]\(' + re.escape(path) + r'\)', text):
                found.append((page, text.count('\n', 0, m.start()) + 1, m.group(1).strip()))
    return found


def category_of(page: Path) -> str | None:
    rel = page.relative_to(DOCS).with_suffix('').as_posix()
    for name, sections, _ in CATEGORIES:
        if any(rel == s or rel.startswith(s + '/') for s in sections):
            return name
    return None


def collect() -> list[Item]:
    """Every item of docs/public with the page that shows it; GalleryError lists those that cannot be placed."""
    texts = {p: p.read_text(encoding='utf-8') for p in site_pages()}
    order = sidebar_order()
    figures, casts = light_items()
    items, errors = [], []
    for path, cast in [(f, False) for f in figures] + [(c, True) for c in casts]:
        section = path.split('/')[1]
        uses = usages(path, cast, texts)
        if not uses:
            errors.append(f'{path}: shown on no page')
            continue

        def preference(use: tuple[Path, int, str], section: str = section) -> tuple[int, int, int, int]:
            page, line, _ = use
            return (page.name == 'index.md', page.relative_to(DOCS).parts[0] != section,
                    order.get(link_of(page), len(order)), line)

        page, line, caption = min(uses, key=preference)
        category = category_of(page)
        if category is None:
            errors.append(f'{path}: its page {page.relative_to(ROOT)} is in no category')
            continue
        if not caption:
            errors.append(f'{path}: no caption on {page.relative_to(ROOT)}')
            continue
        heading = section_of(texts[page], line)
        title = title_of(texts[page])
        if heading and heading not in GENERIC:
            title += ' · ' + re.sub(r'\{#[\w-]+\}\s*$', '', heading).replace('`', '').replace('$', '').strip()
        items.append(Item(path, cast, page, line, title, anchor_of(heading) if heading else '', caption, category,
                          order.get(link_of(page), len(order))))
    if errors:
        raise GalleryError('\n'.join(errors))
    return items


def card(item: Item) -> str:
    link = link_of(item.page) + (f'#{item.anchor}' if item.anchor else '')
    if not item.cast:
        span = re.sub(r'\b(seth_\w+)', r'`\1`', item.caption)  # a kernel's name as code
        return f'[![{item.caption}]({item.path})<strong>{item.title}</strong><span>{span}</span>]({link})'
    label = html.escape(item.caption, quote=True)
    videos = []
    for theme in ('light', 'dark'):
        src = f'{item.path}-{theme}'
        videos.append(f'<video class="{theme}-only" controls loop muted playsinline preload="none" poster="{src}.png" '
                      f'aria-label="{label}"><source src="{src}.webm" type="video/webm">'
                      f'<source src="{src}.mp4" type="video/mp4"></video>')
    return '\n'.join([
        '<figure class="seth-cast">', *videos,
        f'<figcaption><a href="..{link}"><strong>{html.escape(item.title)}</strong>'
        f'<span>{html.escape(item.caption)}</span></a></figcaption>',
        '</figure>',
    ])


def slug(name: str) -> str:
    return re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')


def render(items: list[Item]) -> str:
    by_category = {name: sorted((i for i in items if i.category == name), key=lambda i: (i.rank, i.line, i.path))
                   for name, _, _ in CATEGORIES}
    n_fig = sum(not i.cast for i in items)
    n_cast = sum(i.cast for i in items)
    out = [
        '---',
        'title: Gallery',
        'aside: false',
        '---',
        '',
        '<!-- written by docs/scripts/make_gallery.py from docs/public: do not edit; rerun the script -->',
        '',
        '# Gallery',
        '',
        f'Every figure and animation of these pages, {n_fig} figures and {n_cast} animations, by category. Each is a '
        'SETH run, regenerated by the scripts of `docs/scripts/` (and `scripts/run_vv.sh` for the verification data); '
        'each card opens the page that explains it. Every image follows the light and dark mode of the site: the '
        'dark one is a twin drawn on the night ground, not an inverted copy. `docs/scripts/make_gallery.py` writes '
        'this page from `docs/public/`, so a new figure cannot be missing from it.',
        '',
        '| Category | Figures | Animations |',
        '|---|---|---|',
    ]
    for name, _, _ in CATEGORIES:
        group = by_category[name]
        out.append(f'| [{name}](#{slug(name)}) | {sum(not i.cast for i in group)} | {sum(i.cast for i in group)} |')
    for name, _, intro in CATEGORIES:
        group = by_category[name]
        if not group:
            continue
        out += ['', f'## {name}', '', intro, '', '<div class="seth-gallery">', '']
        for item in group:
            out += [card(item), '']
        out.append('</div>')
    return '\n'.join(out) + '\n'


def check(text: str, items: list[Item]) -> list[str]:
    """What is wrong with the page on disk: an item missing or repeated, or a difference from the generated page."""
    current = PAGE.read_text(encoding='utf-8') if PAGE.is_file() else ''
    problems = []
    for item in items:
        needle = f'{item.path}-light.webm' if item.cast else f']({item.path})'
        count = current.count(needle)
        if count != 1:
            problems.append(f'{item.path}: {count} times on {PAGE.relative_to(ROOT)} (expected once)')
    if current != text:
        problems.append(f'{PAGE.relative_to(ROOT)} differs from what make_gallery.py writes: rerun it')
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n', 1)[0])
    parser.add_argument('--check', action='store_true', help='compare the page with docs/public, write nothing')
    args = parser.parse_args()
    try:
        items = collect()
    except GalleryError as err:
        print(f'make_gallery: items that cannot be placed:\n{err}', file=sys.stderr)
        return 1
    text = render(items)
    if args.check:
        problems = check(text, items)
        for p in problems:
            print(f'make_gallery: {p}', file=sys.stderr)
        if problems:
            return 1
        print(f'make_gallery: ok ({sum(not i.cast for i in items)} figures, {sum(i.cast for i in items)} animations)')
        return 0
    PAGE.write_text(text, encoding='utf-8')
    print(f'make_gallery: wrote {PAGE.relative_to(ROOT)} ({len(items)} items)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
