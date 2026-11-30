<script setup lang="ts">
// I2 · The family: every scheme, by family and stencil order (issue #10, 0.2). The orders come from kernels.json, the
// variants and the hybrid pieces from facts.json, both checked against the sources by scripts/check_docs.py. A table
// for a screen reader (ARIA roles on a grid: the page's table styles stay out). Colours from the theme tokens only.
import { families, facts, kernelAt, kernels, listing, orders, variantLabels, word } from './util'

defineProps<{ tag?: string }>()

// the mockup's dot inks: the WENOs in moegi, the centred and the linear muted, TENO and the composites in ink
const dotInk: Record<string, string> = {
  js: 'var(--vp-c-brand-1)', z: 'var(--vp-c-brand-1)', c: 'var(--seth-muted)',
  teno: 'var(--vp-c-text-1)', np: 'var(--vp-c-text-1)', lin: 'var(--seth-muted)',
}

function label(family: string, order: number): string {
  const v = variantLabels(family, order)
  if (family === 'teno') return [String(order), ...v].join(' · ')
  return v.join(' · ')
}

const rows = families.map((f) => ({
  ...f,
  color: dotInk[f.id],
  cells: orders.map((o) => {
    const k = kernelAt(f.id, o)
    return k ? { order: o, kernel: `seth_${k.name}`, label: label(f.id, o) } : { order: o, kernel: '', label: '' }
  }),
  variants: orders.map((o) => (kernelAt(f.id, o) ? label(f.id, o) : '')).filter((s) => s).join('; '),
}))

const linear = kernels.filter((k) => k.family === 'lin').map((k) => k.order).join(', ')
const hybrid = `linear ${linear} · ${word(facts.sensors.length)} stencil sensors · KEEP-PE central fluxes ` +
  `${facts.keepPe.join('/')} · Ducros sensors`
const summary = `Orders by family: ` + families.map((f) =>
  `${f.name} ${listing(kernels.filter((k) => k.family === f.id).map((k) => String(k.order)))}`).join('; ') + '.'
</script>

<template>
  <figure class="seth-infographic seth-family">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">The family</span>
      <span class="seth-ig-sub">every scheme, by family and stencil order</span>
    </figcaption>

    <div class="grid" role="table" :aria-label="summary">
      <div class="row head" role="row">
        <span class="seth-ig-label corner" role="columnheader">order →</span>
        <span v-for="o in orders" :key="o" class="order seth-ig-mono" role="columnheader">{{ o }}</span>
      </div>
      <div v-for="r in rows" :key="r.id" class="row" role="row">
        <span class="family" role="rowheader">
          <span class="fname">{{ r.name }}</span>
          <span class="fnote seth-ig-mono">{{ r.note }}</span>
        </span>
        <span v-for="c in r.cells" :key="c.order" class="slot" role="cell">
          <template v-if="c.kernel">
            <span class="dot" :style="{ background: r.color }" aria-hidden="true" />
            <span class="seth-ig-sr">{{ c.kernel }}</span>
            <span v-if="c.label" class="clabel">{{ c.label }}</span>
          </template>
        </span>
        <span v-if="r.variants" class="variants" aria-hidden="true">{{ r.variants }}</span>
      </div>
    </div>

    <div class="pieces">
      <div class="piece">
        <span class="seth-ig-label">Hybrid pieces</span>
        <span>{{ hybrid }}</span>
      </div>
      <div class="piece">
        <span class="seth-ig-label">Limiters</span>
        <span>monotonicity-preserving bound · positivity-preserving flux limiter for Euler</span>
      </div>
      <div class="piece">
        <span class="seth-ig-label">Point interpolation</span>
        <span>WENO-6 at any quarter or midpoint of six nodes (AMR seams)</span>
      </div>
    </div>
  </figure>
</template>

<style scoped>
.grid { border-top: 1.5px solid var(--vp-c-border); }
.row {
  display: grid;
  grid-template-columns: repeat(9, minmax(0, 1fr));
  align-items: center;
  border-bottom: 1px solid var(--vp-c-divider);
}
.row.head { border-bottom-width: 0; }
.corner, .family { grid-column: 1 / -1; }
.corner { padding: 10px 0 2px; }
.order { padding: 6px 0 8px; text-align: center; font-size: 14px; color: var(--vp-c-text-2); }
.family { display: flex; flex-wrap: wrap; align-items: baseline; column-gap: 10px; padding-top: 10px; }
.fname { font-size: 15px; font-weight: 600; }
.fnote { font-size: 12px; color: var(--vp-c-text-2); }
.slot { display: flex; flex-direction: column; align-items: center; gap: 3px; min-height: 34px; justify-content: center; padding: 4px 1px; }
.dot { display: block; width: 16px; height: 16px; border-radius: 50%; }
.clabel { display: none; font-size: 11px; line-height: 1.25; text-align: center; }
.variants { grid-column: 1 / -1; padding: 0 0 8px; font-size: 12px; color: var(--vp-c-text-2); }

.pieces { display: grid; grid-template-columns: 1fr; gap: 12px; margin-top: 22px; }
.piece {
  display: flex;
  flex-direction: column;
  gap: 6px;
  padding: 14px 16px;
  border: 1.5px solid var(--vp-c-border);
  border-radius: 10px;
  background: var(--vp-c-bg-elv);
  font-size: 14px;
  line-height: 1.5;
}

/* the family in its own column, the variants on a line under the dots */
@container (min-width: 480px) {
  .row { grid-template-columns: 140px repeat(9, minmax(0, 1fr)); min-height: 50px; }
  .corner, .family { grid-column: auto; }
  .corner { padding: 10px 0; }
  .order { padding: 10px 0; font-size: 15px; }
  .row.head { border-bottom-width: 0; }
  .family { flex-direction: column; align-items: flex-start; gap: 2px; padding: 6px 0; }
  .fname { font-size: 16px; }
  .slot { padding: 6px 2px; }
  .dot { width: 18px; height: 18px; }
  .variants { grid-column: 2 / -1; margin-top: -4px; }
  .pieces { grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 16px; }
}
/* the mockup's grid: the variants under their dots */
@container (min-width: 900px) {
  .row { grid-template-columns: 170px repeat(9, minmax(0, 1fr)); }
  .clabel { display: block; }
  .variants { display: none; }
}
</style>
