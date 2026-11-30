<script setup lang="ts">
// I6 · One call, every scheme: I1 × I2, interactive (issue #10, 0.2). The family grid's dots are buttons; picking one
// updates the stencil strip (cells -5..6, the kernel's bounds shaded), the kernel's name, its outputs and the call.
// The kernel table is kernels.json, checked against the sources by scripts/check_docs.py. Rendered on the server with
// seth_weno5_js selected (no window access at setup), so the page without JavaScript shows a complete figure.
// Colours from the theme tokens only (custom.css).
import { computed, ref } from 'vue'
import { families, facts, kernelAt, kernels, listing, orders, signed, variantLabels } from './util'

defineProps<{ tag?: string }>()

const picked = ref('weno5_js')
const cur = computed(() => kernels.find((k) => k.name === picked.value) ?? kernels.find((k) => k.name === 'weno5_js')!)
const fam = computed(() => families.find((f) => f.id === cur.value.family)!)

// the mockup's inks: row names and dots per family
const rowInk: Record<string, string> = {
  js: 'var(--vp-c-brand-2)', z: 'var(--vp-c-brand-2)', c: 'var(--vp-c-text-1)',
  teno: 'var(--vp-c-text-1)', np: 'var(--vp-c-text-1)', lin: 'var(--vp-c-text-2)',
}
const dotInk: Record<string, string> = {
  js: 'var(--vp-c-brand-1)', z: 'var(--seth-brand-mid)', c: 'var(--seth-muted)',
  teno: 'var(--vp-c-text-1)', np: 'var(--vp-c-text-1)', lin: 'var(--seth-faint)',
}
const rows = families.map((f) => ({
  id: f.id,
  name: f.longName ?? f.name,
  short: f.name,
  cells: orders.map((o) => ({ order: o, kernel: kernelAt(f.id, o) })),
}))

const offsets = Array.from({ length: 12 }, (_, i) => i - 5)
const call = computed(() => `do i = 1, n\n   call seth_${cur.value.name}(${cur.value.args.join(', ')})\nend do`)
const status = computed(() => `seth_${cur.value.name} selected: ${fam.value.longName ?? fam.value.name}, ` +
  `vp and vm span cells ${signed(cur.value.lo)} to ${cur.value.hi}.`)
const stripLabel = computed(() => `Cells ${signed(-5)} to 6 by offset from the face i+½ (between cells 0 and 1); ` +
  `seth_${cur.value.name} reads cells ${signed(cur.value.lo)} to ${cur.value.hi}.`)

// the footnote under the grid: the variants of facts.json, which the grid does not show
const tenoVariants = [...new Set([5, 6, 8].flatMap((o) => variantLabels('teno', o)))]
const tenoOrders = listing(kernels.filter((k) => k.family === 'teno').map((k) => String(k.order)))
const npVariants = listing(variantLabels('np', 5))
</script>

<template>
  <figure class="seth-infographic seth-scheme">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">One call, every scheme</span>
      <span class="seth-ig-sub">pick a scheme: the face, the kernel and the call follow</span>
    </figcaption>

    <div class="cols">
      <div class="family">
        <div class="grid" role="group" aria-label="The family: pick a kernel by family and order">
          <div class="row head" aria-hidden="true">
            <span class="seth-ig-label corner">order →</span>
            <span v-for="o in orders" :key="o" class="order seth-ig-mono">{{ o }}</span>
          </div>
          <div v-for="r in rows" :key="r.id" class="row">
            <span class="rname" :style="{ color: rowInk[r.id] }">{{ r.name }}</span>
            <span v-for="c in r.cells" :key="c.order" class="slot">
              <button
                v-if="c.kernel"
                type="button"
                class="pick"
                :class="{ on: c.kernel.name === picked }"
                :aria-label="`seth_${c.kernel.name}`"
                :aria-pressed="c.kernel.name === picked ? 'true' : 'false'"
                @click="picked = c.kernel.name"
              >
                <span class="dot" :style="{ background: dotInk[r.id] }" />
              </button>
            </span>
          </div>
        </div>
        <div class="gnote">TENO's {{ tenoOrders }} also come as {{ listing(tenoVariants) }}; non-polynomial as
          {{ npVariants }}. Each dot is a kernel.</div>
      </div>

      <div class="panel">
        <span class="seth-ig-sr" aria-live="polite">{{ status }}</span>
        <div class="idea">
          <span class="seth-ig-label">{{ fam.longName ?? fam.name }}</span>
          <span class="itext">{{ fam.idea }}</span>
        </div>

        <div class="stencil">
          <div class="strip" role="img" :aria-label="stripLabel">
            <span
              v-for="m in offsets"
              :key="m"
              class="cell seth-ig-mono"
              :class="{ in: m >= cur.lo && m <= cur.hi }"
            >{{ signed(m) }}</span>
            <span class="face" />
          </div>
          <div class="under">
            <span>vp, vm span cells {{ signed(cur.lo) }}…{{ cur.hi }}</span>
            <span class="fname seth-ig-mono">face i+½</span>
          </div>
        </div>

        <div class="io">
          <div class="kbox">
            <span class="kname seth-ig-mono">seth_{{ cur.name }}</span>
            <span class="kattr">pure · acc routine seq · omp declare target</span>
          </div>
          <svg class="seth-ig-arrow arrow" width="40" height="20" viewBox="0 0 40 20" aria-hidden="true" focusable="false"><path d="M2 10h32M28 4l6 6-6 6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>
          <div class="outs">
            <span><b class="seth-ig-mono">rp, rm</b> <span class="dim">the two states at the face</span></span>
            <span v-if="cur.family === 'js'"><b class="seth-ig-mono">wrp, wrm</b> <span class="dim">with _wr: the
              weights ratios</span></span>
          </div>
        </div>

        <pre class="code seth-ig-mono">{{ call }}</pre>

        <div class="shape">Every kernel has the same shape: the two biased stencils, a regulariser, the scheme's own
          parameter ({{ fam.param }}), two states out. Changing scheme is changing one name.</div>
      </div>
    </div>
  </figure>
</template>

<style scoped>
.cols { display: flex; flex-direction: column; gap: 26px; }
.family { display: flex; flex-direction: column; min-width: 0; }
.grid { border-bottom: 0; }
.row {
  display: grid;
  grid-template-columns: repeat(9, minmax(0, 1fr));
  align-items: center;
  border-bottom: 1px solid var(--vp-c-divider);
}
.row.head { border-bottom: 1.5px solid var(--vp-c-border); }
.corner, .rname { grid-column: 1 / -1; }
.corner { padding: 6px 0 0; font-size: 11px; }
.order { padding: 4px 0 6px; text-align: center; font-size: 13px; color: var(--vp-c-text-2); }
.rname { padding-top: 8px; font-size: 14px; font-weight: 600; }
.slot { display: flex; align-items: center; justify-content: center; min-height: 40px; }
.pick {
  display: flex;
  align-items: center;
  justify-content: center;
  width: min(44px, 100%);
  aspect-ratio: 1;
  min-width: 26px;
  padding: 0;
  border: 2px solid transparent;
  border-radius: 50%;
  background: transparent;
  cursor: pointer;
}
.pick:hover { border-color: var(--vp-c-divider); }
.pick.on { border: 3px solid var(--vp-c-brand-1); }
.dot { display: block; width: 16px; height: 16px; border-radius: 50%; transition: width 0.12s, height 0.12s; }
.pick.on .dot { width: 22px; height: 22px; }
.gnote { margin-top: 14px; font-size: 13px; line-height: 1.5; color: var(--vp-c-text-2); }

.panel { display: flex; flex-direction: column; gap: 18px; min-width: 0; }
.idea { display: flex; flex-direction: column; gap: 4px; }
.itext { font-size: 15px; line-height: 1.5; }
.stencil { display: flex; flex-direction: column; gap: 8px; max-width: 576px; }
.strip { position: relative; display: grid; grid-template-columns: repeat(12, minmax(0, 1fr)); margin-top: 10px; }
.cell {
  display: flex;
  align-items: center;
  justify-content: center;
  height: 44px;
  box-sizing: border-box;
  border: 1.5px solid var(--vp-c-divider);
  margin-left: -1.5px;
  background: var(--vp-c-bg-elv);
  color: var(--vp-c-border);
  font-size: 13px;
}
.cell:first-child { margin-left: 0; }
.cell.in { position: relative; border-color: var(--vp-c-brand-1); background: var(--seth-brand-wash); color: var(--vp-c-text-1); z-index: 1; }
.face {
  position: absolute;
  left: 50%;
  top: -10px;
  z-index: 2;
  width: 4px;
  height: 64px;
  margin-left: -2px;
  border-radius: 2px;
  background: var(--vp-c-brand-1);
}
.under { display: flex; flex-wrap: wrap; justify-content: space-between; gap: 4px 12px; margin-top: 6px; font-size: 13px; color: var(--vp-c-text-2); }
.fname { color: var(--vp-c-brand-1); font-weight: 500; }

.io { display: flex; flex-direction: column; align-items: flex-start; gap: 10px; }
.kbox {
  display: flex;
  flex-direction: column;
  gap: 4px;
  box-sizing: border-box;
  max-width: 100%;
  padding: 14px 18px;
  border: 2px solid var(--vp-c-brand-1);
  border-radius: 12px;
  background: var(--vp-c-bg-elv);
}
.kname { font-size: 18px; font-weight: 500; color: var(--vp-c-brand-2); }
.kattr { font-size: 13px; color: var(--vp-c-text-2); }
.arrow { transform: rotate(90deg); margin-left: 24px; }
.outs { display: flex; flex-direction: column; gap: 4px; font-size: 14px; }
.outs b { font-weight: 500; }
.dim { color: var(--vp-c-text-2); }
.code {
  margin: 0;
  padding: 14px 18px;
  border: 1px solid var(--vp-c-divider);
  border-radius: 10px;
  background: var(--seth-code-bg);
  color: var(--seth-code-fg);
  font-size: 13px;
  line-height: 1.6;
  white-space: pre-wrap;
  overflow-wrap: anywhere;
}
.shape { font-size: 13px; line-height: 1.5; color: var(--vp-c-text-2); }

/* the family's name beside its dots once the grid is wide enough */
@container (min-width: 520px) {
  .row { grid-template-columns: 128px repeat(9, minmax(0, 1fr)); min-height: 56px; }
  .corner, .rname { grid-column: auto; }
  .corner { padding: 8px 0; }
  .order { padding: 8px 0; font-size: 14px; }
  .rname { padding-top: 0; }
  .io { flex-direction: row; align-items: center; gap: 18px; }
  .arrow { transform: none; margin: 0; }
  .kbox { min-width: 260px; }
  .kname { font-size: 20px; }
  .code { font-size: 14px; }
}
/* the mockup's two columns: the family, the face */
@container (min-width: 960px) {
  .cols { display: grid; grid-template-columns: minmax(0, 540fr) minmax(0, 640fr); gap: 36px; }
}
</style>
