<script setup lang="ts">
// I5 · Where it runs: compilers × back ends, as tested (issue #10, 0.2). The rows come from facts.json (versions,
// fobos modes, checked by scripts/check_docs.py). A table for a screen reader (ARIA roles on a grid); on a phone each
// compiler becomes a card of its four back ends. Colours from the theme tokens only (custom.css).
import { facts } from './util'

defineProps<{ tag?: string }>()

const columns = [
  { key: 'host', name: 'host CPU' },
  { key: 'acc', name: 'GPU, OpenACC' },
  { key: 'omp', name: 'GPU, OpenMP offload' },
  { key: 'r4', name: 'single precision' },
] as const
const status: Record<string, { mark: string; sr: string }> = {
  yes: { mark: '✓', sr: 'tested' },
  wait: { mark: '…', sr: 'built for, not yet run' },
  no: { mark: '', sr: 'not a target' },
}
const rows = facts.compilers.map((c) => ({
  name: c.name,
  version: c.version,
  cells: columns.map((col) => {
    const [state, note] = c.cells[col.key]
    return { key: col.key, column: col.name, state, note, ...status[state] }
  }),
}))
</script>

<template>
  <figure class="seth-infographic seth-runs">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">Where it runs</span>
      <span class="seth-ig-sub">compilers × back ends, as tested</span>
    </figcaption>

    <div class="table" role="table" aria-label="Compilers and back ends">
      <div class="row head" role="row">
        <span class="seth-ig-label" role="columnheader">compiler</span>
        <span v-for="col in columns" :key="col.key" class="colhead" role="columnheader">{{ col.name }}</span>
      </div>
      <div v-for="r in rows" :key="r.name" class="row" role="row">
        <span class="compiler" role="rowheader">
          <span class="cname">{{ r.name }}</span>
          <span class="cver seth-ig-mono">{{ r.version }}</span>
        </span>
        <span v-for="c in r.cells" :key="c.key" class="cell" role="cell">
          <span class="mark" :class="`m-${c.state}`" aria-hidden="true">{{ c.mark }}</span>
          <span class="seth-ig-sr">{{ c.sr }}<template v-if="c.note">, </template></span>
          <span class="text">
            <span class="colname" aria-hidden="true">{{ c.column }}</span>
            <span v-if="c.note" class="note">{{ c.note }}</span>
          </span>
        </span>
      </div>
    </div>

    <div class="legend">
      <span><i class="mark m-yes" aria-hidden="true" />tested on every change</span>
      <span><i class="mark m-wait" aria-hidden="true" />built for, not yet run (issue #{{ facts.pendingIssue }})</span>
      <span><i class="mark m-no" aria-hidden="true" />not a target of that compiler</span>
    </div>
  </figure>
</template>

<style scoped>
.table { border-top: 1.5px solid var(--vp-c-border); border-bottom: 1.5px solid var(--vp-c-border); }
/* phones and narrow columns: one card per compiler, its four back ends in a list */
.row.head { display: none; }
.row { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 8px 12px; padding: 12px 0 14px; }
.row + .row { border-top: 1px solid var(--vp-c-divider); }
.compiler { grid-column: 1 / -1; display: flex; align-items: baseline; gap: 10px; }
.cname { font-size: 16px; font-weight: 600; }
.cver { font-size: 12px; color: var(--vp-c-text-2); }
.cell { display: flex; align-items: center; gap: 8px; min-width: 0; }
.text { display: flex; flex-direction: column; min-width: 0; }
.colname { font-size: 13px; line-height: 1.3; }
.note { font-size: 12px; line-height: 1.3; color: var(--vp-c-text-2); }
.mark {
  display: inline-flex;
  flex: none;
  align-items: center;
  justify-content: center;
  width: 26px;
  height: 26px;
  box-sizing: border-box;
  border-radius: 50%;
  font-size: 14px;
  font-style: normal;
  font-weight: 700;
}
.m-yes { background: var(--vp-c-brand-1); color: var(--seth-on-brand); }
.m-wait { border: 2px dashed var(--seth-pending); color: var(--seth-pending); }
.m-no { background: var(--seth-na-fill); border: 1px solid var(--seth-na-line); }

.legend { display: flex; flex-wrap: wrap; gap: 10px 28px; margin-top: 22px; font-size: 13px; color: var(--vp-c-text-2); }
.legend > span { display: inline-flex; align-items: center; gap: 8px; }
.legend .mark { width: 18px; height: 18px; }

/* the mockup's table: the compilers down, the back ends across */
@container (min-width: 500px) {
  .row, .row.head {
    display: grid;
    grid-template-columns: minmax(96px, 220fr) repeat(4, minmax(0, 200fr));
    gap: 0;
    padding: 0;
  }
  .row.head > * { padding: 14px 8px; }
  .row.head > :first-child { padding-left: 0; }
  .colhead { font-size: 15px; font-weight: 600; text-align: center; }
  .row + .row { border-top: 1px solid var(--vp-c-divider); }
  .compiler { grid-column: auto; flex-direction: column; gap: 2px; padding: 16px 0; }
  .cell { flex-direction: column; justify-content: center; gap: 4px; padding: 12px 8px; text-align: center; }
  .text { align-items: center; }
  .colname { display: none; }
  .mark { width: 30px; height: 30px; font-size: 15px; }
}
</style>
