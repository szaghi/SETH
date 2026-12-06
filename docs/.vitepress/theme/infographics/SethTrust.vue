<script setup lang="ts">
// I4 · How far to trust it: the verification ladder (issue #10, 0.2). The rungs, the test count and the compilers come
// from facts.json, checked against the repository by scripts/check_docs.py. A list from the foot up (each rung rests
// on the one below), drawn bottom-up. Colours from the theme tokens only (custom.css: --seth-rung-*).
import { facts, listing } from './util'

defineProps<{ tag?: string }>()

const rungs = facts.ladder.map((r, i) => ({
  ...r,
  style: { '--fill': `var(--seth-rung-${i + 1})`, '--ink': `var(--seth-rung-ink-${i + 1})`, '--indent': `${i * 10}px` },
}))
const tested = facts.compilers.filter((c) => c.tested)
</script>

<template>
  <figure class="seth-infographic seth-trust">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">How far to trust it</span>
      <span class="seth-ig-sub">every claim is a program; each rung rests on the one below</span>
    </figcaption>

    <div class="body">
      <ol class="ladder" aria-label="The verification ladder, from its foot">
        <li v-for="r in rungs" :key="r.ids" class="rung" :style="r.style">
          <span class="tagbox">
            <span class="ids seth-ig-mono">{{ r.ids }}</span>
            <span class="rname">{{ r.name }}</span>
          </span>
          <span class="what">{{ r.what }}</span>
        </li>
      </ol>

      <div class="matrix">
        <div class="count">
          <span class="num">{{ facts.tests }}</span>
          <span class="cap">test programs, every one exits non-zero on a broken claim</span>
        </div>
        <ul class="times">
          <li><b>× {{ tested.length }} compilers</b> {{ listing(tested.map((c) => c.name)) }}</li>
          <li><b>× 2 builds</b> debug (all checks, FP traps) and optimised</li>
          <li><b>× 2 kinds</b> double and single precision</li>
          <li><b>+ the GPU</b> OpenACC and OpenMP offload</li>
        </ul>
        <div class="golden">Golden values are never overwritten: a deliberate change gets a new version, the old one
          stays as its first lines.</div>
      </div>
    </div>
  </figure>
</template>

<style scoped>
.body { display: flex; flex-direction: column; gap: 28px; }
.ladder { display: flex; flex-direction: column-reverse; gap: 8px; margin: 0; padding: 0; list-style: none; }
.rung { display: flex; flex-direction: column; margin: 0; }
.tagbox {
  display: flex;
  flex-wrap: wrap;
  align-items: baseline;
  column-gap: 10px;
  padding: 8px 14px;
  border-radius: 8px 8px 0 0;
  background: var(--fill);
  color: var(--ink);
}
.ids { font-size: 13px; font-weight: 500; }
.rname { font-size: 15px; font-weight: 600; }
.what {
  padding: 10px 14px;
  border: 1.5px solid var(--vp-c-border);
  border-top: none;
  border-radius: 0 0 8px 8px;
  background: var(--vp-c-bg-elv);
  font-size: 14px;
  line-height: 1.45;
}

.matrix { display: flex; flex-direction: column; gap: 18px; justify-content: center; }
.count { display: flex; flex-direction: column; gap: 2px; }
.num { font-family: var(--seth-font-display); font-weight: var(--sumi-font-display-weight); font-size: 56px; line-height: 1; color: var(--vp-c-brand-2); }
.cap { font-size: 14px; color: var(--vp-c-text-2); }
.times { display: flex; flex-direction: column; gap: 6px; margin: 0; padding: 0; list-style: none; font-size: 14px; line-height: 1.5; }
.times li { margin: 0; }
.golden { padding-top: 12px; border-top: 1px solid var(--vp-c-divider); font-size: 13px; line-height: 1.5; color: var(--vp-c-text-2); }

/* the rung's tag beside its text, each rung set in a little more than the one below */
@container (min-width: 520px) {
  .rung { flex-direction: row; align-items: stretch; margin-left: var(--indent); }
  .tagbox { flex: 0 0 150px; flex-direction: column; justify-content: center; padding: 10px 14px; border-radius: 8px 0 0 8px; }
  .what { flex: 1; display: flex; align-items: center; border-top: 1.5px solid var(--vp-c-border); border-left: none; border-radius: 0 8px 8px 0; }
}
/* the mockup's two columns: the ladder, the test matrix */
@container (min-width: 900px) {
  .body { flex-direction: row; gap: 40px; }
  .ladder { flex: 0 1 700px; }
  .matrix { flex: 1 1 0; }
}
</style>
