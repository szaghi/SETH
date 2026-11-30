<script setup lang="ts">
// I1 · One face, one kernel: what a call does (issue #10, 0.2). The stencil of seth_weno5_js (kernels.json), the
// kernel's four stages, its outputs and the loop that calls it. Real text; the stencil strip is one image for a
// screen reader. Colours from the theme tokens only (custom.css).
import { kernels, signed } from './util'

defineProps<{ tag?: string }>()

const k = kernels.find((x) => x.name === 'weno5_js')!
const cells = Array.from({ length: k.hi - k.lo + 1 }, (_, i) => k.lo + i)
const n = cells.length
// the face i+1/2 lies between cells 0 and 1; vp reads lo..hi-1, vm reads lo+1..hi
const facePos = `${((1 - k.lo) / n) * 100}%`
const barWidth = `${((n - 1) / n) * 100}%`
const barShift = `${(1 / n) * 100}%`
const callLine = `   call seth_${k.name}(${k.args.join(', ')})`
const stripLabel = `Cells ${signed(k.lo)} to ${k.hi} by offset from the face i+½, which lies between cells 0 and 1; ` +
  `vp spans cells ${signed(k.lo)} to ${k.hi - 1}, vm cells ${signed(k.lo + 1)} to ${k.hi}.`
</script>

<template>
  <figure class="seth-infographic seth-face">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">One face, one kernel</span>
      <span class="seth-ig-sub">what a call does</span>
    </figcaption>

    <div class="flow">
      <div class="stencil">
        <span class="seth-ig-label">Cells by offset from the face</span>
        <div class="strip" role="img" :aria-label="stripLabel" :style="{ gridTemplateColumns: `repeat(${n}, minmax(0, 1fr))` }">
          <span v-for="c in cells" :key="c" class="cell seth-ig-mono">{{ signed(c) }}</span>
          <span class="face" :style="{ left: facePos }" />
        </div>
        <div class="face-row" aria-hidden="true"><span class="face-name seth-ig-mono" :style="{ marginLeft: facePos }">face i+½</span></div>
        <div class="bars">
          <span class="bar bar-p" :style="{ width: barWidth }" />
          <span class="bar-text"><b class="seth-ig-mono">vp</b> cells {{ signed(k.lo) }}…{{ k.hi - 1 }}, left bias → left state</span>
          <span class="bar bar-m" :style="{ width: barWidth, marginLeft: barShift }" />
          <span class="bar-text"><b class="seth-ig-mono">vm</b> cells {{ signed(k.lo + 1) }}…{{ k.hi }}, right bias → right state</span>
        </div>
      </div>

      <svg class="seth-ig-arrow arrow" width="44" height="24" viewBox="0 0 44 24" aria-hidden="true" focusable="false"><path d="M2 12h36M30 4l8 8-8 8" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>

      <div class="kernel">
        <div class="inputs seth-ig-mono">
          <span>eps</span>
          <span>rmu</span>
        </div>
        <div class="box">
          <span class="name seth-ig-mono">seth_{{ k.name }}</span>
          <ol class="stages">
            <li>1 · candidate polynomials</li>
            <li>2 · smoothness indicators</li>
            <li>3 · nonlinear weights</li>
            <li>4 · convolution</li>
          </ol>
        </div>
      </div>

      <svg class="seth-ig-arrow arrow" width="44" height="24" viewBox="0 0 44 24" aria-hidden="true" focusable="false"><path d="M2 12h36M30 4l8 8-8 8" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>

      <dl class="outputs">
        <div><dt class="seth-ig-mono">rp</dt><dd>left state at the face</dd></div>
        <div><dt class="seth-ig-mono">rm</dt><dd>right state at the face</dd></div>
        <div><dt class="seth-ig-mono">wrp, wrm <small>(_wr)</small></dt><dd>weights ratio: 1 smooth … 0 at a jump</dd></div>
      </dl>
    </div>

    <div class="foot">
      <pre class="code seth-ig-mono"><span class="c-narrow">! your loop, CPU or GPU
</span>do i = 1, n<span class="c-wide">            ! your loop, CPU or GPU</span>
{{ callLine }}
end do</pre>
      <div class="pills">
        <span class="pill">pure</span>
        <span class="pill seth-ig-mono">!$acc routine seq</span>
        <span class="pill seth-ig-mono">!$omp declare target</span>
        <span class="pill-note">Coefficients are compile-time constants: nothing to set up, nothing to copy to the device.</span>
      </div>
    </div>
  </figure>
</template>

<style scoped>
.flow {
  display: flex;
  flex-direction: column;
  align-items: stretch;
  gap: 18px;
}
.stencil { display: flex; flex-direction: column; gap: 12px; min-width: 0; }
.strip {
  position: relative;
  display: grid;
  max-width: 384px;
  margin-top: 10px;
}
.cell {
  display: flex;
  align-items: center;
  justify-content: center;
  height: 56px;
  border: 1.5px solid var(--vp-c-border);
  background: var(--vp-c-bg-elv);
  font-size: 16px;
  color: var(--vp-c-text-1);
}
.cell + .cell { border-left: none; }
.face {
  position: absolute;
  top: -14px;
  width: 4px;
  height: 84px;
  margin-left: -2px;
  border-radius: 2px;
  background: var(--vp-c-brand-1);
}
.face-row { max-width: 384px; margin-top: 4px; }
.face-name {
  display: inline-block;
  transform: translateX(-50%);
  white-space: nowrap;
  font-size: 14px;
  font-weight: 500;
  color: var(--vp-c-brand-1);
}
.bars { display: flex; flex-direction: column; gap: 8px; max-width: 384px; }
.bar { display: block; height: 10px; border-radius: 5px; }
.bar-p { background: var(--vp-c-brand-1); }
.bar-m { background: var(--seth-muted); }
.bar-text { font-size: 14px; line-height: 1.45; }
.bar-text b { font-weight: 500; }

.arrow { align-self: center; transform: rotate(90deg); }

.kernel { display: flex; flex-direction: column; gap: 10px; min-width: 0; }
.inputs { display: flex; gap: 8px; font-size: 13px; color: var(--vp-c-text-2); }
.inputs span { padding: 4px 10px; border: 1px dashed var(--vp-c-border); border-radius: 6px; }
.box {
  display: flex;
  flex-direction: column;
  gap: 12px;
  padding: 18px 18px 20px;
  border: 2px solid var(--vp-c-brand-1);
  border-radius: 12px;
  background: var(--vp-c-bg-elv);
}
.name { font-size: 18px; font-weight: 500; color: var(--vp-c-brand-2); }
.stages { display: flex; flex-direction: column; gap: 6px; margin: 0; padding: 0; list-style: none; font-size: 14px; }
.stages li { margin: 0; padding: 6px 10px; border-radius: 6px; background: var(--vp-c-bg-alt); }

.outputs { display: flex; flex-direction: column; gap: 14px; margin: 0; min-width: 0; }
.outputs div { display: flex; flex-direction: column; gap: 2px; }
.outputs dt { font-size: 18px; font-weight: 500; }
.outputs dt small { font-size: 13px; color: var(--vp-c-text-2); }
.outputs dd { margin: 0; font-size: 14px; color: var(--vp-c-text-2); }

.foot { display: flex; flex-direction: column; gap: 16px; margin-top: 24px; }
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
.c-wide { display: none; }
.pills { display: flex; flex-wrap: wrap; gap: 10px; align-content: center; align-items: center; }
.pill {
  padding: 6px 12px;
  border-radius: 999px;
  background: var(--vp-c-brand-soft);
  color: var(--vp-c-brand-2);
  font-size: 13px;
  font-weight: 600;
}
.pill-note { font-size: 14px; line-height: 1.5; color: var(--vp-c-text-2); }

/* a column: the stencil, then the kernel and its outputs side by side */
@container (min-width: 480px) {
  .flow { display: grid; grid-template-columns: minmax(0, 1fr) auto minmax(0, 1fr); align-items: center; gap: 18px 16px; }
  .stencil { grid-column: 1 / -1; }
  .flow > .arrow:first-of-type { grid-column: 1 / -1; }
  .arrow { transform: none; }
  .flow > .arrow:first-of-type { transform: rotate(90deg); }
}
/* the mockup's row: stencil -> kernel -> outputs, the loop beside the pills */
@container (min-width: 900px) {
  .flow { display: flex; flex-direction: row; align-items: center; gap: 24px; }
  .stencil { flex: 0 1 400px; }
  .kernel { flex: 0 1 300px; }
  .outputs { flex: 1 1 0; }
  .flow > .arrow:first-of-type { transform: none; }
  .foot { flex-direction: row; align-items: stretch; gap: 24px; margin-top: 28px; }
  .code { flex: 0 0 470px; font-size: 14px; }
  .c-wide { display: inline; }
  .c-narrow { display: none; }
  .pills { flex: 1; }
  .pill { padding: 8px 14px; font-size: 14px; }
}
</style>
