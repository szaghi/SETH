<script setup lang="ts">
// I3 · Where SETH sits in a solver: space, not time, not physics (issue #10, 0.2). A pipeline of the solver's stages,
// each marked as the caller's, SETH's or SELAH's (the time integrator); real text, decorative arrows. Colours from
// the theme tokens only (custom.css).
defineProps<{ tag?: string }>()
</script>

<template>
  <figure class="seth-infographic seth-solver">
    <figcaption class="seth-ig-head">
      <span v-if="tag" class="seth-ig-tag">{{ tag }}</span>
      <span class="seth-ig-title">Where SETH sits in a solver</span>
      <span class="seth-ig-sub">space, not time, not physics</span>
    </figcaption>

    <div class="legend">
      <span><i class="sw sw-caller" aria-hidden="true" />the caller's</span>
      <span><i class="sw sw-seth" aria-hidden="true" />SETH</span>
      <span><i class="sw sw-time" aria-hidden="true" />SELAH (time)</span>
    </div>

    <div class="pipe">
      <div class="step caller s-fields">
        <span class="seth-ig-sr">The caller's: </span>
        <span class="t">Fields</span>
        <span class="seth-ig-mono m">q(:, i, j, k)</span>
        <span class="d">the grid, the blocks, AMR</span>
      </div>
      <svg class="seth-ig-arrow a a1" width="30" height="20" viewBox="0 0 30 20" aria-hidden="true" focusable="false"><path d="M2 10h22M18 4l6 6-6 6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>
      <div class="step caller s-project">
        <span class="seth-ig-sr">The caller's: </span>
        <span class="t">Project</span>
        <span class="d">the stencil into the face's characteristic basis (or primitive variables)</span>
      </div>
      <svg class="seth-ig-arrow a a2" width="30" height="20" viewBox="0 0 30 20" aria-hidden="true" focusable="false"><path d="M2 10h22M18 4l6 6-6 6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>
      <div class="step seth s-kernel">
        <span class="seth-ig-sr">SETH's: </span>
        <span class="t">SETH kernel</span>
        <span class="d">one call per face and field</span>
        <span class="seth-ig-mono m">rp, rm, wrp, wrm</span>
      </div>
      <svg class="seth-ig-arrow a a3" width="30" height="20" viewBox="0 0 30 20" aria-hidden="true" focusable="false"><path d="M2 10h22M18 4l6 6-6 6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>
      <div class="step caller s-flux">
        <span class="seth-ig-sr">The caller's: </span>
        <span class="t">Flux</span>
        <span class="d">back to the physical basis, the Riemann solver</span>
      </div>
      <svg class="seth-ig-arrow a a4" width="30" height="20" viewBox="0 0 30 20" aria-hidden="true" focusable="false"><path d="M2 10h22M18 4l6 6-6 6" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" /></svg>
      <div class="step time s-time">
        <span class="seth-ig-sr">SELAH's: </span>
        <span class="t">Time step</span>
        <span class="d">SSP Runge–Kutta, from SELAH</span>
      </div>
      <div class="also">
        <span class="seth-ig-label">also from SETH, for a hybrid</span>
        <span>a sensor decides the face · a KEEP-PE central flux where it is smooth · the MP bound and the positivity
          limiter on the states</span>
      </div>
    </div>

    <div class="notes">
      <div><b>Not SETH's:</b> the grid, the characteristic projection, the Riemann solver, the time integration. SETH
        needs none of them, so it fits any of them.</div>
      <div><b>A real client:</b> ADAM's FLUME, PRISM and RIPPLE call SETH this way, with every regression case bitwise
        the same as ADAM's former WENO.</div>
    </div>
  </figure>
</template>

<style scoped>
.legend { display: flex; flex-wrap: wrap; gap: 8px 16px; margin-bottom: 22px; font-size: 13px; color: var(--vp-c-text-2); }
.legend > span { display: inline-flex; align-items: center; gap: 6px; }
.sw { display: inline-block; width: 16px; height: 16px; box-sizing: border-box; border-radius: 4px; }
.sw-caller { border: 1.5px dashed var(--vp-c-border); }
.sw-seth { border: 2px solid var(--vp-c-brand-1); background: var(--vp-c-brand-soft); }
.sw-time { border: 2px solid var(--seth-time); }

/* phones and the doc column: a column, the arrows pointing down */
.pipe { display: flex; flex-direction: column; align-items: stretch; gap: 8px; }
.step {
  display: flex;
  flex-direction: column;
  justify-content: center;
  gap: 4px;
  box-sizing: border-box;
  min-width: 0;
  padding: 12px 14px;
  border-radius: 12px;
}
.t { font-size: 16px; font-weight: 600; }
.d { font-size: 12px; line-height: 1.45; color: var(--vp-c-text-2); }
.m { font-size: 13px; color: var(--vp-c-text-2); }
.caller { border: 1.5px dashed var(--vp-c-border); }
.seth { border: 2.5px solid var(--vp-c-brand-1); background: var(--vp-c-brand-soft); padding: 14px 16px; gap: 6px; }
.seth .t { font-size: 18px; font-weight: 700; color: var(--vp-c-brand-2); }
.seth .d { font-size: 13px; color: var(--vp-c-text-1); }
.seth .m { color: var(--vp-c-brand-2); }
.time { border: 2px solid var(--seth-time); }
.time .t { color: var(--seth-time); }
.a { align-self: center; transform: rotate(90deg); }
.s-fields { order: 1; } .a1 { order: 2; } .s-project { order: 3; } .a2 { order: 4; } .s-kernel { order: 5; }
.also { order: 6; } .a3 { order: 7; } .s-flux { order: 8; } .a4 { order: 9; } .s-time { order: 10; }
.also {
  display: flex;
  flex-direction: column;
  gap: 4px;
  margin: 2px 0 0 18px;
  padding: 12px 16px;
  border: 1.5px solid var(--vp-c-brand-1);
  border-radius: 10px;
  background: var(--vp-c-bg-elv);
  font-size: 14px;
  line-height: 1.5;
}
.also .seth-ig-label { color: var(--vp-c-brand-2); }

.notes {
  display: flex;
  flex-direction: column;
  gap: 12px;
  margin-top: 24px;
  padding-top: 18px;
  border-top: 1px solid var(--vp-c-divider);
  font-size: 14px;
  line-height: 1.5;
}

/* the mockup's row: five stages and four arrows, the hybrid's pieces under the kernel and the flux */
@container (min-width: 820px) {
  .pipe {
    display: grid;
    grid-template-columns: minmax(0, 160fr) 30px minmax(0, 180fr) 30px minmax(0, 200fr) 30px minmax(0, 160fr) 30px minmax(0, 150fr);
    grid-template-rows: auto auto;
    align-items: center;
    gap: 20px 10px;
  }
  .step { min-height: 120px; }
  .s-kernel { min-height: 150px; }
  .a { transform: none; }
  .s-fields, .a1, .s-project, .a2, .s-kernel, .a3, .s-flux, .a4, .s-time { grid-row: 1; }
  .also { grid-row: 2; grid-column: 5 / 8; margin: 0; }
  .notes { flex-direction: row; gap: 40px; margin-top: 30px; }
  .notes > div { flex: 1; }
}
</style>
