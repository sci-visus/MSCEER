// Per-frame time of src/odacc2d.mjs vs the reference port on the animated blobs field.
// usage: node bench/bench.mjs
import { sampleField } from '../src/fields/blobs.mjs';
import { OnDemandAccurate2D as Ref } from '../test/reference/odacc2d_reference.mjs';
import { OnDemandAccurate2D as Fast } from '../src/odacc2d.mjs';
const P = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const q = (a, p) => { const s = [...a].sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.floor(p * s.length))].toFixed(2); };
for (const [W, H, CELL, M] of [[1440, 800, 14, 8], [1440, 800, 8, 14], [653, 653, 14, 8]]) {
  for (const [name, Impl] of [['reference', Ref], ['typed', Fast]]) {
    const T = { sample: [], cls: [], acc: [], arcs: [], total: [] };
    for (let k = -50; k < 250; k++) {                 // 50 warm-up frames, then 10 s at 25 fps
      const t = 20000 + 40 * k, a = performance.now();
      const { X, Y, f } = sampleField(W, H, CELL, t, null, M);
      const b = performance.now();
      const m = new Impl(X, Y, f, P).run();
      const c = performance.now(); m.separatrices(); const d = performance.now();
      if (k < 0) continue;
      T.sample.push(b - a); T.cls.push(m.timing.cls); T.acc.push(m.timing.accurate); T.arcs.push(d - c); T.total.push(d - b);
    }
    const { X, Y } = sampleField(W, H, CELL, 0, null, M);
    console.log(`${W}x${H} @${CELL}px margin ${M} (${X}x${Y}) ${name.padEnd(9)} | CLS ${q(T.cls, .5)} | accurate ${q(T.acc, .5)} | arcs ${q(T.arcs, .5)} | total median ${q(T.total, .5)} p95 ${q(T.total, .95)} ms | (field sampling ${q(T.sample, .5)} ms)`);
  }
}
