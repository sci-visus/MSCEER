// Invariants and frame-to-frame stability of src/skeleton.mjs on the animated blobs field.
// usage: node test/skeleton_check.mjs [w h cell margin seconds]   (exit code 1 if an invariant fails)
import { sampleField } from '../src/fields/blobs.mjs';
import { OnDemandAccurate2D } from '../src/odacc2d.mjs';
import { buildSkeleton } from '../src/skeleton.mjs';

const [W, H, CELL, MARGIN, SECS] = [1440, 800, 14, 8, 20].map((d, i) => +(process.argv[2 + i] ?? d));
const P = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const pct = (a, q) => { const s = [...a].sort((x, y) => x - y); return s.length ? s[Math.min(s.length - 1, Math.floor(q * s.length))] : NaN; };
const f1 = (x) => x.toFixed(1);
const resample = (flat, h = 0.25) => { const o = [[flat[0], flat[1]]];
  for (let i = 2; i < flat.length; i += 2) { const ax = flat[i - 2], ay = flat[i - 1], bx = flat[i], by = flat[i + 1], n = Math.ceil(Math.hypot(bx - ax, by - ay) / h);
    for (let k = 1; k <= n; k++) o.push([ax + (bx - ax) * k / n, ay + (by - ay) * k / n]); }
  return o; };
const hausdorff = (A, B) => { const d = (P, Q) => { let mx = 0; for (const p of P) { let mn = Infinity; for (const q of Q) { const t = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2; if (t < mn) mn = t; } if (mn > mx) mx = mn; } return Math.sqrt(mx); }; return Math.max(d(A, B), d(B, A)); };

let fails = 0, frames = 0, arcsN = 0; const src = { numeric: 0, mixed: 0, vpath: 0 }, jumps = [], times = [], devs = [];
const fail = (msg) => { if (fails++ < 10) console.log('FAIL', msg); };
let prev = null;
for (let k = 0; k < SECS * 25; k++) {
  const t = 20000 + 40 * k, { X, Y, f } = sampleField(W, H, CELL, t, null, MARGIN);
  const m = new OnDemandAccurate2D(X, Y, f, P).run();
  const a0 = performance.now(); const sk = buildSkeleton(m); times.push(performance.now() - a0);
  frames++;
  const cnt = [0, 0, 0]; for (const c of sk.crit) cnt[c.index]++;
  if (cnt[0] - cnt[1] + cnt[2] !== 1) fail(`t=${t}: #min-#saddle+#max = ${cnt[0] - cnt[1] + cnt[2]}`);
  const inCanvas = (x, y) => x >= MARGIN && y >= MARGIN && x <= X - 1 - MARGIN && y <= Y - 1 - MARGIN;
  const cur = [];
  for (const a of sk.arcs) {
    const s = sk.crit[a.saddle], n = a.pts.length;
    if (a.pts[0] !== s.x || a.pts[1] !== s.y) fail(`t=${t}: arc does not start at its saddle`);
    if (a.end < 0) fail(`t=${t}: arc without an end`);
    else { const e = sk.crit[a.end]; if (a.pts[n - 2] !== e.x || a.pts[n - 1] !== e.y) fail(`t=${t}: arc does not end at its extremum`);
      if (e.index !== (a.asc ? 2 : 0)) fail(`t=${t}: ${a.asc ? 'ascending' : 'descending'} arc ends at index ${e.index}`); }
    if (!inCanvas(s.x, s.y)) continue;
    arcsN++; src[a.source]++;
    for (let i = 2; i < n; i += 2) devs.push(Math.hypot(a.pts[i] - a.pts[i - 2], a.pts[i + 1] - a.pts[i - 1]));
    const pts = resample(a.pts).filter(([x, y]) => inCanvas(x, y));   // only what is visible
    if (pts.length < 2) continue;
    cur.push({ asc: a.asc, s: [s.x, s.y], e: a.end >= 0 ? [sk.crit[a.end].x, sk.crit[a.end].y] : null, d: [a.pts[2] - s.x, a.pts[3] - s.y], pts });
  }
  if (prev) for (const a of cur) {
    const cands = prev.filter((b) => b.asc === a.asc && Math.hypot(b.s[0] - a.s[0], b.s[1] - a.s[1]) <= 1.5 && b.d[0] * a.d[0] + b.d[1] * a.d[1] > 0
      && a.e && b.e && Math.hypot(a.e[0] - b.e[0], a.e[1] - b.e[1]) <= 3);
    if (!cands.length) continue;
    jumps.push(Math.min(...cands.map((b) => hausdorff(a.pts, b.pts))) * CELL);
  }
  prev = cur;
}
console.log(`${W}x${H} @${CELL}px margin ${MARGIN}, ${frames} frames: ${arcsN} arcs from saddles in the canvas`);
console.log(`  geometry: numeric ${(100 * src.numeric / arcsN).toFixed(1)}%, numeric then V-path ${(100 * src.mixed / arcsN).toFixed(1)}%, V-path only ${(100 * src.vpath / arcsN).toFixed(1)}%`);
console.log(`  longest polyline segment ${f1(devs.reduce((a, b) => Math.max(a, b), 0))} cells`);
console.log(`  per-frame jump of matched arcs, visible part (px): median ${f1(pct(jumps, .5))} p90 ${f1(pct(jumps, .9))} p95 ${f1(pct(jumps, .95))} p99 ${f1(pct(jumps, .99))}`);
console.log(`  buildSkeleton: median ${pct(times, .5).toFixed(2)} ms, p95 ${pct(times, .95).toFixed(2)} ms`);
console.log(fails ? `${fails} invariant failures` : 'all invariants hold (Euler characteristic 1, arcs start/end exactly at their critical points, ascending->max, descending->min)');
process.exitCode = fails ? 1 : 0;
