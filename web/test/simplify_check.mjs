// Invariants and cost of src/simplify.mjs on the orbiting-blobs field, at several thresholds.
// usage: node test/simplify_check.mjs [w h cell margin seconds]   (exit code 1 if an invariant fails)
import { makeOrbitField } from '../src/fields/orbits.mjs';
import { OnDemandAccurate2D } from '../src/odacc2d.mjs';
import { buildSkeleton } from '../src/skeleton.mjs';
import { simplify } from '../src/simplify.mjs';

const [W, H, CELL, MARGIN, SECS] = [1440, 800, 8, 14, 200].map((d, i) => +(process.argv[2 + i] ?? d));
const THRESHOLDS = [0, 0.005, 0.02, 0.05, 0.1];
const pct = (a, q) => { const s = [...a].sort((x, y) => x - y); return s.length ? s[Math.min(s.length - 1, Math.floor(q * s.length))] : NaN; };
let fails = 0;
const fail = (msg) => { if (fails++ < 10) console.log('FAIL', msg); };
const field = makeOrbitField(), stats = THRESHOLDS.map(() => ({ crit: [], extra: [], time: [] }));
for (let t = 0; t <= SECS * 1000; t += 2000) {
  field.setTime(t);
  const F = field.sample(W, H, CELL, null, MARGIN);
  const m = new OnDemandAccurate2D(F.X, F.Y, F.f).run(), sk = buildSkeleton(m);
  THRESHOLDS.forEach((thr, k) => {
    const t0 = performance.now(), out = simplify(m, sk, { persistence: thr }); stats[k].time.push(performance.now() - t0);
    const alive = out.crit.filter((c) => c.alive), cnt = [0, 0, 0];
    for (const c of alive) cnt[c.index]++;
    if (cnt[0] - cnt[1] + cnt[2] !== 1) fail(`t=${t} thr=${thr}: Euler characteristic ${cnt[0] - cnt[1] + cnt[2]}`);
    for (const a of out.arcs) {
      const s = out.crit[a.saddle], n = a.pts.length;
      if (!s.alive || (a.end >= 0 && !out.crit[a.end].alive)) fail(`t=${t} thr=${thr}: arc touches a cancelled critical point`);
      if (a.pts[0] !== s.x || a.pts[1] !== s.y) fail(`t=${t} thr=${thr}: arc does not start at its saddle`);
      if (a.end >= 0) { const e = out.crit[a.end];
        if (a.pts[n - 2] !== e.x || a.pts[n - 1] !== e.y) fail(`t=${t} thr=${thr}: arc does not end at its extremum`);
        if (e.index !== (a.asc ? 2 : 0)) fail(`t=${t} thr=${thr}: arc ends at the wrong index`); }
    }
    const shown = alive.filter((c) => !c.nearEdge);
    stats[k].crit.push(shown.length);
    stats[k].extra.push(shown.filter((c) => m.firstPair[c.cell] !== c.cell).length);
  });
}
THRESHOLDS.forEach((thr, k) => {
  const s = stats[k];
  console.log(`persistence < ${String(thr).padEnd(5)}: on-screen critical points median ${pct(s.crit, .5)} max ${Math.max(...s.crit)}; `
    + `made by constrained CLS median ${pct(s.extra, .5)} max ${Math.max(...s.extra)}; simplify ${pct(s.time, .5).toFixed(2)} ms (p95 ${pct(s.time, .95).toFixed(2)})`);
});
console.log(fails ? `${fails} invariant failures` : 'all invariants hold (Euler characteristic 1, arcs join living critical points, start/end exactly at them, ascending->max)');
process.exitCode = fails ? 1 : 0;
