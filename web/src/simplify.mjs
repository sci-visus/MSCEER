// Persistence simplification of the Morse-Smale complex skeleton from src/skeleton.mjs.
//
// Works on the arc graph (critical points joined by separatrices), not on the gradient: the
// classic cancellation of a saddle s with an extremum e joined by exactly one arc. For a maximum
// e (ascending arc a = s -> e), every other saddle s' with an ascending arc b = s' -> e gets a new
// arc s' -> e', where e' is the end of s's other ascending arc c; its geometry is b, then a
// backwards, then c. Then s, e and every arc touching them are removed. Minima are the same with
// descending arcs. Pairs go in order of persistence |f(s) - f(e)| while it is below the threshold.
//
// The extra pairs that constrained CLS leaves next to real critical points have tiny persistence,
// so even a small threshold removes them.
//
//   const out = simplify(m, sk, { persistence: 0.02, smooth: 20 });   // { crit, arcs, cancelled }
// out.crit has every critical point of sk with alive and value added; out.arcs are the surviving
// and newly made arcs, with flat pts like sk.arcs. Neither input is changed.
import { resample, laplacian, STEP, BLEND } from './skeleton.mjs';

const toPts = (flat) => { const o = []; for (let i = 0; i < flat.length; i += 2) o.push([flat[i], flat[i + 1]]); return o; };
const toFlat = (pts) => { const f = new Float64Array(2 * pts.length); pts.forEach((p, i) => { f[2 * i] = p[0]; f[2 * i + 1] = p[1]; }); return f; };

// b + reversed a + c (shared end points once), with the two corners smoothed
function glue(b, a, c, rounds) {
  const B = toPts(b), A = toPts(a).reverse(), C = toPts(c);
  const pts = [...B, ...A.slice(1), ...C.slice(1)];
  if (rounds <= 0) return toFlat(pts);
  const len = [0];
  for (let i = 1; i < pts.length; i++) len.push(len[i - 1] + Math.hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]));
  const corners = [len[B.length - 1], len[B.length + A.length - 2]];
  const { out, at } = resample(pts, STEP);
  const fixed = at.map((s, i) => i === 0 || i === at.length - 1 || corners.every((z) => Math.abs(s - z) > BLEND));
  return toFlat(laplacian(out, fixed, rounds));
}

export function simplify(m, sk, { persistence = 0, smooth = 20 } = {}) {
  const crit = sk.crit.map((c) => ({ ...c, value: m.cellValue(c.cell), alive: true }));
  const arcs = sk.arcs.map((a) => ({ ...a, alive: true }));
  const adj = crit.map(() => []);
  const link = (a) => { adj[a.saddle].push(a); if (a.end >= 0) adj[a.end].push(a); };
  arcs.forEach(link);
  const live = (list) => list.filter((a) => a.alive);
  let cancelled = 0;

  for (;;) {
    let best = null, bestP = persistence;
    for (const a of arcs) {
      if (!a.alive || a.end < 0) continue;
      const p = Math.abs(crit[a.saddle].value - crit[a.end].value);
      if (p >= bestP) continue;
      const sArcs = live(adj[a.saddle]);
      if (sArcs.filter((b) => b.end === a.end).length !== 1) continue;      // joined by exactly one arc
      const others = sArcs.filter((b) => b !== a && b.asc === a.asc);
      if (others.length !== 1 || others[0].end < 0) continue;               // edge saddles with one arc that way
      best = { a, c: others[0] }; bestP = p;
    }
    if (!best) break;
    const { a, c } = best, s = a.saddle, e = a.end;
    const made = [];
    for (const b of live(adj[e])) {
      if (b === a) continue;
      made.push({ asc: a.asc, saddle: b.saddle, end: c.end, pts: glue(b.pts, a.pts, c.pts, smooth), source: 'merged', alive: true });
    }
    for (const b of adj[s]) b.alive = false;
    for (const b of adj[e]) b.alive = false;
    crit[s].alive = crit[e].alive = false;
    for (const n of made) { arcs.push(n); link(n); }
    cancelled++;
    // drop dead arcs from adjacency now and then so the lists stay short
    if (cancelled % 16 === 0) for (let i = 0; i < adj.length; i++) adj[i] = live(adj[i]);
  }
  return { crit, arcs: arcs.filter((a) => a.alive), cancelled };
}
