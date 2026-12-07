// How well do the numeric lines embed the separatrices, and how much do drawn arcs jump per frame?
// usage: [MARGIN=cells] node bench/measure.mjs [w h cell seconds interior|boundary [interior|boundary end filter]]
import { sampleField } from '../src/fields/blobs.mjs';
import { OnDemandAccurate2D, EV } from '../src/odacc2d.mjs';

const W = +(process.argv[2] || 1440), H = +(process.argv[3] || 800), CELL = +(process.argv[4] || 14), SECS = +(process.argv[5] || 20);
const MARGIN = +(process.env.MARGIN || 0);
const END_FILTER = process.argv[7] || '';
const ONLY_BOUNDARY = process.argv[6] === 'boundary';
const P = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };

const centroid = (m, c) => [(c % m.MX) * 0.5, ((c / m.MX) | 0) * 0.5];
function chaikin(pts, it = 3) {
  for (let k = 0; k < it; k++) { if (pts.length < 3) return pts; const o = [pts[0]];
    for (let i = 0; i < pts.length - 1; i++) { const [a, b] = [pts[i], pts[i + 1]];
      o.push([.75 * a[0] + .25 * b[0], .75 * a[1] + .25 * b[1]], [.25 * a[0] + .75 * b[0], .25 * a[1] + .75 * b[1]]); }
    o.push(pts[pts.length - 1]); pts = o; }
  return pts;
}
function resample(pts, h = 0.25) { const o = [pts[0]];
  for (let i = 1; i < pts.length; i++) { const [a, b] = [pts[i - 1], pts[i]], L = Math.hypot(b[0] - a[0], b[1] - a[1]), n = Math.ceil(L / h);
    for (let k = 1; k <= n; k++) o.push([a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n]); }
  return o; }
function hausdorff(A, B) { const d = (P, Q) => { let mx = 0; for (const p of P) { let mn = Infinity; for (const q of Q) { const t = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2; if (t < mn) mn = t; } if (mn > mx) mx = mn; } return Math.sqrt(mx); };
  return Math.max(d(A, B), d(B, A)); }
const pct = (a, q) => { if (!a.length) return NaN; const s = [...a].sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.floor(q * s.length))]; };

// Numeric embedding of an arc: start at the saddle, follow the line seeded from the arc's first cell;
// when a line stopped on a cell another line labeled, continue along that line from its closest point.
function numericChain(m, arc, owner) {
  const first = arc.cells[1];
  let line = m.lines.find((l) => l.saddle === arc.saddle && l.seedCell === first && l.asc === arc.asc);
  if (!line) return null;
  const out = [centroid(m, arc.saddle)]; const used = new Set();
  for (let hop = 0; hop < 50 && line && !used.has(line); hop++) {
    used.add(line);
    let from = 0;
    if (out.length > 1) { const last = out[out.length - 1]; let best = Infinity;
      line.pts.forEach((p, i) => { const d = (p[0] - last[0]) ** 2 + (p[1] - last[1]) ** 2; if (d < best) { best = d; from = i; } }); }
    for (let i = from; i < line.pts.length; i++) out.push(line.pts[i]);
    if (line.code !== EV.HIT_PREASSIGNED) break;
    const e = line.pts[line.pts.length - 1];
    const cell = arc.asc ? (Math.floor(e[0]) * 2 + 1) + (Math.floor(e[1]) * 2 + 1) * m.MX : Math.floor(e[0] + .5) * 2 + Math.floor(e[1] + .5) * 2 * m.MX;
    line = owner.get(cell);
  }
  if (arc.end >= 0) out.push(centroid(m, arc.end));
  out.hops = used.size;
  return out;
}

// sub-cell position of a critical cell: Newton step of a quadratic fit at the cell's extreme vertex
function refine(m, c, asc) {
  const vc = asc === null ? m.highestVertex(c) : (m.dim(c) === 2 ? m.highestVertex(c) : m.dim(c) === 0 ? c : m.highestVertex(c));
  const v = m.vnum(vc), x = v % m.X, y = (v / m.X) | 0, F = (i, j) => m.f[Math.min(m.X - 1, Math.max(0, i)) + Math.min(m.Y - 1, Math.max(0, j)) * m.X];
  const fx = (F(x + 1, y) - F(x - 1, y)) / 2, fy = (F(x, y + 1) - F(x, y - 1)) / 2;
  const fxx = F(x + 1, y) - 2 * F(x, y) + F(x - 1, y), fyy = F(x, y + 1) - 2 * F(x, y) + F(x, y - 1);
  const fxy = (F(x + 1, y + 1) - F(x + 1, y - 1) - F(x - 1, y + 1) + F(x - 1, y - 1)) / 4;
  const det = fxx * fyy - fxy * fxy; if (Math.abs(det) < 1e-12) return [x, y];
  let dx = -(fyy * fx - fxy * fy) / det, dy = -(-fxy * fx + fxx * fy) / det;
  const n = Math.hypot(dx, dy); if (n > 1) { dx /= n; dy /= n; }
  return [x + dx, y + dy];
}
let prev = null; const jumps = { stair: [], num: [], stairNS: [], body: [], draw: [] }; const diag = { single: { n: 0, big: 0 }, multi: { n: 0, big: 0 }, pos: [], lenOK: [] }; let switchesArt = 0, artSad = 0, artCancel = 0, switches = 0, noLineNewSaddle = 0, noLineOther = 0, tcls = [], tacc = []; const devs = [], share = [], ends = { crit: 0, boundary: 0 }, times = [];
const bad = { n: 0, lowLabel: 0, multi: 0, lineEndsElsewhere: 0, artEnd: 0 }; let consistent = 0, chained = 0, births = 0, arcsTotal = 0;
const FR = Math.round(SECS * 25);
for (let k = 0; k < FR; k++) {
  const t = 20000 + 40 * k;
  const { X, Y, f } = sampleField(W, H, CELL, t, null, MARGIN);
  const inCanvas = (c) => { const x = (c % (2 * X - 1)) / 2 - MARGIN, y = (((c / (2 * X - 1)) | 0) / 2) - MARGIN; return x >= 0 && y >= 0 && x <= Math.ceil(W / CELL) && y <= Math.ceil(H / CELL); };
  const t0 = performance.now();
  const m = new OnDemandAccurate2D(X, Y, f, P).run();
  const arcs = m.separatrices();
  times.push(performance.now() - t0); tcls.push(m.timing.cls); tacc.push(m.timing.accurate);
  { const byS = new Map(); for (const a of arcs) { if (!byS.has(a.saddle)) byS.set(a.saddle, []); byS.get(a.saddle).push(a); }
    for (const [s, as] of byS) { if (m.firstPair[s] === s || (MARGIN && !inCanvas(s))) continue; artSad++;
      const ok = as.some((a) => a.end >= 0 && m.firstPair[a.end] !== a.end && as.filter((b) => b.end === a.end).length === 1);
      if (ok) artCancel++; } }
  const owner = new Map();
  for (const l of m.lines) for (const c of l.dline) if (!owner.has(c)) owner.set(c, l);
  const cur = [];
  for (const a of arcs) {
    if ((m.bv(a.saddle) > 0) !== ONLY_BOUNDARY) continue;
    if (MARGIN && !inCanvas(a.saddle)) continue;
    if (END_FILTER && ((a.end >= 0 && m.bv(a.end) === 0) ? 'interior' : 'boundary') !== END_FILTER) continue;
    arcsTotal++;
    if (a.end >= 0) ends.crit++; else ends.boundary++;
    const key = a.asc ? 2 : 0;   // quads for ascending, vertices for descending
    const own = a.cells.filter((c) => m.dim(c) === key), lab = own.filter((c) => m.labels[c] === (a.asc ? 1 : 2));
    share.push(own.length ? lab.length / own.length : 1);
    const stair = resample(chaikin(a.cells.map((c) => centroid(m, c))));
    const ch = numericChain(m, a, owner);
    let num = null, body = null;
    if (!ch) { if (m.firstPair[a.saddle] !== a.saddle) noLineNewSaddle++; else noLineOther++; }
    if (ch) { chained++; num = resample(ch); { const s0 = ch[0], e0 = ch[ch.length - 1]; const bp = ch.filter((p) => Math.hypot(p[0] - s0[0], p[1] - s0[1]) > 1.5 && Math.hypot(p[0] - e0[0], p[1] - e0[1]) > 1.5); body = bp.length > 1 ? resample(bp) : null; }
      const dv = hausdorff(num, a.cells.map((c) => centroid(m, c))); devs.push(dv); if (dv <= 1.0) consistent++; else if (dv > 2) {
        const lab2 = own.length ? lab.length / own.length : 1; bad.n++; if (lab2 < 0.8) bad.lowLabel++; if (ch.hops > 1) bad.multi++;
        const re = a.end >= 0 ? centroid(m, a.end) : null, ce = ch[ch.length - 2]; if (re && Math.hypot(re[0] - ce[0], re[1] - ce[1]) > 2) bad.lineEndsElsewhere++;
        if (m.dim(a.end) === (a.asc ? 2 : 0) && m.firstPair[a.end] !== a.end) bad.artEnd++; } }
    let draw = null;
    if (ch) { const rs = refine(m, a.saddle, null), re = a.end >= 0 ? refine(m, a.end, a.asc) : null, s0 = ch[0], e0 = ch[ch.length - 1];
      const mid = ch.filter((p) => Math.hypot(p[0] - s0[0], p[1] - s0[1]) > 1.0 && (!re || Math.hypot(p[0] - e0[0], p[1] - e0[1]) > 1.0));
      draw = resample([rs, ...mid, ...(re ? [re] : [])]); }
    const s = centroid(m, a.saddle), dir = centroid(m, a.cells[1]);
    const e = a.end >= 0 ? centroid(m, a.end) : null;
    cur.push({ draw, hops: ch ? ch.hops : 0, art: m.firstPair[a.saddle] !== a.saddle, asc: a.asc, s, e, dir: [dir[0] - s[0], dir[1] - s[1]], stair, num, body });
  }
  if (prev) for (const a of cur) {
    const cands = prev.filter((b) => b.asc === a.asc && Math.hypot(b.s[0] - a.s[0], b.s[1] - a.s[1]) <= 2 && b.dir[0] * a.dir[0] + b.dir[1] * a.dir[1] > 0);
    if (!cands.length) { births++; continue; }
    let best = Infinity, bn = null;
    for (const b of cands) { const h = hausdorff(a.stair, b.stair); if (h < best) { best = h; bn = b; } }
    jumps.stair.push(best * CELL);
    const switched = a.e && bn.e && Math.hypot(a.e[0] - bn.e[0], a.e[1] - bn.e[1]) > 3;
    if (switched) { switches++; if (a.art || bn.art) switchesArt++; continue; }
    jumps.stairNS.push(best * CELL);
    if (a.num && bn.num) jumps.num.push(hausdorff(a.num, bn.num) * CELL);
    if (a.draw && bn.draw) jumps.draw.push(hausdorff(a.draw, bn.draw) * CELL);
    if (a.body && bn.body) { const hb = hausdorff(a.body, bn.body) * CELL; jumps.body.push(hb);
      const hk = (a.hops > 1 || bn.hops > 1) ? 'multi' : 'single'; diag[hk].n++; if (hb > 10) { diag[hk].big++;
        // where along a.body is the worst point?
        let wi = 0, wd = -1; a.body.forEach((p, i) => { let mn = Infinity; for (const q of bn.body) { const d = (p[0]-q[0])**2+(p[1]-q[1])**2; if (d < mn) mn = d; } if (mn > wd) { wd = mn; wi = i; } });
        diag.pos.push(wi / (a.body.length - 1)); diag.lenOK.push(Math.abs(a.body.length - bn.body.length) * 0.25); } }
  }
  prev = cur;
}
const f1 = (x) => x.toFixed(1);
console.log(`margin ${MARGIN}: ${ONLY_BOUNDARY ? 'BOUNDARY' : 'INTERIOR'} saddles, end=${END_FILTER || 'any'}: ${W}x${H} @ ${CELL}px, ${FR} frames (${SECS}s), ${arcsTotal} arcs`);
console.log(`  arcs ending at a critical cell: ${(100 * ends.crit / arcsTotal).toFixed(1)}%, ending at the domain boundary: ${(100 * ends.boundary / arcsTotal).toFixed(1)}%`);
console.log(`  share of arc cells carrying the line label: median ${(100 * pct(share, .5)).toFixed(0)}%, p10 ${(100 * pct(share, .1)).toFixed(0)}%`);
console.log(`  numeric chain built for ${(100 * chained / arcsTotal).toFixed(1)}% of arcs; within 1 cell of its V-path: ${(100 * consistent / chained).toFixed(1)}%; deviation median ${f1(pct(devs, .5))} p95 ${f1(pct(devs, .95))} max ${f1(Math.max(...devs))} cells`);
console.log(`  per-frame jump (px), smoothed staircase: median ${f1(pct(jumps.stair, .5))} p95 ${f1(pct(jumps.stair, .95))} p99 ${f1(pct(jumps.stair, .99))} max ${f1(Math.max(...jumps.stair))}`);
console.log(`  per-frame jump (px), numeric lines:      median ${f1(pct(jumps.num, .5))} p95 ${f1(pct(jumps.num, .95))} p99 ${f1(pct(jumps.num, .99))} max ${f1(Math.max(...jumps.num))}`);
console.log(`  -- excluding destination switches (${switches}, ${(switches / SECS).toFixed(1)}/s; ${switchesArt} involve artifact saddles):`);
console.log(`  artifact saddles (critical only after constrained CLS): ${artSad} (${(artSad / FR).toFixed(2)}/frame); with a unique arc to an artifact extremum (directly cancellable): ${artCancel}`);
console.log(`  per-frame jump (px), smoothed staircase: median ${f1(pct(jumps.stairNS, .5))} p95 ${f1(pct(jumps.stairNS, .95))} p99 ${f1(pct(jumps.stairNS, .99))} max ${f1(Math.max(...jumps.stairNS))}`);
console.log(`  per-frame jump (px), numeric lines:      median ${f1(pct(jumps.num, .5))} p95 ${f1(pct(jumps.num, .95))} p99 ${f1(pct(jumps.num, .99))} max ${f1(Math.max(...jumps.num))}`);
console.log(`  per-frame jump (px), body (>1.5 cells from ends):     median ${f1(pct(jumps.body, .5))} p95 ${f1(pct(jumps.body, .95))} p99 ${f1(pct(jumps.body, .99))} max ${f1(Math.max(...jumps.body))}`);
console.log(`  arcs with no numeric line: from saddles created by constrained CLS ${noLineNewSaddle}, other ${noLineOther}`);
console.log(`  timing split: CLS median ${f1(pct(tcls, .5))} ms, accurate median ${f1(pct(tacc, .5))} ms`);
console.log(`  unmatched arcs (births or saddle jumps > 2 cells): ${births} (${(births / SECS).toFixed(1)}/s)`);
console.log(`  time per frame (pipeline + retrace): median ${f1(pct(times, .5))} ms, p95 ${f1(pct(times, .95))} ms`);

console.log(`  body jumps > 10px: single-line arcs ${diag.single.big}/${diag.single.n}, stitched arcs ${diag.multi.big}/${diag.multi.n}`);
console.log(`  where along the arc the worst point is (0 = saddle end, 1 = extremum end): p10 ${f1(pct(diag.pos, .1))} median ${f1(pct(diag.pos, .5))} p90 ${f1(pct(diag.pos, .9))}`);
console.log(`  arc length change on those frames (cells): median ${f1(pct(diag.lenOK, .5))} p90 ${f1(pct(diag.lenOK, .9))}`);
console.log(`  per-frame jump (px), DRAWN (sub-cell saddle -> lines -> sub-cell extremum): median ${f1(pct(jumps.draw, .5))} p90 ${f1(pct(jumps.draw, .9))} p95 ${f1(pct(jumps.draw, .95))} p99 ${f1(pct(jumps.draw, .99))}`);
console.log('  arcs > 2 cells off their V-path:', JSON.stringify(bad));
