// Drawable 1-skeleton of the Morse-Smale complex from an OnDemandAccurate2D run.
//
// Topology comes from the discrete gradient: every arc is a V-path from a critical saddle to the
// critical cell it reaches. Geometry comes from the numeric lines where they agree with it:
//   sub-cell saddle -> the line dispatched from the arc's first cell, continued along the line it
//   merged into (HIT_PREASSIGNED) -> sub-cell extremum.
// Where the lines leave the V-path (more than ~1 cell away) or the arc has no line (saddles created
// by constrained CLS, lines stopped at the domain edge), the rest of the arc follows the V-path's
// cell centres. That staircase is smoothed with rounds of (1,2,1)/4 Laplacian smoothing on the
// arc resampled at half-cell spacing, with both critical points fixed. The numeric part stays put
// except within BLEND of a seam (the saddle, a switch between lines, the switch to the V-path,
// the extremum), so the pieces meet without a kink.
// All coordinates are in grid units (vertex spacing 1, origin at vertex 0).
import { EV } from './odacc2d.mjs';

const NEAR = 2;          // a line point is "on" the V-path if a V-path cell is within NEAR doubled units (1 grid cell)
const MIN_SPACING = 0.2; // thin polylines to this spacing (grid units)
export const STEP = 0.5;        // resampling spacing for smoothing (grid units): one V-path step
export const BLEND = 2;         // numeric points within this arc length of a seam are smoothed too

// Sub-cell position of a critical cell: one Newton step of a quadratic fit at its extreme vertex
// (the vertex itself for a minimum, the highest vertex for a saddle or maximum), kept within
// 0.75 cells of the cell centre.
function refine(m, c) {
  const MX = m.MX, cx = c % MX, cy = (c / MX) | 0, d = (cx & 1) + (cy & 1);
  const v = d === 0 ? (cx >> 1) + (cy >> 1) * m.X : m.hv(cx, cy);
  const X = m.X, Y = m.Y, f = m.f, x = v % X, y = (v / X) | 0;
  const F = (i, j) => f[Math.min(X - 1, Math.max(0, i)) + Math.min(Y - 1, Math.max(0, j)) * X];
  const fx = (F(x + 1, y) - F(x - 1, y)) / 2, fy = (F(x, y + 1) - F(x, y - 1)) / 2;
  const fxx = F(x + 1, y) - 2 * F(x, y) + F(x - 1, y), fyy = F(x, y + 1) - 2 * F(x, y) + F(x, y - 1);
  const fxy = (F(x + 1, y + 1) - F(x + 1, y - 1) - F(x - 1, y + 1) + F(x - 1, y - 1)) / 4;
  const det = fxx * fyy - fxy * fxy;
  let px = x, py = y;
  if (Math.abs(det) > 1e-12) { px = x - (fyy * fx - fxy * fy) / det; py = y - (fxx * fy - fxy * fx) / det; }
  const ox = cx * 0.5, oy = cy * 0.5, dx = px - ox, dy = py - oy, r = Math.hypot(dx, dy);
  if (r > 0.75) { px = ox + dx * 0.75 / r; py = oy + dy * 0.75 / r; }
  return [px, py];
}

// Resample a polyline at uniform arc-length spacing; keeps both end points. Returns the points and
// the arc length at each.
export function resample(pts, step) {
  const out = [pts[0]], at = [0];
  let acc = 0, next = step;
  for (let i = 1; i < pts.length; i++) {
    const a = pts[i - 1], b = pts[i], d = Math.hypot(b[0] - a[0], b[1] - a[1]);
    while (d > 0 && next <= acc + d) {
      const u = (next - acc) / d;
      out.push([a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1])]); at.push(next); next += step;
    }
    acc += d;
  }
  if (acc - at[at.length - 1] < 0.5 * step && out.length > 1) { out.pop(); at.pop(); }
  out.push(pts[pts.length - 1]); at.push(acc);
  return { out, at };
}

// rounds of p[i] <- (p[i-1] + 2 p[i] + p[i+1]) / 4 on the points not marked fixed
export function laplacian(pts, fixed, rounds) {
  const n = pts.length;
  let x = Float64Array.from(pts, (p) => p[0]), y = Float64Array.from(pts, (p) => p[1]);
  let nx = new Float64Array(n), ny = new Float64Array(n);
  for (let r = 0; r < rounds; r++) {
    for (let i = 0; i < n; i++) {
      if (fixed[i]) { nx[i] = x[i]; ny[i] = y[i]; continue; }
      nx[i] = 0.25 * (x[i - 1] + 2 * x[i] + x[i + 1]); ny[i] = 0.25 * (y[i - 1] + 2 * y[i] + y[i + 1]);
    }
    [x, nx] = [nx, x]; [y, ny] = [ny, y];
  }
  return pts.map((_, i) => [x[i], y[i]]);
}

// opts.smooth: rounds of Laplacian smoothing on the staircase part of each arc (default 20)
export function buildSkeleton(m, opts = {}) {
  const rounds = opts.smooth ?? 20;
  const MX = m.MX, MY = m.MY, N = m.N, P = m.pair;

  // which line first labeled each cell
  const owner = new Int32Array(N).fill(-1);
  m.lines.forEach((l, i) => { for (const c of l.dline) if (owner[c] < 0) owner[c] = i; });

  // critical points
  const crit = [], critOf = new Map();
  for (let c = 0; c < N; c++) {
    if (P[c] !== c) continue;
    const cx = c % MX, cy = (c / MX) | 0, [x, y] = refine(m, c);
    critOf.set(c, crit.length);
    // nearEdge: within one grid cell of the domain edge, where no numeric lines are traced
    // (the C++ integrator stops at DistToBoundary <= 1) and the gradient keeps edge/corner criticals
    const de = Math.min(cx, cy, MX - 1 - cx, MY - 1 - cy);
    crit.push({ cell: c, index: (cx & 1) + (cy & 1), x, y, boundary: m.bvAt(cx, cy) > 0, nearEdge: de <= 2 });
  }

  const stamp = new Int32Array(N);   // stamp[c] === arcId+1 marks the current arc's V-path cells
  const arcs = [];
  for (const a of m.separatrices()) {
    const id = arcs.length + 1;
    for (const c of a.cells) stamp[c] = id;
    const onPath = (x, y) => {
      const ux = Math.round(2 * x), uy = Math.round(2 * y);
      for (let j = Math.max(0, uy - NEAR); j <= Math.min(MY - 1, uy + NEAR); j++)
        for (let i = Math.max(0, ux - NEAR); i <= Math.min(MX - 1, ux + NEAR); i++) if (stamp[i + j * MX] === id) return true;
      return false;
    };

    const s = crit[critOf.get(a.saddle)], pts = [[s.x, s.y]];
    let numeric = 0;
    // follow the arc's own line, then the lines it merged into, while they stay on the V-path
    let li = m.lines.findIndex((l) => l.saddle === a.saddle && l.seedCell === a.cells[1] && l.asc === a.asc);
    const used = new Set(), seams = []; let left = false;
    while (li >= 0 && !used.has(li) && !left) {
      used.add(li);
      seams.push(pts.length - 1);     // index where this line's points begin (the saddle for the first)
      const L = m.lines[li].pts;
      let from = 0;
      if (pts.length > 1) {           // join a merged-into line at its closest point
        const [qx, qy] = pts[pts.length - 1]; let best = Infinity;
        for (let i = 0; i < L.length; i++) { const d = (L[i][0] - qx) ** 2 + (L[i][1] - qy) ** 2; if (d < best) { best = d; from = i; } }
      }
      for (let i = from; i < L.length; i++) {
        if (!onPath(L[i][0], L[i][1])) { left = true; break; }
        pts.push(L[i]); numeric++;
      }
      const line = m.lines[li];
      if (left || line.code !== EV.HIT_PREASSIGNED) break;
      const e = line.pts[line.pts.length - 1];
      const cell = a.asc ? (Math.floor(e[0]) * 2 + 1) + (Math.floor(e[1]) * 2 + 1) * MX : Math.floor(e[0] + 0.5) * 2 + Math.floor(e[1] + 0.5) * 2 * MX;
      li = owner[cell];
    }

    // finish along the V-path from the cell nearest to where the lines stopped
    const endPt = a.end >= 0 ? crit[critOf.get(a.end)] : null;
    const last = pts[pts.length - 1];
    const tail = [];
    if (endPt && numeric > 0 && Math.hypot(last[0] - endPt.x, last[1] - endPt.y) <= 1.5) {
      // the lines reached the extremum's neighbourhood: nothing to add
    } else {
      let k = 0, best = Infinity;
      for (let i = 0; i < a.cells.length; i++) {
        const c = a.cells[i], d = ((c % MX) * 0.5 - last[0]) ** 2 + (((c / MX) | 0) * 0.5 - last[1]) ** 2;
        if (d < best) { best = d; k = i; }
      }
      for (let i = k + 1; i < a.cells.length - 1; i++) { const c = a.cells[i]; tail.push([(c % MX) * 0.5, ((c / MX) | 0) * 0.5]); }
    }
    const vpath = tail.length;
    if (endPt) tail.push([endPt.x, endPt.y]);
    else if (a.cells.length > 1) { const c = a.cells[a.cells.length - 1]; tail.push([(c % MX) * 0.5, ((c / MX) | 0) * 0.5]); }

    // smooth the staircase part (and the last BLEND of the numeric part), then thin
    let src = [...pts, ...tail];
    if (rounds > 0 && src.length > 2) {
      // arc length of every seam: saddle, each switch to a merged-into line, numeric -> V-path, extremum
      const len = [0];
      for (let i = 1; i < src.length; i++) len.push(len[i - 1] + Math.hypot(src[i][0] - src[i - 1][0], src[i][1] - src[i - 1][1]));
      const seamAt = [0, ...seams.map((i) => len[Math.max(0, i)]), len[pts.length - 1], len[len.length - 1]];
      const join = len[pts.length - 1];
      const { out, at } = resample(src, STEP);
      // numeric points away from every seam keep their place; staircase points and seam
      // neighbourhoods are smoothed; the two critical points are fixed
      const fixed = at.map((s, i) => i === 0 || i === at.length - 1
        || (numeric > 0 && s < join && seamAt.every((z) => Math.abs(s - z) > BLEND)));
      src = laplacian(out, fixed, rounds);
    }
    const all = [];
    for (const p of src) {
      const q = all[all.length - 1];
      if (!q || Math.hypot(p[0] - q[0], p[1] - q[1]) >= MIN_SPACING) all.push(p);
    }
    const endLast = src[src.length - 1], q = all[all.length - 1];
    if (q !== endLast) { if (all.length > 1) all[all.length - 1] = endLast; else all.push(endLast); }   // keep the exact end point
    const flat = new Float64Array(2 * all.length);
    all.forEach((p, i) => { flat[2 * i] = p[0]; flat[2 * i + 1] = p[1]; });
    arcs.push({
      asc: a.asc, saddle: critOf.get(a.saddle), end: a.end >= 0 ? critOf.get(a.end) : -1, pts: flat,
      source: vpath === 0 ? 'numeric' : numeric > 0 ? 'mixed' : 'vpath',
    });
  }
  return { crit, arcs };
}
