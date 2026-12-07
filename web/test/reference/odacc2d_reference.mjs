// Reference (readable, slow) JS port of MSCEER's 2D on-demand accurate gradient (tools/ondemandaccurate2d).
// test/same_as_reference.mjs checks src/odacc2d.mjs against it. Pipeline:
//   CLS lower-star gradient -> rule-based dispatch of numeric lines from critical saddles
//   -> digitize lines into restriction labels -> constrained CLS on touched lower stars
//   -> retrace V-paths into separatrices.
// Non-periodic grid only. Cell ids use the doubled topological grid: id = cx + cy*MX,
// MX = 2X-1, dimension = (cx&1)+(cy&1). Ported line-for-line where order or float32
// rounding can change the result; references are to the C++ sources.
const fr = Math.fround;
export const EV = { NONE: 0, OUT_OF_VOXEL: 1, OVER_MAX_ITERATIONS: 2, LOW_GRADIENT: 3, HIT_EXTREMUM: 4, HIT_PREASSIGNED: 5, OTHER: 6 };

export class OnDemandAccurate2D {
  constructor(X, Y, f, opts = {}) {
    this.X = X; this.Y = Y; this.f = f;                     // f: Float32Array, x fastest
    this.MX = 2 * X - 1; this.MY = 2 * Y - 1; this.N = this.MX * this.MY;
    this.errThr = fr(opts.errorThreshold ?? 1e-5);
    this.gradThr = fr(opts.gradientThreshold ?? 1e-7);
    this.maxSteps = opts.iterationLimit ?? 2000;
    this.pair = new Int32Array(this.N).fill(-1);           // pair cell id, or self if critical
    this.labels = new Int8Array(this.N);                    // restriction labels: 1 = asc line, 2 = dsc line
    this.lines = [];                                        // numeric polylines: {dir, saddle, seedCell, pts, code}
  }

  // ---------------- mesh ----------------
  dim(c) { const cx = c % this.MX, cy = (c / this.MX) | 0; return (cx & 1) + (cy & 1); }
  bv(c) { const cx = c % this.MX, cy = (c / this.MX) | 0;   // boundaryValue, non-periodic
    return ((cx === 0 || cx === this.MX - 1) ? 1 : 0) + ((cy === 0 || cy === this.MY - 1) ? 1 : 0); }
  // FacetsIterator order: +x, -x, +y, -y (only along odd axes), skipping out-of-domain
  facets(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0, r = [];
    if (cx & 1) { if (cx !== MX - 1) r.push(c + 1); if (cx !== 0) r.push(c - 1); }
    if (cy & 1) { if (cy !== this.MY - 1) r.push(c + MX); if (cy !== 0) r.push(c - MX); }
    return r; }
  cofacets(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0, r = [];
    if (!(cx & 1)) { if (cx !== MX - 1) r.push(c + 1); if (cx !== 0) r.push(c - 1); }
    if (!(cy & 1)) { if (cy !== this.MY - 1) r.push(c + MX); if (cy !== 0) r.push(c - MX); }
    return r; }
  // AdjacentCellsIterator: 3x3 block, x fastest, from (-1,-1), including the cell itself
  star(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0, r = [];
    for (let dy = -1; dy <= 1; dy++) { const y = cy + dy; if (y < 0 || y >= this.MY) continue;
      for (let dx = -1; dx <= 1; dx++) { const x = cx + dx; if (x < 0 || x >= MX) continue; r.push(x + y * MX); } }
    return r; }
  vnum(c) { const cx = c % this.MX, cy = (c / this.MX) | 0; return (cx >> 1) + (cy >> 1) * this.X; }
  isGreater(a, b) { const f = this.f; return f[a] > f[b] ? true : f[b] > f[a] ? false : a > b; }  // vertex numbers
  before(a, b) { return this.isGreater(b, a); }
  cellVerts(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0;
    const xs = cx & 1 ? [cx - 1, cx + 1] : [cx], ys = cy & 1 ? [cy - 1, cy + 1] : [cy], r = [];
    for (const y of ys) for (const x of xs) r.push(x + y * MX); return r; }
  highestVertex(c) { let best = -1, bv = -1; for (const v of this.cellVerts(c)) { const n = this.vnum(v); if (best < 0 || this.isGreater(n, bv)) { best = v; bv = n; } } return best; }
  lowestVertexNum(c) { let bv = -1; for (const v of this.cellVerts(c)) { const n = this.vnum(v); if (bv < 0 || this.isGreater(bv, n)) bv = n; } return bv; }
  cellValue(c) { return this.f[this.vnum(this.highestVertex(c))]; }   // TopologicalMaxVertexMeshFunction
  crit(c) { return this.pair[c] === c; }

  // ---------------- CLS (gradient/gi_cls_gradient.h) ----------------
  computeLowerStar(v, useLabels) {
    const subsets = new Map();
    for (const c of this.star(v)) {
      if (this.highestVertex(c) !== v) continue;
      let key = (useLabels ? this.labels[c] : 0) * 2 + this.bv(c);   // label*maxDim + boundaryValue
      if (key > 23) key = 23;
      if (!subsets.has(key)) subsets.set(key, []);
      subsets.get(key).push(c);
    }
    for (const key of [...subsets.keys()].sort((a, b) => a - b)) this.homotopyExpand(subsets.get(key));
  }
  homotopyExpand(cells) {
    const n = cells.length, id = cells, pair = new Int32Array(n).fill(-1), paired = new Uint8Array(n), miss = new Int32Array(n);
    const find = (c) => id.indexOf(c);
    const byDim = [[], [], [], []];
    for (let i = 0; i < n; i++) { byDim[this.dim(id[i])].push(i); for (const fc of this.facets(id[i])) if (find(fc) !== -1) miss[i]++; }
    const dec = (c) => { for (const cf of this.cofacets(c)) { const o = find(cf); if (o !== -1) miss[o]--; } };
    const pickLowest = (cands) => { if (cands.length === 1) return cands[0];
      let cur = cands[0], lv = this.lowestVertexNum(id[cands[0]]);
      for (let i = 1; i < cands.length; i++) { const o = this.lowestVertexNum(id[cands[i]]); if (this.before(o, lv)) { lv = o; cur = cands[i]; } }
      return cur; };
    if (byDim[0].length > 0) {
      const vl = byDim[0][0], vid = id[vl];
      if (byDim[1].length === 0) { pair[vl] = vid; paired[vl] = 1; dec(vid); }
      else {
        let le = byDim[1][0], leId = id[le];
        if (byDim[1].length > 1) {
          const otherV = (e) => { const fs = this.facets(e); return this.vnum(fs[0] === vid ? fs[1] : fs[0]); };
          let leOther = otherV(leId);
          for (let i = 1; i < byDim[1].length; i++) {
            const ol = byDim[1][i];
            const r = otherV(id[ol]); const steeper = this.before(leOther, r) ? leOther : r;   // is_steeper
            if (steeper !== leOther) { leId = id[ol]; le = ol; leOther = steeper; }
          }
        }
        pair[vl] = leId; paired[vl] = 1; pair[le] = vid; paired[le] = 1; dec(vid); dec(leId);
      }
    }
    for (let d = 0; d < 4; d++) {
      const L = byDim[d]; let done = 0, total = 0;
      for (const li of L) if (!paired[li]) total++;
      while (done < total) {
        const start = done;
        for (const li of L) {
          if (paired[li]) continue;
          const cands = [];
          for (const cf of this.cofacets(id[li])) { const o = find(cf); if (o === -1) continue; if (miss[o] === 1) cands.push(o); }
          if (cands.length > 0) {
            const lo = pickLowest(cands), cf = id[lo];
            pair[li] = cf; paired[li] = 1; pair[lo] = id[li]; paired[lo] = 1; dec(id[li]); dec(cf); done++; break;
          }
        }
        if (start === done) {
          const cands = []; for (const li of L) if (!paired[li]) cands.push(li);
          const o = pickLowest(cands); pair[o] = id[o]; paired[o] = 1; dec(id[o]); done++;
        }
      }
    }
    for (let j = 0; j < n; j++) { const c = id[j], p = pair[j]; if (c === p) this.pair[c] = c; else { this.pair[c] = p; this.pair[p] = c; } }
  }
  computeCLS() { for (let c = 0; c < this.N; c++) if (this.dim(c) === 0) this.computeLowerStar(c, false); }

  // ---------------- numeric gradient (RegularGridBilinearFunction) ----------------
  computeGradFromImage() {
    const { X, Y, f } = this; this.g = new Float64Array(2 * X * Y);
    for (let j = 0; j < Y; j++) for (let i = 0; i < X; i++) {
      const k = i + j * X;
      const dx = Math.min(i, X - 1 - i) >= 1 ? fr(0.5 * f[k + 1]) + fr(-0.5 * f[k - 1]) : 0;   // rk level 1, 0 at boundary
      const dy = Math.min(j, Y - 1 - j) >= 1 ? fr(0.5 * f[k + X]) + fr(-0.5 * f[k - X]) : 0;
      this.g[2 * k] = dx; this.g[2 * k + 1] = dy;
    }
  }
  surround(bx, by, check) {   // GatherSurrounding (with or without boundary clamp), order (0,0),(1,0),(0,1),(1,1)
    let x0 = bx, x1 = bx + 1, y0 = by, y1 = by + 1;
    if (check) { const { X, Y } = this;
      if (bx < 0) x0 = 0; if (bx >= X - 1) { x0 = x1 = X - 1; } else if (bx >= X) x1 = X - 1;
      if (by < 0) y0 = 0; if (by >= Y - 1) { y0 = y1 = Y - 1; } else if (by >= Y) y1 = Y - 1; }
    const g = this.g, X = this.X, ids = [x0 + y0 * X, x1 + y0 * X, x0 + y1 * X, x1 + y1 * X];
    return ids.map((k) => [g[2 * k], g[2 * k + 1]]);
  }
  interp(px, py, bx, by, s) {   // BiLinInterpGrad with Lerp(a,b,t) = a*(1-t) + b*t
    const tx = px - bx, ty = py - by;
    const x0x = s[0][0] * (1 - tx) + s[1][0] * tx, x0y = s[0][1] * (1 - tx) + s[1][1] * tx;
    const x1x = s[2][0] * (1 - tx) + s[3][0] * tx, x1y = s[2][1] * (1 - tx) + s[3][1] * tx;
    return [x0x * (1 - ty) + x1x * ty, x0y * (1 - ty) + x1y * ty];
  }
  inboundsD(x, y) { const { X, Y } = this; if (x < 0) x = 0; if (x >= X) x = X - 1; if (y < 0) y = 0; if (y >= Y) y = Y - 1; return [x, y]; }

  // AdaptiveEulerAdvector2D::AdvectThroughVoxel{NoCheck,NearBoundary}; MAX_STEP_IN_GRID_CELLS = 0.5
  advect(p, near, st, S, checker) {
    const MAXS = 0.5;
    let ox = p[0], oy = p[1];
    let bx, by;
    if (near) { const ib = this.inboundsD(p[0], p[1]); bx = Math.trunc(ib[0]); by = Math.trunc(ib[1]); }
    else { bx = Math.trunc(p[0]); by = Math.trunc(p[1]); }
    const s = this.surround(bx, by, near);
    let g = this.interp(p[0], p[1], bx, by, s);
    let gm = fr(Math.sqrt(g[0] * g[0] + g[1] * g[1]));
    let step = fr(MAXS / gm);
    while (st.iters-- > 0) {
      if (!(ox === p[0] && oy === p[1])) {
        if (Math.trunc(p[0]) !== Math.trunc(ox) || Math.trunc(p[1]) !== Math.trunc(oy)) return EV.OUT_OF_VOXEL;
        g = this.interp(p[0], p[1], bx, by, s);
        gm = fr(Math.sqrt(g[0] * g[0] + g[1] * g[1]));
        if (fr(gm * step) > MAXS) step = fr(MAXS / gm);
        ox = p[0]; oy = p[1];
      }
      if (gm < this.gradThr) return EV.LOW_GRADIENT;
      const m1 = fr(S * step);
      const ex = g[0] * m1, ey = g[1] * m1;
      const mh = step * (S * 0.5);
      const hx = g[0] * mh, hy = g[1] * mh;
      const hg = this.interp(p[0] + hx, p[1] + hy, bx, by, s);
      const e2x = hg[0] * mh + hx, e2y = hg[1] * mh + hy;
      const dx = e2x - ex, dy = e2y - ey;
      const err = fr(dx * dx + dy * dy);
      if (err < this.errThr) {
        let nx = p[0] + e2x, ny = p[1] + e2y;
        if (near) [nx, ny] = this.inboundsD(nx, ny);
        p[0] = nx; p[1] = ny;
        step = Math.min(fr(step * 1.8), fr(MAXS / gm));
        const ev = checker(p, near); if (ev !== EV.NONE) return ev;
      } else step = fr(step * 0.5);
    }
    return EV.OVER_MAX_ITERATIONS;
  }

  // DigitizingNumericStreamlineIntegrator2d{ASC,DSC}
  integrate(seed, asc, target) {
    const S = asc ? 1 : -1, MX = this.MX, labels = this.labels;
    const checker = asc
      ? (p, near) => { if (near) return EV.HIT_PREASSIGNED; const c = (Math.floor(p[0]) * 2 + 1) + (Math.floor(p[1]) * 2 + 1) * MX; return labels[c] === target ? EV.HIT_PREASSIGNED : EV.NONE; }
      : (p, near) => { if (near) return EV.HIT_PREASSIGNED; const c = Math.floor(p[0] + 0.5) * 2 + Math.floor(p[1] + 0.5) * 2 * MX; return labels[c] === target ? EV.HIT_PREASSIGNED : EV.NONE; };
    let cx = Math.trunc(seed[0] + 0.5), cy = Math.trunc(seed[1] + 0.5);
    const p = [seed[0], seed[1]], pts = [[p[0], p[1]]], dline = [], st = { iters: this.maxSteps };
    for (;;) {
      const a = [p[0], p[1]]; let code;
      const dist = Math.min(cx, this.X - 1 - cx, cy, this.Y - 1 - cy);
      if (dist <= 1) {
        code = this.advect(p, true, st, S, checker);
        const ib = this.inboundsD(p[0] + 0.5, p[1] + 0.5); cx = Math.trunc(ib[0]); cy = Math.trunc(ib[1]);
      } else {
        code = this.advect(p, false, st, S, checker);
        cx = Math.trunc(p[0] + 0.5); cy = Math.trunc(p[1] + 0.5);
        this.digitize(a, [p[0], p[1]], dline, asc, target);
      }
      pts.push([p[0], p[1]]);
      if (code === EV.LOW_GRADIENT || code === EV.HIT_EXTREMUM || code === EV.HIT_PREASSIGNED || code === EV.OVER_MAX_ITERATIONS) return { code, pts, dline };
    }
  }
  digitize(a, b, dline, asc, target) {
    const MX = this.MX, labels = this.labels;
    if (!asc) { a = [a[0] + 0.5, a[1] + 0.5]; b = [b[0] + 0.5, b[1] + 0.5]; }
    const a2b = [b[0] - a[0], b[1] - a[1]], idx = [], ts = [];
    for (let d = 0; d < 2; d++) {
      const va = Math.floor(a[d]), vb = Math.floor(b[d]);
      if (va === vb) continue;
      const plane = va > vb ? va : vb, t = (plane - a[d]) / (b[d] - a[d]);
      if (t < 0 || t > 1) return EV.OTHER;
      const fc = [Math.floor(a2b[0] * t + a[0]) * 2, Math.floor(a2b[1] * t + a[1]) * 2];
      fc[1 - d] += 1;
      if (!asc) { fc[0] -= 1; fc[1] -= 1; }
      idx.push(fc[0] + fc[1] * MX); ts.push(t);
    }
    if (idx.length === 0) return EV.HIT_EXTREMUM;
    if (idx.length === 2 && ts[0] > ts[1]) { idx.reverse(); ts.reverse(); }
    let start = asc ? (Math.floor(a[0]) * 2 + 1) + (Math.floor(a[1]) * 2 + 1) * MX : Math.floor(a[0]) * 2 + Math.floor(a[1]) * 2 * MX;
    for (const face of idx) {
      let next = -1, has = false;
      for (const h of (asc ? this.cofacets(face) : this.facets(face))) { if (h === start) { has = true; continue; } next = h; }
      if (!has) continue;
      if (labels[start] === target) return EV.HIT_PREASSIGNED;
      labels[start] = target; dline.push(start);
      if (labels[face] === target) return EV.HIT_PREASSIGNED;
      labels[face] = target; dline.push(face);
      start = next;
    }
    return EV.NONE;
  }

  // ReIntegrate{Up,Down}FromSaddles: rule-based dispatch around each critical saddle
  dispatch(asc) {
    const target = asc ? 1 : 2, sads = [];
    for (let c = 0; c < this.N; c++) if (this.dim(c) === 1 && this.crit(c)) sads.push([fr(asc ? this.cellValue(c) : -this.cellValue(c)), c]);
    sads.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
    for (let k = sads.length - 1; k >= 0; k--) {
      const sad = sads[k][1], result = [], queue = [sad], visited = new Set();
      let counter = 10;
      while (queue.length && counter >= 0) {
        const cur = queue.shift(); visited.add(cur);
        for (const t of (asc ? this.cofacets(cur) : this.facets(cur))) {
          if (this.crit(t) && !visited.has(t)) { result.push(t); visited.add(t); }
          else if (!visited.has(t)) { const p = this.pair[t]; result.push(t); visited.add(t); visited.add(p); queue.push(p); }
        }
        counter--;
      }
      for (const c of result) {
        if (this.dim(c) !== (asc ? 2 : 0)) continue;
        const seed = [(c % this.MX) * 0.5, ((c / this.MX) | 0) * 0.5];
        const r = this.integrate(seed, asc, target);
        this.lines.push({ asc, saddle: sad, seedCell: c, pts: r.pts, dline: r.dline, code: r.code });
      }
      this.labels[sad] = target;
    }
  }
  conformingRecompute() {
    let n = 0;
    for (let v = 0; v < this.N; v++) {
      if (this.dim(v) !== 0) continue;
      let has = this.labels[v] > 0;
      if (!has) for (const c of this.star(v)) if (this.labels[c] > 0 && this.highestVertex(c) === v) { has = true; break; }
      if (has) { this.computeLowerStar(v, true); n++; }
    }
    return n;
  }

  run({ asc = true, dsc = true } = {}) {
    const t0 = performance.now();
    this.computeCLS();
    const t1 = performance.now();
    this.firstPair = this.pair.slice();
    let fixed = 0;
    if (asc || dsc) {
      this.computeGradFromImage();
      if (asc) this.dispatch(true);
      if (dsc) this.dispatch(false);
      fixed = this.conformingRecompute();
    }
    const t2 = performance.now();
    this.timing = { cls: t1 - t0, accurate: t2 - t1, fixed };
    return this;
  }

  // ---------------- 1-skeleton: retrace V-paths from critical saddles ----------------
  separatrices() {
    const arcs = [];
    for (let s = 0; s < this.N; s++) {
      if (this.dim(s) !== 1 || !this.crit(s)) continue;
      for (const q0 of this.cofacets(s)) {               // ascending: edge -> quad -> paired edge -> ...
        const cells = [s]; let q = q0, e = s, end = -1;
        for (let guard = 0; guard < this.N; guard++) {
          cells.push(q);
          if (this.crit(q)) { end = q; break; }
          const e2 = this.pair[q]; if (this.dim(e2) !== 1 || e2 === e) break;
          cells.push(e2);
          const nq = this.cofacets(e2).filter((x) => x !== q);
          if (nq.length === 0) break;                     // reached the domain boundary
          e = e2; q = nq[0];
        }
        arcs.push({ asc: true, saddle: s, end, cells });
      }
      for (const v0 of this.facets(s)) {                  // descending: edge -> vertex -> paired edge -> ...
        const cells = [s]; let v = v0, e = s, end = -1;
        for (let guard = 0; guard < this.N; guard++) {
          cells.push(v);
          if (this.crit(v)) { end = v; break; }
          const e2 = this.pair[v]; if (this.dim(e2) !== 1 || e2 === e) break;
          cells.push(e2);
          const nv = this.facets(e2).filter((x) => x !== v);
          e = e2; v = nv[0];
        }
        arcs.push({ asc: false, saddle: s, end, cells });
      }
    }
    return arcs;
  }
}
