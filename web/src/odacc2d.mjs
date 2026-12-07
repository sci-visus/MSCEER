// MSCEER on-demand accurate 2D gradient in plain JS (typed arrays, allocation-light).
// Gives bit-identical gradients to OnDemandAccurate2d (see test/parity_cpp.mjs); the readable
// line-for-line port it is checked against is test/reference/odacc2d_reference.mjs.
// Port of MSCEER tools/ondemandaccurate2d: CLS -> dispatch numeric lines from critical saddles
// -> digitize into restriction labels -> constrained CLS on touched lower stars -> retrace V-paths.
// Non-periodic grid. Cell id = cx + cy*MX on the doubled grid, MX = 2X-1, dim = (cx&1)+(cy&1).
const fr = Math.fround;
export const EV = { NONE: 0, OUT_OF_VOXEL: 1, OVER_MAX_ITERATIONS: 2, LOW_GRADIENT: 3, HIT_EXTREMUM: 4, HIT_PREASSIGNED: 5, OTHER: 6 };

// scratch for one lower-star subset (at most 9 cells)
const S_ID = new Int32Array(9), S_CX = new Int32Array(9), S_CY = new Int32Array(9), S_DIM = new Int8Array(9);
const S_PAIR = new Int32Array(9), S_PAIRED = new Uint8Array(9), S_MISS = new Int32Array(9);
const BY0 = new Int32Array(9), BY1 = new Int32Array(9), BY2 = new Int32Array(9), BY = [BY0, BY1, BY2];
const BYN = new Int32Array(3), CAND = new Int32Array(9);
// scratch for one star (at most 9 cells)
const T_ID = new Int32Array(9), T_CX = new Int32Array(9), T_CY = new Int32Array(9), T_KEY = new Int32Array(9), KEYS = new Int32Array(9);

export class OnDemandAccurate2D {
  constructor(X, Y, f, opts = {}) {
    this.X = X; this.Y = Y; this.f = f;
    this.MX = 2 * X - 1; this.MY = 2 * Y - 1; this.N = this.MX * this.MY;
    this.errThr = fr(opts.errorThreshold ?? 1e-5);
    this.gradThr = fr(opts.gradientThreshold ?? 1e-7);
    this.maxSteps = opts.iterationLimit ?? 2000;
    this.pair = new Int32Array(this.N).fill(-1);
    this.labels = new Int8Array(this.N);
    this.lines = [];
    this.g = new Float64Array(2 * X * Y);
    this.sg = new Float64Array(8);   // surrounding gradients of the current voxel
    this.ix = 0; this.iy = 0;        // interp output
  }

  // ---------------- order and cell helpers ----------------
  gt(a, b) { const f = this.f, fa = f[a], fb = f[b]; return fa > fb || (fa === fb && a > b); }
  // highest / lowest vertex number of the cell at (cx, cy)
  hv(cx, cy) {
    const X = this.X, x0 = cx >> 1, x1 = (cx + 1) >> 1, y0 = cy >> 1, y1 = (cy + 1) >> 1;
    let b = x0 + y0 * X, o;
    if (x1 !== x0) { o = x1 + y0 * X; if (this.gt(o, b)) b = o; }
    if (y1 !== y0) { o = x0 + y1 * X; if (this.gt(o, b)) b = o; if (x1 !== x0) { o = x1 + y1 * X; if (this.gt(o, b)) b = o; } }
    return b;
  }
  lv(cx, cy) {
    const X = this.X, x0 = cx >> 1, x1 = (cx + 1) >> 1, y0 = cy >> 1, y1 = (cy + 1) >> 1;
    let b = x0 + y0 * X, o;
    if (x1 !== x0) { o = x1 + y0 * X; if (this.gt(b, o)) b = o; }
    if (y1 !== y0) { o = x0 + y1 * X; if (this.gt(b, o)) b = o; if (x1 !== x0) { o = x1 + y1 * X; if (this.gt(b, o)) b = o; } }
    return b;
  }
  bvAt(cx, cy) { return ((cx === 0 || cx === this.MX - 1) ? 1 : 0) + ((cy === 0 || cy === this.MY - 1) ? 1 : 0); }
  // compatibility API (used by measure/probe scripts)
  dim(c) { const cx = c % this.MX, cy = (c / this.MX) | 0; return (cx & 1) + (cy & 1); }
  bv(c) { return this.bvAt(c % this.MX, (c / this.MX) | 0); }
  vnum(c) { const cx = c % this.MX, cy = (c / this.MX) | 0; return (cx >> 1) + (cy >> 1) * this.X; }
  highestVertex(c) { const v = this.hv(c % this.MX, (c / this.MX) | 0); return 2 * (v % this.X) + 2 * ((v / this.X) | 0) * this.MX; }
  cellValue(c) { return this.f[this.hv(c % this.MX, (c / this.MX) | 0)]; }
  crit(c) { return this.pair[c] === c; }
  facets(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0, r = [];
    if (cx & 1) { r.push(c + 1, c - 1); } if (cy & 1) { r.push(c + MX, c - MX); } return r; }
  cofacets(c) { const MX = this.MX, cx = c % MX, cy = (c / MX) | 0, r = [];
    if (!(cx & 1)) { if (cx !== MX - 1) r.push(c + 1); if (cx !== 0) r.push(c - 1); }
    if (!(cy & 1)) { if (cy !== this.MY - 1) r.push(c + MX); if (cy !== 0) r.push(c - MX); }
    return r; }

  // ---------------- CLS (gradient/gi_cls_gradient.h) ----------------
  find(n, c) { for (let i = 0; i < n; i++) if (S_ID[i] === c) return i; return -1; }
  // decrementCofacets for subset entry i
  dec(n, i) {
    const c = S_ID[i], cx = S_CX[i], cy = S_CY[i], MX = this.MX; let o;
    if (!(cx & 1)) {
      if (cx !== MX - 1 && (o = this.find(n, c + 1)) !== -1) S_MISS[o]--;
      if (cx !== 0 && (o = this.find(n, c - 1)) !== -1) S_MISS[o]--;
    }
    if (!(cy & 1)) {
      if (cy !== this.MY - 1 && (o = this.find(n, c + MX)) !== -1) S_MISS[o]--;
      if (cy !== 0 && (o = this.find(n, c - MX)) !== -1) S_MISS[o]--;
    }
  }
  pickLowest(cands, k) {
    if (k === 1) return cands[0];
    let cur = cands[0], lvv = this.lv(S_CX[cur], S_CY[cur]);
    for (let i = 1; i < k; i++) { const o = this.lv(S_CX[cands[i]], S_CY[cands[i]]); if (this.gt(lvv, o)) { lvv = o; cur = cands[i]; } }
    return cur;
  }
  homotopyExpand(n) {
    const MX = this.MX, MY = this.MY;
    BYN[0] = BYN[1] = BYN[2] = 0;
    for (let i = 0; i < n; i++) {
      S_PAIR[i] = -1; S_PAIRED[i] = 0;
      const cx = S_CX[i], cy = S_CY[i], c = S_ID[i], d = (cx & 1) + (cy & 1);
      S_DIM[i] = d; BY[d][BYN[d]++] = i;
      let m = 0;   // facets in the subset; odd axes always have both facets
      if (cx & 1) { if (this.find(n, c + 1) !== -1) m++; if (this.find(n, c - 1) !== -1) m++; }
      if (cy & 1) { if (this.find(n, c + MX) !== -1) m++; if (this.find(n, c - MX) !== -1) m++; }
      S_MISS[i] = m;
    }
    if (BYN[0] > 0) {
      const vl = BY0[0], vid = S_ID[vl];
      if (BYN[1] === 0) { S_PAIR[vl] = vid; S_PAIRED[vl] = 1; this.dec(n, vl); }
      else {
        let le = BY1[0];
        if (BYN[1] > 1) {
          // other vertex of an edge: facet order is +x,-x / +y,-y
          const other = (i) => { const c = S_ID[i], f0 = (S_CX[i] & 1) ? c + 1 : c + MX, f1 = (S_CX[i] & 1) ? c - 1 : c - MX, o = f0 === vid ? f1 : f0;
            return ((o % MX) >> 1) + (((o / MX) | 0) >> 1) * this.X; };
          let leOther = other(le);
          for (let k = 1; k < BYN[1]; k++) {
            const ol = BY1[k], r = other(ol), steeper = this.gt(r, leOther) ? leOther : r;   // is_steeper: Before(leOther, r)
            if (steeper !== leOther) { le = ol; leOther = steeper; }
          }
        }
        S_PAIR[vl] = S_ID[le]; S_PAIRED[vl] = 1; S_PAIR[le] = vid; S_PAIRED[le] = 1; this.dec(n, vl); this.dec(n, le);
      }
    }
    for (let d = 0; d < 3; d++) {
      const L = BY[d], LN = BYN[d]; let done = 0, total = 0;
      for (let k = 0; k < LN; k++) if (!S_PAIRED[L[k]]) total++;
      while (done < total) {
        const start = done;
        for (let k = 0; k < LN; k++) {
          const li = L[k]; if (S_PAIRED[li]) continue;
          const c = S_ID[li], cx = S_CX[li], cy = S_CY[li]; let nc = 0, o;
          if (!(cx & 1)) {
            if (cx !== MX - 1 && (o = this.find(n, c + 1)) !== -1 && S_MISS[o] === 1) CAND[nc++] = o;
            if (cx !== 0 && (o = this.find(n, c - 1)) !== -1 && S_MISS[o] === 1) CAND[nc++] = o;
          }
          if (!(cy & 1)) {
            if (cy !== MY - 1 && (o = this.find(n, c + MX)) !== -1 && S_MISS[o] === 1) CAND[nc++] = o;
            if (cy !== 0 && (o = this.find(n, c - MX)) !== -1 && S_MISS[o] === 1) CAND[nc++] = o;
          }
          if (nc > 0) {
            const lo = this.pickLowest(CAND, nc);
            S_PAIR[li] = S_ID[lo]; S_PAIRED[li] = 1; S_PAIR[lo] = c; S_PAIRED[lo] = 1; this.dec(n, li); this.dec(n, lo); done++; break;
          }
        }
        if (start === done) {
          let nc = 0; for (let k = 0; k < LN; k++) if (!S_PAIRED[L[k]]) CAND[nc++] = L[k];
          const o = this.pickLowest(CAND, nc); S_PAIR[o] = S_ID[o]; S_PAIRED[o] = 1; this.dec(n, o); done++;
        }
      }
    }
    const P = this.pair;
    for (let j = 0; j < n; j++) { const c = S_ID[j], p = S_PAIR[j]; if (c === p) P[c] = c; else { P[c] = p; P[p] = c; } }
  }
  computeLowerStar(vx, vy, useLabels) {
    const MX = this.MX, MY = this.MY, cx0 = 2 * vx, cy0 = 2 * vy, vn = vx + vy * this.X, labels = this.labels;
    let t = 0, kmin = 99, kmax = -1;
    for (let dy = -1; dy <= 1; dy++) {               // AdjacentCellsIterator order
      const y = cy0 + dy; if (y < 0 || y >= MY) continue;
      for (let dx = -1; dx <= 1; dx++) {
        const x = cx0 + dx; if (x < 0 || x >= MX) continue;
        if (this.hv(x, y) !== vn) continue;
        const c = x + y * MX;
        let key = (useLabels ? labels[c] : 0) * 2 + this.bvAt(x, y); if (key > 23) key = 23;
        T_ID[t] = c; T_CX[t] = x; T_CY[t] = y; T_KEY[t] = key; t++;
        if (key < kmin) kmin = key; if (key > kmax) kmax = key;
      }
    }
    if (kmin === kmax) {                              // common case: one subset
      for (let i = 0; i < t; i++) { S_ID[i] = T_ID[i]; S_CX[i] = T_CX[i]; S_CY[i] = T_CY[i]; }
      this.homotopyExpand(t); return;
    }
    let nk = 0;                                       // distinct keys, ascending
    for (let i = 0; i < t; i++) { const k = T_KEY[i]; let j = 0; while (j < nk && KEYS[j] < k) j++; if (j < nk && KEYS[j] === k) continue; for (let m = nk; m > j; m--) KEYS[m] = KEYS[m - 1]; KEYS[j] = k; nk++; }
    for (let q = 0; q < nk; q++) {
      let n = 0;
      for (let i = 0; i < t; i++) if (T_KEY[i] === KEYS[q]) { S_ID[n] = T_ID[i]; S_CX[n] = T_CX[i]; S_CY[n] = T_CY[i]; n++; }
      this.homotopyExpand(n);
    }
  }
  computeCLS() { for (let vy = 0; vy < this.Y; vy++) for (let vx = 0; vx < this.X; vx++) this.computeLowerStar(vx, vy, false); }

  // ---------------- numeric gradient ----------------
  computeGradFromImage() {
    const { X, Y, f, g } = this;
    for (let j = 0; j < Y; j++) for (let i = 0; i < X; i++) {
      const k = i + j * X;
      g[2 * k] = Math.min(i, X - 1 - i) >= 1 ? fr(0.5 * f[k + 1]) + fr(-0.5 * f[k - 1]) : 0;
      g[2 * k + 1] = Math.min(j, Y - 1 - j) >= 1 ? fr(0.5 * f[k + X]) + fr(-0.5 * f[k - X]) : 0;
    }
  }
  loadSurround(bx, by, check) {   // GatherSurrounding; order (0,0),(1,0),(0,1),(1,1)
    let x0 = bx, x1 = bx + 1, y0 = by, y1 = by + 1;
    if (check) { const { X, Y } = this;
      if (bx < 0) x0 = 0; if (bx >= X - 1) { x0 = x1 = X - 1; } else if (bx >= X) x1 = X - 1;
      if (by < 0) y0 = 0; if (by >= Y - 1) { y0 = y1 = Y - 1; } else if (by >= Y) y1 = Y - 1; }
    const g = this.g, s = this.sg, X = this.X;
    let k = 2 * (x0 + y0 * X); s[0] = g[k]; s[1] = g[k + 1];
    k = 2 * (x1 + y0 * X); s[2] = g[k]; s[3] = g[k + 1];
    k = 2 * (x0 + y1 * X); s[4] = g[k]; s[5] = g[k + 1];
    k = 2 * (x1 + y1 * X); s[6] = g[k]; s[7] = g[k + 1];
  }
  interp(px, py, bx, by) {        // BiLinInterpGrad, Lerp(a,b,t) = a*(1-t) + b*t
    const s = this.sg, tx = px - bx, ty = py - by;
    const x0x = s[0] * (1 - tx) + s[2] * tx, x0y = s[1] * (1 - tx) + s[3] * tx;
    const x1x = s[4] * (1 - tx) + s[6] * tx, x1y = s[5] * (1 - tx) + s[7] * tx;
    this.ix = x0x * (1 - ty) + x1x * ty; this.iy = x0y * (1 - ty) + x1y * ty;
  }
  check(px, py, near, asc, target) {   // TerminateNearAssigned{Quad,Vert}2D
    if (near) return EV.HIT_PREASSIGNED;
    const MX = this.MX;
    const c = asc ? (Math.floor(px) * 2 + 1) + (Math.floor(py) * 2 + 1) * MX : Math.floor(px + 0.5) * 2 + Math.floor(py + 0.5) * 2 * MX;
    return this.labels[c] === target ? EV.HIT_PREASSIGNED : EV.NONE;
  }
  // AdaptiveEulerAdvector2D; p = this.px/this.py; MAX_STEP_IN_GRID_CELLS = 0.5
  advect(near, S, asc, target) {
    const MAXS = 0.5, X = this.X, Y = this.Y;
    let px = this.px, py = this.py, ox = px, oy = py, bx, by;
    if (near) { let ix = px, iy = py; if (ix < 0) ix = 0; if (ix >= X) ix = X - 1; if (iy < 0) iy = 0; if (iy >= Y) iy = Y - 1; bx = Math.trunc(ix); by = Math.trunc(iy); }
    else { bx = Math.trunc(px); by = Math.trunc(py); }
    this.loadSurround(bx, by, near);
    this.interp(px, py, bx, by);
    let gx = this.ix, gy = this.iy, gm = fr(Math.sqrt(gx * gx + gy * gy)), step = fr(MAXS / gm), ret = EV.OVER_MAX_ITERATIONS;
    while (this.iters-- > 0) {
      if (!(ox === px && oy === py)) {
        if (Math.trunc(px) !== Math.trunc(ox) || Math.trunc(py) !== Math.trunc(oy)) { ret = EV.OUT_OF_VOXEL; break; }
        this.interp(px, py, bx, by); gx = this.ix; gy = this.iy;
        gm = fr(Math.sqrt(gx * gx + gy * gy));
        if (fr(gm * step) > MAXS) step = fr(MAXS / gm);
        ox = px; oy = py;
      }
      if (gm < this.gradThr) { ret = EV.LOW_GRADIENT; break; }
      const m1 = fr(S * step), ex = gx * m1, ey = gy * m1;
      const mh = step * (S * 0.5), hx = gx * mh, hy = gy * mh;
      this.interp(px + hx, py + hy, bx, by);
      const e2x = this.ix * mh + hx, e2y = this.iy * mh + hy, dx = e2x - ex, dy = e2y - ey;
      const err = fr(dx * dx + dy * dy);
      if (err < this.errThr) {
        px = px + e2x; py = py + e2y;
        if (near) { if (px < 0) px = 0; if (px >= X) px = X - 1; if (py < 0) py = 0; if (py >= Y) py = Y - 1; }
        step = Math.min(fr(step * 1.8), fr(MAXS / gm));
        const ev = this.check(px, py, near, asc, target); if (ev !== EV.NONE) { ret = ev; break; }
      } else step = fr(step * 0.5);
    }
    this.px = px; this.py = py;
    return ret;
  }
  integrate(sx, sy, asc, target) {
    const S = asc ? 1 : -1, X = this.X, Y = this.Y;
    let cx = Math.trunc(sx + 0.5), cy = Math.trunc(sy + 0.5);
    this.px = sx; this.py = sy; this.iters = this.maxSteps;
    const pts = [[sx, sy]], dline = [];
    for (;;) {
      const ax = this.px, ay = this.py; let code;
      if (Math.min(cx, X - 1 - cx, cy, Y - 1 - cy) <= 1) {
        code = this.advect(true, S, asc, target);
        let ix = this.px + 0.5, iy = this.py + 0.5; if (ix < 0) ix = 0; if (ix >= X) ix = X - 1; if (iy < 0) iy = 0; if (iy >= Y) iy = Y - 1;
        cx = Math.trunc(ix); cy = Math.trunc(iy);
      } else {
        code = this.advect(false, S, asc, target);
        cx = Math.trunc(this.px + 0.5); cy = Math.trunc(this.py + 0.5);
        this.digitize(ax, ay, this.px, this.py, dline, asc, target);
      }
      pts.push([this.px, this.py]);
      if (code === EV.LOW_GRADIENT || code === EV.HIT_EXTREMUM || code === EV.HIT_PREASSIGNED || code === EV.OVER_MAX_ITERATIONS) return { code, pts, dline };
    }
  }
  digitize(ax, ay, bx, by, dline, asc, target) {
    const MX = this.MX, labels = this.labels;
    if (!asc) { ax += 0.5; ay += 0.5; bx += 0.5; by += 0.5; }
    const abx = bx - ax, aby = by - ay;
    let n = 0, i0 = 0, i1 = 0, t0 = 0, t1 = 0;
    for (let d = 0; d < 2; d++) {
      const a = d ? ay : ax, b = d ? by : bx, va = Math.floor(a), vb = Math.floor(b);
      if (va === vb) continue;
      const plane = va > vb ? va : vb, t = (plane - a) / (b - a);
      if (t < 0 || t > 1) return EV.OTHER;
      let fx = Math.floor(abx * t + ax) * 2, fy = Math.floor(aby * t + ay) * 2;
      if (d === 0) fy += 1; else fx += 1;
      if (!asc) { fx -= 1; fy -= 1; }
      if (n === 0) { i0 = fx + fy * MX; t0 = t; } else { i1 = fx + fy * MX; t1 = t; }
      n++;
    }
    if (n === 0) return EV.HIT_EXTREMUM;
    if (n === 2 && t0 > t1) { const ti = i0; i0 = i1; i1 = ti; }
    let start = asc ? (Math.floor(ax) * 2 + 1) + (Math.floor(ay) * 2 + 1) * MX : Math.floor(ax) * 2 + Math.floor(ay) * 2 * MX;
    for (let q = 0; q < n; q++) {
      const face = q ? i1 : i0;
      const nb = asc ? this.cofacets(face) : this.facets(face);
      let next = -1, has = false;
      for (const h of nb) { if (h === start) { has = true; continue; } next = h; }
      if (!has) continue;
      if (labels[start] === target) return EV.HIT_PREASSIGNED;
      labels[start] = target; dline.push(start);
      if (labels[face] === target) return EV.HIT_PREASSIGNED;
      labels[face] = target; dline.push(face);
      start = next;
    }
    return EV.NONE;
  }

  // rule-based dispatch around each critical saddle (ReIntegrate{Up,Down}FromSaddles)
  dispatch(asc) {
    const target = asc ? 1 : 2, sads = [], MX = this.MX, P = this.pair;
    for (let cy = 0; cy < this.MY; cy++) for (let cx = (cy & 1) ? 0 : 1; cx < MX; cx += 2) {
      const c = cx + cy * MX; if (P[c] !== c) continue;
      const v = this.f[this.hv(cx, cy)]; sads.push([fr(asc ? v : -v), c]);
    }
    sads.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
    for (let k = sads.length - 1; k >= 0; k--) {
      const sad = sads[k][1], result = [], queue = [sad], visited = new Set();
      let counter = 10, qh = 0;
      while (qh < queue.length && counter >= 0) {
        const cur = queue[qh++]; visited.add(cur);
        for (const t of (asc ? this.cofacets(cur) : this.facets(cur))) {
          if (P[t] === t && !visited.has(t)) { result.push(t); visited.add(t); }
          else if (!visited.has(t)) { const p = P[t]; result.push(t); visited.add(t); visited.add(p); queue.push(p); }
        }
        counter--;
      }
      for (const c of result) {
        const cx = c % MX, cy = (c / MX) | 0;
        if ((cx & 1) + (cy & 1) !== (asc ? 2 : 0)) continue;
        const r = this.integrate(cx * 0.5, cy * 0.5, asc, target);
        this.lines.push({ asc, saddle: sad, seedCell: c, pts: r.pts, dline: r.dline, code: r.code });
      }
      this.labels[sad] = target;
    }
  }
  conformingRecompute() {
    const MX = this.MX, MY = this.MY, L = this.labels; let n = 0;
    for (let vy = 0; vy < this.Y; vy++) for (let vx = 0; vx < this.X; vx++) {
      const cx0 = 2 * vx, cy0 = 2 * vy, vn = vx + vy * this.X;
      let has = L[cx0 + cy0 * MX] > 0;
      for (let dy = -1; dy <= 1 && !has; dy++) { const y = cy0 + dy; if (y < 0 || y >= MY) continue;
        for (let dx = -1; dx <= 1; dx++) { const x = cx0 + dx; if (x < 0 || x >= MX) continue;
          if (L[x + y * MX] > 0 && this.hv(x, y) === vn) { has = true; break; } } }
      if (has) { this.computeLowerStar(vx, vy, true); n++; }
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

  // 1-skeleton: retrace V-paths from critical saddles
  separatrices() {
    const arcs = [], MX = this.MX, MY = this.MY, P = this.pair;
    for (let cy = 0; cy < MY; cy++) for (let cx = (cy & 1) ? 0 : 1; cx < MX; cx += 2) {
      const s = cx + cy * MX; if (P[s] !== s) continue;
      for (const q0 of this.cofacets(s)) {             // ascending: edge -> quad -> paired edge -> ...
        const cells = [s]; let q = q0, end = -1, e = s;
        for (let guard = 0; guard < this.N; guard++) {
          cells.push(q);
          if (P[q] === q) { end = q; break; }
          const e2 = P[q]; if (e2 === e) break;
          cells.push(e2);
          const ex = e2 % MX, ey = (e2 / MX) | 0;       // the other quad of edge e2
          let nq = -1;
          if (!(ex & 1)) { if (ex !== MX - 1 && e2 + 1 !== q) nq = e2 + 1; else if (ex !== 0 && e2 - 1 !== q) nq = e2 - 1; }
          else { if (ey !== MY - 1 && e2 + MX !== q) nq = e2 + MX; else if (ey !== 0 && e2 - MX !== q) nq = e2 - MX; }
          if (nq < 0) break;                            // reached the domain boundary
          e = e2; q = nq;
        }
        arcs.push({ asc: true, saddle: s, end, cells });
      }
      for (const v0 of this.facets(s)) {                // descending: edge -> vertex -> paired edge -> ...
        const cells = [s]; let v = v0, end = -1, e = s;
        for (let guard = 0; guard < this.N; guard++) {
          cells.push(v);
          if (P[v] === v) { end = v; break; }
          const e2 = P[v]; if (e2 === e) break;
          cells.push(e2);
          const ex = e2 % MX;
          v = (ex & 1) ? (e2 + 1 === v ? e2 - 1 : e2 + 1) : (e2 + MX === v ? e2 - MX : e2 + MX);
          e = e2;
        }
        arcs.push({ asc: false, saddle: s, end, cells });
      }
    }
    return arcs;
  }
}
