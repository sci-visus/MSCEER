/*!
 * MSCEER animated Morse-Smale background, v0.1.0
 * Morse-Smale complex of an animated 2D field, computed every frame with MSCEER's on-demand
 * accurate gradient, persistence simplification and smoothed separatrices. No dependencies.
 * Source: https://github.com/sci-visus/MSCEER/tree/master/web (apps/background/embed.mjs).
 * Built by web/tools/build_embed.mjs; do not edit by hand.
 *
 *   <canvas class="contours"></canvas>
 *   <script src="msceer-background.js"></script>
 *   <script>MSCEERBackground.mount(document.querySelector('canvas.contours'));</script>
 *
 * Copyright 2018 Attila Gyulassy
 *
 * Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
(function (global) {
'use strict';
const __m = {};
// ---- src/fields/blobs.mjs ----
__m["src/fields/blobs.mjs"] = (() => {
// Animated scalar field: five drifting Gaussian blobs plus a low ripple (the website hero background),
// sampled on a regular grid as a Float32Array, x fastest. t is time in ms.
const BLOBS = [
  { ax: .30, ay: .35, fx: .00011, fy: .00017, r: .30, w: 1.0 },
  { ax: .72, ay: .40, fx: .00013, fy: .00009, r: .26, w: .9 },
  { ax: .55, ay: .75, fx: .00008, fy: .00014, r: .34, w: -.8 },
  { ax: .85, ay: .80, fx: .00016, fy: .00012, r: .22, w: .7 },
  { ax: .15, ay: .80, fx: .00010, fy: .00015, r: .24, w: -.6 },
];
function gridDims(w, h, cell, margin = 0) { return [Math.ceil(w / cell) + 1 + 2 * margin, Math.ceil(h / cell) + 1 + 2 * margin]; }
// margin: extra grid cells on every side, so the canvas is a window onto a larger field
function sampleField(w, h, cell, t, out, margin = 0) {
  const [cols, rows] = gridDims(w, h, cell, margin);
  const field = out || new Float32Array(cols * rows);
  const s = Math.max(w, h);
  const centers = BLOBS.map((b, i) => ({
    x: (b.ax + .18 * Math.sin(t * b.fx + i)) * w, y: (b.ay + .18 * Math.cos(t * b.fy + 2 * i)) * h,
    r2: (b.r * s) ** 2, w: b.w,
  }));
  for (let j = 0; j < rows; j++) for (let i = 0; i < cols; i++) {
    const x = (i - margin) * cell, y = (j - margin) * cell;
    let v = .15 * Math.sin(x * .004 + t * .0002) * Math.cos(y * .005 - t * .00015);
    for (const c of centers) { const dx = x - c.x, dy = y - c.y; v += c.w * Math.exp(-(dx * dx + dy * dy) / c.r2); }
    field[j * cols + i] = v;
  }
  return { X: cols, Y: rows, f: field, margin };
}
// The same field behind the widget's field interface (see orbits.mjs): setTime, then sample.
function makeBlobField() {
  let t = 0;
  return {
    range: [-0.6, 0.9],
    setTime(tMs) { t = tMs; },
    sample(w, h, cell, out, margin = 0) { return sampleField(w, h, cell, t, out, margin); },
  };
}
return { BLOBS, gridDims, sampleField, makeBlobField };
})();

// ---- src/odacc2d.mjs ----
__m["src/odacc2d.mjs"] = (() => {
// MSCEER on-demand accurate 2D gradient in plain JS (typed arrays, allocation-light).
// Gives bit-identical gradients to OnDemandAccurate2d (see test/parity_cpp.mjs); the readable
// line-for-line port it is checked against is test/reference/odacc2d_reference.mjs.
// Port of MSCEER tools/ondemandaccurate2d: CLS -> dispatch numeric lines from critical saddles
// -> digitize into restriction labels -> constrained CLS on touched lower stars -> retrace V-paths.
// Non-periodic grid. Cell id = cx + cy*MX on the doubled grid, MX = 2X-1, dim = (cx&1)+(cy&1).
const fr = Math.fround;
const EV = { NONE: 0, OUT_OF_VOXEL: 1, OVER_MAX_ITERATIONS: 2, LOW_GRADIENT: 3, HIT_EXTREMUM: 4, HIT_PREASSIGNED: 5, OTHER: 6 };

// scratch for one lower-star subset (at most 9 cells)
const S_ID = new Int32Array(9), S_CX = new Int32Array(9), S_CY = new Int32Array(9), S_DIM = new Int8Array(9);
const S_PAIR = new Int32Array(9), S_PAIRED = new Uint8Array(9), S_MISS = new Int32Array(9);
const BY0 = new Int32Array(9), BY1 = new Int32Array(9), BY2 = new Int32Array(9), BY = [BY0, BY1, BY2];
const BYN = new Int32Array(3), CAND = new Int32Array(9);
// scratch for one star (at most 9 cells)
const T_ID = new Int32Array(9), T_CX = new Int32Array(9), T_CY = new Int32Array(9), T_KEY = new Int32Array(9), KEYS = new Int32Array(9);

class OnDemandAccurate2D {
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
return { EV, OnDemandAccurate2D };
})();

// ---- src/skeleton.mjs ----
__m["src/skeleton.mjs"] = (() => {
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
const { EV } = __m["src/odacc2d.mjs"];
const NEAR = 2;          // a line point is "on" the V-path if a V-path cell is within NEAR doubled units (1 grid cell)
const MIN_SPACING = 0.2; // thin polylines to this spacing (grid units)
const STEP = 0.5;        // resampling spacing for smoothing (grid units): one V-path step
const BLEND = 2;         // numeric points within this arc length of a seam are smoothed too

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
function resample(pts, step) {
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
function laplacian(pts, fixed, rounds) {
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
function buildSkeleton(m, opts = {}) {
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
return { STEP, BLEND, resample, laplacian, buildSkeleton };
})();

// ---- src/simplify.mjs ----
__m["src/simplify.mjs"] = (() => {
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
const { resample, laplacian, STEP, BLEND } = __m["src/skeleton.mjs"];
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

function simplify(m, sk, { persistence = 0, smooth = 20 } = {}) {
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
return { simplify };
})();

// ---- apps/background/contours.mjs ----
__m["apps/background/contours.mjs"] = (() => {
// Animated Morse-Smale background for a <canvas>: contour lines of a drifting field, its critical
// points, and the separatrices of its Morse-Smale complex, computed every frame with MSCEER's
// on-demand accurate gradient (src/odacc2d.mjs) and drawn from the numeric lines (src/skeleton.mjs).
//
//   import { mountContours } from './contours.mjs';
//   const widget = mountContours(canvas, { cell: 14 });   // widget.setOptions({...}); widget.destroy();
//
// The field is any object with setTime(ms) and sample(w, h, cell, out, margin) (src/fields/):
// the drifting blobs by default, or the orbiting blobs of src/fields/orbits.mjs.
// The field is sampled with a margin of extra cells around the canvas so the domain edge, where
// lines are not traced, stays off-screen.
const { makeBlobField, gridDims } = __m["src/fields/blobs.mjs"];
const { OnDemandAccurate2D } = __m["src/odacc2d.mjs"];
const { buildSkeleton } = __m["src/skeleton.mjs"];
const { simplify } = __m["src/simplify.mjs"];
const PARAMS = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const LEVELS = 16;

function mountContours(canvas, options = {}) {
  const opt = { cell: 14, margin: 8, strength: 1, speed: 1, fps: 25, smooth: 20, persistence: 0.01, edgeArcs: true, debug: false, hideNew: false, showBlobs: false, paused: false, time: null, onStats: null, ...options };
  if (!opt.field) opt.field = makeBlobField();
  const ctx = canvas.getContext('2d');
  const reduceMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  let lastFrame = null, w = 0, h = 0, field = null, running = false, last = 0, raf = 0, frameT = 20000, alive = true;

  function resize() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    w = canvas.clientWidth; h = canvas.clientHeight;
    canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const [X, Y] = gridDims(w, h, opt.cell, opt.margin);
    field = new Float32Array(X * Y);
  }

  function drawContours(F) {
    const { X, Y, f } = F, cell = opt.cell, off = -opt.margin * cell;
    const [lo, hi] = opt.field.range || [-0.6, 0.9];
    ctx.lineWidth = 1.2;
    for (let k = 0; k < LEVELS; k++) {
      const iso = lo + (k / (LEVELS - 1)) * (hi - lo), warm = k / (LEVELS - 1);
      ctx.strokeStyle = `rgba(${150 + 105 * warm | 0},${180 - 140 * warm | 0},${230 - 170 * warm | 0},${(0.10 + 0.30 * warm) * opt.strength})`;
      ctx.beginPath();
      for (let j = 0; j < Y - 1; j++) for (let i = 0; i < X - 1; i++) {
        const a = f[i + j * X], b = f[i + 1 + j * X], c = f[i + 1 + (j + 1) * X], d = f[i + (j + 1) * X];
        const code = (a > iso) | ((b > iso) << 1) | ((c > iso) << 2) | ((d > iso) << 3);
        if (code === 0 || code === 15) continue;
        const x = off + i * cell, y = off + j * cell, t = (p, q) => (iso - p) / (q - p);
        const T = [x + cell * t(a, b), y], R = [x + cell, y + cell * t(b, c)], B = [x + cell * t(d, c), y + cell], L = [x, y + cell * t(a, d)];
        const seg = (p, q) => { ctx.moveTo(p[0], p[1]); ctx.lineTo(q[0], q[1]); };
        // ambiguous cells split by the cell-centre value
        const mid = (a + b + c + d) / 4 > iso;
        switch (code) {
          case 1: case 14: seg(L, T); break;
          case 2: case 13: seg(T, R); break;
          case 3: case 12: seg(L, R); break;
          case 4: case 11: seg(R, B); break;
          case 6: case 9: seg(T, B); break;
          case 7: case 8: seg(L, B); break;
          case 5: if (mid) { seg(L, B); seg(T, R); } else { seg(L, T); seg(R, B); } break;
          case 10: if (mid) { seg(L, T); seg(R, B); } else { seg(T, R); seg(L, B); } break;
        }
      }
      ctx.stroke();
    }
  }

  function drawSkeleton(m, sk, t) {
    const cell = opt.cell, off = -opt.margin * cell, px = (g) => off + g * cell;
    // display only: critical cells that constrained CLS created (not critical in the first CLS gradient)
    const isNew = (c) => m.firstPair[c.cell] !== c.cell;
    if (opt.debug) {                                      // V-path cells and raw numeric lines
      ctx.fillStyle = 'rgba(255,255,255,0.10)';
      for (const a of m.separatrices()) for (const c of a.cells) ctx.fillRect(px((c % m.MX) / 2) - 2, px(((c / m.MX) | 0) / 2) - 2, 4, 4);
      ctx.lineWidth = 0.8; ctx.strokeStyle = 'rgba(250,204,21,0.35)'; ctx.beginPath();
      for (const l of m.lines) { ctx.moveTo(px(l.pts[0][0]), px(l.pts[0][1])); for (const p of l.pts) ctx.lineTo(px(p[0]), px(p[1])); }
      ctx.stroke();
    }
    ctx.lineCap = 'round'; ctx.lineJoin = 'round';
    for (const asc of [true, false]) {
      ctx.lineWidth = asc ? 1.8 : 1.4;
      ctx.setLineDash(asc ? [] : [4, 5]);
      ctx.strokeStyle = asc ? `rgba(252,165,165,${0.85 * opt.strength})` : `rgba(147,197,253,${0.7 * opt.strength})`;
      ctx.beginPath();
      for (const a of sk.arcs) {
        if (a.asc !== asc) continue;
        // saddles at the domain edge (out in the margin) are artifacts of cutting the field off;
        // no lines are traced there, so their arcs would be bare V-path staircases
        if (!opt.edgeArcs && sk.crit[a.saddle].nearEdge) continue;
        if (opt.hideNew && isNew(sk.crit[a.saddle])) continue;
        const p = a.pts; ctx.moveTo(px(p[0]), px(p[1]));
        for (let i = 2; i < p.length; i += 2) ctx.lineTo(px(p[i]), px(p[i + 1]));
      }
      ctx.stroke();
    }
    ctx.setLineDash([]);
    const pulse = 1 + 0.2 * Math.sin(t * 0.003);
    for (const c of sk.crit) {
      if (c.alive === false) continue;
      if (c.nearEdge) continue;
      if (opt.hideNew && isNew(c)) continue;
      const x = px(c.x), y = px(c.y);
      if (x < -20 || y < -20 || x > w + 20 || y > h + 20) continue;
      const rgb = c.index === 2 ? '239,68,68' : c.index === 0 ? '96,165,250' : '255,255,255';
      const r = c.index === 1 ? 4 : 5 * pulse;
      const glow = ctx.createRadialGradient(x, y, 0, x, y, r * 4);
      glow.addColorStop(0, `rgba(${rgb},${0.5 * opt.strength})`); glow.addColorStop(1, `rgba(${rgb},0)`);
      ctx.fillStyle = glow; ctx.beginPath(); ctx.arc(x, y, r * 4, 0, 2 * Math.PI); ctx.fill();
      ctx.fillStyle = `rgba(${rgb},${0.95 * opt.strength})`; ctx.beginPath();
      if (c.index === 1) { ctx.moveTo(x, y - r); ctx.lineTo(x + r, y); ctx.lineTo(x, y + r); ctx.lineTo(x - r, y); ctx.closePath(); }
      else ctx.arc(x, y, r, 0, 2 * Math.PI);
      ctx.fill();
    }
  }

  function drawBlobs(blobs) {                             // centres: ring radius = sigma, + bump / - pit
    const u = 0.5 * Math.max(w, h);
    ctx.lineWidth = 1;
    for (const b of blobs) {
      const x = 0.5 * w * (1 + b.x), y = 0.5 * h * (1 + b.y), a = Math.abs(b.w);
      const rgb = b.w >= 0 ? '252,165,165' : '147,197,253';
      ctx.strokeStyle = `rgba(${rgb},${0.15 + 0.35 * a})`; ctx.setLineDash([2, 4]);
      ctx.beginPath(); ctx.arc(x, y, b.sigma * u, 0, 2 * Math.PI); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = `rgba(${rgb},${0.4 + 0.6 * a})`; ctx.lineWidth = 2; ctx.beginPath();
      ctx.moveTo(x - 5, y); ctx.lineTo(x + 5, y); if (b.w >= 0) { ctx.moveTo(x, y - 5); ctx.lineTo(x, y + 5); }
      ctx.stroke(); ctx.lineWidth = 1;
    }
  }

  function draw(t) {
    const t0 = performance.now();
    opt.field.setTime(t);
    const F = opt.field.sample(w, h, opt.cell, field, opt.margin);
    const t1 = performance.now();
    const m = new OnDemandAccurate2D(F.X, F.Y, F.f, PARAMS).run();
    const full = buildSkeleton(m, { smooth: opt.smooth });
    const sk = opt.persistence > 0 ? simplify(m, full, { persistence: opt.persistence, smooth: opt.smooth }) : full;
    lastFrame = { t, m, sk, F };
    const t2 = performance.now();
    ctx.clearRect(0, 0, w, h);
    drawContours(F);
    drawSkeleton(m, sk, t);
    if (opt.showBlobs && opt.field.blobs) drawBlobs(opt.field.blobs());
    const t3 = performance.now();
    if (opt.onStats) opt.onStats({ t, grid: [F.X, F.Y], sample: t1 - t0, msc: t2 - t1, draw: t3 - t2, crit: sk.crit.filter((c) => c.alive !== false).length, arcs: sk.arcs.length, cancelled: sk.cancelled ?? 0 });
  }

  function loop(now) {
    if (!running || !alive) return;
    if (opt.paused) last = now;
    else {
      // frame rate and simulation speed are independent: speed scales the time each frame advances
      const interval = 1000 / opt.fps;
      if (now - last >= interval - 2) { frameT += (now - last > 200 ? interval : now - last) * opt.speed; last = now; draw(opt.time ?? frameT); }
    }
    raf = requestAnimationFrame(loop);
  }

  resize(); draw(opt.time ?? frameT);
  const onResize = () => { resize(); draw(opt.time ?? frameT); };
  window.addEventListener('resize', onResize);
  let io = null;
  if (!reduceMotion) {
    io = new IntersectionObserver(([e]) => { running = e.isIntersecting; if (running) { last = performance.now(); raf = requestAnimationFrame(loop); } });
    io.observe(canvas);
  }
  return {
    setOptions(o) { const re = 'cell' in o || 'margin' in o; Object.assign(opt, o); if (re) resize(); draw(opt.time ?? frameT); },
    inspect() { return lastFrame; },   // last frame's field, gradient and skeleton (debugging)
    destroy() { alive = false; cancelAnimationFrame(raf); window.removeEventListener('resize', onResize); if (io) io.disconnect(); },
  };
}
return { mountContours };
})();

// ---- src/fields/orbits.mjs ----
__m["src/fields/orbits.mjs"] = (() => {
// Animated scalar field: Gaussian blobs whose centres orbit each other.
//
// The centres are point masses under softened mutual gravity plus a weak spring that tethers
// them to the canvas centre, integrated with leapfrog at a fixed step, so they swing around
// each other, wander past the canvas edge and come back. Each blob's weight oscillates
// smoothly between positive and negative (a bump that becomes a pit and back), and its
// sigma breathes on its own period. A tiny fixed tilt keeps the field free of exact
// plateaus where every blob has decayed to zero.
//
// Positions live in normalized units: the canvas is [-1, 1] on both axes, so orbits are
// stretched to the canvas's aspect. Sigmas are in units of half the longer side. The state
// does not depend on canvas size or grid resolution.
//
//   const field = makeOrbitField({ count: 6, seed: 1 });
//   field.setTime(tMs);                                   // steps the simulation forward (replays if t goes back)
//   const F = field.sample(w, h, cell, out, margin);      // { X, Y, f, margin }, f is Float32Array, x fastest
//   field.set({ gravity: 1.5 });                          // live knobs; count/seed restart the orbits
const { gridDims } = __m["src/fields/blobs.mjs"];
const ORBIT_DEFAULTS = {
  count: 15,       // number of blobs
  seed: 1,         // initial positions, velocities and phases
  gravity: 4,      // strength of the mutual pull (0 = only the tether)
  tether: 0.34,    // spring constant pulling every centre toward the canvas centre
  size: 0.8,       // scales every sigma
  pulse: 4,        // scales how fast weights and sigmas vary
  tilt: 0.003,     // tiny linear ramp so far-away regions are never exactly flat
};

const H = 1 / 120;              // integration step, simulation seconds
const SOFT2 = 0.15 * 0.15;      // gravitational softening squared
const SIGMA0 = 0.28;            // base sigma, normalized units
const W_PERIOD = 16, S_PERIOD = 11;   // mean seconds per weight / sigma cycle at pulse = 1

function rng(seed) {             // mulberry32
  let a = seed >>> 0;
  return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}

function makeOrbitField(params = {}) {
  const p = { ...ORBIT_DEFAULTS, ...params };
  let n, x, y, vx, vy, ax, ay, wPh, wRate, sPh, sRate, sBase, simT, origin;
  let x0, y0, wPh0, sPh0, alpha = 1;   // state one step back, and where tMs falls between the two

  function accel() {
    const G = 0.25 * p.gravity / n, k = p.tether;
    for (let i = 0; i < n; i++) { ax[i] = -k * x[i]; ay[i] = -k * y[i]; }
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      const dx = x[j] - x[i], dy = y[j] - y[i], r2 = dx * dx + dy * dy + SOFT2, s = G / (r2 * Math.sqrt(r2));
      ax[i] += s * dx; ay[i] += s * dy; ax[j] -= s * dx; ay[j] -= s * dy;
    }
  }

  function restart(tOrigin) {
    const r = rng(p.seed * 7919 + p.count);
    n = Math.max(1, Math.round(p.count));
    [x, y, vx, vy, ax, ay, wPh, wRate, sPh, sRate, sBase] = Array.from({ length: 11 }, () => new Float64Array(n));
    for (let i = 0; i < n; i++) {
      const rad = 0.25 + 0.7 * Math.sqrt(r()), th = 2 * Math.PI * (i + 0.6 * r()) / n;
      x[i] = rad * Math.cos(th); y[i] = rad * Math.sin(th);
      // alternate signs at the start so there are pits and bumps from the first frame
      wPh[i] = Math.PI * (i & 1) + Math.PI / 2 + (r() - 0.5) * 1.2;
      wRate[i] = 2 * Math.PI / W_PERIOD * (0.6 + 0.8 * r());
      sPh[i] = 2 * Math.PI * r();
      sRate[i] = 2 * Math.PI / S_PERIOD * (0.6 + 0.8 * r());
      sBase[i] = 0.7 + 0.6 * r();
    }
    // near-circular start: tangential speed that balances the inward pull, most bodies turning the same way
    accel();
    let mvx = 0, mvy = 0;
    for (let i = 0; i < n; i++) {
      const rr = Math.hypot(x[i], y[i]) || 1e-9, inward = -(ax[i] * x[i] + ay[i] * y[i]) / rr;
      const v = Math.sqrt(Math.max(0, rr * inward)) * (0.85 + 0.3 * r()), dir = r() < 0.8 ? 1 : -1;
      vx[i] = -dir * v * y[i] / rr; vy[i] = dir * v * x[i] / rr;
      mvx += vx[i] / n; mvy += vy[i] / n;
    }
    for (let i = 0; i < n; i++) { vx[i] -= mvx; vy[i] -= mvy; }
    simT = 0; origin = tOrigin;
    x0 = x.slice(); y0 = y.slice(); wPh0 = wPh.slice(); sPh0 = sPh.slice(); alpha = 1;
  }

  function step() {
    x0.set(x); y0.set(y); wPh0.set(wPh); sPh0.set(sPh);
    for (let i = 0; i < n; i++) { vx[i] += 0.5 * H * ax[i]; vy[i] += 0.5 * H * ay[i]; x[i] += H * vx[i]; y[i] += H * vy[i]; }
    accel();
    for (let i = 0; i < n; i++) {
      vx[i] += 0.5 * H * ax[i]; vy[i] += 0.5 * H * ay[i];
      wPh[i] += H * p.pulse * wRate[i]; sPh[i] += H * p.pulse * sRate[i];
    }
    simT += H;
  }

  restart(0);
  let lastT = 0;
  let rowBuf = new Float64Array(0), colBuf = new Float64Array(0);

  return {
    params: p,
    range: [-0.9, 0.9],   // contour range: weights swing between -1 and 1
    /** Advance to wall time tMs (ms). Going backwards replays from the last restart. The
     *  simulation runs at a fixed step; what is sampled is interpolated between the two steps
     *  around tMs, so slow speeds still move a little every frame. */
    setTime(tMs) {
      lastT = tMs;
      const target = Math.max(0, (tMs - origin) / 1000);
      if (target < simT - H - 1e-9) restart(origin);
      while (simT < target - 1e-12) step();
      alpha = simT > 0 ? 1 - (simT - target) / H : 1;
    },
    /** Change knobs. count or seed restart the orbits from the current time. */
    set(o) {
      const re = ('count' in o && Math.round(o.count) !== n) || ('seed' in o && o.seed !== p.seed);
      Object.assign(p, o);
      if (re) restart(lastT);
    },
    /** Current blobs: centre (normalized), weight in [-1, 1], sigma (normalized). */
    blobs() {
      const a = alpha, L = (u0, u, i) => u0[i] + a * (u[i] - u0[i]);
      return Array.from({ length: n }, (_, i) => ({ x: L(x0, x, i), y: L(y0, y, i), w: Math.sin(L(wPh0, wPh, i)), sigma: SIGMA0 * p.size * sBase[i] * (1 + 0.35 * Math.sin(L(sPh0, sPh, i))) }));
    },
    sample(w, h, cell, out, margin = 0) {
      const [cols, rows] = gridDims(w, h, cell, margin);
      const f = out && out.length === cols * rows ? out : new Float32Array(cols * rows);
      const u = 0.5 * Math.max(w, h), cx = 0.5 * w, cy = 0.5 * h;
      if (rowBuf.length < n * cols) rowBuf = new Float64Array(n * cols);
      if (colBuf.length < n * rows) colBuf = new Float64Array(n * rows);
      // Gaussians are separable: one exp per blob per column and per row, then products
      const bl = this.blobs();
      for (let b = 0; b < n; b++) {
        const { x: bx, y: by, w: bw, sigma } = bl[b], inv = 1 / (2 * (sigma * u) ** 2);
        const px = cx + bx * cx, py = cy + by * cy;
        for (let i = 0; i < cols; i++) { const d = (i - margin) * cell - px; rowBuf[b * cols + i] = bw * Math.exp(-d * d * inv); }
        for (let j = 0; j < rows; j++) { const d = (j - margin) * cell - py; colBuf[b * rows + j] = Math.exp(-d * d * inv); }
      }
      const tilt = p.tilt / u;
      for (let j = 0; j < rows; j++) {
        const yy = (j - margin) * cell;
        for (let i = 0; i < cols; i++) {
          let v = tilt * ((i - margin) * cell + 0.7 * yy);
          for (let b = 0; b < n; b++) v += rowBuf[b * cols + i] * colBuf[b * rows + j];
          f[j * cols + i] = v;
        }
      }
      return { X: cols, Y: rows, f, margin };
    },
  };
}
return { ORBIT_DEFAULTS, makeOrbitField };
})();

// ---- apps/background/embed.mjs ----
__m["apps/background/embed.mjs"] = (() => {
// Entry point for embedding the animated Morse-Smale background in another site.
// tools/build_embed.mjs bundles this file and everything it imports into one classic script,
// dist/msceer-background.js, which defines window.MSCEERBackground.
//
//   MSCEERBackground.mount(canvas, { strength: 1 });   // returns { setOptions, inspect, destroy }
//
// The defaults are the settings chosen on apps/background/index.html: orbiting blobs, persistence
// simplification, heavy smoothing of staircase arcs, 60 fps at a slow simulation speed.
const { mountContours } = __m["apps/background/contours.mjs"];
const { makeOrbitField } = __m["src/fields/orbits.mjs"];
const VERSION = '0.1.0';

const DEFAULTS = {
  cell: 'auto',        // px per grid cell; 'auto' picks the finest of CELLS that keeps the grid under MAX_VERTICES
  strength: 1,         // opacity multiplier for everything drawn
  speed: 0.04,         // simulation seconds per wall-clock second
  fps: 60,             // redraws per second while the canvas is on screen
  persistence: 0.04,   // cancel saddle-extremum pairs below this persistence
  smooth: 63,          // rounds of (1,2,1)/4 smoothing on staircase parts of arcs
  orbits: { count: 15, gravity: 4, tether: 0.34, size: 0.8, pulse: 4, seed: 1 },
};

const CELLS = [8, 10, 12, 14, 16, 20, 24];
const MAX_VERTICES = 27000;   // about 10 ms per frame on a 2024 desktop
const MARGIN_PX = 112;        // field sampled this far beyond each canvas edge

function autoCell(w, h) {
  for (const c of CELLS) {
    const m = Math.ceil(MARGIN_PX / c), X = Math.ceil(w / c) + 1 + 2 * m, Y = Math.ceil(h / c) + 1 + 2 * m;
    if (X * Y <= MAX_VERTICES) return c;
  }
  return CELLS[CELLS.length - 1];
}

function mount(canvas, options = {}) {
  const o = { ...DEFAULTS, ...options, orbits: { ...DEFAULTS.orbits, ...(options.orbits || {}) } };
  const field = makeOrbitField(o.orbits);
  const pick = () => (o.cell === 'auto' ? autoCell(canvas.clientWidth || 1, canvas.clientHeight || 1) : o.cell);
  let cell = pick();
  const widget = mountContours(canvas, {
    cell, margin: Math.ceil(MARGIN_PX / cell), field,
    strength: o.strength, speed: o.speed, fps: o.fps, persistence: o.persistence, smooth: o.smooth,
  });
  // with cell 'auto', re-pick the cell size when the canvas changes size
  const onResize = () => {
    if (o.cell !== 'auto') return;
    const c = pick();
    if (c !== cell) { cell = c; widget.setOptions({ cell, margin: Math.ceil(MARGIN_PX / cell) }); }
  };
  window.addEventListener('resize', onResize);
  return {
    setOptions(opts) {
      if (opts.orbits) field.set(opts.orbits);
      const { orbits, ...rest } = opts;
      if ('cell' in rest) { o.cell = rest.cell; cell = pick(); rest.cell = cell; rest.margin = Math.ceil(MARGIN_PX / cell); }
      widget.setOptions(rest);
    },
    inspect: widget.inspect,
    destroy() { window.removeEventListener('resize', onResize); widget.destroy(); },
  };
}
return { VERSION, DEFAULTS, mount };
})();

global.MSCEERBackground = __m["apps/background/embed.mjs"];
})(typeof window !== 'undefined' ? window : globalThis);
