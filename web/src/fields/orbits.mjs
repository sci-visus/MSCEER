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
import { gridDims } from './blobs.mjs';

export const ORBIT_DEFAULTS = {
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

export function makeOrbitField(params = {}) {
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
