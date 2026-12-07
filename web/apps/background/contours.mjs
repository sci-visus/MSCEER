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
import { makeBlobField, gridDims } from '../../src/fields/blobs.mjs';
import { OnDemandAccurate2D } from '../../src/odacc2d.mjs';
import { buildSkeleton } from '../../src/skeleton.mjs';
import { simplify } from '../../src/simplify.mjs';

const PARAMS = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const LEVELS = 16;

export function mountContours(canvas, options = {}) {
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
