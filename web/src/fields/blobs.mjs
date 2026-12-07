// Animated scalar field: five drifting Gaussian blobs plus a low ripple (the website hero background),
// sampled on a regular grid as a Float32Array, x fastest. t is time in ms.
export const BLOBS = [
  { ax: .30, ay: .35, fx: .00011, fy: .00017, r: .30, w: 1.0 },
  { ax: .72, ay: .40, fx: .00013, fy: .00009, r: .26, w: .9 },
  { ax: .55, ay: .75, fx: .00008, fy: .00014, r: .34, w: -.8 },
  { ax: .85, ay: .80, fx: .00016, fy: .00012, r: .22, w: .7 },
  { ax: .15, ay: .80, fx: .00010, fy: .00015, r: .24, w: -.6 },
];
export function gridDims(w, h, cell, margin = 0) { return [Math.ceil(w / cell) + 1 + 2 * margin, Math.ceil(h / cell) + 1 + 2 * margin]; }
// margin: extra grid cells on every side, so the canvas is a window onto a larger field
export function sampleField(w, h, cell, t, out, margin = 0) {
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
export function makeBlobField() {
  let t = 0;
  return {
    range: [-0.6, 0.9],
    setTime(tMs) { t = tMs; },
    sample(w, h, cell, out, margin = 0) { return sampleField(w, h, cell, t, out, margin); },
  };
}
