// Entry point for embedding the animated Morse-Smale background in another site.
// tools/build_embed.mjs bundles this file and everything it imports into one classic script,
// dist/msceer-background.js, which defines window.MSCEERBackground.
//
//   MSCEERBackground.mount(canvas, { strength: 1 });   // returns { setOptions, inspect, destroy }
//
// The defaults are the settings chosen on apps/background/index.html: orbiting blobs, persistence
// simplification, heavy smoothing of staircase arcs, 60 fps at a slow simulation speed.
import { mountContours } from './contours.mjs';
import { makeOrbitField } from '../../src/fields/orbits.mjs';

export const VERSION = '0.1.0';

export const DEFAULTS = {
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

export function mount(canvas, options = {}) {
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
