// src/odacc2d.mjs vs the reference port: identical gradients, labels, lines and arcs on many frames.
// usage: node test/same_as_reference.mjs   (exit code 1 on any difference)
import { sampleField } from '../src/fields/blobs.mjs';
import { OnDemandAccurate2D as Ref } from './reference/odacc2d_reference.mjs';
import { OnDemandAccurate2D as Fast } from '../src/odacc2d.mjs';
const P = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const eqA = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
let bad = 0, n = 0;
for (const [W, H, CELL, MARGIN] of [[1440, 800, 14, 8], [1440, 800, 8, 14], [653, 653, 14, 0], [1440, 800, 14, 0]]) {
  for (let k = 0; k < 60; k++) {
    const t = 20000 + 997 * k, { X, Y, f } = sampleField(W, H, CELL, t, null, MARGIN);
    const a = new Ref(X, Y, f, P).run(), b = new Fast(X, Y, f, P).run(); n++;
    const why = [];
    if (!eqA(a.firstPair, b.firstPair)) why.push('firstPair');
    if (!eqA(a.pair, b.pair)) why.push('pair');
    if (!eqA(a.labels, b.labels)) why.push('labels');
    if (a.lines.length !== b.lines.length || a.lines.some((l, i) => l.code !== b.lines[i].code || l.seedCell !== b.lines[i].seedCell || !eqA(l.pts.flat(), b.lines[i].pts.flat()) || !eqA(l.dline, b.lines[i].dline))) why.push('lines');
    const sa = a.separatrices(), sb = b.separatrices();
    const key = (s) => s.map((x) => `${x.asc}|${x.saddle}|${x.end}|${x.cells.join(',')}`).sort().join(';');
    if (key(sa) !== key(sb)) why.push('arcs');
    if (why.length) { bad++; if (bad < 5) console.log(`${W}x${H}@${CELL} m${MARGIN} t=${t}: differs in ${why}`); }
  }
}
console.log(`${n} frames compared, ${bad} differ`);
process.exitCode = bad ? 1 : 0;
