// Parity: src/odacc2d.mjs vs the C++ OnDemandAccurate2d tool, cell by cell, on frames of the blobs field.
// Compares the plain CLS gradient (needASC1 = needDSC1 = 0) and the accurate gradient (both = 1).
// usage: node test/parity_cpp.mjs [path/to/OnDemandAccurate2d.exe]
//   (or set MSCEER_ODA2D_EXE; otherwise the newest build_*/ondemandaccurate2d/Release/OnDemandAccurate2d.exe)
// The C++ is run single-threaded: with threads, which line labels a cell first depends on scheduling.
import { execFileSync } from 'node:child_process';
import { writeFileSync, readFileSync, mkdtempSync, rmSync, readdirSync, existsSync, statSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { tmpdir } from 'node:os';
import { fileURLToPath } from 'node:url';
import { sampleField } from '../src/fields/blobs.mjs';
import { OnDemandAccurate2D } from '../src/odacc2d.mjs';

const P = { errorThreshold: 1e-5, gradientThreshold: 1e-7, iterationLimit: 2000 };
const CASES = [[1440, 800, 14], [1440, 800, 8], [653, 653, 14]];
const TIMES = [20000, 31000, 47000, 63000, 79000];

function findExe() {
  if (process.argv[2]) return process.argv[2];
  if (process.env.MSCEER_ODA2D_EXE) return process.env.MSCEER_ODA2D_EXE;
  const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
  const found = readdirSync(root).filter((d) => d.startsWith('build'))
    .map((d) => join(root, d, 'ondemandaccurate2d', 'Release', 'OnDemandAccurate2d.exe')).filter(existsSync)
    .sort((a, b) => statSync(b).mtimeMs - statSync(a).mtimeMs);
  return found[0];
}
// .grad bitfield (MSVC, LSB first): assigned:1 flag:1 pair:3 ldir:3; pair 7 = critical, else 0:+x 1:-x 2:+y 3:-y
function decode(buf, X) {
  const MX = 2 * X - 1, off = [1, -1, MX, -MX], out = new Int32Array(buf.length);
  for (let c = 0; c < buf.length; c++) { const code = (buf[c] >> 2) & 7; out[c] = code === 7 ? c : c + off[code]; }
  return out;
}
const countDiff = (a, b) => { let d = 0; for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) d++; return d; };

const exe = findExe();
if (!exe || !existsSync(exe)) { console.log('OnDemandAccurate2d.exe not found: build the OnDemandAccurate2d target or pass its path. Skipping.'); process.exit(0); }
const dir = mkdtempSync(join(tmpdir(), 'msceer-web-parity-'));
let bad = 0;
try {
  for (const [W, H, CELL] of CASES) for (const t of TIMES) {
    const { X, Y, f } = sampleField(W, H, CELL, t);
    const raw = join(dir, `frame_${W}x${H}_${CELL}_${t}.raw`);
    writeFileSync(raw, Buffer.from(f.buffer));
    const run = (asc, dsc) => {
      try { execFileSync(exe, [X, Y, raw, P.errorThreshold, P.gradientThreshold, P.iterationLimit, asc, dsc, 0, 1].map(String), { cwd: dir, stdio: 'pipe' }); }
      catch (e) { if (e.status !== 1) throw e; }   // the tool's main() returns 1 on success
      return decode(readFileSync(raw + '.grad'), X);
    };
    const base = run(0, 0), fin = run(1, 1);
    const m = new OnDemandAccurate2D(X, Y, f, P).run();
    const d0 = countDiff(m.firstPair, base), d1 = countDiff(m.pair, fin);
    if (d0 || d1) bad++;
    console.log(`${W}x${H} @${CELL}px t=${t} (${X}x${Y}, ${m.N} cells): CLS ${d0} cells differ, accurate ${d1} cells differ, ${m.lines.length} lines`);
  }
} finally { rmSync(dir, { recursive: true, force: true }); }
console.log(`${CASES.length * TIMES.length} frames, ${bad} with differences (exe: ${exe})`);
process.exitCode = bad ? 1 : 0;
