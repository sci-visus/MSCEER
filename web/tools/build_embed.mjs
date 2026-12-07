// Bundle apps/background/embed.mjs and the modules it imports into one dependency-free classic
// script, dist/msceer-background.js, that defines window.MSCEERBackground. No npm packages: each
// module becomes a function scope, its imports become reads from the modules before it.
//
//   node tools/build_embed.mjs            # writes dist/msceer-background.js and prints its SHA-256
//   node tools/build_embed.mjs --check    # exit 1 if dist/ is not what the sources build to
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, resolve, relative } from 'node:path';
import { fileURLToPath } from 'node:url';

// sources are read with LF line ends, so the bundle is the same bytes on every checkout
const read = (file) => readFileSync(file, 'utf8').replace(/\r\n/g, '\n');
const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const entry = resolve(root, 'apps/background/embed.mjs');
const out = resolve(root, 'dist/msceer-background.js');

const IMPORT = /^import\s*\{([^}]*)\}\s*from\s*'([^']+)';\s*$/gm;
const EXPORT = /^export\s+(const|let|function|class)\s+([A-Za-z_$][\w$]*)/gm;

// depth-first, so every module comes after the modules it imports
const order = [], seen = new Set();
function visit(file) {
  if (seen.has(file)) return;
  seen.add(file);
  const src = read(file);
  for (const [, , spec] of src.matchAll(IMPORT)) visit(resolve(dirname(file), spec));
  order.push(file);
}
visit(entry);

const id = (file) => relative(root, file).replace(/\\/g, '/');
const parts = order.map((file) => {
  let src = read(file);
  if (/^\s*(import|export)\b(?!\s*(\{[^}]*\}\s*from|const|let|function|class))/m.test(src)) throw new Error(`${id(file)}: import/export form the bundler does not handle`);
  const names = [...src.matchAll(EXPORT)].map((m) => m[2]);
  src = src.replace(IMPORT, (_, list, spec) => {
    const from = id(resolve(dirname(file), spec));
    const binds = list.split(',').map((s) => s.trim()).filter(Boolean).map((s) => s.replace(/\s+as\s+/, ': '));
    return `const { ${binds.join(', ')} } = __m[${JSON.stringify(from)}];`;
  });
  src = src.replace(/^export\s+(?=const|let|function|class)/gm, '');
  return `// ---- ${id(file)} ----\n__m[${JSON.stringify(id(file))}] = (() => {\n${src.trimEnd()}\nreturn { ${names.join(', ')} };\n})();\n`;
});

const license = read(resolve(root, '../LICENSE.txt')).trim().split('\n').map((l) => ` * ${l}`.trimEnd()).join('\n');
const version = read(entry).match(/VERSION = '([^']+)'/)[1];
const bundle = `/*!
 * MSCEER animated Morse-Smale background, v${version}
 * Morse-Smale complex of an animated 2D field, computed every frame with MSCEER's on-demand
 * accurate gradient, persistence simplification and smoothed separatrices. No dependencies.
 * Source: https://github.com/sci-visus/MSCEER/tree/master/web (apps/background/embed.mjs).
 * Built by web/tools/build_embed.mjs; do not edit by hand.
 *
 *   <canvas class="contours"></canvas>
 *   <script src="msceer-background.js"></script>
 *   <script>MSCEERBackground.mount(document.querySelector('canvas.contours'));</script>
 *
${license}
 */
(function (global) {
'use strict';
const __m = {};
${parts.join('\n')}
global.MSCEERBackground = __m[${JSON.stringify(id(entry))}];
})(typeof window !== 'undefined' ? window : globalThis);
`;

const sha = createHash('sha256').update(bundle).digest('hex');
if (process.argv.includes('--check')) {
  let cur = '';
  try { cur = readFileSync(out, 'utf8'); } catch {}
  if (cur !== bundle) { console.log(`${id(out)} is out of date: run node tools/build_embed.mjs`); process.exit(1); }
  console.log(`${id(out)} is up to date (sha256 ${sha})`);
} else {
  mkdirSync(dirname(out), { recursive: true });
  writeFileSync(out, bundle);
  console.log(`wrote ${id(out)}: ${(bundle.length / 1024).toFixed(1)} KiB, ${order.length} modules, sha256 ${sha}`);
}
