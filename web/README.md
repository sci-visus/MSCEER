# MSCEER in the browser

Plain-JavaScript port of MSCEER's 2D **on-demand accurate** gradient (`tools/ondemandaccurate2d`).
It has no dependencies and no build step: ES modules that run in Node and in browsers.

The pipeline:

1. CLS lower-star gradient.
2. Rule-based dispatch of numeric streamlines from the critical saddles.
3. The lines are digitized into restriction labels.
4. Constrained CLS is recomputed on the lower stars the lines touch.
5. V-paths are retraced into separatrices.

It gives the same gradient as the C++ tool, cell for cell.

## Layout

| Path | What |
|---|---|
| `src/odacc2d.mjs` | The implementation (typed arrays). `new OnDemandAccurate2D(X, Y, f, opts).run()`, then `.separatrices()`; `.lines` holds the numeric polylines. |
| `test/reference/odacc2d_reference.mjs` | Readable line-for-line port of the C++; the oracle `src/` is checked against. |
| `src/fields/blobs.mjs` | Animated test field (drifting Gaussian blobs), optionally with a margin of extra cells. |
| `src/fields/orbits.mjs` | Animated field: Gaussian blobs whose centres orbit each other; weights swing between positive and negative, sigmas breathe. |
| `src/skeleton.mjs` | Drawable arcs: sub-cell critical points, numeric lines where they follow the V-path, Laplacian-smoothed V-path elsewhere. |
| `src/simplify.mjs` | Persistence simplification on the arc graph. |
| `apps/background/` | The animated hero background: `contours.mjs` (the widget), `index.html` (demo with knobs), `embed.mjs` (entry with the chosen defaults), `embed-example.html`. |
| `dist/msceer-background.js` | Single-file build of `embed.mjs` for other sites: one classic script, no dependencies, defines `window.MSCEERBackground`. See `apps/background/INTEGRATION.md`. |
| `tools/build_embed.mjs` | Builds `dist/`. `npm test` fails if `dist/` is stale. |
| `test/same_as_reference.mjs` | `src/` vs the reference: gradients, labels, line points and arcs identical on 240 frames. |
| `test/parity_cpp.mjs` | `src/` vs `OnDemandAccurate2d.exe`, every cell, CLS and accurate stages. Skips when the exe isn't built. |
| `bench/bench.mjs` | Per-frame time, reference vs `src/`. |
| `bench/measure.mjs` | How well the numeric lines embed the arcs, and per-frame jumps of drawn arcs vs smoothed staircases. |

```
npm test          # reference, C++ parity (needs the OnDemandAccurate2d target), simplification, dist/ up to date
npm run build     # rebuild dist/msceer-background.js after changing anything it bundles
npm run bench
python serve.py 8138   # then open http://localhost:8138/apps/background/index.html
```

## Behaviour to know about

- **Domain edge.** As in the C++, a line stops as soon as it enters the 1-cell band at the domain edge, so saddles near the edge get no lines. For a moving field, sample a margin of extra cells around the visible region (`sampleField(..., margin)`; 8 cells at 14 px works).
- **Extra critical pairs.** Constrained CLS creates extra critical pairs next to the lines (about 0.36 per frame on the blobs field; bursts of dozens on the orbiting-blobs field). They have tiny persistence, so `src/simplify.mjs` removes them: it cancels saddle-extremum pairs on the arc graph (not the gradient) in order of persistence, below a threshold, and glues the arcs through the cancelled pair. A threshold of 0.005 already does it; `test/simplify_check.mjs` checks the invariants.
- **Parity runs.** The C++ must run single-threaded for parity. With threads, which line labels a cell first depends on scheduling.

## Timing (Node 22, desktop, median per frame)

| Grid | Total |
|---|---|
| 120×75 (1440×800 at 14 px + margin 8) | 1.6 ms |
| 209×129 (8 px + margin 14) | 4.7 ms |
| 64×64 | 0.9 ms |
