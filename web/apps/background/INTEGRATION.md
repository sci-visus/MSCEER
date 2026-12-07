# Putting the MSCEER background on cedmav.org

Instructions for whoever (person or coding agent) maintains the cedmav.org site. These steps
replace the hero background with one that computes a real Morse-Smale complex every frame. It
uses MSCEER's on-demand accurate gradient, persistence simplification and smoothed separatrices.

You vendor one file into the site. Nothing is loaded from GitHub or any other server at run time.

## What you are adding

| | |
|---|---|
| File | `msceer-background.js`: one classic script with no dependencies and no network access, about 57 KiB unminified. |
| Version | 0.1.0, from MSCEER commit `9de0abaecdcc80babfc947cb9914293f1442b877` |
| SHA-256 | `c07f0a2a77390d8636cb9482b4d79d60857c44d7716a5d9ef2ea1aa67a085b16` |
| Pinned download | https://raw.githubusercontent.com/sci-visus/MSCEER/9de0abaecdcc80babfc947cb9914293f1442b877/web/dist/msceer-background.js |
| API | Defines `window.MSCEERBackground` with `mount(canvas, options)`, `DEFAULTS` and `VERSION`. |
| License | BSD-style (MSCEER `LICENSE.txt`). The license is in the file's header comment; keep that comment. |

`mount()` does everything the old `contours(canvas)` function in `main.js` did:
- sizes the canvas for the device pixel ratio, and redraws on window resize;
- animates only while the canvas is on screen (IntersectionObserver);
- draws a single static frame when the visitor has `prefers-reduced-motion` set.

It draws contour lines, maxima (red), minima (blue), saddles (white), and the arcs between them. Ascending arcs are solid and warm, descending arcs dashed and cool.

## Steps (the site is Jekyll; the hero is `<section class="hero"><canvas class="contours" aria-hidden="true">`)

1. **Download the pinned file and check it.** Do not fetch from `master`. Use the commit URL above, so you get exactly the bytes whose hash is listed.

   ```sh
   mkdir -p assets/js/vendor
   curl -fsSL -o assets/js/vendor/msceer-background.js \
     https://raw.githubusercontent.com/sci-visus/MSCEER/9de0abaecdcc80babfc947cb9914293f1442b877/web/dist/msceer-background.js
   echo "c07f0a2a77390d8636cb9482b4d79d60857c44d7716a5d9ef2ea1aa67a085b16  assets/js/vendor/msceer-background.js" | sha256sum -c -
   ```

   If `sha256sum` is missing, use `shasum -a 256` (macOS) or `Get-FileHash -Algorithm SHA256` (PowerShell) and compare the hash by eye. Commit the file to the site's repository. Never point a `<script src>` at raw.githubusercontent.com: it serves `text/plain` with `nosniff`, so browsers refuse to run it. It is also not a CDN.

2. **Load it before `main.js`.** Find where the layout includes `/assets/js/main.js` (a `<script src="/assets/js/main.js" defer>` in `_layouts/` or `_includes/`). Add this line directly before it:

   ```html
   <script src="{{ '/assets/js/vendor/msceer-background.js' | relative_url }}" defer></script>
   ```

   Deferred scripts run in document order, so the background exists by the time `main.js` runs. Match the other script tags if they don't use `relative_url`.

   *Inline instead, if you prefer one request fewer:* paste the whole file into a `<script>` element before `main.js`, or at the top of `main.js` itself. It is a self-contained IIFE, so either works. Keep the header comment.

3. **Mount it in `main.js`.** Near the end of the "Animated topology" section, `main.js` has this line:

   ```js
   document.querySelectorAll('canvas.contours').forEach(contours);
   ```

   Replace it with:

   ```js
   document.querySelectorAll('canvas.contours').forEach((canvas) => {
     if (window.MSCEERBackground) {
       MSCEERBackground.mount(canvas, { strength: parseFloat(canvas.dataset.strength || '1') });
     } else {
       contours(canvas);   // old background, if the vendored file failed to load
     }
   });
   ```

   This keeps the `data-strength` attribute working. Keep the old `contours()` function as the fallback, or delete it and the `else` branch once you are happy.

4. **Check it.**
   - Serve the site (`bundle exec jekyll serve`) and open the home page. The hero should show contours, a few critical points and smooth arcs, moving slowly at about 60 fps. There should be no console errors.
   - With reduced motion turned on in the OS (or emulated in DevTools > Rendering), it shows one still frame.
   - Scroll the hero out of view: CPU use should drop to zero, because it stops when off screen.

5. **Content Security Policy.** If the site has one, the script needs nothing special: no `eval`, no workers, no network, no inline styles. If you inlined it in step 2, the inline `<script>` needs whatever your CSP already requires for inline scripts.

## Options

Pass any of these to `mount(canvas, { ... })`. All are optional; the defaults are the tuned look.

| Option | Default | Meaning |
|---|---|---|
| `strength` | `1` | Opacity multiplier for everything drawn (the existing `data-strength`). |
| `cell` | `'auto'` | Pixels per grid cell. `'auto'` picks the finest of 8/10/12/14/16/20/24 px that keeps the grid at or under about 27k vertices, roughly 10 ms per frame on a desktop. It re-picks when the canvas is resized. Use a number to fix it; larger is cheaper and coarser. |
| `fps` | `60` | Redraws per second while on screen. Lower it (for example to 30) to halve the CPU cost. The motion stays smooth, because speed does not depend on frame rate. |
| `speed` | `0.04` | Simulation seconds per real second. |
| `persistence` | `0.04` | Hides features less significant than this, by cancelling low-persistence saddle-extremum pairs. `0` shows the raw complex. |
| `smooth` | `63` | Rounds of smoothing applied to the parts of arcs that follow the grid. |
| `orbits` | `{ count: 15, gravity: 4, tether: 0.34, size: 0.8, pulse: 4, seed: 1 }` | The moving field: number of blobs, their mutual pull, the pull back to the centre, blob size, how fast blobs swing between positive and negative, and the random layout. |

`mount()` returns `{ setOptions(opts), inspect(), destroy() }`. `setOptions` takes the same keys and applies them live. `destroy()` stops the animation and removes the resize listener, for single-page navigation.

## Cost

On a desktop the whole computation takes about 3–10 ms per frame at 60 fps, depending on canvas size. On a phone the hero is small, so `'auto'` stays at 8 px cells with under 10k vertices. If a low-end device struggles, pass `fps: 30` or a fixed larger `cell`.

## Updating later

New versions are published by committing a rebuilt `web/dist/msceer-background.js` to MSCEER. To update:
1. Take the new commit's SHA and download from `https://raw.githubusercontent.com/sci-visus/MSCEER/<sha>/web/dist/msceer-background.js`.
2. Check the file against the SHA-256 that its `web/apps/background/INTEGRATION.md` lists, and replace the vendored file.
3. Check the `VERSION` line in the header comment.

The source, and a demo page with knobs for every option, live in `web/apps/background/` of the MSCEER repository. Run `python web/serve.py 8138` and open `/apps/background/index.html`.
