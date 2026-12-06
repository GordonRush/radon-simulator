# CLAUDE.md

Guidance for working on this repo.

## What this is

A static, dependency-free browser simulator of sub-slab radon mitigation for one specific house. See README.md for the user-facing description and MODEL.md for the equations. Keep MODEL.md in sync when the physics or constants change.

- `model.js` is the physics engine. It is a UMD-style IIFE: it exports with `module.exports` in Node and sets `window.RadonModel` in a browser. Keep it free of DOM code.
- `optimize.js` is the option D search: a generator `search(o)` that yields progress after each model run. The same file is the Web Worker script, sets `window.RadonOptimize` in a page (with `runSliced` as the main-thread fallback) and is a CommonJS module in Node. Search runs set `cgTol: 1e-10` (the model's default is 1e-20) and use `steady(25)`.
- `index.html` holds the whole UI: CSS, markup and one inline `<script>`. It draws the plan-view maps and the chart on `<canvas>`.

There is no build, bundler or test framework. To check model changes, write a small Node script that `require('./model.js')` and prints `metrics()`.

## The real house (do not "fix" these into generic defaults)

- Geometry comes from the user's ground-floor plan (main block 24.2 ft wide, 53.7 ft on the north wall and 65.0 ft on the south, with a slanted east wall; an angled addition 18.5 × 26.7 ft built out from that wall). Three slabs, all 4 in thick over clay and sand soil, at these depths below the ground floor:
  - slab-on-grade wing at the west end (12.2 ft of the main block): 8 in
  - basement (rest of the main block): 80 in
  - crawlspace under the angled addition: 56 in
- The basement is poorly sealed to outside air. The 20 pCi/L reading is in the basement.
- Existing system (option A, "Current setup"): a slab suction pipe with an inline fan and a sump fan on a loosely sealed cap, in the two west corners of the basement. Which corner holds which is not confirmed; defaults are `sumpCorner: 'll'` (south-west) and `pipeCorner: 'ul'` (north-west).
- With the window and door closed, this setup measures about 20 pCi/L.
- Not known and set by assumption: how freely the crawlspace trades air with the basement (`crawlMixAch`, default 2/h, a slider).
- The sump never moves. Only the slab pipe(s) move.
- The sump is 18 in deep, with concrete sides and a soil bottom that is usually under water.
- The user's best fix so far is opening a window and a door on opposite walls.
- Option B defaults to two movable slab pipes on one fan through a manifold (`twoPipes`), starting at (28, 12) and (44, 12) ft in the basement.
- Option C defaults to a single movable slab pipe in the middle of the basement (`middle`, at (36, 12) ft).
- `bsmtCrawl` manifolds a basement pipe and a crawlspace pipe onto one fan.
- Option D (`optimal`, hidden from the A–C menus) is placed by `optimize.js`: two pits, each on its own fan (systems `'new'` and `'new2'`), sump fan unchanged. With defaults it finds (19.1, 11.9) in the basement and (60.9, 10.9) in the crawlspace, about 0.5 pCi/L everywhere. The search re-runs when its inputs change, keyed by a JSON string of them; clicks on D's map are ignored.
- The options are listed in `KEYS`; each has its own entry in `sc` and its own color token (`--a`, `--b`, `--c`, `--d`). The panels sit in a 2 × 2 grid.

## Model conventions

- Internally SI units. Concentrations are in pCi/L. The UI shows ft, in WC and cfm. Use the constants `FT`, `PA_PER_INWC` and `M3S_PER_CFM` to convert.
- Positions are world ft from the north-west outer corner of the main block: x east, y south. The crawlspace reaches about x = 82 and y = −8. `geometry(p)` gives the zone outlines; `basementCorner(p, c, off)` gives corner positions.
- The grid is 1 ft cells covering the footprint plus a 10 ft margin, 102 × 53 cells. `g.zone` marks each cell: 0 outside, `Z_BSMT` 1, `Z_CRAWL` 2, `Z_SLAB` 3 (the wing). `g.x0`, `g.y0` are the cell indices of the world origin, so canvas x = (g.x0 + x) × cell.
- Each slab feeds its own air space: `Cz = [basement, crawlspace, ground floor]`; `Cin` is a getter for `Cz[0]`. `Pref` per cell is the pressure of the space above it.
- Scenario config is `{ systems: [...] }`. Each system has its own fan:
  - `{type:'pit', x, y, r?}` is one suction pit.
  - `{type:'pit', pits:[{x,y},...]}` is several pits on one manifolded fan, all held at the same suction.
  - `{type:'sump'}` is the fan on the capped sump.
- Pressure is linear in fan suction, so `updateFlowField` stores one basis field per system. It then solves the fan operating points together: bisection on each fan curve against its system curve, wrapped in Gauss-Seidel across fans.
- Calibration relies on the model being linear in concentration. `calibrate()` sets deep soil-gas radon `cInf` so that the baseline config's basement reads `p.target`.
- `makeBaseline(p, cfg)` builds the calibrated steady state. `cloneScenario(base, cfg, pOverride)` copies its state and applies a new config or parameters at the change point.
- Page timeline: house closed from −12 h, baseline test 0–48 h, change at 48 h, retest 120–168 h, time step 10 min. Changing one option re-runs it from the hour-48 snapshot.

## Page conventions

- Options live in the `OPTIONS` table in `index.html`. `sysOf()` maps the system names `'sump'`, `'corner'`, `'manifold'`, `'new'` and `'new2'` to model systems. `scenParams()` applies per-option overrides: ventilation ACH and stack pressure, and sealing the cap when the pipe moves.
- Colors come from the CSS theme tokens and must work in light and dark mode. The series palette was checked with the dataviz validator, so re-validate it if you change it.
- Fonts are IBM Plex Sans, Plex Sans Condensed and Plex Mono, from Google Fonts.
- Keep hover tooltips on the maps and chart, and keep the results table.

## Publishing

The page is also published as a claude.ai artifact (index.html with model.js and optimize.js as supporting files). The artifact is shared publicly, so every republish is visible to anyone with the link. index.html must stay a complete document (doctype, charset, viewport); the publishing server no longer wraps it. The git remote is https://github.com/GordonRush/radon-simulator.git (branch `main`).
