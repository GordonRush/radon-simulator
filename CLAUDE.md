# CLAUDE.md

Guidance for working on this repo.

## What this is

A static, dependency-free browser simulator of sub-slab radon mitigation for one specific basement. See README.md for the user-facing description and MODEL.md for the equations. Keep MODEL.md in sync when the physics or constants change.

- `model.js` is the physics engine. It is a UMD-style IIFE: it exports with `module.exports` in Node and sets `window.RadonModel` in a browser. Keep it free of DOM code.
- `index.html` holds the whole UI: CSS, markup and one inline `<script>`. It draws the plan-view maps and the chart on `<canvas>`.

There is no build, bundler or test framework. To check model changes, write a small Node script that `require('./model.js')` and prints `metrics()`.

## The real house (do not "fix" these into generic defaults)

- Slab: 24 ft × 60 ft, 4 in thick, over clay and sand soil. The basement is poorly sealed to outside air.
- Existing system (option A, "Current setup"):
  - A slab suction pipe with an inline fan in one corner.
  - A sump fan on a loosely sealed cap, in the opposite corner along the same 24 ft wall.
  - Defaults: `sumpCorner: 'ur'` and `pipeCorner: 'lr'`.
  - With the window and door closed, this setup measures about 20 pCi/L.
- The sump never moves. Only the slab pipe(s) move.
- The sump is 18 in deep, with concrete sides and a soil bottom that is usually under water.
- The user's best fix so far is opening a window and a door on opposite walls.
- Option B defaults to two movable slab pipes on one fan through a manifold (`twoPipes`), starting at (30, 12) and (15, 12) ft.
- Option C defaults to a single movable slab pipe in the middle of the slab (`middle`, at (30, 12) ft).
- The options are listed in `KEYS`; each has its own entry in `sc` and its own color token (`--a`, `--b`, `--c`).

## Model conventions

- Internally SI units. Concentrations are in pCi/L. The UI shows ft, in WC and cfm. Use the constants `FT`, `PA_PER_INWC` and `M3S_PER_CFM` to convert.
- Positions are in ft from the slab's upper-left corner: x runs 0–60 and y runs 0–24.
- The grid is 1 ft cells covering the slab plus a 10 ft margin, 80 × 44 cells.
- Scenario config is `{ systems: [...] }`. Each system has its own fan:
  - `{type:'pit', x, y, r?}` is one suction pit.
  - `{type:'pit', pits:[{x,y},...]}` is several pits on one manifolded fan, all held at the same suction.
  - `{type:'sump'}` is the fan on the capped sump.
- Pressure is linear in fan suction, so `updateFlowField` stores one basis field per system. It then solves the fan operating points together: bisection on each fan curve against its system curve, wrapped in Gauss-Seidel across fans.
- Calibration relies on the model being linear in concentration. `calibrate()` sets deep soil-gas radon `cInf` so that the baseline config reads `p.target`.
- `makeBaseline(p, cfg)` builds the calibrated steady state. `cloneScenario(base, cfg, pOverride)` copies its state and applies a new config or parameters at the change point.
- Page timeline: house closed from −12 h, baseline test 0–48 h, change at 48 h, retest 120–168 h, time step 10 min. Changing one option re-runs it from the hour-48 snapshot.

## Page conventions

- Options live in the `OPTIONS` table in `index.html`. `sysOf()` maps the system names `'sump'`, `'corner'`, `'manifold'`, `'new'` and `'new2'` to model systems. `scenParams()` applies per-option overrides: ventilation ACH and stack pressure, and sealing the cap when the pipe moves.
- Colors come from the CSS theme tokens and must work in light and dark mode. The series palette was checked with the dataviz validator, so re-validate it if you change it.
- Fonts are IBM Plex Sans, Plex Sans Condensed and Plex Mono, from Google Fonts.
- Keep hover tooltips on the maps and chart, and keep the results table.

## Publishing

The page is also published as a claude.ai artifact (index.html with model.js as a supporting file). The git remote is https://github.com/GordonRush/radon-simulator.git (branch `main`).
