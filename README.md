# Radon Mitigation Simulator

**[Open the live simulator](https://claude.ai/artifact/7Eq5pzA6est7j2syMrWVyb)**

A browser simulation of radon moving from clay–sand soil into one house, and of what sub-slab suction fans do about it. The house has three slabs at different depths, taken from its ground-floor plan:

- a slab-on-grade wing at the west end, 8 in below the ground floor
- a basement under the rest of the main block, 80 in below
- a crawlspace under the angled addition on the east side, 56 in below

The model first reproduces the measured basement reading (20 pCi/L by default). It then lets you compare mitigation options side by side: where to put a slab suction pipe, whether to manifold two pipes onto one fan (including one in the crawlspace), and whether to ventilate the basement. A fourth panel searches for the best spots for two pipes, each on its own fan.

## Running it

There is no build step and nothing to install. Open `index.html` in a browser. It loads `model.js` and `optimize.js` from the same folder. The option D search runs in a Web Worker, which some browsers block for pages opened from `file://`; the page then runs the search on the main thread in small slices instead. Serving the folder (for example `python -m http.server`) avoids that.

## What it models

The full equations and numerical methods are in [MODEL.md](MODEL.md).

- **Soil.** A plan-view (depth-averaged) grid of 1 ft cells covering the footprint plus a 10 ft margin. One soil layer ends 2 m below the basement slab, so it is thinner under deeper slabs, and gas moving between zones has to pass under the deeper footing. Permeability and radon diffusivity change on a log scale from clay to sand as you move the sand-fraction slider.
- **Soil-gas pressure.** Steady Darcy flow, solved with a preconditioned conjugate-gradient method. Outside the house, the soil surface is at outdoor pressure. Under each slab, soil gas reaches the space above only through the unsealed slab–wall joints and cracks. Each space sits slightly below outdoor pressure because of the stack effect, more for deeper floors.
- **Slabs.** Radon diffuses through 4 in of concrete as well as being carried by airflow through cracks.
- **Sump well.** In a west corner of the basement: an 18 in deep well with concrete sides and a soil bottom, usually under standing water. A 4 in hose and inline fan sit on a loosely sealed cap. The cap gaps are modeled as an orifice. With water on the bottom, the sump fan pulls almost entirely basement air through the cap, not soil gas.
- **Fans.** Each fan runs at the point where its fan curve meets the resistance of the soil, pipe and cap. Several fans pulling on the same soil are solved together. Two pipes on one fan through a manifold are held at the same suction.
- **Radon transport.** Time-stepped advection, diffusion, decay and generation in the soil gas.
- **Indoor air.** Three well-mixed spaces: the basement (where the reading is taken), the crawlspace, which trades air with the basement, and the ground floor, which gets the wing slab's radon plus basement air rising through the house. Outdoor radon is 0.4 pCi/L.
- **Calibration.** Radon in the deep soil gas is chosen so that the basement, as tested, reads the target value.

## Timeline

The simulation follows EPA closed-house test protocol:

| Hours | What happens |
|---|---|
| −12 to 0 | House closed up |
| 0 to 48 | Baseline 48-hour test |
| 48 | Mitigation change made |
| 120 to 168 | 48-hour retest |

## Comparing options

The page compares four options, A to D, in a 2 × 2 grid, each with its own plan-view map and a line on the basement radon chart. Each option also shows the crawlspace and ground-floor readings and how much of each slab is depressurized. By default A is the current setup, B is two basement pipes on one manifolded fan, and C is a single pipe in the middle of the basement. A, B and C can each be set to any of these choices:

- **Current setup.** The corner slab pipe and the sump fan run, with the window and door closed. This is calibrated to the measured reading.
- **Two pipes on one fan.** Two movable slab pipes joined by a manifold to one fan, alongside the sump fan: two in the basement, or one in the basement and one in the crawlspace.
- **One pipe moved.** Single slab pipe in the middle of the basement, the middle of its south wall, its slanted east wall or its south-east corner, the middle of the crawlspace, or the wing.
- **Ventilation.** A window and a door on opposite walls are open, either with the existing corner pipe or with the pipe moved to the middle.
- **Custom.** Click a map to place a pipe yourself.

Option D is not set by hand. It searches for the two pipe spots, each pipe on its own fan with the sump fan unchanged, that give the lowest reading, and it re-runs when a setting changes. A menu chooses what it minimizes: the higher of the basement and ground-floor readings (the default), the basement alone, or the highest of all three spaces. With the default settings it puts pipe 1 near the west end of the basement, at (19.1, 11.9) ft, and pipe 2 in the crawlspace, at (60.9, 10.9) ft. All three spaces then read about 0.5 pCi/L and every slab is depressurized. The search takes about 200 model runs, roughly 20–30 s in a browser.

Click on any slab in the A, B or C map to move a pipe there. With two pipes, the click moves whichever pipe is closer. The sump never moves.

The settings panel controls these inputs:

- Soil sand fraction and target baseline reading
- Stack pressure, basement ACH, crawlspace–basement air exchange, slab crack leakage (log scale, 0.1× to about 300× typical), and slab sealing
- Fan model, suction-pit radius, and diameter of moved or added slab pipes (3 in or 4 in)
- Which west corner of the basement holds the sump and which the existing pipe, and which fans ran during the baseline reading
- Sump cap leakage and whether water is standing in the sump
- Ventilation strength
- Whether the sump cap is sealed when the pipe is moved

## Files

| File | Purpose |
|---|---|
| `index.html` | The page: layout, controls, maps, charts and the results table |
| `model.js` | The physics engine (`window.RadonModel` in a browser, a CommonJS module in Node) |
| `optimize.js` | The option D search for the best two-pipe, two-fan layout (Web Worker script, `window.RadonOptimize`, or a CommonJS module) |
| `MODEL.md` | The mathematical model: equations, discretization and simplifications |

## Using the model from Node

```js
const M = require('./model.js');
const p = Object.assign(M.defaults(), { ach: 1.0 });

// Baseline: existing pipe in the basement's north-west corner, plus the sump fan (south-west corner by default)
const pipe = M.basementCorner(p, 'ul', 1.5);
const { base } = M.makeBaseline(p, { systems: [{ type: 'pit', x: pipe.x, y: pipe.y }, { type: 'sump' }] });

// Mitigation: one fan on a basement pipe and a crawlspace pipe, sump fan unchanged
const crawl = M.geometry(p).crawlCenter;
const s = M.cloneScenario(base, { systems: [
  { type: 'pit', pits: [{ x: 36, y: 12 }, crawl] },
  { type: 'sump' }
]});
s.steady(400);
const m = s.metrics();
console.log(m.indoor.toFixed(2), m.crawl.toFixed(2), m.ground.toFixed(2));   // basement, crawlspace, ground floor: about 0.56, 0.54, 4.29 pCi/L
```

To run the option D search from Node:

```js
const O = require('./optimize.js');
const it = O.search({ params: p, baseCfg: { systems: [{ type: 'pit', x: pipe.x, y: pipe.y }, { type: 'sump' }] },
                      scenParams: p, objective: 'occupied', spacing: 6 });
let r; while (!(r = it.next()).done) {}
console.log(r.value.a, r.value.b, r.value.indoor, r.value.ground);
```

Coordinates are in feet from the north-west outer corner of the main block (upper left on the plan). x runs east along the main block and y runs south across it; the crawlspace extends to about x = 82 and y = −8.

## Limitations

This is a screening model, not a design tool. It treats the soil as one depth-averaged layer, treats each air space as well mixed, ignores soil gas entering through the below-grade walls, and uses generic fan curves. How freely the crawlspace trades air with the basement is not known and has a large effect. Real results depend on things the model cannot see, such as gravel under the slab, hidden cracks and utility penetrations. Always confirm a mitigation with a follow-up radon test.
