# Radon Slab Mitigation Simulator

**[Open the live simulator](https://claude.ai/artifact/7Eq5pzA6est7j2syMrWVyb)**

A browser simulation of radon moving from clay–sand soil through a 4 in concrete slab (24 ft × 60 ft) into a basement, and of what sub-slab suction fans do about it.

The model first reproduces a measured baseline reading (20 pCi/L by default). It then lets you compare mitigation options side by side: where to put a slab suction pipe, whether to use two manifolded pipes, and whether to ventilate the basement.

## Running it

There is no build step and nothing to install. Open `index.html` in a browser. It loads `model.js` from the same folder.

## What it models

The full equations and numerical methods are in [MODEL.md](MODEL.md).

- **Soil.** A plan-view (depth-averaged) grid of 1 ft cells covering the slab plus a 10 ft margin. The soil layer is 2 m thick. Permeability and radon diffusivity change on a log scale from clay to sand as you move the sand-fraction slider.
- **Soil-gas pressure.** Steady Darcy flow, solved with a preconditioned conjugate-gradient method. Outside the slab, the soil surface is at outdoor pressure. Under the slab, soil gas reaches the house only through the unsealed slab–wall joint and cracks. The house sits slightly below outdoor pressure because of the stack effect. Footings partly block lateral flow at the slab edge.
- **Slab.** Radon diffuses through 4 in of concrete as well as being carried by airflow through cracks.
- **Sump well.** An 18 in deep well with concrete sides and a soil bottom, usually under standing water. A 4 in hose and inline fan sit on a loosely sealed cap. The cap gaps are modeled as an orifice. With water on the bottom, the sump fan pulls almost entirely house air through the cap, not soil gas.
- **Fans.** Each fan runs at the point where its fan curve meets the resistance of the soil, pipe and cap. Several fans pulling on the same soil are solved together. Two pipes on one fan through a manifold are held at the same suction.
- **Radon transport.** Time-stepped advection, diffusion, decay and generation in the soil gas.
- **Indoor air.** One well-mixed volume with air changes per hour (ACH), outdoor radon at 0.4 pCi/L, and radon decay.
- **Calibration.** Radon in the deep soil gas is chosen so that the baseline setup reads the target value.

## Timeline

The simulation follows EPA closed-house test protocol:

| Hours | What happens |
|---|---|
| −12 to 0 | House closed up |
| 0 to 48 | Baseline 48-hour test |
| 48 | Mitigation change made |
| 120 to 168 | 48-hour retest |

## Comparing options

The page compares three options side by side, A, B and C, each with its own plan-view map and a line on the indoor radon chart. By default A is the current setup, B is two pipes on one manifolded fan, and C is a single slab pipe in the middle of the slab. Each option can be set to any of these choices:

- **Current setup.** The corner slab pipe and the sump fan run, with the window and door closed. This is calibrated to the measured reading.
- **Two pipes on one fan.** Two movable slab pipes joined by a manifold to one fan, alongside the sump fan.
- **One pipe moved.** Single slab pipe at the middle, at the middle of a long wall, at the far wall, or at the far corner.
- **Ventilation.** A window and a door on opposite walls are open, either with the existing corner pipe or with the pipe moved to the middle.
- **Custom.** Click a map to place a pipe yourself.

Click a map to move a pipe. With two pipes, the click moves whichever pipe is closer. The sump never moves.

The settings panel controls these inputs:

- Soil sand fraction and target baseline reading
- Stack pressure, ACH, slab crack leakage (log scale, 0.1× to about 300× typical), and slab sealing
- Fan model and suction-pit radius
- Sump corner, the existing pipe's corner, and which fans ran during the baseline reading
- Sump cap leakage and whether water is standing in the sump
- Ventilation strength
- Whether the sump cap is sealed when the pipe is moved

## Files

| File | Purpose |
|---|---|
| `index.html` | The page: layout, controls, maps, charts and the results table |
| `model.js` | The physics engine (`window.RadonModel` in a browser, a CommonJS module in Node) |
| `MODEL.md` | The mathematical model: equations, discretization and simplifications |

## Using the model from Node

```js
const M = require('./model.js');
const p = Object.assign(M.defaults(), { ach: 1.0 });

// Baseline: lower-right corner pipe plus the sump fan (sump is upper-right by default)
const { base } = M.makeBaseline(p, { systems: [{ type: 'pit', x: 58.5, y: 22.5 }, { type: 'sump' }] });

// Mitigation: two pipes on one manifolded fan, sump fan unchanged
const s = M.cloneScenario(base, { systems: [
  { type: 'pit', pits: [{ x: 20, y: 12 }, { x: 40, y: 12 }] },
  { type: 'sump' }
]});
s.steady(400);
console.log(s.metrics().indoor.toFixed(2), 'pCi/L');   // baseline 20.00 -> about 0.38
```

Coordinates are in feet from the slab's upper-left corner. x runs along the 60 ft length and y across the 24 ft width.

## Limitations

This is a screening model, not a design tool. It treats the soil as one depth-averaged layer, treats indoor air as a single well-mixed volume, and uses generic fan curves. Real results depend on things the model cannot see, such as gravel under the slab, hidden cracks and utility penetrations. Always confirm a mitigation with a follow-up radon test.
