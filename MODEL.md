# Mathematical model

The simulator couples three models:

1. Steady soil-gas airflow under and around three slabs at different depths
2. Radon carried, diffused and decaying in that soil gas
3. Three well-mixed air spaces: basement, crawlspace and ground floor

All of it is in [model.js](model.js). Units are SI internally, and concentrations are in pCi/L throughout. The UI converts to ft, in WC and cfm.

## 1. Geometry

The footprint comes from the ground-floor plan. Coordinates are in ft from the north-west outer corner of the main block, with x running east and y running south.

| Zone | Plan shape | Slab top below the ground floor | Depth below grade |
|---|---|---|---|
| Slab-on-grade wing | west end of the main block, 12.2 × 24.2 ft | 8 in | 0 (grade is taken at this slab) |
| Basement | rest of the main block: north wall 53.7 ft, south wall 65.0 ft, slanted east wall | 80 in | 72 in (1.83 m) |
| Crawlspace | under the angled addition, an 18.5 × 26.7 ft rectangle built out from the slanted wall | 56 in | 48 in (1.22 m) |

- **Plan view only.** The model looks down on the house and averages over depth.
- **Grid.** 1 ft × 1 ft cells cover the footprint plus a 10 ft margin of open ground, 102 × 53 cells in all. A cell belongs to the zone whose outline contains its center, so the slanted walls are stair-stepped.
- **Soil layer.** The bottom of the active soil is soilDepth = 2 m below the basement slab (3.83 m below grade). Under each slab the layer runs from that slab down to this bottom, so its thickness H_z is 2.00 m under the basement, 2.61 m under the crawlspace and 3.83 m under the wing and open ground. Porosity φ = 0.35.
- **Footings.** Each zone's footing bottom is 0.3 m below its slab, and never shallower than the 42 in frost depth: 2.13 m for the basement, 1.52 m for the crawlspace and 1.07 m for the wing.
- **Soil properties from the sand fraction s** (0 = all clay, 1 = all sand). Both blend on a log scale:
  - permeability: k = 10^[(1−s)·log₁₀(2×10⁻¹²) + s·log₁₀(2×10⁻¹⁰)] m²
  - bulk radon diffusivity: Dₑ blends the same way between 3×10⁻⁷ and 3×10⁻⁶ m²/s

## 2. Soil-gas pressure (steady Darcy flow)

Each cell holds one pressure P, measured relative to outdoors. Flow between neighboring cells i and j is

  F_ij = C_ij (P_i − P_j), with C_ij = k·h_ij/μ (μ = 1.8×10⁻⁵ Pa·s)

The face thickness h_ij is the thinner of the two cells' layers. Where the face crosses a wall between zones, or between a zone and open ground, gas has to pass beneath the deeper footing, so h_ij is also capped at the soil left below that footing: 1.70 m under a basement wall, 2.31 m under a crawlspace wall and 2.76 m under the wing's frost wall.

Each cell also leaks to a reference pressure with conductance G_i:

| Cell | Reference pressure | Leak conductance G_i |
|---|---|---|
| Under a slab | its own air space, −ΔP_z | interior cracks (m_crack × 1×10⁻⁸ m/(s·Pa) × cell area) plus the slab–wall joint (3×10⁻⁶ m²/(s·Pa) × joint length) |
| Open ground | outdoors, 0 | k / (μ·L_v) × cell area, with L_v = soilDepth/2 = 1 m |
| Sump cell (basement) | sump air space | G_b = 4·r·k/μ (flow into a disk of radius r = 9 in on the soil surface), × 0.02 when water covers the bottom |

Joint length counts every side of a slab cell that meets a wall, including the walls between zones.

Each air space sits below outdoor pressure by a stack effect that grows linearly with depth below a neutral plane 8 ft above the ground floor:

  ΔP_z = ΔP_stack × (8 ft + drop_z) / (8 ft + 80 in)

With the default ΔP_stack = 4 Pa at the basement slab, that is 4.0 Pa for the basement, 3.4 Pa for the crawlspace and 2.4 Pa for the wing.

The sump air space is at the fan's suction when the sump fan runs. With no fan and a leaky cap, it is at basement pressure.

m_crack is the crack-leakage multiplier set by the "Leakage through slab cracks" slider (`crackMult`, default 1, slider range 0.1–316 on a log scale). At 1×, interior cracks carry under 1% of the slabs' leakage and the wall joints carry the rest.

Sealing the slabs multiplies the crack conductance by 0.4 and lowers the joint conductance to 1.5×10⁻⁷ m²/(s·Pa).

Flow is conserved in every free cell:

  Σⱼ C_ij (P_i − P_j) + G_i (P_i − P_ref,i) = 0

Cells inside a suction pit (radius about 1 ft) are held at their fan's suction S. A pit only covers cells of the slab it is placed in. A manifolded system holds all of its pits at the same S, and its pits may be under different slabs.

## 3. Fan operating points

Pressure is linear in the suctions. The model therefore solves once with no suction (P₀) and once per fan with a unit suction (ΔPₖ). Any combination of suctions is then a sum:

  P = P₀ + Σₖ Sₖ ΔPₖ

Soil flow into fan k is also linear in the suctions:

  Q_soil,k = Q₀ₖ + Σᵢ Aₖᵢ Sᵢ

The sump fan also pulls basement air through the gaps around the cap, modeled as an orifice:

  Q_cap = 0.61·A_cap·√(2|ΔP|/ρ), with ΔP = −ΔP_stack − S_sump and A_cap = 3 in² by default

Each fan runs where its fan curve meets its system curve:

| Curve | Equation |
|---|---|
| Fan | P_fan = P_max (1 − Q/Q_max) |
| System | P_fan = −S + K·Q·\|Q\| (K = 16,600 Pa/(m³/s)², about 25 ft of 4 in pipe with elbows) |

Q is the fan's total flow: soil gas plus, for the sump fan, cap air.

K is for 4 in Schedule 40 pipe (4.026 in inside diameter). Slab pipes can be set to 3 in (`slabPipeIn`, or `pipeIn` on a system), with 3.068 in inside diameter. At the same flow, friction loss scales as D⁻⁵ and fitting loss as D⁻⁴. The model blends these as K × (4.026/ID)^4.75, which makes a 3 in pipe's K about 3.6 times larger (about 60,000 Pa/(m³/s)²). The sump hose is always 4 in.

At this house's soil-gas flows (a few cfm to about 35 cfm), the extra loss in a 3 in pipe is under 0.07 in WC, small next to the fan's 1–4 in WC. Pipe size only starts to matter as flow approaches the fan's maximum, as it would with a gravel bed under the slab.

Each fan is solved by bisection on S while the others are held fixed. Because the fans pull on the same soil, this is repeated over all fans for 30 sweeps (block Gauss-Seidel).

| Fan model | P_max (in WC) | Q_max (cfm) |
|---|---|---|
| Low-flow | 0.9 | 90 |
| Standard | 1.6 | 150 |
| High-suction | 3.8 | 110 |

## 4. Radon in the soil gas

Each cell holds a soil-gas radon concentration C in pore volume V_p = φ·H_z·A, where A is the cell area and H_z the layer thickness under that cell. The balance in each cell is

  V_p dC/dt = λV_p(C∞ − C) + advection + diffusion + exchange − Q_pipe·C

| Term | Meaning |
|---|---|
| λ | radon-222 decay constant (half-life 3.82 days) |
| C∞ | deep soil-gas radon concentration, set by calibration (section 6) |
| Advection | the Darcy flows from section 2, upwinded. Inflow from an air space or the atmosphere carries that space's or outdoor radon. |
| Diffusion | conductance Dₑ·h_ij between neighbors, with the same face thickness as the airflow |
| Exchange through the slab | diffusion through concrete with decay: h = √(D_c·λ)/sinh(d/L), with L = √(D_c/λ), d = 4 in and D_c = 3×10⁻⁹ m²/s |
| Exchange through open ground | Dₑ/L_v to outdoor air |
| Q_pipe | flow into suction pits and the sump, which removes radon |

## 5. Indoor air

There are three well-mixed air spaces. Each slab feeds the space above it: the basement slab the basement, the crawlspace slab the crawlspace, and the wing slab the ground floor.

| Space | Volume | Exchange |
|---|---|---|
| Basement (B) | basement floor area × (80 − 10) in of headroom | ACH_B with outdoors (1.0/h closed, 4/h with the window and door open); Q_up rises to the ground floor, made up from outdoors |
| Crawlspace (K) | crawlspace floor area × (56 − 10) in | M with the basement (crawlMixAch = 2/h of crawl volume); 0.5/h with outdoors |
| Ground floor (G) | whole footprint × 8 ft | Q_up from the basement (0.3/h of basement volume); 0.5/h with outdoors |

  V_B dC_B/dt = E_B + (ACH_B·V_B + Q_up + Q_cap)·C_out − (ACH_B·V_B + Q_up + Q_cap + λV_B)·C_B + M·(C_K − C_B)

  V_K dC_K/dt = E_K + ACH_K·V_K·C_out − (ACH_K + λ)·V_K·C_K + M·(C_B − C_K)

  V_G dC_G/dt = E_G + ACH_G·V_G·C_out + Q_up·C_B − (ACH_G·V_G + Q_up + λV_G)·C_G

- **E_z** is radon entering that space through its slab: upward crack flow × C plus diffusion through the concrete, summed over the slab's cells. Where air flows down through the cracks instead, it is a loss from the space.
- **C_out** is outdoor radon, 0.4 pCi/L.
- **Q_cap** is basement air the sump fan pulls out through the cap, replaced by outdoor air.
- Opening the window and door raises ACH_B and drops ΔP_stack to 0.5 Pa; the other levels' depressurization scales with it.

Basement and crawlspace are solved together as a 2 × 2 system at each step, and the ground floor follows from the basement.

## 6. Calibration

The basement reading is linear in C∞ and C_out, so

  C_B = a·C_out + b·C∞

Two runs find the coefficients: one with C∞ = 1 and C_out = 0 gives b, and one with C∞ = 0 and C_out = 1 gives a. The model then sets

  C∞ = (target − a·C_out)/b

so the basement, as tested, reads exactly the target (20 pCi/L) at steady state. The crawlspace and ground-floor values then follow from the model; they are predictions, not measurements.

## 7. Timeline and outputs

| Time | Event |
|---|---|
| −12 h | Baseline steady state; house closed |
| 0–48 h | Baseline test |
| 48 h | The option's fan layout and settings switch in |
| 120–168 h | Retest; the result is the average over this window |

The outputs are:

- **Readings.** Basement (the chart and headline number), crawlspace and ground floor, each averaged over the retest.
- **Slab depressurized.** The fraction of slab cells where soil pressure is below the pressure of the space above, so no soil gas flows up; given for all slabs together and for each zone.
- **Fans.** Each fan's suction and flow, split into soil gas and cap air.
- **Exhaust.** The radon the fans carry out.
- **Entry split.** Each slab's share of the radon entering the house, and the sump's share.

### Optimal placement (option D)

`optimize.js` searches for the best spots for two pits, each on its own fan, with the sump fan left as it is. Each candidate layout is a steady state reached from the hour-48 snapshot, and its score is one of these:

- **Occupied** (the default): the higher of the basement and ground-floor readings
- **Basement:** the basement reading
- **All:** the highest of the basement, crawlspace and ground-floor readings

The search runs in three stages:

1. **Coordinate scan.** Candidates lie on a 6 ft lattice over all three slabs. A pit must be at least 1.4 ft inside its zone's walls, must not sit on the sump, and must be at least 4 ft from the other pit. The scan holds one pit fixed and tries the other at every candidate, then swaps roles. It repeats while either pit moves, up to three passes.
2. **Pattern refinement.** Each pit tries steps of 3, 1.5 and 0.75 ft in eight directions and keeps any step that lowers the score.
3. **Final check.** The winning layout is re-solved at full accuracy.

To keep each evaluation fast, the search loosens the pressure solver's relative tolerance to `cgTol` = 1e-10 (the default is 1e-20) and warm-starts the steady radon solve with 25 passes. Both change the readings by well under 1%. The search finds a good local optimum, not a proven global one.

## 8. Discretization

The model uses the **finite-volume** method. Each 1 ft cell is a control volume with P and C stored at its center. The equations are flux balances on each cell: flows through its four faces, plus its leak to the house or atmosphere, sum to zero for pressure or to the rate of change for radon. Each face flux is a conductance times the difference between the two neighbors.

On this uniform Cartesian grid, dividing by the cell area gives the standard 5-point finite-difference Laplacian. For the pressure equation, the matrix is the same as a finite-difference one. The finite-volume form adds three things:

- **Exact conservation.** Pit and sump flows are the flux balance on the held cells, so every bit of soil gas is accounted for in the fan flows.
- **Interface changes on faces.** Footings set the thickness of the faces that cross a wall.
- **Vertical terms are lumped.** The model is 2D with "leaky" vertical terms, as in a leaky-aquifer groundwater model. Crack and joint leakage, diffusion through the slab, and exchange with open ground are each one conductance per cell, not a vertical grid.

| Part | Scheme |
|---|---|
| Diffusion terms (pressure and radon) | Centered, second order |
| Radon advection | First-order upwind: stable and positive, with slight smearing of steep fronts |
| Time | Implicit backward Euler, 10-minute steps, unconditionally stable |
| Pit cells | Held at the fan suction (Dirichlet) |
| Outer edge of the 10 ft margin | No flux. Open ground connects to the atmosphere through its vertical leak instead. |
| Pressure solver | Jacobi-preconditioned conjugate gradient (the matrix is symmetric positive-definite) |
| Radon solver | Gauss-Seidel with alternating sweep direction (the matrix is non-symmetric but diagonally dominant) |

At each time step, the soil and indoor equations are iterated together for a few passes.

The main accuracy limit is grid resolution. A 1 ft cell is coarse next to a pit about 1 ft in radius, so the suction right at the pipe is approximate. Pressures across the rest of the slab are much less sensitive to this.

## 9. Simplifications

- One soil layer, averaged over depth, with uniform properties and no gravel layer under the slabs. The depth of each slab only enters through the layer thickness under it, the footing depths and the stack pressure.
- Soil gas entering through the below-grade basement and crawlspace walls is not modeled; only the slabs and their joints are.
- Cracks are spread evenly over each slab rather than located.
- Steady airflow: no wind, and the stack pressure does not vary with weather.
- Each air space is perfectly mixed. How freely the crawlspace trades air with the basement is not known; it is the crawlspace exchange slider, and it matters a lot.
- Fan curves are straight lines.
- Several key constants are engineering estimates chosen to give realistic flows, not measured for this house:
  - crack and joint conductances
  - footing depths and the neutral-plane height
  - the 0.02 water factor
  - the permeability range
  - the air-exchange rates of the crawlspace and ground floor

Calibrating to 20 pCi/L fixes the overall radon level, but not how much air the soil actually lets through. The predicted reduction for each option is more meaningful than its exact pCi/L value.
