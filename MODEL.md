# Mathematical model

The simulator couples three models:

1. Steady soil-gas airflow under and around the slab
2. Radon carried, diffused and decaying in that soil gas
3. One well-mixed volume of basement air

All of it is in [model.js](model.js). Units are SI internally, and concentrations are in pCi/L throughout. The UI converts to ft, in WC and cfm.

## 1. Geometry

- **Plan view only.** The model looks down on the slab and averages over depth.
- **Grid.** 1 ft × 1 ft cells cover the 60 × 24 ft slab plus a 10 ft margin of open ground, 80 × 44 cells in all.
- **Soil.** One layer of thickness H = 2 m and porosity φ = 0.35.
- **Soil properties from the sand fraction s** (0 = all clay, 1 = all sand). Both blend on a log scale:
  - permeability: k = 10^[(1−s)·log₁₀(2×10⁻¹²) + s·log₁₀(2×10⁻¹⁰)] m²
  - bulk radon diffusivity: Dₑ blends the same way between 3×10⁻⁷ and 3×10⁻⁶ m²/s

## 2. Soil-gas pressure (steady Darcy flow)

Each cell holds one pressure P, measured relative to outdoors. Flow between neighboring cells i and j is

  F_ij = C_ij (P_i − P_j), with C_ij = k·H/μ (μ = 1.8×10⁻⁵ Pa·s)

Where a face crosses the slab edge, C_ij is multiplied by 0.6. This stands in for the footing partly blocking sideways flow.

Each cell also leaks to a reference pressure with conductance G_i:

| Cell | Reference pressure | Leak conductance G_i |
|---|---|---|
| Under the slab | house, −ΔP_stack (4 Pa) | interior cracks (m_crack × 1×10⁻⁸ m/(s·Pa) × cell area) plus the slab–wall joint (3×10⁻⁶ m²/(s·Pa) × joint length) |
| Open ground | outdoors, 0 | k / (μ·H/2) × cell area |
| Sump cell | sump air space | G_b = 4·r·k/μ (flow into a disk of radius r = 9 in on the soil surface), × 0.02 when water covers the bottom |

The sump air space is at the fan's suction when the sump fan runs. With no fan and a leaky cap, it is at house pressure.

m_crack is the crack-leakage multiplier set by the "Leakage through slab cracks" slider (`crackMult`, default 1, slider range 0.1–316 on a log scale). At 1×, interior cracks carry about 1% of the slab's leakage and the wall joint carries the rest; at 100× they carry about half.

Sealing the slab multiplies the crack conductance by 0.4 and lowers the joint conductance to 1.5×10⁻⁷ m²/(s·Pa).

Flow is conserved in every free cell:

  Σⱼ C_ij (P_i − P_j) + G_i (P_i − P_ref,i) = 0

Cells inside a suction pit (radius about 1 ft) are held at their fan's suction S. A manifolded system holds all of its pits at the same S.

## 3. Fan operating points

Pressure is linear in the suctions. The model therefore solves once with no suction (P₀) and once per fan with a unit suction (ΔPₖ). Any combination of suctions is then a sum:

  P = P₀ + Σₖ Sₖ ΔPₖ

Soil flow into fan k is also linear in the suctions:

  Q_soil,k = Q₀ₖ + Σᵢ Aₖᵢ Sᵢ

The sump fan also pulls house air through the gaps around the cap, modeled as an orifice:

  Q_cap = 0.61·A_cap·√(2|ΔP|/ρ), with ΔP = −ΔP_stack − S_sump and A_cap = 3 in² by default

Each fan runs where its fan curve meets its system curve:

| Curve | Equation |
|---|---|
| Fan | P_fan = P_max (1 − Q/Q_max) |
| System | P_fan = −S + K·Q·\|Q\| (K = 16,600 Pa/(m³/s)², about 25 ft of 4 in pipe with elbows) |

Q is the fan's total flow: soil gas plus, for the sump fan, cap air.

Each fan is solved by bisection on S while the others are held fixed. Because the fans pull on the same soil, this is repeated over all fans for 30 sweeps (block Gauss-Seidel).

| Fan model | P_max (in WC) | Q_max (cfm) |
|---|---|---|
| Low-flow | 0.9 | 90 |
| Standard | 1.6 | 150 |
| High-suction | 3.8 | 110 |

## 4. Radon in the soil gas

Each cell holds a soil-gas radon concentration C in pore volume V_p = φ·H·A, where A is the cell area. The balance in each cell is

  V_p dC/dt = λV_p(C∞ − C) + advection + diffusion + exchange − Q_pipe·C

| Term | Meaning |
|---|---|
| λ | radon-222 decay constant (half-life 3.82 days) |
| C∞ | deep soil-gas radon concentration, set by calibration (section 6) |
| Advection | the Darcy flows from section 2, upwinded. Inflow from the house or the atmosphere carries indoor or outdoor radon. |
| Diffusion | conductance Dₑ·H between neighbors, also × 0.6 at footings |
| Exchange through the slab | diffusion through concrete with decay: h = √(D_c·λ)/sinh(d/L), with L = √(D_c/λ), d = 4 in and D_c = 3×10⁻⁹ m²/s |
| Exchange through open ground | Dₑ/(H/2) to outdoor air |
| Q_pipe | flow into suction pits and the sump, which removes radon |

## 5. Indoor air

The basement air is one volume, V = 60 × 24 × 8 ft³:

  V dC_in/dt = E + ACH·V·C_out − (ACH + λ)·V·C_in − Q_cap·C_in

- **E** is radon entering through the slab. It is the sum over slab cells of upward crack flow × C, plus diffusion through the concrete.
- **C_out** is outdoor radon, 0.4 pCi/L.
- **ACH** is air changes per hour. It is 1.0 for the leaky basement closed up, and 4 with the window and door open. Opening them also cuts the stack pressure to 0.5 Pa.
- **Q_cap·C_in** is house air the sump fan pulls out through the cap. It removes indoor radon, but it barely changes house pressure or soil-gas flow.

## 6. Calibration

Indoor radon is linear in C∞ and C_out, so

  C_in = a·C_out + b·C∞

Two runs find the coefficients: one with C∞ = 1 and C_out = 0 gives b, and one with C∞ = 0 and C_out = 1 gives a. The model then sets

  C∞ = (target − a·C_out)/b

so the current setup reads exactly the target (20 pCi/L) at steady state.

## 7. Timeline and outputs

| Time | Event |
|---|---|
| −12 h | Baseline steady state; house closed |
| 0–48 h | Baseline test |
| 48 h | The option's fan layout and settings switch in |
| 120–168 h | Retest; the result is the average over this window |

The outputs are:

- **Slab depressurized.** The fraction of slab cells where soil pressure is below house pressure, so no soil gas flows up.
- **Fans.** Each fan's suction and flow, split into soil gas and cap air.
- **Exhaust.** The radon the fans carry out.
- **Sump share.** The sump's share of radon entering the house.

## 8. Discretization

The model uses the **finite-volume** method. Each 1 ft cell is a control volume with P and C stored at its center. The equations are flux balances on each cell: flows through its four faces, plus its leak to the house or atmosphere, sum to zero for pressure or to the rate of change for radon. Each face flux is a conductance times the difference between the two neighbors.

On this uniform Cartesian grid, dividing by the cell area gives the standard 5-point finite-difference Laplacian. For the pressure equation, the matrix is the same as a finite-difference one. The finite-volume form adds three things:

- **Exact conservation.** Pit and sump flows are the flux balance on the held cells, so every bit of soil gas is accounted for in the fan flows.
- **Interface changes on faces.** The footing factor multiplies the conductance of the faces that cross the slab edge.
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

- One soil layer, averaged over depth, with uniform properties and no gravel layer under the slab.
- Cracks are spread evenly over the slab rather than located.
- Steady airflow: no wind, and the stack pressure does not vary with weather.
- Indoor air is perfectly mixed.
- Fan curves are straight lines.
- Several key constants are engineering estimates chosen to give realistic flows, not measured for this house:
  - crack and joint conductances
  - the 0.6 footing factor
  - the 0.02 water factor
  - the permeability range

Calibrating to 20 pCi/L fixes the overall radon level, but not how much air the soil actually lets through. The predicted reduction for each option is more meaningful than its exact pCi/L value.
