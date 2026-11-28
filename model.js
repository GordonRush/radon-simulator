/*
 * Radon sub-slab transport model
 * ------------------------------------------------------------------
 * Plan-view (depth-averaged) finite-volume model of the soil beneath and
 * around a 24 ft x 60 ft, 4 in concrete slab, coupled to a well-mixed
 * indoor air volume.
 *
 *  Soil gas pressure  : steady Darcy flow, solved with preconditioned CG.
 *     - soil layer of thickness H with transmissivity T = k H / mu
 *     - beyond the slab, the soil surface is open to outdoor air (P = 0)
 *     - under the slab, soil gas reaches the house only through the slab
 *       (perimeter cold-joint crack + interior cracks); the house sits at
 *       -dP_stack relative to outdoors (stack effect)
 *     - perimeter footings partly block lateral flow
 *  Sump well          : 18 in dia x 18 in deep, concrete sides, soil bottom
 *       that is usually under standing water. Soil gas can reach the sump
 *       only through that bottom. A cap with some leakage area sits on top.
 *  Suction systems    :
 *     'pit'  - pipe(s) through the slab into a suction pit (fixed-pressure cells)
 *     'sump' - fan pulls on the capped sump: soil gas through the bottom,
 *              house air through the cap gaps (orifice flow)
 *     The fan operating point is where the fan curve meets the system curve.
 *  Radon in soil gas  : transient advection-diffusion-decay-generation,
 *     implicit upwind finite volume, Gauss-Seidel.
 *  Indoor radon       : V dC/dt = entry - (ACH + lambda) V C + ACH V C_out - Qcap C
 *
 *  Concentrations are carried in pCi/L throughout (model is linear in them).
 */
(function (root) {
  'use strict';

  var FT = 0.3048;
  var MU = 1.8e-5;                 // air viscosity, Pa s
  var RHO = 1.2;                   // air density, kg/m3
  var LAMBDA = Math.log(2) / (3.8235 * 86400); // Rn-222 decay, 1/s
  var PA_PER_INWC = 249.089;
  var M3S_PER_CFM = 0.000471947;
  var M2_PER_IN2 = 0.00064516;

  var FANS = {
    low:  { label: 'Low-flow inline fan',      pmax: 0.9 * PA_PER_INWC, qmax: 90 * M3S_PER_CFM },
    std:  { label: 'Standard inline fan',      pmax: 1.6 * PA_PER_INWC, qmax: 150 * M3S_PER_CFM },
    high: { label: 'High-suction inline fan',  pmax: 3.8 * PA_PER_INWC, qmax: 110 * M3S_PER_CFM }
  };

  function defaults() {
    return {
      slabLenFt: 60, slabWidFt: 24, slabThickIn: 4, marginFt: 10,
      ceilingFt: 8,
      sandFrac: 0.5,        // 0 = all clay, 1 = all sand
      soilDepth: 2.0,       // m, active soil layer thickness
      porosity: 0.35,
      dPstack: 4.0,         // Pa, house depressurization (stack effect)
      ach: 0.5,             // air changes per hour
      cOut: 0.4,            // pCi/L outdoor
      target: 20,           // pCi/L baseline indoor reading
      sealed: false,        // slab-wall joint and cracks sealed?
      perimC: 3.0e-6,       // m2/(s Pa) per m: unsealed slab-wall joint conductance
      crackMult: 1.0,       // interior slab-crack leakage, multiple of typical (1e-8 m/(s Pa))
      fan: 'std',
      pitRadiusFt: 1.0,
      pipeLossK: 16600,     // Pa/(m3/s)^2, ~25 ft of 4" pipe/hose + elbows
      Dconcrete: 3e-9,      // m2/s effective radon diffusivity of slab
      // sump well: concrete sides, soil bottom, usually standing water
      sumpCorner: 'ur',     // ul | ur | ll | lr (as drawn on the plan)
      sumpWater: true,      // standing water covers the soil bottom
      capLeakIn2: 3.0       // leakage area of the sump cap, in2 (0 = airtight)
    };
  }

  function soilProps(p) {
    var s = p.sandFrac;
    var lerpLog = function (a, b) { return Math.pow(10, Math.log10(a) * (1 - s) + Math.log10(b) * s); };
    return {
      k: lerpLog(2e-12, 2e-10),     // m2  (sandy clay ~2e-12, clean sand ~2e-10)
      De: lerpLog(3e-7, 3e-6)       // m2/s bulk radon diffusivity
    };
  }

  /* sump centre (ft, slab coordinates): 18 in well set ~1 ft off both walls */
  function sumpPos(p) {
    var off = 1.75;
    return {
      x: (p.sumpCorner === 'ur' || p.sumpCorner === 'lr') ? p.slabLenFt - off : off,
      y: (p.sumpCorner === 'll' || p.sumpCorner === 'lr') ? p.slabWidFt - off : off
    };
  }

  /* Gas conductance between the soil and the sump air space (m3/(s Pa)).
     Concrete sides: only the 18 in soil bottom connects. Flow into a disk on
     a soil surface: Q = 4 r k dP / mu. Standing water blocks nearly all of it. */
  function sumpBottomG(p, sp) {
    var r = 0.2286;
    var dry = 4 * r * sp.k / MU;
    return p.sumpWater ? dry * 0.02 : dry;
  }

  /* cap leakage as an orifice: Q = Cd A sqrt(2 dP / rho), signed */
  function capFlow(p, dP) {
    var A = p.capLeakIn2 * M2_PER_IN2;
    if (A <= 0) return 0;
    return 0.61 * A * Math.sign(dP) * Math.sqrt(2 * Math.abs(dP) / RHO);
  }

  /* ---------------- Grid / geometry ---------------- */
  function Grid(p) {
    this.dx = FT;
    this.nx = p.slabLenFt + 2 * p.marginFt;
    this.ny = p.slabWidFt + 2 * p.marginFt;
    this.n = this.nx * this.ny;
    this.area = this.dx * this.dx;
    this.slab = new Uint8Array(this.n);
    this.edge = new Uint8Array(this.n);   // # of slab sides on perimeter
    var x0 = p.marginFt, x1 = p.marginFt + p.slabLenFt, y0 = p.marginFt, y1 = p.marginFt + p.slabWidFt;
    this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1;
    for (var j = 0; j < this.ny; j++) for (var i = 0; i < this.nx; i++) {
      var id = j * this.nx + i;
      if (i >= x0 && i < x1 && j >= y0 && j < y1) {
        this.slab[id] = 1;
        var e = 0;
        if (i === x0) e++; if (i === x1 - 1) e++; if (j === y0) e++; if (j === y1 - 1) e++;
        this.edge[id] = e;
      }
    }
    this.nSlab = p.slabLenFt * p.slabWidFt;
  }

  /* ---------------- Scenario: one house + its suction systems ----------------
     cfg = { systems: [ {type:'pit', x, y, r?} | {type:'sump'} ] }   (ft, slab coords)
     Every system has its own inline fan of the selected model. */
  function Scenario(p, grid, cfg) {
    this.p = p; this.g = grid;
    this.cfg = cfg || { systems: [] };
    this.sys = this.cfg.systems || [];
    var n = grid.n;
    this.P = new Float64Array(n);
    this.C = new Float64Array(n);
    this.Cin = p.cOut;
    this.fix = new Int8Array(n);     // 0 = free cell, i+1 = held at suction of system i
    this.Fx = new Float64Array(n);   // flow (m3/s) from cell i to i+1 (x)
    this.Fy = new Float64Array(n);   // flow from cell i to i+nx (y)
    this.qL = new Float64Array(n);   // leak flow INTO cell from its reference (house/atmosphere)
    this.qPipe = new Float64Array(n);// flow from cell into a suction system
    this.sumpSys = -1;
    for (var i = 0; i < this.sys.length; i++) if (this.sys[i].type === 'sump') this.sumpSys = i;
    this.Svec = this.sys.map(function () { return 0; });
    this.Qsys = this.sys.map(function () { return 0; });   // soil gas per system
    this.Qcap = 0;
    this.build();
  }

  Scenario.prototype.build = function () {
    var p = this.p, g = this.g, n = g.n, nx = g.nx;
    var sp = soilProps(p);
    this.k = sp.k; this.De = sp.De;
    var H = p.soilDepth, a = g.area;
    var T = sp.k * H / MU;
    var footing = 0.6;
    this.Cx = new Float64Array(n); this.Cy = new Float64Array(n);
    this.Dx = new Float64Array(n); this.Dy = new Float64Array(n);
    var Dl = sp.De * H;
    for (var j = 0; j < g.ny; j++) for (var i = 0; i < nx; i++) {
      var id = j * nx + i;
      if (i < nx - 1) {
        var f = (g.slab[id] !== g.slab[id + 1]) ? footing : 1;
        this.Cx[id] = T * f; this.Dx[id] = Dl * f;
      }
      if (j < g.ny - 1) {
        var f2 = (g.slab[id] !== g.slab[id + nx]) ? footing : 1;
        this.Cy[id] = T * f2; this.Dy[id] = Dl * f2;
      }
    }
    var gInt = 1.0e-8 * p.crackMult * (p.sealed ? 0.4 : 1);   // m/(s Pa) interior cracks
    var cPerim = p.sealed ? 1.5e-7 : p.perimC;     // m2/(s Pa) per m of slab-wall joint
    var gOpen = sp.k / (MU * (H / 2));
    var d = p.slabThickIn * 0.0254, L = Math.sqrt(p.Dconcrete / LAMBDA);
    var hd = Math.sqrt(p.Dconcrete * LAMBDA) / Math.sinh(d / L);
    this.leak = new Float64Array(n); this.Pref = new Float64Array(n);
    this.exch = new Float64Array(n);
    for (var c = 0; c < n; c++) {
      if (g.slab[c]) {
        this.leak[c] = gInt * a + cPerim * g.dx * g.edge[c];
        this.Pref[c] = -p.dPstack;
        this.exch[c] = hd * a;
      } else {
        this.leak[c] = gOpen * a;
        this.Pref[c] = 0;
        this.exch[c] = sp.De / (H / 2) * a;
      }
    }
    // sump well
    var spos = sumpPos(p);
    this.sumpPos = spos;
    this.sumpId = (g.y0 + Math.floor(spos.y)) * nx + (g.x0 + Math.floor(spos.x));
    this.Gb = sumpBottomG(p, sp);
    // no fan on the sump: if the cap leaks, the sump air space sits at house
    // pressure, so the bottom is a (small) soil-to-house opening
    if (this.sumpSys < 0 && p.capLeakIn2 > 0) {
      this.leak[this.sumpId] += this.Gb;
      if (!p.sumpWater) this.exch[this.sumpId] += sp.De / 0.05 * Math.PI * 0.2286 * 0.2286 * 0.3;
    }
    this.Vp = p.porosity * H * a;
    this.V = p.slabLenFt * p.slabWidFt * p.ceilingFt * FT * FT * FT;
    this.markPits();
  };

  Scenario.prototype.markPits = function () {
    var g = this.g, self = this;
    this.fix.fill(0);
    var pits = [];   // a 'pit' system may manifold several pits onto one fan: {pits:[{x,y},...]}
    this.sys.forEach(function (sy, si) {
      if (sy.type !== 'pit') return;
      (sy.pits || [sy]).forEach(function (pp) { pits.push({ sy: sy, si: si, x: pp.x, y: pp.y, r: pp.r || sy.r }); });
    });
    pits.forEach(function (pt) {
      var si = pt.si;
      var r = Math.max(pt.r || self.p.pitRadiusFt, 0.5);
      var cx = g.x0 + pt.x, cy = g.y0 + pt.y;
      for (var j = g.y0; j < g.y1; j++) for (var i = g.x0; i < g.x1; i++) {
        var dx = i + 0.5 - cx, dy = j + 0.5 - cy;
        var id = j * g.nx + i;
        if (dx * dx + dy * dy <= r * r + 1e-9 && id !== self.sumpId) self.fix[id] = si + 1;
      }
      var ci = Math.min(g.x1 - 1, Math.max(g.x0, Math.floor(cx)));
      var cj = Math.min(g.y1 - 1, Math.max(g.y0, Math.floor(cy)));
      if (cj * g.nx + ci !== self.sumpId) self.fix[cj * g.nx + ci] = si + 1;
    });
    this.flowValid = false;
  };

  /* Steady soil-gas pressure for suction vector Sv (Pa rel. outdoor, one per system). CG. */
  Scenario.prototype.solvePressure = function (Sv, out) {
    var g = this.g, n = g.n, nx = g.nx, ny = g.ny;
    var Cx = this.Cx, Cy = this.Cy, leak = this.leak, fix = this.fix;
    var x = out || new Float64Array(n);
    var diag = new Float64Array(n), b = new Float64Array(n);
    var isFree = function (id) { return fix[id] === 0; };
    var hold = function (id) { return Sv[fix[id] - 1]; };
    var sumpOn = this.sumpSys >= 0;
    for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) {
      var id = j * nx + i;
      if (!isFree(id)) { x[id] = hold(id); continue; }
      var dsum = leak[id], rhs = leak[id] * this.Pref[id];
      if (i > 0) { dsum += Cx[id - 1]; if (!isFree(id - 1)) rhs += Cx[id - 1] * hold(id - 1); }
      if (i < nx - 1) { dsum += Cx[id]; if (!isFree(id + 1)) rhs += Cx[id] * hold(id + 1); }
      if (j > 0) { dsum += Cy[id - nx]; if (!isFree(id - nx)) rhs += Cy[id - nx] * hold(id - nx); }
      if (j < ny - 1) { dsum += Cy[id]; if (!isFree(id + nx)) rhs += Cy[id] * hold(id + nx); }
      if (sumpOn && id === this.sumpId) { dsum += this.Gb; rhs += this.Gb * Sv[this.sumpSys]; }
      diag[id] = dsum; b[id] = rhs;
    }
    var Ax = function (v, r) {
      for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) {
        var id = j * nx + i;
        if (!isFree(id)) { r[id] = 0; continue; }
        var s = diag[id] * v[id];
        if (i > 0 && isFree(id - 1)) s -= Cx[id - 1] * v[id - 1];
        if (i < nx - 1 && isFree(id + 1)) s -= Cx[id] * v[id + 1];
        if (j > 0 && isFree(id - nx)) s -= Cy[id - nx] * v[id - nx];
        if (j < ny - 1 && isFree(id + nx)) s -= Cy[id] * v[id + nx];
        r[id] = s;
      }
    };
    var r = new Float64Array(n), z = new Float64Array(n), pv = new Float64Array(n), Ap = new Float64Array(n);
    Ax(x, Ap);
    var rz = 0, bn = 0, c;
    for (c = 0; c < n; c++) {
      if (!isFree(c)) { r[c] = 0; z[c] = 0; pv[c] = 0; continue; }
      r[c] = b[c] - Ap[c]; z[c] = r[c] / diag[c]; pv[c] = z[c]; rz += r[c] * z[c]; bn += b[c] * b[c];
    }
    var tol = 1e-20 * Math.max(bn, 1e-30);
    for (var it = 0; it < 4000; it++) {
      Ax(pv, Ap);
      var pAp = 0; for (c = 0; c < n; c++) pAp += pv[c] * Ap[c];
      if (pAp === 0) break;
      var alpha = rz / pAp, rr = 0;
      for (c = 0; c < n; c++) { x[c] += alpha * pv[c]; r[c] -= alpha * Ap[c]; rr += r[c] * r[c]; }
      if (rr < tol) break;
      var rzNew = 0;
      for (c = 0; c < n; c++) { if (isFree(c)) { z[c] = r[c] / diag[c]; rzNew += r[c] * z[c]; } }
      var beta = rzNew / rz; rz = rzNew;
      for (c = 0; c < n; c++) pv[c] = z[c] + beta * pv[c];
    }
    return x;
  };

  /* flows for pressure P and suction vector Sv; returns soil-gas flow into each system */
  Scenario.prototype.computeFlows = function (P, Sv) {
    var g = this.g, n = g.n, nx = g.nx, id;
    var Q = this.sys.map(function () { return 0; });
    for (id = 0; id < n; id++) {
      var i = id % nx, j = (id / nx) | 0;
      this.Fx[id] = (i < nx - 1) ? this.Cx[id] * (P[id] - P[id + 1]) : 0;
      this.Fy[id] = (j < g.ny - 1) ? this.Cy[id] * (P[id] - P[id + nx]) : 0;
      this.qL[id] = this.leak[id] * (this.Pref[id] - P[id]);
      this.qPipe[id] = 0;
    }
    for (id = 0; id < n; id++) {
      if (!this.fix[id]) continue;
      var i2 = id % nx, j2 = (id / nx) | 0;
      var inflow = this.qL[id] - this.Fx[id] - this.Fy[id];
      if (i2 > 0) inflow += this.Fx[id - 1];
      if (j2 > 0) inflow += this.Fy[id - nx];
      this.qPipe[id] = inflow; Q[this.fix[id] - 1] += inflow;
    }
    if (this.sumpSys >= 0) {
      var qs = this.Gb * (P[this.sumpId] - Sv[this.sumpSys]);
      this.qPipe[this.sumpId] += qs; Q[this.sumpSys] += qs;
    }
    return Q;
  };

  /* Operating point of every fan; the soil is linear in the suctions, the cap is not.
     Solved by block Gauss-Seidel: each fan's bisection with the others held fixed. */
  Scenario.prototype.updateFlowField = function () {
    var p = this.p, pin = -p.dPstack, N = this.sys.length, self = this;
    var zero = this.sys.map(function () { return 0; });
    if (N === 0) {
      this.solvePressure(zero, this.P);
      this.computeFlows(this.P, zero);
      this.Qcap = 0; this.flowValid = true;
      return;
    }
    var P0 = this.solvePressure(zero), Q0 = this.computeFlows(P0, zero);
    var dP = [], A = [];                 // dP[i]: field per Pa of suction i;  A[k][i] = dQk/dSi
    for (var i = 0; i < N; i++) {
      var Sv = zero.slice(); Sv[i] = -100;
      var Pi = this.solvePressure(Sv), Qi = this.computeFlows(Pi, Sv);
      var d = new Float64Array(this.g.n);
      for (var c = 0; c < this.g.n; c++) d[c] = (Pi[c] - P0[c]) / -100;
      dP.push(d);
      for (var k = 0; k < N; k++) { A[k] = A[k] || []; A[k][i] = (Qi[k] - Q0[k]) / -100; }
    }
    var fan = FANS[p.fan], K = p.pipeLossK, S = zero.slice();
    var qSoil = function (k) { var q = Q0[k]; for (var i = 0; i < N; i++) q += A[k][i] * S[i]; return q; };
    var qCap = function (k) { return k === self.sumpSys ? capFlow(p, pin - S[k]) : 0; };
    for (var sweep = 0; sweep < (N > 1 ? 30 : 1); sweep++) {
      for (var k2 = 0; k2 < N; k2++) {
        var lo = -fan.pmax * 1.05, hi = 0;
        for (var it = 0; it < 70; it++) {
          S[k2] = 0.5 * (lo + hi);
          var Q = qSoil(k2) + qCap(k2);
          var gval = fan.pmax * (1 - Math.max(Q, 0) / fan.qmax) - (-S[k2] + K * Q * Math.abs(Q));
          if (gval > 0) hi = S[k2]; else lo = S[k2];
        }
        S[k2] = 0.5 * (lo + hi);
      }
    }
    for (var c2 = 0; c2 < this.g.n; c2++) {
      var v = P0[c2];
      for (var i2 = 0; i2 < N; i2++) v += S[i2] * dP[i2][c2];
      this.P[c2] = v;
    }
    this.Svec = S;
    this.Qsys = this.computeFlows(this.P, S);
    this.Qcap = this.sumpSys >= 0 ? capFlow(p, pin - S[this.sumpSys]) : 0;
    this.flowValid = true;
  };

  /* One implicit step of soil-gas radon (dt in s; Infinity = steady sweep) */
  Scenario.prototype.sweep = function (dt, Cold, sweeps) {
    var g = this.g, n = g.n, nx = g.nx, ny = g.ny, C = this.C;
    var Vp = this.Vp, lamV = LAMBDA * Vp, cInf = this.cInf, cOut = this.p.cOut;
    var storage = isFinite(dt) ? Vp / dt : 0;
    var Fx = this.Fx, Fy = this.Fy, qL = this.qL, Dx = this.Dx, Dy = this.Dy;
    for (var s = 0; s < sweeps; s++) {
      var dir = s & 1;
      for (var k = 0; k < n; k++) {
        var id = dir ? n - 1 - k : k;
        var i = id % nx, j = (id / nx) | 0;
        var ref = g.slab[id] ? this.Cin : cOut;
        var diag = storage + lamV + this.exch[id] + Math.max(this.qPipe[id], 0);
        var rhs = storage * (Cold ? Cold[id] : 0) + lamV * cInf + this.exch[id] * ref;
        var q = qL[id];
        if (q > 0) rhs += q * ref; else diag -= q;
        var f, dd;
        if (i > 0) { f = Fx[id - 1]; dd = Dx[id - 1]; diag += dd; rhs += dd * C[id - 1]; if (f > 0) rhs += f * C[id - 1]; else diag -= f; }
        if (i < nx - 1) { f = -Fx[id]; dd = Dx[id]; diag += dd; rhs += dd * C[id + 1]; if (f > 0) rhs += f * C[id + 1]; else diag -= f; }
        if (j > 0) { f = Fy[id - nx]; dd = Dy[id - nx]; diag += dd; rhs += dd * C[id - nx]; if (f > 0) rhs += f * C[id - nx]; else diag -= f; }
        if (j < ny - 1) { f = -Fy[id]; dd = Dy[id]; diag += dd; rhs += dd * C[id + nx]; if (f > 0) rhs += f * C[id + nx]; else diag -= f; }
        C[id] = rhs / diag;
      }
    }
  };

  /* radon fluxes into the house (pCi/L * m3/s) */
  Scenario.prototype.entry = function () {
    var g = this.g, src = 0, sinkCoef = 0, adv = 0, dif = 0, sump = 0;
    for (var id = 0; id < g.n; id++) {
      if (!g.slab[id]) continue;
      var q = -this.qL[id];          // flow from soil into house (positive = up)
      var e = 0;
      if (q > 0) { e += q * this.C[id]; adv += q * this.C[id]; } else sinkCoef += -q;
      e += this.exch[id] * this.C[id]; dif += this.exch[id] * this.C[id];
      sinkCoef += this.exch[id];
      src += e;
      if (id === this.sumpId) sump = e;
    }
    // house air drawn out through the sump cap by the fan
    if (this.Qcap > 0) sinkCoef += this.Qcap;
    return { src: src, sinkCoef: sinkCoef, adv: adv, dif: dif, sump: sump };
  };

  Scenario.prototype.updateIndoor = function (dt, CinOld) {
    var e = this.entry(), V = this.V, ach = this.p.ach / 3600;
    var storage = isFinite(dt) ? V / dt : 0;
    this.Cin = (storage * CinOld + e.src + ach * V * this.p.cOut) /
               (storage + e.sinkCoef + ach * V + LAMBDA * V);
    this.lastEntry = e;
  };

  Scenario.prototype.steady = function (iters) {
    if (!this.flowValid) this.updateFlowField();
    for (var k = 0; k < iters; k++) {
      this.sweep(Infinity, null, 4);
      this.updateIndoor(Infinity, this.Cin);
    }
  };

  Scenario.prototype.step = function (dt) {
    if (!this.flowValid) this.updateFlowField();
    var Cold = Float64Array.from(this.C), CinOld = this.Cin;
    for (var k = 0; k < 3; k++) {
      this.sweep(dt, Cold, 2);
      this.updateIndoor(dt, CinOld);
    }
  };

  Scenario.prototype.metrics = function () {
    var g = this.g, rev = 0, csum = 0;
    var pin = -this.p.dPstack;
    for (var id = 0; id < g.n; id++) {
      if (!g.slab[id]) continue;
      if (this.P[id] - pin < 0) rev++;
      csum += this.C[id];
    }
    var exhaust = this.Qcap > 0 ? this.Qcap * this.Cin : 0;
    for (id = 0; id < g.n; id++) exhaust += Math.max(this.qPipe[id], 0) * this.C[id];
    var e = this.lastEntry, self = this;
    var fans = this.sys.map(function (sy, i) {
      var soil = self.Qsys[i], cap = i === self.sumpSys ? self.Qcap : 0;
      return { type: sy.type, soilCfm: soil / M3S_PER_CFM, capCfm: cap / M3S_PER_CFM,
               flowCfm: (soil + cap) / M3S_PER_CFM, suctionInWC: -self.Svec[i] / PA_PER_INWC };
    });
    var tot = fans.reduce(function (t, f) { return t + f.flowCfm; }, 0);
    return {
      indoor: this.Cin,
      subslabAvg: csum / g.nSlab,
      coverage: rev / g.nSlab,
      fans: fans,
      flowCfm: tot,
      capCfm: this.Qcap / M3S_PER_CFM,
      exhaustPCiPerMin: exhaust * 1000 * 60,   // pCi/L * m3/s -> pCi/min
      sumpRnShare: e && e.src > 0 ? e.sump / e.src : 0,
      sumpSoilDp: this.P[this.sumpId] - pin,   // soil under sump vs indoor, Pa
      entry: e
    };
  };

  /* --------- Calibrate soil-gas radon so baseline indoor = target --------- */
  function calibrate(p, grid, cfg) {
    var p0 = Object.assign({}, p, { cOut: 0 });
    var s = new Scenario(p0, grid, cfg);
    s.cInf = 1; s.C.fill(0.5); s.Cin = 0;
    s.steady(400);
    var b = s.Cin;
    var p1 = Object.assign({}, p, { cOut: 1 });
    var s1 = new Scenario(p1, grid, cfg);
    s1.cInf = 0; s1.C.fill(0); s1.Cin = 1;
    s1.steady(60);
    var a = s1.Cin;                    // indoor per unit outdoor concentration
    return Math.max(0, (p.target - a * p.cOut) / b);
  }

  /* Baseline steady state. cfg = how the house is running when the reading is taken. */
  function makeBaseline(p, cfg) {
    cfg = cfg || { systems: [] };
    var grid = new Grid(p);
    var cInf = calibrate(p, grid, cfg);
    var base = new Scenario(p, grid, cfg);
    base.cInf = cInf;
    base.C.fill(cInf * 0.5);
    base.Cin = p.target;
    base.steady(400);
    return { grid: grid, base: base, cInf: cInf, steadyIndoor: base.Cin };
  }

  function cloneScenario(base, cfg, pOverride) {
    var s = new Scenario(pOverride || base.p, base.g, cfg || base.cfg);
    s.cInf = base.cInf;
    s.C.set(base.C);
    s.Cin = base.Cin;
    s.updateFlowField();
    return s;
  }

  var api = {
    FT: FT, LAMBDA: LAMBDA, PA_PER_INWC: PA_PER_INWC, M3S_PER_CFM: M3S_PER_CFM,
    FANS: FANS, defaults: defaults, soilProps: soilProps, sumpPos: sumpPos,
    Grid: Grid, Scenario: Scenario, makeBaseline: makeBaseline, cloneScenario: cloneScenario
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.RadonModel = api;
})(this);
