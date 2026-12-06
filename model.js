/*
 * Radon sub-slab transport model
 * ------------------------------------------------------------------
 * Plan-view (depth-averaged) finite-volume model of the soil beneath and
 * around a house with three slabs at different depths, coupled to three
 * well-mixed indoor air spaces.
 *
 *  Footprint (from the ground-floor plan, origin at the NW outer corner of
 *  the main block, x east, y south, ft):
 *     - slab-on-grade wing (west end of the main block), slab 8 in below the floor
 *     - basement (rest of the main block, east wall slanted), slab 80 in below
 *     - crawlspace under the angled addition on the slanted wall, slab 56 in below
 *  Soil gas pressure  : steady Darcy flow, solved with preconditioned CG.
 *     - one soil layer whose bottom is soilDepth below the basement slab;
 *       under each slab the layer runs from that slab down, so it is thinner
 *       under deeper slabs; under open ground it runs from grade
 *     - between zones, gas must pass beneath the footing of the deeper wall
 *     - beyond the house, the soil surface is open to outdoor air (P = 0)
 *     - under each slab, soil gas reaches that slab's air space only through
 *       the slab (perimeter joint + interior cracks)
 *     - each air space sits below outdoor pressure by a stack effect that
 *       grows with its depth below the neutral plane
 *  Sump well          : 18 in dia x 18 in deep, concrete sides, soil bottom
 *       that is usually under standing water, in a basement corner.
 *  Suction systems    :
 *     'pit'  - pipe(s) through a slab into a suction pit (fixed-pressure cells)
 *     'sump' - fan pulls on the capped sump: soil gas through the bottom,
 *              basement air through the cap gaps (orifice flow)
 *     The fan operating point is where the fan curve meets the system curve.
 *  Radon in soil gas  : transient advection-diffusion-decay-generation,
 *     implicit upwind finite volume, Gauss-Seidel.
 *  Indoor radon       : three coupled boxes: basement, crawlspace, ground floor.
 *
 *  Concentrations are carried in pCi/L throughout (model is linear in them).
 */
(function (root) {
  'use strict';

  var FT = 0.3048;
  var IN = 0.0254;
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

  /* Slab zones (0 = open ground outside the house) and the air space each one feeds. */
  var Z_OUT = 0, Z_BSMT = 1, Z_CRAWL = 2, Z_SLAB = 3;
  var ZONE_NAMES = ['Outside', 'Basement', 'Crawlspace', 'Slab-on-grade wing'];
  var AIR_OF_ZONE = [-1, 0, 1, 2];          // air spaces: 0 basement, 1 crawlspace, 2 ground floor
  var AIR_NAMES = ['Basement', 'Crawlspace', 'Ground floor'];

  function defaults() {
    return {
      // plan (ft), from the ground-floor drawing
      mainWidthFt: 24.2,    // N-S width of the main block
      mainTopLenFt: 53.7,   // north wall length (to the slanted east wall)
      mainBotLenFt: 65.0,   // south wall length
      blueLenFt: 12.2,      // slab-on-grade wing at the west end
      pinkDepthFt: 18.5,    // angled addition, measured out from the slanted wall
      marginFt: 10,
      // slab tops, inches below the ground-floor level
      blueDropIn: 8, crawlDropIn: 56, bsmtDropIn: 80,
      framingIn: 10,        // floor framing: air space height = drop - framing
      groundCeilFt: 8,
      slabThickIn: 4,
      npHeightFt: 8,        // stack neutral plane above the ground floor
      sandFrac: 0.5,        // 0 = all clay, 1 = all sand
      soilDepth: 2.0,       // m of active soil below the basement slab
      porosity: 0.35,
      dPstack: 4.0,         // Pa, basement depressurization (stack effect)
      ach: 0.5,             // basement air changes per hour with outdoors
      crawlMixAch: 2.0,     // crawlspace <-> basement exchange, per hour of crawl volume
      crawlAch: 0.5,        // crawlspace <-> outdoors, per hour
      groundAch: 0.5,       // ground floor <-> outdoors, per hour
      upAch: 0.3,           // basement air rising to the ground floor, per hour of basement volume
      cOut: 0.4,            // pCi/L outdoor
      target: 20,           // pCi/L baseline basement reading
      sealed: false,        // slab-wall joints and cracks sealed?
      perimC: 3.0e-6,       // m2/(s Pa) per m: unsealed slab-wall joint conductance
      crackMult: 1.0,       // interior slab-crack leakage, multiple of typical (1e-8 m/(s Pa))
      fan: 'std',
      pitRadiusFt: 1.0,
      pipeLossK: 16600,     // Pa/(m3/s)^2, ~25 ft of 4" pipe/hose + elbows
      slabPipeIn: 4,        // nominal diameter of slab suction pipes, in (3 or 4); sump hose stays 4"
      Dconcrete: 3e-9,      // m2/s effective radon diffusivity of slab
      sumpCorner: 'll',     // basement corner: ul | ll (west end) | ur | lr (slanted east wall)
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

  /* ---------------- Plan geometry (ft) ---------------- */
  function geometry(p) {
    var W = p.mainWidthFt, Lb = p.blueLenFt, Lt = p.mainTopLenFt, Lbot = p.mainBotLenFt, d = p.pinkDepthFt;
    var ux = Lbot - Lt, uy = W, ul = Math.hypot(ux, uy);
    ux /= ul; uy /= ul;
    var nx = uy, ny = -ux;                     // outward normal of the slanted east wall
    var polys = {};
    polys[Z_SLAB] = [[0, 0], [Lb, 0], [Lb, W], [0, W]];
    polys[Z_BSMT] = [[Lb, 0], [Lt, 0], [Lbot, W], [Lb, W]];
    polys[Z_CRAWL] = [[Lt, 0], [Lt + d * nx, d * ny], [Lbot + d * nx, W + d * ny], [Lbot, W]];
    var c = polys[Z_CRAWL];
    return {
      polys: polys, wallU: [ux, uy], wallN: [nx, ny],
      crawlCenter: { x: (c[0][0] + c[2][0]) / 2, y: (c[0][1] + c[2][1]) / 2 },
      wallX: function (y) { return Lt + (Lbot - Lt) * y / W; }
    };
  }
  function inPoly(poly, x, y) {
    var inside = false;
    for (var i = 0, j = poly.length - 1; i < poly.length; j = i++) {
      var xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
      if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) inside = !inside;
    }
    return inside;
  }

  /* A point `off` ft in from a basement corner (ul/ll on the west wall, ur/lr on the slanted east wall). */
  function basementCorner(p, c, off) {
    off = off == null ? 1.75 : off;
    var W = p.mainWidthFt, y = (c === 'll' || c === 'lr') ? W - off : off;
    if (c === 'ul' || c === 'll') return { x: p.blueLenFt + off, y: y };
    return { x: geometry(p).wallX(y) - off * 1.2, y: y };
  }
  function sumpPos(p) { return basementCorner(p, p.sumpCorner, 1.75); }

  /* Depths (m below grade; grade = the slab-on-grade level), soil thickness under
     each zone, footing bottoms and stack factors. */
  function zoneInfo(p) {
    var gradeIn = p.blueDropIn;
    var depth = [0, (p.bsmtDropIn - gradeIn) * IN, (p.crawlDropIn - gradeIn) * IN, 0];
    var bottom = depth[Z_BSMT] + p.soilDepth;
    var H = depth.map(function (d) { return bottom - d; });
    // footing bottom: 0.3 m below the slab, never shallower than 42 in frost depth
    var wall = depth.map(function (d, z) { return z === Z_OUT ? 0 : Math.max(d + 0.3, 1.07); });
    var drop = [0, p.bsmtDropIn * IN, p.crawlDropIn * IN, p.blueDropIn * IN];
    var np = p.npHeightFt * FT, ref = np + p.bsmtDropIn * IN;
    var dPfac = drop.map(function (dr, z) { return z === Z_OUT ? 0 : (np + dr) / ref; });
    return { depth: depth, bottom: bottom, H: H, wall: wall, dPfac: dPfac };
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

  /* Pipe loss coefficient for one suction system, Pa/(m3/s)^2.
     pipeLossK is for 4 in Schedule 40 (4.026 in ID). Friction scales as D^-5 and
     fitting losses as D^-4 at the same flow; D^-4.75 blends the two for ~25 ft + elbows.
     The sump's 4 in hose is fixed. */
  var PIPE_ID_IN = { 3: 3.068, 4: 4.026 };
  function pipeK(p, sy) {
    if (sy && sy.type === 'sump') return p.pipeLossK;
    var nom = (sy && sy.pipeIn) || p.slabPipeIn || 4;
    var id = PIPE_ID_IN[nom] || nom;
    return p.pipeLossK * Math.pow(4.026 / id, 4.75);
  }

  /* ---------------- Grid ---------------- */
  function Grid(p) {
    var geo = geometry(p), polys = geo.polys;
    var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    [Z_BSMT, Z_CRAWL, Z_SLAB].forEach(function (z) {
      polys[z].forEach(function (pt) {
        minX = Math.min(minX, pt[0]); maxX = Math.max(maxX, pt[0]);
        minY = Math.min(minY, pt[1]); maxY = Math.max(maxY, pt[1]);
      });
    });
    var m = p.marginFt;
    this.ox = Math.floor(minX) - m; this.oy = Math.floor(minY) - m;      // world ft of cell (0,0)
    this.nx = Math.ceil(maxX) + m - this.ox; this.ny = Math.ceil(maxY) + m - this.oy;
    this.x0 = -this.ox; this.y0 = -this.oy;                                // cell index of the world origin
    this.dx = FT;
    this.n = this.nx * this.ny;
    this.area = this.dx * this.dx;
    this.geo = geo; this.polys = polys;
    this.zone = new Uint8Array(this.n);
    this.slab = new Uint8Array(this.n);
    this.edge = new Uint8Array(this.n);      // sides of a slab cell that meet a wall
    this.nZone = [0, 0, 0, 0];
    var nx = this.nx, ny = this.ny, id, i, j;
    for (j = 0; j < ny; j++) for (i = 0; i < nx; i++) {
      id = j * nx + i;
      var x = i + 0.5 + this.ox, y = j + 0.5 + this.oy, z = Z_OUT;
      if (inPoly(polys[Z_SLAB], x, y)) z = Z_SLAB;
      else if (inPoly(polys[Z_BSMT], x, y)) z = Z_BSMT;
      else if (inPoly(polys[Z_CRAWL], x, y)) z = Z_CRAWL;
      this.zone[id] = z; this.slab[id] = z ? 1 : 0; this.nZone[z]++;
    }
    this.nEdges = 0;
    for (j = 0; j < ny; j++) for (i = 0; i < nx; i++) {
      id = j * nx + i;
      if (!this.slab[id]) continue;
      var zz = this.zone[id], e = 0;
      if (i === 0 || this.zone[id - 1] !== zz) e++;
      if (i === nx - 1 || this.zone[id + 1] !== zz) e++;
      if (j === 0 || this.zone[id - nx] !== zz) e++;
      if (j === ny - 1 || this.zone[id + nx] !== zz) e++;
      this.edge[id] = e; this.nEdges += e;
    }
    this.nSlab = this.nZone[1] + this.nZone[2] + this.nZone[3];
  }
  Grid.prototype.cellAt = function (x, y) {
    var i = Math.floor(x - this.ox), j = Math.floor(y - this.oy);
    if (i < 0 || j < 0 || i >= this.nx || j >= this.ny) return -1;
    return j * this.nx + i;
  };
  Grid.prototype.nearestSlab = function (x, y) {
    var best = -1, bd = Infinity;
    for (var id = 0; id < this.n; id++) {
      if (!this.slab[id]) continue;
      var dx = (id % this.nx) + 0.5 + this.ox - x, dy = ((id / this.nx) | 0) + 0.5 + this.oy - y, d = dx * dx + dy * dy;
      if (d < bd) { bd = d; best = id; }
    }
    return best;
  };

  /* ---------------- Scenario: one house + its suction systems ----------------
     cfg = { systems: [ {type:'pit', x, y, r?} | {type:'pit', pits:[{x,y},...]} | {type:'sump'} ] }
     (world ft). Every system has its own inline fan of the selected model. */
  function Scenario(p, grid, cfg) {
    this.p = p; this.g = grid;
    this.cfg = cfg || { systems: [] };
    this.sys = this.cfg.systems || [];
    var n = grid.n;
    this.P = new Float64Array(n);
    this.C = new Float64Array(n);
    this.Cz = new Float64Array(3).fill(p.cOut);   // basement, crawlspace, ground floor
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
  Object.defineProperty(Scenario.prototype, 'Cin', {    // the basement reading
    get: function () { return this.Cz[0]; },
    set: function (v) { this.Cz[0] = v; }
  });

  Scenario.prototype.build = function () {
    var p = this.p, g = this.g, n = g.n, nx = g.nx;
    var sp = soilProps(p);
    this.k = sp.k; this.De = sp.De;
    var zi = zoneInfo(p); this.zi = zi;
    var a = g.area, H = zi.H;
    var faceH = function (i1, i2) {
      var z1 = g.zone[i1], z2 = g.zone[i2], h = Math.min(H[z1], H[z2]);
      if (z1 !== z2) h = Math.min(h, zi.bottom - Math.max(zi.wall[z1], zi.wall[z2]));
      return Math.max(h, 0.05);
    };
    this.Cx = new Float64Array(n); this.Cy = new Float64Array(n);
    this.Dx = new Float64Array(n); this.Dy = new Float64Array(n);
    for (var j = 0; j < g.ny; j++) for (var i = 0; i < nx; i++) {
      var id = j * nx + i, h;
      if (i < nx - 1) { h = faceH(id, id + 1); this.Cx[id] = sp.k * h / MU; this.Dx[id] = sp.De * h; }
      if (j < g.ny - 1) { h = faceH(id, id + nx); this.Cy[id] = sp.k * h / MU; this.Dy[id] = sp.De * h; }
    }
    var gInt = 1.0e-8 * p.crackMult * (p.sealed ? 0.4 : 1);   // m/(s Pa) interior cracks
    var cPerim = p.sealed ? 1.5e-7 : p.perimC;     // m2/(s Pa) per m of slab-wall joint
    var Lv = p.soilDepth / 2;                      // vertical path from open ground to the surface
    var gOpen = sp.k / (MU * Lv);
    var d = p.slabThickIn * IN, L = Math.sqrt(p.Dconcrete / LAMBDA);
    var hd = Math.sqrt(p.Dconcrete * LAMBDA) / Math.sinh(d / L);
    this.leak = new Float64Array(n); this.Pref = new Float64Array(n);
    this.exch = new Float64Array(n); this.Vp = new Float64Array(n);
    this.air = new Int8Array(n);
    for (var c = 0; c < n; c++) {
      var z = g.zone[c];
      this.air[c] = AIR_OF_ZONE[z];
      this.Vp[c] = p.porosity * H[z] * a;
      if (z) {
        this.leak[c] = gInt * a + cPerim * g.dx * g.edge[c];
        this.Pref[c] = -p.dPstack * zi.dPfac[z];
        this.exch[c] = hd * a;
      } else {
        this.leak[c] = gOpen * a;
        this.Pref[c] = 0;
        this.exch[c] = sp.De / Lv * a;
      }
    }
    // sump well (a basement cell)
    var spos = sumpPos(p);
    this.sumpPos = spos;
    var sid = g.cellAt(spos.x, spos.y);
    if (sid < 0 || g.zone[sid] !== Z_BSMT) sid = g.nearestSlab(spos.x, spos.y);
    this.sumpId = sid;
    this.Gb = sumpBottomG(p, sp);
    // no fan on the sump: if the cap leaks, the sump air space sits at basement
    // pressure, so the bottom is a (small) soil-to-basement opening
    if (this.sumpSys < 0 && p.capLeakIn2 > 0) {
      this.leak[sid] += this.Gb;
      if (!p.sumpWater) this.exch[sid] += sp.De / 0.05 * Math.PI * 0.2286 * 0.2286 * 0.3;
    }
    // air spaces
    this.Vz = [
      g.nZone[Z_BSMT] * a * (p.bsmtDropIn - p.framingIn) * IN,
      g.nZone[Z_CRAWL] * a * (p.crawlDropIn - p.framingIn) * IN,
      g.nSlab * a * p.groundCeilFt * FT
    ];
    this.markPits();
  };

  Scenario.prototype.markPits = function () {
    var g = this.g, self = this;
    this.fix.fill(0);
    var pits = [];   // a 'pit' system may manifold several pits onto one fan: {pits:[{x,y},...]}
    this.sys.forEach(function (sy, si) {
      if (sy.type !== 'pit') return;
      (sy.pits || [sy]).forEach(function (pp) { pits.push({ si: si, x: pp.x, y: pp.y, r: pp.r || sy.r }); });
    });
    pits.forEach(function (pt) {
      var r = Math.max(pt.r || self.p.pitRadiusFt, 0.5);
      var cid = g.cellAt(pt.x, pt.y);
      if (cid < 0 || !g.slab[cid]) cid = g.nearestSlab(pt.x, pt.y);
      var cz = g.zone[cid];
      for (var id = 0; id < g.n; id++) {
        if (g.zone[id] !== cz || id === self.sumpId) continue;   // a pit stays under its own slab
        var dx = (id % g.nx) + 0.5 + g.ox - pt.x, dy = ((id / g.nx) | 0) + 0.5 + g.oy - pt.y;
        if (dx * dx + dy * dy <= r * r + 1e-9) self.fix[id] = pt.si + 1;
      }
      if (cid !== self.sumpId) self.fix[cid] = pt.si + 1;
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
    var tol = (this.p.cgTol || 1e-20) * Math.max(bn, 1e-30);
    for (var it = 0; it < 5000; it++) {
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
    var fan = FANS[p.fan], S = zero.slice();
    var Kv = this.sys.map(function (sy) { return pipeK(p, sy); });
    var qSoil = function (k) { var q = Q0[k]; for (var i = 0; i < N; i++) q += A[k][i] * S[i]; return q; };
    var qCap = function (k) { return k === self.sumpSys ? capFlow(p, pin - S[k]) : 0; };
    for (var sweep = 0; sweep < (N > 1 ? 30 : 1); sweep++) {
      for (var k2 = 0; k2 < N; k2++) {
        var lo = -fan.pmax * 1.05, hi = 0;
        for (var it = 0; it < 70; it++) {
          S[k2] = 0.5 * (lo + hi);
          var Q = qSoil(k2) + qCap(k2);
          var gval = fan.pmax * (1 - Math.max(Q, 0) / fan.qmax) - (-S[k2] + Kv[k2] * Q * Math.abs(Q));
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
    var cInf = this.cInf, cOut = this.p.cOut, fin = isFinite(dt);
    var Fx = this.Fx, Fy = this.Fy, qL = this.qL, Dx = this.Dx, Dy = this.Dy, Vp = this.Vp, air = this.air, Cz = this.Cz;
    for (var s = 0; s < sweeps; s++) {
      var dir = s & 1;
      for (var k = 0; k < n; k++) {
        var id = dir ? n - 1 - k : k;
        var i = id % nx, j = (id / nx) | 0;
        var ref = air[id] >= 0 ? Cz[air[id]] : cOut;
        var storage = fin ? Vp[id] / dt : 0, lamV = LAMBDA * Vp[id];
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

  /* radon fluxes into each air space (pCi/L * m3/s) */
  Scenario.prototype.entry = function () {
    var g = this.g, src = [0, 0, 0], sink = [0, 0, 0], adv = 0, dif = 0, sump = 0;
    for (var id = 0; id < g.n; id++) {
      var a = this.air[id];
      if (a < 0) continue;
      var q = -this.qL[id];          // flow from soil into the air space (positive = up)
      var e = 0;
      if (q > 0) { e += q * this.C[id]; adv += q * this.C[id]; } else sink[a] += -q;
      e += this.exch[id] * this.C[id]; dif += this.exch[id] * this.C[id];
      sink[a] += this.exch[id];
      src[a] += e;
      if (id === this.sumpId) sump = e;
    }
    if (this.Qcap > 0) sink[0] += this.Qcap;   // basement air drawn out through the sump cap
    return { src: src, sink: sink, total: src[0] + src[1] + src[2], adv: adv, dif: dif, sump: sump };
  };

  /* Basement (0) and crawlspace (1) exchange air; basement air rises into the ground floor (2). */
  Scenario.prototype.updateIndoor = function (dt, CzOld) {
    var e = this.entry(), V = this.Vz, p = this.p, co = p.cOut, fin = isFinite(dt);
    var sb = fin ? V[0] / dt : 0, sk = fin ? V[1] / dt : 0, sg = fin ? V[2] / dt : 0;
    var Qb = p.ach / 3600 * V[0], Qk = p.crawlAch / 3600 * V[1], Qg = p.groundAch / 3600 * V[2];
    var Qup = p.upAch / 3600 * V[0], M = p.crawlMixAch / 3600 * V[1], Qc = Math.max(this.Qcap, 0);
    var a11 = sb + e.sink[0] + Qb + Qup + LAMBDA * V[0] + M;
    var r1 = sb * CzOld[0] + e.src[0] + (Qb + Qup + Qc) * co;
    var a22 = sk + e.sink[1] + Qk + LAMBDA * V[1] + M;
    var r2 = sk * CzOld[1] + e.src[1] + Qk * co;
    var det = a11 * a22 - M * M;
    var Cb = (r1 * a22 + M * r2) / det, Ck = (a11 * r2 + M * r1) / det;
    var Cg = (sg * CzOld[2] + e.src[2] + Qg * co + Qup * Cb) / (sg + e.sink[2] + Qg + Qup + LAMBDA * V[2]);
    this.Cz[0] = Cb; this.Cz[1] = Ck; this.Cz[2] = Cg;
    this.lastEntry = e;
  };

  Scenario.prototype.steady = function (iters) {
    if (!this.flowValid) this.updateFlowField();
    for (var k = 0; k < iters; k++) {
      this.sweep(Infinity, null, 4);
      this.updateIndoor(Infinity, this.Cz);
    }
  };

  Scenario.prototype.step = function (dt) {
    if (!this.flowValid) this.updateFlowField();
    var Cold = Float64Array.from(this.C), CzOld = Float64Array.from(this.Cz);
    for (var k = 0; k < 3; k++) {
      this.sweep(dt, Cold, 2);
      this.updateIndoor(dt, CzOld);
    }
  };

  Scenario.prototype.metrics = function () {
    var g = this.g, rev = 0, csum = 0, revZ = [0, 0, 0, 0];
    var pin = -this.p.dPstack;
    for (var id = 0; id < g.n; id++) {
      if (!g.slab[id]) continue;
      if (this.P[id] - this.Pref[id] < 0) { rev++; revZ[g.zone[id]]++; }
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
      indoor: this.Cz[0],
      crawl: this.Cz[1],
      ground: this.Cz[2],
      subslabAvg: csum / g.nSlab,
      coverage: rev / g.nSlab,
      coverageZone: { basement: revZ[Z_BSMT] / g.nZone[Z_BSMT], crawl: revZ[Z_CRAWL] / g.nZone[Z_CRAWL], slab: revZ[Z_SLAB] / g.nZone[Z_SLAB] },
      fans: fans,
      flowCfm: tot,
      capCfm: this.Qcap / M3S_PER_CFM,
      exhaustPCiPerMin: exhaust * 1000 * 60,   // pCi/L * m3/s -> pCi/min
      sumpRnShare: e && e.total > 0 ? e.sump / e.total : 0,
      sumpSoilDp: this.P[this.sumpId] - pin,   // soil under sump vs basement, Pa
      entry: e
    };
  };

  /* --------- Calibrate soil-gas radon so the baseline basement reading = target --------- */
  function calibrate(p, grid, cfg) {
    var p0 = Object.assign({}, p, { cOut: 0 });
    var s = new Scenario(p0, grid, cfg);
    s.cInf = 1; s.C.fill(0.5); s.Cz.fill(0);
    s.steady(400);
    var b = s.Cz[0];
    var p1 = Object.assign({}, p, { cOut: 1 });
    var s1 = new Scenario(p1, grid, cfg);
    s1.cInf = 0; s1.C.fill(0); s1.Cz.fill(1);
    s1.steady(80);
    var a = s1.Cz[0];                  // basement per unit outdoor concentration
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
    base.Cz.fill(p.target);
    base.steady(400);
    return { grid: grid, base: base, cInf: cInf, steadyIndoor: base.Cin };
  }

  function cloneScenario(base, cfg, pOverride) {
    var s = new Scenario(pOverride || base.p, base.g, cfg || base.cfg);
    s.cInf = base.cInf;
    s.C.set(base.C);
    s.Cz.set(base.Cz);
    s.updateFlowField();
    return s;
  }

  var api = {
    FT: FT, LAMBDA: LAMBDA, PA_PER_INWC: PA_PER_INWC, M3S_PER_CFM: M3S_PER_CFM,
    FANS: FANS, Z_OUT: Z_OUT, Z_BSMT: Z_BSMT, Z_CRAWL: Z_CRAWL, Z_SLAB: Z_SLAB,
    ZONE_NAMES: ZONE_NAMES, AIR_NAMES: AIR_NAMES,
    defaults: defaults, soilProps: soilProps, geometry: geometry, zoneInfo: zoneInfo,
    basementCorner: basementCorner, sumpPos: sumpPos, pipeK: pipeK,
    Grid: Grid, Scenario: Scenario, makeBaseline: makeBaseline, cloneScenario: cloneScenario
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.RadonModel = api;
})(this);
