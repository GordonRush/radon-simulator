/*
 * Optimal locations for two suction pits, each on its own inline fan, with the
 * existing sump fan left as it is.
 *
 * The search is a generator: every model evaluation yields a progress report,
 * so it can run in a Web Worker (this file is also the worker script), on the
 * main thread in small slices, or in Node.
 *
 *   1. Coordinate scan: hold pit 2 fixed and try pit 1 at every point of a
 *      lattice covering all three slabs, then swap roles. Repeat while it helps.
 *   2. Pattern refinement: move each pit by 3, 1.5 and 0.75 ft in 8 directions
 *      while the objective improves.
 *   3. Final check of the winner at full solver accuracy.
 *
 * Search evaluations use a looser pressure-solver tolerance (cgTol 1e-10) and a
 * warm-started steady radon solve; both change readings by well under 1%.
 */
(function (root) {
  'use strict';
  var M = root.RadonModel;
  if (!M && typeof importScripts === 'function') { importScripts('model.js'); M = root.RadonModel; }
  if (!M && typeof require === 'function') M = require('./model.js');

  var OBJECTIVES = {
    occupied: { label: 'Higher of the basement and ground-floor readings', f: function (m) { return Math.max(m.indoor, m.ground); } },
    basement: { label: 'Basement reading', f: function (m) { return m.indoor; } },
    all:      { label: 'Highest of basement, crawlspace and ground floor', f: function (m) { return Math.max(m.indoor, m.crawl, m.ground); } }
  };

  /* o: { params (baseline), baseCfg, scenParams (after the change), objective, spacing } */
  function* search(o) {
    var t0 = Date.now();
    yield { phase: 'Calibrating the baseline', evals: 0 };
    var base = M.makeBaseline(o.params, o.baseCfg).base, g = base.g;
    var pFast = Object.assign({}, o.scenParams, { cgTol: 1e-10 });
    var f = (OBJECTIVES[o.objective] || OBJECTIVES.occupied).f;
    var cache = {}, evals = 0;
    var r2 = function (v) { return Math.round(v * 100) / 100; };

    function cfgOf(a, b) {
      return { systems: [{ type: 'pit', x: a.x, y: a.y }, { type: 'pit', x: b.x, y: b.y }, { type: 'sump' }] };
    }
    function ev(a, b) {
      var k = r2(a.x) + ',' + r2(a.y) + '|' + r2(b.x) + ',' + r2(b.y);
      if (cache[k]) return cache[k];
      var s = M.cloneScenario(base, cfgOf(a, b), pFast);
      s.steady(25);
      var m = s.metrics();
      evals++;
      return (cache[k] = { v: f(m), indoor: m.indoor, crawl: m.crawl, ground: m.ground });
    }
    // a pit must sit on a slab, at least ~1.4 ft from its walls, and not on the sump
    var OFF = [[1.4, 0], [-1.4, 0], [0, 1.4], [0, -1.4], [1, 1], [1, -1], [-1, 1], [-1, -1]];
    function ok(pt) {
      var id = g.cellAt(pt.x, pt.y);
      if (id < 0 || !g.slab[id] || id === base.sumpId) return false;
      var z = g.zone[id];
      for (var i = 0; i < OFF.length; i++) {
        var j = g.cellAt(pt.x + OFF[i][0], pt.y + OFF[i][1]);
        if (j < 0 || g.zone[j] !== z) return false;
      }
      return true;
    }
    var dist = function (a, b) { return Math.hypot(a.x - b.x, a.y - b.y); };

    // candidate lattice over all three slabs
    var sp = o.spacing || 5, cands = [];
    for (var y = g.oy + sp / 2; y < g.oy + g.ny; y += sp)
      for (var x = g.ox + sp / 2; x < g.ox + g.nx; x += sp) {
        var c = { x: x, y: y };
        if (ok(c)) cands.push(c);
      }

    // start: middle of the basement and middle of the crawlspace
    var cc = M.geometry(o.params).crawlCenter;
    var pts = [{ x: 36, y: 12 }, { x: Math.round(cc.x * 10) / 10, y: Math.round(cc.y * 10) / 10 }];
    var best = ev(pts[0], pts[1]);
    var plan = cands.length * 4 + 120;      // rough number of evaluations, for the progress bar
    var report = function (phase) {
      return { phase: phase, evals: evals, plan: plan, best: { a: pts[0], b: pts[1], v: best.v, indoor: best.indoor, crawl: best.crawl, ground: best.ground } };
    };
    yield report('Scanning');

    for (var round = 0; round < 3; round++) {
      var moved = false;
      for (var w = 0; w < 2; w++) {
        var other = pts[1 - w], bestPt = null;
        for (var ci = 0; ci < cands.length; ci++) {
          var cand = cands[ci];
          if (dist(cand, other) < 4) continue;
          var r = w === 0 ? ev(cand, other) : ev(other, cand);
          if (r.v < best.v - 1e-6) { best = r; bestPt = cand; }
          yield report('Scanning pipe ' + (w + 1) + ', pass ' + (round + 1));
        }
        if (bestPt) { pts[w] = bestPt; moved = true; }
      }
      if (!moved) break;
    }

    var DIRS = [[1, 0], [-1, 0], [0, 1], [0, -1], [0.7071, 0.7071], [0.7071, -0.7071], [-0.7071, 0.7071], [-0.7071, -0.7071]];
    var steps = [3, 1.5, 0.75];
    for (var si = 0; si < steps.length; si++) {
      var step = steps[si];
      for (var loop = 0; loop < 8; loop++) {
        var improved = false;
        for (var w2 = 0; w2 < 2; w2++) {
          var oth = pts[1 - w2], bp = null;
          for (var d = 0; d < DIRS.length; d++) {
            var q = { x: r2(pts[w2].x + DIRS[d][0] * step), y: r2(pts[w2].y + DIRS[d][1] * step) };
            if (!ok(q) || dist(q, oth) < 3) continue;
            var rr = w2 === 0 ? ev(q, oth) : ev(oth, q);
            if (rr.v < best.v - 1e-6) { best = rr; bp = q; }
            yield report('Refining in ' + step + ' ft steps');
          }
          if (bp) { pts[w2] = bp; improved = true; }
        }
        if (!improved) break;
      }
    }

    // final check at full accuracy
    var sf = M.cloneScenario(base, cfgOf(pts[0], pts[1]), o.scenParams);
    sf.steady(200);
    var mf = sf.metrics();
    return {
      a: pts[0], b: pts[1], v: f(mf), indoor: mf.indoor, crawl: mf.crawl, ground: mf.ground,
      zoneA: M.ZONE_NAMES[g.zone[g.cellAt(pts[0].x, pts[0].y)]], zoneB: M.ZONE_NAMES[g.zone[g.cellAt(pts[1].x, pts[1].y)]],
      fans: mf.fans.map(function (fn) { return { soilCfm: fn.soilCfm, flowCfm: fn.flowCfm, suctionInWC: fn.suctionInWC }; }),
      coverage: mf.coverageZone, evals: evals, ms: Date.now() - t0, candidates: cands.length
    };
  }

  /* Run a search in slices on the current thread (page fallback when Workers are unavailable). */
  function runSliced(o, onProgress, onDone, budgetMs) {
    var it = search(o), cancelled = false;
    (function tick() {
      if (cancelled) return;
      var t = Date.now(), r;
      do { r = it.next(); } while (!r.done && Date.now() - t < (budgetMs || 120));
      if (r.done) onDone(r.value); else { onProgress(r.value); setTimeout(tick, 0); }
    })();
    return { cancel: function () { cancelled = true; } };
  }

  var api = { OBJECTIVES: OBJECTIVES, search: search, runSliced: runSliced };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.RadonOptimize = api;

  // as a Web Worker: { id, opts } in; progress and done messages out
  if (typeof importScripts === 'function' && typeof document === 'undefined' && typeof module === 'undefined') {
    root.onmessage = function (e) {
      var id = e.data.id, it = search(e.data.opts), t = 0, r;
      try {
        while (!(r = it.next()).done) {
          if (Date.now() - t > 200) { root.postMessage({ id: id, type: 'progress', p: r.value }); t = Date.now(); }
        }
        root.postMessage({ id: id, type: 'done', result: r.value });
      } catch (err) {
        root.postMessage({ id: id, type: 'error', message: String(err && err.message || err) });
      }
    };
  }
})(this);
