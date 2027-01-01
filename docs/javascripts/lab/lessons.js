/* Interactive lessons of the guide pages. circle-lab.js loads this file on a
   page that has one of these mounts, and supplies the shared helpers:
     data-lab="bayes"       docs/bayes-basics.md
     data-lab="regression"  docs/regression-basics.md
     data-lab="pooling"     docs/regression-basics.md
     data-lab="steps"       docs/rediscretization.md
     data-lab="mixture"     docs/math/mixtures.md
     data-lab="prior"       docs/priors.md
     data-lab="tests"       docs/classical-tests.md
     data-lab="question"    a question to answer before reading on

   Every posterior here is computed exactly, without a sampler. Given the
   concentration, a von Mises prior on the mean direction is conjugate, so
   only the concentration needs a grid. tests/test_docs_lessons.py compares
   the functions in `math` with SciPy. */
(() => {
  const U = window.uwLab;
  if (!U) return;
  const { TAU, deg, rad, wrapPi, bearing, fmtDeg, fmtSigned, logI0, A1, vmDensity, vmQuantiles, vmSample, mulberry, resultant, P, el, h, ringPath, ringArea, compass, svgPoint, readouts, shell, slider } = U;

  // ====================================================================
  // Calculations
  // ====================================================================
  const softplus = (x) => (x > 30 ? x : Math.log1p(Math.exp(x)));
  const invSoftplus = (y) => (y > 30 ? y : Math.log(Math.expm1(y)));
  const clamp = (x, a, b) => Math.min(b, Math.max(a, x));

  // Concentration whose mean resultant length is R (bisection on the log scale).
  function A1inv(R) {
    if (R <= 0) return 0;
    let lo = Math.log(1e-4), hi = Math.log(1e4);
    for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (A1(Math.exp(m)) < R) lo = m; else hi = m; }
    return Math.exp((lo + hi) / 2);
  }

  // Concentration grid, even on the log scale.
  const NK = 220, K_LO = Math.log(0.01), K_HI = Math.log(400);
  const KGRID = Float64Array.from({ length: NK }, (_, i) => Math.exp(K_LO + ((i + 0.5) / NK) * (K_HI - K_LO)));
  const KLOGI0 = KGRID.map(logI0);

  /* Posterior of one von Mises sample with
       mu ~ vonMises(0, kMu),  kappa = softplus(eta),  eta ~ Normal(centre, sd).
     Returns, for each concentration k of the grid, its posterior weight w, and
     the direction m and concentration rho of mu given k. */
  function posterior(angles, { kMu = 1, centre = invSoftplus(2), sd = 1 } = {}) {
    let C = 0, S = 0;
    angles.forEach((a) => { C += Math.cos(a); S += Math.sin(a); });
    const n = angles.length, lw = new Float64Array(NK), m = new Float64Array(NK), rho = new Float64Array(NK);
    let top = -Infinity;
    for (let i = 0; i < NK; i++) {
      const k = KGRID[i], x = k * C + kMu, y = k * S;
      m[i] = Math.atan2(y, x); rho[i] = Math.hypot(x, y);
      const eta = invSoftplus(k), z = (eta - centre) / sd;
      // prior density of kappa, times kappa for the log-spaced grid
      const prior = -0.5 * z * z - Math.log(-Math.expm1(-k)) + Math.log(k);
      lw[i] = prior - n * KLOGI0[i] + logI0(rho[i]);
      if (lw[i] > top) top = lw[i];
    }
    let sum = 0;
    const w = lw.map((v) => { const e = Math.exp(v - top); sum += e; return e; });
    for (let i = 0; i < NK; i++) w[i] /= sum;
    return { n, w, m, rho };
  }

  const GRID = (n) => Float64Array.from({ length: n }, (_, i) => -Math.PI + (TAU * i) / n);
  const ANG = GRID(720);

  // Density of the mean direction at the angles of `grid`.
  function muDensity(post, grid = ANG) {
    const out = new Float64Array(grid.length);
    for (let i = 0; i < NK; i++) {
      if (post.w[i] < 1e-7) continue;
      const lc = logI0(post.rho[i]);
      for (let j = 0; j < grid.length; j++) out[j] += (post.w[i] * Math.exp(post.rho[i] * Math.cos(grid[j] - post.m[i]) - lc)) / TAU;
    }
    return out;
  }
  // Density of a new heading, averaged over the posterior.
  function predictive(post, grid) {
    const out = new Float64Array(grid.length);
    for (let i = 0; i < NK; i++) {
      if (post.w[i] < 1e-5) continue;
      const k = KGRID[i], r = post.rho[i], base = KLOGI0[i] + logI0(r);
      for (let j = 0; j < grid.length; j++) {
        const len = Math.sqrt(Math.max(0, k * k + r * r + 2 * k * r * Math.cos(grid[j] - post.m[i])));
        out[j] += (post.w[i] * Math.exp(logI0(len) - base)) / TAU;
      }
    }
    return out;
  }
  /* Highest density region of a density on an even grid round the circle, as
     arcs [start, end] in radians with start <= end. */
  function hdiArcs(dens, prob = 0.9) {
    const n = dens.length, order = Array.from(dens.keys()).sort((a, b) => dens[b] - dens[a]);
    const total = dens.reduce((a, b) => a + b, 0), inside = new Uint8Array(n);
    let acc = 0;
    for (const i of order) { inside[i] = 1; acc += dens[i] / total; if (acc >= prob) break; }
    const step = TAU / n, first = inside.indexOf(0);
    if (first < 0) return [[-Math.PI, Math.PI]];
    const arcs = [];
    for (let j = 1, start = -1; j <= n; j++) {
      const i = (first + j) % n;
      if (inside[i] && start < 0) start = first + j;
      if (!inside[i] && start >= 0) { arcs.push([-Math.PI + step * (start - 0.5), -Math.PI + step * (first + j - 0.5)]); start = -1; }
    }
    return arcs;
  }
  // Highest density interval and mean of the concentration. The grid is
  // refined by interpolation, for an interval accurate to the first decimal.
  function kappaSummary(post, prob = 0.9) {
    const F = 12, step = (K_HI - K_LO) / NK, k = [], dens = [], mass = [];
    let total = 0, mean = 0;
    for (let i = 0; i < NK - 1; i++) {
      for (let j = 0; j < F; j++) {
        const t = j / F, w = post.w[i] ** (1 - t) * post.w[i + 1] ** t, v = KGRID[i] * Math.exp(t * step);
        k.push(v); mass.push(w); dens.push(w / v); total += w; mean += w * v;
      }
    }
    const order = [...dens.keys()].sort((a, b) => dens[b] - dens[a]);
    let acc = 0, lo = k.length, hi = -1;
    for (const i of order) { acc += mass[i] / total; lo = Math.min(lo, i); hi = Math.max(hi, i); if (acc >= prob) break; }
    return { lo: k[lo], hi: k[hi], mean: mean / total };
  }
  const gridMean = (dens, grid) => {
    let C = 0, S = 0;
    dens.forEach((d, i) => { C += d * Math.cos(grid[i]); S += d * Math.sin(grid[i]); });
    return { mean: Math.atan2(S, C), R: Math.hypot(C, S) / dens.reduce((a, b) => a + b, 0) };
  };

  // ---------- classical tests ----------
  // P(F > f) for an F distribution with 1 and d degrees of freedom, d a whole
  // number: the two tails of Student's t (Abramowitz & Stegun 1964, 26.7.3-4).
  function fTail(f, d) {
    const th = Math.atan(Math.sqrt(f / d)), c = Math.cos(th), odd = d % 2 === 1;
    let term = odd ? c : 1, sum = d > 1 ? term : 0;
    for (let j = odd ? 3 : 2; j <= d - 2; j += 2) { term *= ((j - 1) / j) * c * c; sum += term; }
    const inside = odd ? (2 / Math.PI) * (th + Math.sin(th) * sum) : Math.sin(th) * sum;
    return Math.max(0, 1 - inside);
  }
  // Watson-Williams test of two samples (Mardia & Jupp 2000, eq. 7.4.11).
  function watsonWilliams(a, b) {
    const N = a.length + b.length, R1 = resultant(a).R * a.length, R2 = resultant(b).R * b.length;
    const R = resultant([...a, ...b]).R * N, k = A1inv((R1 + R2) / N);
    const F = Math.max(0, ((1 + 3 / (8 * k)) * (N - 2) * (R1 + R2 - R)) / (N - R1 - R2));
    return { F, p: fTail(F, N - 2) };
  }
  // Posterior of the rotation from sample a to sample b, each with its own
  // concentration, a uniform prior on direction and the prior on eta above.
  function rotationPosterior(a, b) {
    const pa = muDensity(posterior(a, { kMu: 0 })), pb = muDensity(posterior(b, { kMu: 0 })), n = ANG.length;
    const out = new Float64Array(n);
    for (let i = 0; i < n; i++) { if (pa[i] < 1e-9) continue; for (let d = 0; d < n; d++) out[d] += pa[i] * pb[(i + d + n / 2) % n]; }
    const arcs = hdiArcs(out);
    return { mean: gridMean(out, ANG).mean, lo: arcs[0][0], hi: arcs[arcs.length - 1][1], one: arcs.length === 1 };
  }

  // ---------- regression ----------
  // theta = [b0, b1, a0, a1]: direction b0 + b1 x, concentration softplus(a0 + a1 x)
  function regressionLogLik(theta, data) {
    let s = 0;
    for (const { x, y } of data) { const k = softplus(theta[2] + theta[3] * x); s += k * Math.cos(y - theta[0] - theta[1] * x) - logI0(k) - Math.log(TAU); }
    return s;
  }
  // Maximum of f near start (Nelder-Mead).
  function maximise(f, start, size = 0.4) {
    let pts = [start, ...start.map((_, i) => start.map((v, j) => v + (i === j ? size : 0)))].map((p) => ({ p, f: f(p) }));
    const n = start.length;
    for (let it = 0; it < 600; it++) {
      pts.sort((a, b) => b.f - a.f);
      if (pts[0].f - pts[n].f < 1e-9) break;
      const c = start.map((_, j) => pts.slice(0, n).reduce((s, q) => s + q.p[j], 0) / n);
      const at = (t) => { const p = c.map((v, j) => v + t * (pts[n].p[j] - v)); return { p, f: f(p) }; };
      const r = at(-1);
      if (r.f > pts[0].f) { const e = at(-2); pts[n] = e.f > r.f ? e : r; }
      else if (r.f > pts[n - 1].f) pts[n] = r;
      else {
        const q = at(r.f > pts[n].f ? -0.5 : 0.5);
        if (q.f > Math.max(r.f, pts[n].f)) pts[n] = q;
        else pts = pts.map((o, i) => { if (!i) return o; const p = o.p.map((v, j) => (v + pts[0].p[j]) / 2); return { p, f: f(p) }; });
      }
    }
    return pts[0].p;
  }
  // Half-width of the sector that holds 90% of headings, by concentration.
  const HALF = Array.from({ length: 81 }, (_, i) => vmQuantiles(Math.exp(Math.log(0.02) + (i / 80) * Math.log(50 / 0.02)), [0.95])[0]);
  function halfWidth(k) {
    const t = clamp(((Math.log(k) - Math.log(0.02)) / Math.log(50 / 0.02)) * 80, 0, 79.999), i = Math.floor(t);
    return HALF[i] + (t - i) * (HALF[i + 1] - HALF[i]);
  }

  // ---------- trajectories ----------
  /* Points of a track that are a straight-line distance L apart: from each
     kept point, the first place where the track crosses a circle of radius L. */
  function rediscretize(track, L) {
    const out = [track[0]];
    let [cx, cy] = track[0], i = 1, t0 = 0;
    while (i < track.length) {
      const [ax, ay] = track[i - 1], [bx, by] = track[i];
      if (Math.hypot(bx - cx, by - cy) >= L) {
        const dx = bx - ax, dy = by - ay, fx = ax - cx, fy = ay - cy;
        const A = dx * dx + dy * dy, B = 2 * (fx * dx + fy * dy), D = Math.max(0, B * B - 4 * A * (fx * fx + fy * fy - L * L));
        const t = clamp((-B + Math.sqrt(D)) / (2 * A), t0, 1);
        cx = ax + t * dx; cy = ay + t * dy; t0 = t;
        out.push([cx, cy]);
      } else { i++; t0 = 0; }
    }
    return out;
  }
  const stepHeadings = (pts) => pts.slice(1).map((p, i) => Math.atan2(p[0] - pts[i][0], p[1] - pts[i][1]));

  const math = { softplus, invSoftplus, A1inv, KGRID, posterior, muDensity, predictive, hdiArcs, kappaSummary, gridMean, ANG, GRID, fTail, watsonWilliams, rotationPosterior, regressionLogLik, maximise, halfWidth, rediscretize, stepHeadings };
  U.math = math;

  // ====================================================================
  // Shared pieces of the figures
  // ====================================================================
  const M = () => window.uwMotion;
  const text = (g, x, y, s, attrs = {}) => { const t = el("text", { x, y, "font-size": 14, fill: "var(--uw-on-surface-variant)", ...attrs }, g); t.textContent = s; return t; };
  const clear = (n) => { while (n.firstChild) n.firstChild.remove(); };
  const button = (label, fn, filled) => { const b = h("button", { class: "uw-btn" + (filled ? " uw-btn--filled" : ""), type: "button" }, label); b.addEventListener("click", fn); return b; };
  const row = (...kids) => { const r = h("div", { class: "uw-controls" }); r.append(...kids); return r; };
  const minus = (t) => t.replace(/-/g, "−");
  const half = (w) => `${Math.round(deg(w))}°`;
  const fmtArc = (arcs) => (arcs.length !== 1 ? "several" : arcs[0][1] - arcs[0][0] > rad(330) ? "any direction" : minus(`${fmtSigned(arcs[0][0])} to ${fmtSigned(arcs[0][1])}`));
  // A key with each symbol and its label in one piece.
  const keyed = (html) => html.replace(/(<span class="uw-key__[^>]*><\/span>)((?:(?!<span).)*)/g, '<span class="uw-key__item">$1$2</span> ');
  function arcPath(a, b, r) {
    let d = "";
    const n = Math.max(2, Math.ceil(Math.abs(b - a) / 0.04));
    for (let i = 0; i <= n; i++) { const [x, y] = P(a + ((b - a) * i) / n, r); d += (i ? "L" : "M") + x.toFixed(2) + " " + y.toFixed(2); }
    return d;
  }

  // An array of numbers that glides to its new values.
  function glide(values, draw) {
    let now = Float64Array.from(values), to = now;
    const lp = M().loop((dt) => {
      const f = M().reduced() ? 1 : 1 - Math.exp(-dt * 14);
      let busy = false;
      for (let i = 0; i < now.length; i++) {
        const gap = to[i] - now[i];
        if (Math.abs(gap) < 1e-4) now[i] = to[i]; else { now[i] += gap * f; busy = busy || f < 1; }
      }
      draw(now);
      return busy;
    });
    return { set(v, jump) { to = Float64Array.from(v); if (jump || to.length !== now.length) now = Float64Array.from(to); lp.kick(); } };
  }
  // A curve round the ring from values on GRID(n).
  const ringFn = (v) => (a) => {
    const n = v.length, t = (((a + Math.PI) / TAU) * n + n) % n, i = Math.floor(t);
    return v[i % n] + (t - i) * (v[(i + 1) % n] - v[i % n]);
  };

  /* A short list of things to try. Each is ticked when the figure reaches it,
     and then says what there was to see. Nothing is ticked before the reader
     has changed something. */
  function tasks(lab, defs) {
    const box = h("div", { class: "uw-tasks" });
    box.appendChild(h("p", { class: "uw-tasks__title" }, "Try this"));
    const list = h("ul", { class: "uw-tasks__list" });
    const items = defs.map(({ text: t, test, why }) => {
      const li = h("li", { class: "uw-task" });
      li.appendChild(h("span", { class: "uw-task__mark", "aria-hidden": "true" }));
      const words = h("div");
      words.appendChild(h("span", {}, t));
      const more = h("p", { class: "uw-task__why", role: "status" });
      words.appendChild(more);
      li.appendChild(words);
      list.appendChild(li);
      return { li, test, why, more, done: false };
    });
    box.appendChild(list);
    lab.appendChild(box);
    let touched = false;
    ["pointerdown", "keydown", "input"].forEach((e) => lab.addEventListener(e, () => { touched = true; }, true));
    return () => {
      if (!touched) return;
      items.forEach((it) => {
        if (it.done || !it.test()) return;
        it.done = true;
        it.li.classList.add("is-done");
        it.more.textContent = typeof it.why === "function" ? it.why() : it.why;
      });
    };
  }

  // A handle on a ring that can be dragged or moved with the arrow keys.
  function ringHandle(svg, g, { label, r = 9, onMove, fill = "var(--uw-primary)" }) {
    const node = el("g", { class: "uw-handle", tabindex: 0, role: "slider", "aria-label": label, "aria-valuemin": -180, "aria-valuemax": 180 }, g);
    el("circle", { r: r * 2.2, fill: "transparent" }, node);
    el("circle", { class: "uw-handle-ring", r, fill, stroke: "var(--uw-surface-c-low)", "stroke-width": 2 }, node);
    let on = false, angle = 0;
    const api = {
      node,
      place(a, rr) {
        angle = a;
        const [x, y] = P(a, rr);
        node.setAttribute("transform", `translate(${x} ${y})`);
        node.setAttribute("aria-valuenow", Math.round(deg(wrapPi(a)))); node.setAttribute("aria-valuetext", fmtSigned(a));
      },
    };
    node.addEventListener("pointerdown", (e) => { on = true; node.setPointerCapture(e.pointerId); node.focus({ preventScroll: true }); e.stopPropagation(); });
    node.addEventListener("pointermove", (e) => { if (on) onMove(svgPoint(svg, e).angle); });
    ["pointerup", "pointercancel"].forEach((t) => node.addEventListener(t, () => { on = false; }));
    node.addEventListener("keydown", (e) => {
      const s = { ArrowLeft: -1, ArrowDown: -1, ArrowRight: 1, ArrowUp: 1 }[e.key];
      if (!s) return;
      e.preventDefault();
      onMove(wrapPi(angle + rad(s * (e.shiftKey ? 15 : 5))));
    });
    return api;
  }

  // For the figures of the example studies in studies.js.
  U.parts = { clamp, text, clear, button, row, minus, keyed, arcPath, glide, ringFn, tasks, ringHandle };

  // ====================================================================
  // Bayesian basics: the posterior after each heading
  // ====================================================================
  function bayesLab(mount) {
    const { lab, body } = shell(mount, {
      title: "How each heading changes the posterior",
      hint: "Release the ten beetles one at a time. A click on the left circle adds a heading of your own, and headings can be dragged.",
    });
    const BEETLES = [55, -6, 70, 40, 126, 24, 64, -1, 55, 21], NG = 180, grid = GRID(NG);
    const R0 = 1, SC = 1.15, RIM = 2.15;

    const left = h("div", { class: "uw-pane" });
    left.appendChild(h("p", { class: "uw-pane__title" }, "Headings"));
    const svg = el("svg", { class: "uw-stage uw-stage--pan", viewBox: "-245 -245 490 490", role: "img", "aria-label": "Headings on the outer rim, the predicted density of the next heading, and the 90% interval of the mean direction" });
    const g = el("g", {}, svg);
    const band = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.16 }, g);
    compass(g, R0, true, 15);
    const curve = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 3 }, g);
    const arc = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 9, "stroke-linecap": "round", "stroke-opacity": 0.85 }, g);
    const arrow = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-blue)", "stroke-width": 3, "stroke-linecap": "round" }, g);
    const dotsG = el("g", {}, g);
    left.appendChild(svg);
    left.appendChild(h("p", { class: "uw-key" }, keyed('<span class="uw-key__dot uw-key__dot--obs"></span>headings <span class="uw-key__line"></span>density of the next heading <span class="uw-key__bar"></span>90% HDI of μ')));

    const mid = h("div", { class: "uw-pane" });
    mid.appendChild(h("p", { class: "uw-pane__title" }, "Mean direction μ and concentration κ"));
    const KM = 8, kr = (k) => 0.55 + (Math.min(k, KM) / KM) * 1.6;
    const sv2 = el("svg", { viewBox: "-245 -245 490 490", role: "img", "aria-label": "Draws of the mean direction, as an angle, and the concentration, as the distance from the inner ring. Grey: prior. Blue: posterior." });
    const g2 = el("g", {}, sv2);
    [0, 2, 4, 6, 8].forEach((k) => {
      el("circle", { r: kr(k) * 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": k ? 0.5 : 1, "stroke-opacity": k ? 0.35 : 1 }, g2);
      const [x, y] = P(rad(200), kr(k)); text(g2, x, y, k, { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 14 });
    });
    text(g2, ...P(rad(200), 2.36), "κ", { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 15 });
    [[0, "0°"], [90, "90°"], [180, "180°"], [270, "−90°"]].forEach(([d, t]) => text(g2, ...P(rad(d), 2.32), t, { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 15 }));
    const ND = 260, rng = mulberry(4), us = Array.from({ length: ND }, () => [rng(), rng()]);
    const prG = el("g", { fill: "var(--uw-fig-ref)", "fill-opacity": 0.5 }, g2), poG = el("g", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.6 }, g2);
    const prD = us.map(() => el("circle", { r: 2.6 }, prG)), poD = us.map(() => el("circle", { r: 3.2 }, poG));
    mid.appendChild(sv2);
    mid.appendChild(h("p", { class: "uw-key" }, keyed('<span class="uw-key__dot"></span>prior <span class="uw-key__dot uw-key__dot--blue"></span>posterior. Each dot is one pair (μ, κ).')));

    const ctl = h("div", { class: "uw-pane uw-pane--full uw-split" }), c1 = h("div"), c2 = h("div");
    const ro = readouts([["n", "Headings"], ["mu", "Mean direction, 90% HDI", "key"], ["k", "Concentration, 90% HDI"], ["next", "Next heading, 90% HDI"]]);
    c2.appendChild(ro.wrap);
    let data = [], kMu = 1, next = 0;
    const nextB = button("Release a beetle", () => { if (next < BEETLES.length) { add(rad(BEETLES[next++])); } }, true);
    c1.appendChild(row(nextB, button("All ten", () => { reset(BEETLES.map(rad)); next = BEETLES.length; update(); }), button("Start again", () => { reset([]); next = 0; update(); })));
    const sl = slider({ label: "Prior concentration of μ around the cue (0°)", min: 0, max: 20, step: 0.5, value: 1, fmt: (v) => (v ? String(v) : "0 (uniform)"), onInput: (v) => { kMu = v; update(); } });
    c1.appendChild(sl.box);
    const own = h("details", { class: "uw-own" });
    own.appendChild(h("summary", {}, "Use your own headings"));
    const id = "uw-own-" + Math.random().toString(36).slice(2, 8);
    own.appendChild(h("label", { for: id }, "One independent heading per animal, clockwise from your reference direction. They stay in your browser."));
    const ta = h("textarea", { id, rows: 3, placeholder: "12, 340, 25, 8, 351" });
    const msg = h("p", { class: "uw-lab__hint", role: "status" });
    const use = (toRad) => () => {
      const v = ta.value.split(/[\s,;]+/).filter(Boolean).map((s) => Number(s.replace("−", "-").replace("°", "")));
      if (!v.length || v.some((x) => !Number.isFinite(x))) { msg.textContent = "Enter numbers separated by commas, spaces or new lines."; return; }
      if (v.length > 2000) { msg.textContent = "This figure takes up to 2,000 headings."; return; }
      if (toRad === 1 && v.some((x) => Math.abs(x) > TAU + 0.01)) { msg.textContent = "Some values are larger than a full turn in radians. Are they degrees?"; return; }
      msg.textContent = toRad !== 1 && v.length > 2 && v.every((x) => Math.abs(x) <= TAU) ? "All values are below 6.3. If they are radians, use the other button." : `${v.length} headings.`;
      reset(v.map((x) => wrapPi(x * toRad))); next = BEETLES.length; update();
    };
    own.append(ta, row(button("Use as degrees", use(Math.PI / 180)), button("Use as radians", use(1))), msg);
    c1.appendChild(own);
    ctl.append(c1, c2);
    body.append(left, mid, ctl);
    body.classList.add("uw-lab__body--two");

    let post, arcs;
    const check = tasks(lab, [
      { text: "How many beetles do you need to know the mean direction? Release them until its 90% HDI is narrower than 60°.", test: () => data.length && arcs.length === 1 && arcs[0][1] - arcs[0][0] < rad(60), why: "The interval of the mean direction keeps shrinking with more beetles. The interval for the next heading does not, because it also contains the scatter between beetles." },
      { text: "What does one beetle that goes the wrong way do to the estimates? With at least four headings, drag one to the opposite side of the circle.", test: () => data.length >= 4 && data.some((a) => Math.cos(a - resultant(data).mean) < -0.85), why: "The concentration drops and every interval widens. The model explains one far heading as more scatter around a single direction. A mixture model could explain it as an undirected heading instead." },
      { text: "Can a prior outweigh ten beetles? Release all ten, and raise the prior concentration to 20.", test: () => data.length >= 10 && kMu >= 20, why: "Yes. A prior this concentrated says the mean direction is almost certainly near the cue. It pulls the estimate toward 0° against the headings of ten beetles." },
    ]);

    function addDot(a) {
      const it = { a };
      it.h = ringHandle(svg, dotsG, { label: "Heading", r: 6.5, fill: "var(--uw-fig-obs)", onMove: (v) => { it.a = v; it.h.place(v, RIM); update(); } });
      it.h.place(a, RIM);
      return it;
    }
    let dots = [];
    function add(a) { dots.push(addDot(a)); update(); }
    function reset(list) {
      clear(dotsG);
      // A long list is drawn as plain dots, which cannot be dragged.
      if (list.length > 60) { dots = list.map((a) => { const [cx, cy] = P(a, RIM); el("circle", { cx, cy, r: 4, fill: "var(--uw-fig-obs)", "fill-opacity": 0.45 }, dotsG); return { a }; }); } else dots = list.map(addDot);
    }
    svg.addEventListener("click", (e) => {
      if (e.target.closest(".uw-handle")) return;
      const p = svgPoint(svg, e);
      if (p.r > 0.5 && dots.length < 60) add(p.angle);
    });

    const shape = glide(new Float64Array(NG).fill(1 / TAU), (v) => { const f = ringFn(v); curve.setAttribute("d", ringPath(f, R0, SC)); band.setAttribute("d", ringArea(f, R0, SC)); });
    const ease = (nodes) => glide(new Float64Array(ND * 2), (v) => nodes.forEach((n, i) => { n.setAttribute("cx", v[2 * i].toFixed(1)); n.setAttribute("cy", v[2 * i + 1].toFixed(1)); }));
    const prM = ease(prD), poM = ease(poD);
    // The same random numbers for every posterior, so that each dot moves.
    function draws(p) {
      const cdf = []; let acc = 0;
      p.w.forEach((w) => { acc += w; cdf.push(acc); });
      const out = [];
      us.forEach(([u, v]) => {
        let i = cdf.findIndex((c) => c >= u); if (i < 0) i = NK - 1;
        const f = (u - (i ? cdf[i - 1] : 0)) / Math.max(p.w[i], 1e-12);
        const k = Math.exp(Math.log(KGRID[i]) + (f - 0.5) * ((K_HI - K_LO) / NK));
        const a = p.m[i] + quantile(p.rho[i], v);
        out.push(...P(a, kr(k)));
      });
      return out;
    }
    const memo = new Map();
    function quantile(r, u) { // von Mises quantile, from a table per concentration
      const key = Math.round(Math.log(Math.max(r, 1e-3)) * 20);
      if (!memo.has(key)) memo.set(key, vmQuantiles(Math.exp(key / 20), Array.from({ length: 101 }, (_, i) => i / 100)));
      const q = memo.get(key), t = u * 100, i = Math.min(99, Math.floor(t));
      return q[i] + (t - i) * (q[i + 1] - q[i]);
    }
    function update() {
      data = dots.map((d) => d.a);
      const prior = posterior([], { kMu });
      post = posterior(data, { kMu });
      const md = muDensity(post), pd = predictive(post, grid), ks = kappaSummary(post);
      arcs = hdiArcs(md);
      const nx = hdiArcs(pd), m = gridMean(md, ANG);
      shape.set(pd);
      arc.setAttribute("d", fmtArc(arcs) === "any direction" ? arcPath(-Math.PI, Math.PI, R0) : arcs.map(([a, b]) => arcPath(a, b, R0)).join(""));
      const [x, y] = P(m.mean, 0.8 * m.R);
      arrow.setAttribute("x2", x); arrow.setAttribute("y2", y);
      prM.set(draws(prior)); poM.set(draws(post));
      ro.out.n.textContent = data.length || "0 (prior)";
      ro.out.mu.textContent = fmtArc(arcs);
      ro.out.k.textContent = `${ks.lo.toFixed(1)} to ${ks.hi.toFixed(1)}`;
      ro.out.next.textContent = fmtArc(nx);
      nextB.disabled = next >= BEETLES.length;
      nextB.textContent = next >= BEETLES.length ? "All released" : `Release beetle ${next + 1}`;
      check();
    }
    sl.sync();
  }

  // ====================================================================
  // Circular regression: fit the two equations by hand
  // ====================================================================
  function regressionLab(mount) {
    const { Spring, loop } = M();
    const { lab, body } = shell(mount, {
      title: "Fit the two equations by hand",
      hint: "Move the sliders until the curve and its band describe the headings. The fit score reaches 0 at the best fit.",
    });
    body.classList.add("uw-lab__body--two");
    const W = 420, H = 410, pad = { l: 50, r: 8, t: 8, b: 42 }, X = 2;
    const px = (x) => pad.l + ((x + X) / (2 * X)) * (W - pad.l - pad.r), py = (a) => pad.t + ((Math.PI - a) / TAU) * (H - pad.t - pad.b);
    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Simulated headings against a predictor, with the mean direction and the band that holds 90% of headings" });
    const cid = "uw-clip-" + Math.random().toString(36).slice(2, 8);
    el("rect", { x: pad.l, y: pad.t, width: W - pad.l - pad.r, height: H - pad.t - pad.b }, el("clipPath", { id: cid }, el("defs", {}, svg)));
    [-180, -90, 0, 90, 180].forEach((d) => {
      el("line", { x1: pad.l, x2: W - pad.r, y1: py(rad(d)), y2: py(rad(d)), stroke: "var(--uw-fig-axis)", "stroke-width": 0.5, "stroke-opacity": Math.abs(d) === 180 ? 0.9 : 0.25 }, svg);
      text(svg, pad.l - 5, py(rad(d)), `${String(d).replace("-", "−")}°`, { "text-anchor": "end", "dominant-baseline": "middle" });
    });
    [-2, -1, 0, 1, 2].forEach((x) => text(svg, px(x), H - pad.b + 17, String(x).replace("-", "−"), { "text-anchor": "middle" }));
    text(svg, (pad.l + W - pad.r) / 2, H - 4, "predictor x", { "text-anchor": "middle" });
    const plot = el("g", { "clip-path": `url(#${cid})` }, svg);
    const bandP = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.18 }, plot), lineP = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 2.4 }, plot);
    const dotsG = el("g", { fill: "var(--uw-fig-obs)", "fill-opacity": 0.75 }, plot);
    const cut = el("line", { y1: pad.t, y2: H - pad.b, stroke: "var(--uw-fig-amber)", "stroke-width": 2 }, svg);
    left.append(h("p", { class: "uw-pane__title" }, "90 simulated headings and the model"), svg);

    const ring = el("svg", { viewBox: "-235 -235 470 470", role: "img", "aria-label": "Density of headings at the selected predictor value" });
    const rg = el("g", {}, ring);
    const rb = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.16 }, rg);
    compass(rg, 1, true, 15);
    const rc = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 3 }, rg);
    const rd = el("g", { fill: "var(--uw-fig-obs)", "fill-opacity": 0.8 }, rg);
    const rt = h("p", { class: "uw-pane__title" });
    right.append(rt, ring);

    const ctl = h("div", { class: "uw-pane uw-pane--full" }), grid = h("div", { class: "uw-split" });
    const th = [0, 0, 1, 0], sp = th.map((v) => new Spring(v, { token: "defaultSpatial" }));
    let data = [], best = null, bestLL = 0, x0 = 0, seed = 11;
    const fx = (v, d = 1) => v.toFixed(d).replace("-", "−");
    const mk = (i, label, min, max, step, fmt) => slider({ label, min, max, step, value: i < 2 ? deg(th[i]) : th[i], fmt, onInput: (v) => { th[i] = i < 2 ? rad(v) : v; sp[i].set(th[i]); update(); } });
    const c1 = h("div"), c2 = h("div");
    c1.appendChild(h("p", { class: "uw-pane__title" }, "Mean direction: μ = β₀ + β₁x"));
    c2.appendChild(h("p", { class: "uw-pane__title" }, "Concentration: κ = softplus(α₀ + α₁x)"));
    const f = (v) => `${fx(v, 0)}°`;
    const sls = [];
    sls.push(mk(0, "β₀, direction at x = 0", -180, 180, 1, f), mk(1, "β₁, rotation per unit of x", -180, 180, 1, f), mk(2, "α₀", -3, 6, 0.05, (v) => fx(v, 2)), mk(3, "α₁", -2, 2, 0.05, (v) => fx(v, 2)));
    c1.append(sls[0].box, sls[1].box); c2.append(sls[2].box, sls[3].box);
    grid.append(c1, c2);
    const ro = readouts([["ll", "Fit score (log-likelihood below the best fit)", "key"]]);
    const xs = slider({ label: "Predictor value shown on the circle", min: -2, max: 2, step: 0.05, value: 0, fmt: (v) => fx(v, 2), onInput: (v) => { x0 = v; update(); } });
    xs.box.classList.add("uw-slider--amber");
    let shown = false;
    const goBest = () => { shown = true; best.forEach((v, i) => sls[i].set(i < 2 ? deg(v) : v)); };
    ctl.append(xs.box, grid, ro.wrap, row(button("Show the best fit", goBest, true), button("New data", () => { fresh(); reset(); }), button("Start again", () => reset())));
    body.append(left, right, ctl);

    const check = tasks(lab, [
      { text: "Which line describes the headings best? Find a fit score above −5 yourself, before you show the best fit.", test: () => !shown && regressionLogLik(th, data) - bestLL > -5, why: "You maximised the likelihood by hand. A sampler explores the same surface, and keeps every combination that describes the headings well instead of only the best one." },
      { text: "What does the model predict at a given value of the predictor? Move the predictor value from one end to the other.", test: () => seen.lo && seen.hi, why: "A whole distribution of headings at every value of the predictor, with its own mean direction and its own concentration." },
      { text: "Is it a problem if the mean direction passes 180°? Find a fit that crosses ±180°.", test: () => Math.abs(th[0]) + Math.abs(th[1]) * X > Math.PI + 0.05, why: "No. The line leaves one edge of the plot and comes back at the other. Both edges are the same direction, so nothing jumps, and the model needs no special treatment of the seam." },
    ]);
    const seen = { lo: false, hi: false };

    function fresh() {
      shown = false;
      const r = mulberry(seed++), s = () => (r() < 0.5 ? -1 : 1);
      const t = [(r() - 0.5) * 3, s() * (0.5 + r() * 0.7), 1.2 + r() * 1.2, s() * (0.5 + r() * 0.8)];
      data = Array.from({ length: 90 }, () => { const x = -X + r() * 2 * X; return { x, y: vmSample(t[0] + t[1] * x, softplus(t[2] + t[3] * x), r) }; });
      best = maximise((q) => regressionLogLik(q, data), t); best[0] = wrapPi(best[0]);
      // Keep the button's answer inside the range and the step of the sliders.
      best = [rad(Math.round(deg(best[0]))), rad(Math.round(deg(best[1]))), clamp(Math.round(best[2] * 20) / 20, -3, 6), clamp(Math.round(best[3] * 20) / 20, -2, 2)];
      bestLL = regressionLogLik(best, data);
      clear(dotsG);
      data.forEach((d) => el("circle", { cx: px(d.x), cy: py(wrapPi(d.y)), r: 3 }, dotsG));
    }
    function reset() { shown = false; [0, 0, 1, 0].forEach((v, i) => sls[i].set(v)); }
    function draw() {
      const [b0, b1, a0, a1] = sp.map((s) => s.value), N = 60;
      let line = "", area = "";
      const mu = [], hw = [];
      for (let i = 0; i <= N; i++) { const x = -X + (i / N) * 2 * X; mu.push(b0 + b1 * x); hw.push(halfWidth(softplus(a0 + a1 * x))); }
      const turns = Math.ceil((Math.max(...mu.map(Math.abs)) + Math.PI) / TAU) + 1;
      for (let t = -turns; t <= turns; t++) {
        mu.forEach((m, i) => { line += `${i ? "L" : "M"}${px(-X + (i / N) * 2 * X).toFixed(1)} ${py(m + t * TAU).toFixed(1)}`; });
        mu.forEach((m, i) => { area += `${i ? "L" : "M"}${px(-X + (i / N) * 2 * X).toFixed(1)} ${py(m + hw[i] + t * TAU).toFixed(1)}`; });
        for (let i = N; i >= 0; i--) area += `L${px(-X + (i / N) * 2 * X).toFixed(1)} ${py(mu[i] - hw[i] + t * TAU).toFixed(1)}`;
        area += "Z";
      }
      lineP.setAttribute("d", line); bandP.setAttribute("d", area);
      const m = b0 + b1 * x0, k = softplus(a0 + a1 * x0), fn = (a) => vmDensity(a, m, k);
      rc.setAttribute("d", ringPath(fn, 1, 1)); rb.setAttribute("d", ringArea(fn, 1, 1));
      cut.setAttribute("x1", px(x0)); cut.setAttribute("x2", px(x0));
      rt.textContent = `Headings at x = ${fx(x0, 2)}: μ = ${fmtSigned(m).replace("-", "−")}, κ = ${k.toFixed(1)}`;
    }
    const lp = loop((dt) => { let busy = false; sp.forEach((s) => { busy = s.step(dt) || busy; }); draw(); return busy; });
    function update() {
      if (!best || sls.length < 4) return;
      if (x0 <= -1.9) seen.lo = true;
      if (x0 >= 1.9) seen.hi = true;
      const gap = Math.min(0, regressionLogLik(th, data) - bestLL);
      ro.out.ll.textContent = gap > -0.05 ? "0" : fx(gap, 1);
      clear(rd);
      data.filter((d) => Math.abs(d.x - x0) < 0.25).forEach((d) => { const [cx, cy] = P(d.y, 2.1); el("circle", { cx, cy, r: 5.5 }, rd); });
      check();
      lp.kick();
    }
    fresh(); reset(); xs.sync();
  }

  // ====================================================================
  // Partial pooling: an animal's own headings and the population
  // ====================================================================
  function poolingLab(mount) {
    const { Spring, loop } = M();
    const { lab, body } = shell(mount, {
      title: "Pull each animal toward the population",
      hint: "Eight simulated animals. Select a row to see how that animal's estimate is added up, and change what the model assumes about how closely animals agree.",
    });
    body.classList.add("uw-lab__body--two");
    const KW = 2, KB = 5, NS = [1, 2, 3, 5, 8, 12, 20, 30];
    let kb = KB, sel = 3, seed = 3, animals = [];
    const W = 420, H = 410, pad = { l: 100, r: 18, t: 24, b: 30 };
    const X = (a) => pad.l + ((a + Math.PI) / TAU) * (W - pad.l - pad.r), Y = (i) => pad.t + ((i + 0.5) / NS.length) * (H - pad.t - pad.b);
    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "group", "aria-label": "Each animal's own mean direction and its partially pooled estimate" });
    [-180, -90, 0, 90, 180].forEach((d) => {
      el("line", { x1: X(rad(d)), x2: X(rad(d)), y1: pad.t, y2: H - pad.b, stroke: d ? "var(--uw-fig-axis)" : "var(--uw-fig-amber)", "stroke-width": d ? 0.5 : 2, "stroke-opacity": d ? 0.3 : 1 }, svg);
      text(svg, X(rad(d)), H - pad.b + 18, `${String(d).replace("-", "−")}°`, { "text-anchor": "middle" });
    });
    text(svg, X(0), 13, "population mean direction", { "text-anchor": "middle" });
    const rows = NS.map((_, i) => {
      const g = el("g", { class: "uw-row", tabindex: 0, role: "button" }, svg);
      const bg = el("rect", { x: 2, y: Y(i) - 20, width: W - 4, height: 40, rx: 10, class: "uw-row__bg" }, g);
      const lbl = text(g, 10, Y(i), "", { "dominant-baseline": "middle" });
      const r = { g, bg, lbl, bar: el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 4, "stroke-opacity": 0.4, "stroke-linecap": "round" }, g), link: el("path", { fill: "none", stroke: "var(--uw-fig-ref)", "stroke-width": 1.2 }, g), truth: el("path", { stroke: "var(--uw-fig-obs)", "stroke-width": 1.6 }, g), own: el("circle", { r: 4.6, fill: "var(--uw-surface-c-low)", stroke: "var(--uw-fig-obs)", "stroke-width": 1.8 }, g), est: el("circle", { r: 5.4, fill: "var(--uw-fig-blue)" }, g), s: new Spring(0, { token: "defaultSpatial", angular: true }), w: new Spring(1, { token: "defaultSpatial" }) };
      const pick = () => { sel = i; sn.set(animals[sel].n); };
      g.addEventListener("click", pick);
      g.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(); } });
      return r;
    });
    left.append(h("p", { class: "uw-pane__title" }, "Eight animals"), svg, h("p", { class: "uw-key" }, keyed('<span class="uw-key__dot uw-key__dot--open"></span>mean of its own headings <span class="uw-key__dot uw-key__dot--blue"></span>pooled estimate, 90% HDI <span class="uw-key__tick"></span>true mean direction')));

    const title = h("p", { class: "uw-pane__title" });
    const ring = el("svg", { viewBox: "-150 -150 300 300", role: "img", "aria-label": "The selected animal's headings as arrows placed end to end, then the population's arrow, and their sum" });
    const rg = el("g", {}, ring);
    compass(rg, 1.2, true, 10);
    const chain = el("path", { fill: "none", stroke: "var(--uw-fig-obs)", "stroke-width": 1.8, "stroke-linejoin": "round", "stroke-linecap": "round" }, rg);
    const popV = el("line", { stroke: "var(--uw-fig-amber)", "stroke-width": 4, "stroke-linecap": "round" }, rg);
    const sum = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-blue)", "stroke-width": 4, "stroke-linecap": "round" }, rg);
    const ends = el("g", { fill: "var(--uw-fig-obs)" }, rg);
    right.append(title, ring, h("p", { class: "uw-key" }, keyed('<span class="uw-key__line uw-key__line--obs"></span>own headings, length κ each <span class="uw-key__line uw-key__line--amber"></span>population, length κ<sub>μ</sub> <span class="uw-key__line"></span>sum')));

    const ctl = h("div", { class: "uw-pane uw-pane--full uw-split" }), c1 = h("div"), c2 = h("div");
    const sk = slider({ label: "Between-individual concentration κ<sub>μ</sub> in the model", min: Math.log(0.1), max: Math.log(200), step: 0.02, value: Math.log(KB), fmt: (v) => { const k = Math.exp(v); return k < 10 ? k.toFixed(1) : String(Math.round(k)); }, onInput: (v) => { kb = Math.exp(v); update(); } });
    const sn = slider({ label: "Headings of the selected animal", min: 1, max: 40, step: 1, value: NS[sel], fmt: String, onInput: (v) => { if (animals[sel]) { animals[sel].n = v; update(); } } });
    c1.append(sk.box, sn.box, row(button("No pooling", () => sk.set(Math.log(0.1))), button("Value used to simulate", () => sk.set(Math.log(KB))), button("Complete pooling", () => sk.set(Math.log(200))), button("New animals", () => { fresh(); sn.set(animals[sel].n); })));
    const ro = readouts([["own", "Average error, own headings only", "warn"], ["est", "Average error, pooled estimate", "key"]]);
    c2.append(ro.wrap, h("p", { class: "uw-lab__hint" }, `The average distance from the true mean direction, over 4,000 simulated animals with 1 to 30 headings each. They were simulated with κ = ${KW} and κ<sub>μ</sub> = ${KB}, and the model knows κ and the population mean direction. A fitted model estimates all three.`));
    ctl.append(c1, c2);
    body.append(left, right, ctl);

    // Sums of cosines and sines of the headings of many simulated animals.
    const many = (() => {
      const r = mulberry(99);
      return Array.from({ length: 4000 }, (_, i) => { const t = vmSample(0, KB, r); let C = 0, S = 0; for (let j = 0; j < NS[i % NS.length]; j++) { const a = vmSample(t, KW, r); C += Math.cos(a); S += Math.sin(a); } return { t, C, S }; });
    })();
    const error = (k) => many.reduce((s, m) => s + Math.abs(wrapPi(Math.atan2(KW * m.S, KW * m.C + k) - m.t)), 0) / many.length;
    const errOwn = error(0);
    const check = tasks(lab, [
      { text: "Does pooling bring the estimates closer to the truth? Compare the average error without pooling with the error at the value used to simulate.", test: () => seenLow && kb > 4 && kb < 6.5, why: "On average, yes, although some animals move away from theirs. Animals with few headings gain the most." },
      { text: "Is more pooling always better? Raise it to the maximum.", test: () => kb >= 199, why: "No. Now the model assumes that all animals share one direction. The error is larger again, because real differences between animals are ignored. This is why a multilevel model estimates κμ from the data." },
      { text: "When does an animal stop depending on the population? Take the animal with one heading, and give it 40.", test: () => sel === 0 && animals[0].n >= 40, why: "Each heading adds an arrow of its own, and the population adds only one. With enough headings the animal's own arrows decide the direction of the sum." },
    ]);
    let seenLow = false;
    function fresh() {
      const r = mulberry(seed++);
      animals = NS.map((n) => { const t = vmSample(0, KB, r); return { n, t, y: Array.from({ length: 40 }, () => vmSample(t, KW, r)) }; });
    }
    const parts = (a) => { let C = 0, S = 0; a.y.slice(0, a.n).forEach((v) => { C += Math.cos(v); S += Math.sin(v); }); return { own: Math.atan2(S, C), est: Math.atan2(KW * S, KW * C + kb), rho: Math.hypot(KW * S, KW * C + kb) }; };
    const seam = (a, b, y) => { // a horizontal segment from a to b that may pass ±180°
      let d = "";
      [-1, 0, 1].forEach((t) => { const lo = Math.max(-Math.PI, Math.min(a, b) + t * TAU), hi = Math.min(Math.PI, Math.max(a, b) + t * TAU); if (lo < hi) d += `M${X(lo).toFixed(1)} ${y}H${X(hi).toFixed(1)}`; });
      return d;
    };
    function draw() {
      rows.forEach((r, i) => {
        const y = Y(i), e = wrapPi(r.s.value), o = parts(animals[i]).own;
        r.est.setAttribute("cx", X(e)); r.est.setAttribute("cy", y);
        r.bar.setAttribute("d", seam(e - r.w.value, e + r.w.value, y));
        r.link.setAttribute("d", seam(o, o + wrapPi(e - o), y));
      });
    }
    const lp = loop((dt) => { let b = false; rows.forEach((r) => { b = r.s.step(dt) || b; b = r.w.step(dt) || b; }); draw(); return b; });
    function update() {
      if (!animals.length) return;
      if (kb < 0.15) seenLow = true;
      rows.forEach((r, i) => {
        const a = animals[i], p = parts(a), y = Y(i);
        r.s.set(p.est); r.w.set(Math.min(Math.PI, vmQuantiles(p.rho, [0.95])[0]));
        r.own.setAttribute("cx", X(p.own)); r.own.setAttribute("cy", y);
        r.truth.setAttribute("d", `M${X(a.t)} ${y - 8}V${y + 8}`);
        r.lbl.textContent = `${a.n} heading${a.n > 1 ? "s" : ""}`;
        r.g.setAttribute("aria-pressed", i === sel);
        r.g.setAttribute("aria-label", `Animal with ${a.n} headings. Own mean ${fmtSigned(p.own)}, pooled estimate ${fmtSigned(p.est)}.`);
      });
      const a = animals[sel], p = parts(a);
      let x = 0, y = 0;
      const pts = [[0, 0]];
      a.y.slice(0, a.n).forEach((v) => { x += KW * Math.sin(v); y -= KW * Math.cos(v); pts.push([x, y]); });
      const tip = [x, y - kb], z = 88 / Math.max(6, ...[...pts, tip].map(([u, v]) => Math.hypot(u, v)));
      chain.setAttribute("d", pts.map(([u, v], i) => `${i ? "L" : "M"}${(u * z).toFixed(1)} ${(v * z).toFixed(1)}`).join(""));
      clear(ends);
      pts.slice(1).forEach(([u, v]) => el("circle", { cx: u * z, cy: v * z, r: 2.4 }, ends));
      [["x1", x * z], ["y1", y * z], ["x2", tip[0] * z], ["y2", tip[1] * z]].forEach(([k, v]) => popV.setAttribute(k, v));
      sum.setAttribute("x2", tip[0] * z); sum.setAttribute("y2", tip[1] * z);
      title.textContent = `Selected animal: own mean ${fmtSigned(p.own).replace("-", "−")}, pooled ${fmtSigned(p.est).replace("-", "−")}`;
      ro.out.own.textContent = `${deg(errOwn).toFixed(1)}°`; ro.out.est.textContent = `${deg(error(kb)).toFixed(1)}°`;
      check();
      lp.kick();
    }
    fresh(); sn.sync(); sk.sync();
  }

  // ====================================================================
  // Rediscretization: walk along a track with a fixed step length
  // ====================================================================
  function stepsLab(mount) {
    const { loop } = M();
    const { lab, body } = shell(mount, {
      title: "Walk along a track with a fixed step length",
      hint: "A simulated animal walks toward 90°, slows down, stops for a while, and walks on. Change the step length and compare the two circles.",
    });
    body.classList.add("uw-lab__body--two");
    const N = 560, W = 640, H = 190;
    let noise = 0.15, L = 6, kept = [], raf = null, walk = 1e9, track = [], real = [];
    // True path: gradual turns around 90°, with a slow stretch and a pause.
    const r = mulberry(21), gauss = () => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(TAU * r());
    { let x = 0, y = 0, a = 0; for (let i = 0; i <= N; i++) { real.push([x, y]); const v = i > 170 && i < 250 ? 0.07 : i >= 340 && i < 440 ? 0 : 0.34; a += v ? -0.035 * a + 0.17 * gauss() : 0; x += v * Math.cos(a); y += v * Math.sin(a); } }
    const err = real.map(() => [gauss(), gauss()]);
    const box = (() => { const xs = real.map((p) => p[0]), ys = real.map((p) => p[1]), x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys), z = Math.min((W - 50) / (x1 - x0), (H - 50) / (y1 - y0)); return { z, x: (W - z * (x0 + x1)) / 2, y: (H + z * (y0 + y1)) / 2 }; })();
    const Q = ([x, y]) => [box.x + box.z * x, box.y - box.z * y];
    const top = h("div", { class: "uw-pane uw-pane--full" });
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "The recorded track, and the points kept at a fixed distance from each other" });
    const rawP = el("path", { fill: "none", stroke: "var(--uw-fig-ref)", "stroke-width": 1.4, "stroke-linejoin": "round" }, svg);
    const circ = el("circle", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.1, stroke: "var(--uw-fig-blue)", "stroke-width": 1.2, "stroke-dasharray": "4 3" }, svg);
    const stepP = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 2.4, "stroke-linejoin": "round" }, svg), stepD = el("g", { fill: "var(--uw-fig-blue)" }, svg);
    top.appendChild(svg);
    const rose = (title, color) => {
      const p = h("div", { class: "uw-pane" }), t = h("p", { class: "uw-pane__title" }, title), s = el("svg", { viewBox: "-175 -175 350 350", role: "img", "aria-label": title }), g = el("g", {}, s);
      const bars = el("path", { fill: color, "fill-opacity": 0.55 }, g); compass(g, 0.75, true, 12);
      const ar = el("line", { x1: 0, y1: 0, stroke: color, "stroke-width": 3.5, "stroke-linecap": "round" }, g), cap = h("p", { class: "uw-key" });
      p.append(t, s, cap);
      return { p, set(a) {
        const B = 24, c = new Array(B).fill(0); a.forEach((v) => { c[Math.floor((bearing(v) / 360) * B + 0.5) % B]++; });
        const m = Math.max(...c, 1); let d = "";
        c.forEach((n, i) => { if (!n) return; const q = (i * TAU) / B, w = TAU / B / 2 - 0.02, ro = 0.75 + 0.9 * Math.sqrt(n / m); d += arcPath(q - w, q + w, 0.75) + arcPath(q + w, q - w, ro).replace("M", "L") + "Z"; });
        bars.setAttribute("d", d);
        const re = resultant(a), [x, y] = P(re.mean || 0, re.R * 0.75); ar.setAttribute("x2", x); ar.setAttribute("y2", y);
        cap.innerHTML = `<strong>${a.length}</strong> headings, mean resultant length <strong>${re.R.toFixed(2)}</strong>`;
        return re.R;
      } };
    };
    const A = rose("Heading between every two fixes", "var(--uw-fig-obs)"), B = rose("Heading of every step", "var(--uw-fig-blue)");
    const ctl = h("div", { class: "uw-pane uw-pane--full uw-split" }), c1 = h("div"), c2 = h("div");
    const sL = slider({ label: "Step length L (body lengths)", min: 0.25, max: 20, step: 0.25, value: L, fmt: String, onInput: (v) => { L = v; walk = 1e9; update(); } });
    const sN = slider({ label: "Tracking error (body lengths)", min: 0, max: 0.5, step: 0.01, value: noise, fmt: (v) => v.toFixed(2), onInput: (v) => { noise = v; walk = 1e9; update(); } });
    c1.appendChild(sL.box); c2.appendChild(sN.box); ctl.append(c1, c2);
    const pl = row(button("Play the walk", () => { walk = M().reduced() ? 1e9 : 0; raf.kick(); }, true));
    top.appendChild(pl);
    body.append(top, A.p, B.p, ctl);
    let RA = 0, RB = 0;
    const check = tasks(lab, [
      { text: "Why not use the shortest step? Set the step length to 0.25, and compare how scattered the headings are in the two circles.", test: () => L <= 0.25 && noise > 0.05, why: "At a step this short the tracking error sets many of the directions, as it does between single fixes, and the headings look more scattered than the movement was." },
      { text: "Is that scatter real movement? Set the tracking error to 0.", test: () => noise === 0, why: "Not all of it. Without tracking error the headings between fixes agree with the path. The pause has no movement at all, so the left circle counts only the fixes that moved. Real trackers always have some error." },
      { text: "What do you lose with a long step? Make it so long that fewer than 12 headings are left.", test: () => kept.length - 1 < 12, why: "A long step averages over the turns and leaves few headings. Choose the step well above the tracking error and below the scale of the turns you want to study." },
    ]);
    function draw() {
      const n = Math.min(kept.length, Math.floor(walk) + 1), pts = kept.slice(0, n).map(Q);
      stepP.setAttribute("d", pts.map(([x, y], i) => `${i ? "L" : "M"}${x.toFixed(1)} ${y.toFixed(1)}`).join(""));
      while (stepD.childNodes.length > n) stepD.lastChild.remove();
      pts.forEach(([cx, cy], i) => { const c = stepD.childNodes[i] || el("circle", { r: 3 }, stepD); c.setAttribute("cx", cx); c.setAttribute("cy", cy); });
      const on = walk < kept.length - 1, [cx, cy] = pts[on ? n - 1 : 0];
      circ.setAttribute("cx", cx); circ.setAttribute("cy", cy); circ.setAttribute("r", L * box.z);
    }
    raf = loop((dt) => { if (walk < kept.length) { walk += dt * Math.max(3, kept.length / 8); draw(); return true; } draw(); return false; });
    function update() {
      track = real.map(([x, y], i) => [x + noise * err[i][0], y + noise * err[i][1]]);
      kept = rediscretize(track, L);
      rawP.setAttribute("d", track.map((p, i) => { const [x, y] = Q(p); return `${i ? "L" : "M"}${x.toFixed(1)} ${y.toFixed(1)}`; }).join(""));
      const moved = track.filter((p, i) => !i || p[0] !== track[i - 1][0] || p[1] !== track[i - 1][1]);
      RA = A.set(stepHeadings(moved)); RB = B.set(stepHeadings(kept));
      check();
      raf.kick();
    }
    update(); sL.sync(); sN.sync();
  }

  // ====================================================================
  // Mixtures: how often, and how precisely
  // ====================================================================
  function mixtureLab(mount) {
    const { lab, body } = shell(mount, {
      title: "Two components, one set of headings",
      hint: "The color of a heading shows which component it probably came from. Drag the handle round the circle to ask about any direction.",
    });
    let om = 0.6, k1 = 6, sep = Math.PI, two = false, probe = rad(75), seed = 5;
    const R0 = 1, SC = 0.95, RIM = 2.05, NN = 60;
    const svg = el("svg", { viewBox: "-245 -245 490 490", role: "img", "aria-label": "Mixture density drawn outward from a ring, with its two components and simulated headings" });
    const g = el("g", {}, svg);
    const p2 = el("path", { fill: "var(--uw-fig-amber)", "fill-opacity": 0.35 }, g), p1 = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.3 }, g);
    compass(g, R0, true, 15);
    const single = el("path", { fill: "none", stroke: "var(--uw-fig-ref)", "stroke-width": 2, "stroke-dasharray": "6 4" }, g);
    const total = el("path", { fill: "none", stroke: "var(--uw-fig-obs)", "stroke-width": 2.6 }, g), dotsG = el("g", {}, g);
    const ray = el("line", { stroke: "var(--uw-primary)", "stroke-width": 1.4, "stroke-dasharray": "3 3" }, g);
    const handle = ringHandle(svg, g, { label: "Direction to ask about", onMove: (a) => { probe = a; update(); } });
    const left = h("div"), right = h("div");
    const key = h("p", { class: "uw-key" });
    left.append(svg, key);
    const ro = readouts([["p", "Probability of component 1 at the handle", "key"], ["R", "Mean resultant length of all headings"]]);
    const so = slider({ label: "Mixture weight ω of component 1", min: 0, max: 1, step: 0.01, value: om, fmt: (v) => v.toFixed(2), onInput: (v) => { om = v; update(); } });
    const sk = slider({ label: "Concentration κ of the von Mises component", min: 0, max: 15, step: 0.1, value: k1, fmt: (v) => v.toFixed(1), onInput: (v) => { k1 = v; update(); } });
    const ss = slider({ label: "Angle between the two mean directions", min: 0, max: 180, step: 1, value: 180, fmt: (v) => `${v}°`, onInput: (v) => { sep = rad(v); update(); } });
    const bU = button("Uniform component", () => { two = false; update(); }), bV = button("Second von Mises", () => { two = true; update(); });
    right.append(h("p", { class: "uw-pane__title" }, "Component 2"), row(bU, bV), so.box, sk.box, ss.box, ro.wrap, row(button("New headings", () => { seed++; update(); })));
    body.append(left, right);
    const check = tasks(lab, [
      { text: "Can the mean resultant length tell imprecise headings from undirected ones? With the uniform component, find two settings with a value near 0.5: one with ω above 0.9, and one with ω below 0.6.", test: () => hit.a && hit.b, why: "No. Scattered headings that are always directed and precise headings that are directed about half of the time give the same mean resultant length. A single concentration cannot separate them. The mixture can, from the shape of the whole distribution." },
      { text: "When can the model not estimate the mixture weight? Set the concentration near 0.", test: () => !two && k1 <= 0.3 && om > 0.05, why: "The von Mises component is now almost uniform as well. The two components look the same, so the headings no longer say anything about the mixture weight." },
      { text: "Do two components always give two peaks? Use a second von Mises, and bring the two close together until one peak is left.", test: () => two && om > 0.2 && om < 0.8 && peaks === 1, why: "No. When they overlap, the headings may be described as well by one broad von Mises distribution." },
    ]);
    const hit = { a: false, b: false };
    let peaks = 1;
    const c2 = (a) => (two ? vmDensity(a, sep, k1) : 1 / TAU);
    const shape = glide(new Float64Array(181 * 3), (v) => {
      const n = 180, f = [0, 1, 2].map((j) => ringFn(v.slice(j * 181, j * 181 + n)));
      p1.setAttribute("d", ringArea(f[0], R0, SC)); p2.setAttribute("d", ringArea(f[1], R0, SC));
      total.setAttribute("d", ringPath((a) => f[0](a) + f[1](a), R0, SC)); single.setAttribute("d", ringPath(f[2], R0, SC));
    });
    const G = GRID(180);
    function update() {
      if (!hit) return;
      const C = om * A1(k1) + (two ? (1 - om) * A1(k1) * Math.cos(sep) : 0), S = two ? (1 - om) * A1(k1) * Math.sin(sep) : 0, R = Math.hypot(C, S), ms = Math.atan2(S, C), ks = A1inv(R);
      const a1 = [...G].map((a) => om * vmDensity(a, 0, k1)), a2 = [...G].map((a) => (1 - om) * c2(a)), a3 = [...G].map((a) => vmDensity(a, ms, ks));
      shape.set([...a1, 0, ...a2, 0, ...a3, 0]);
      const tot = a1.map((v, i) => v + a2[i]);
      peaks = tot.filter((v, i) => v > tot[(i + 179) % 180] + 1e-9 && v >= tot[(i + 1) % 180]).length;
      const resp = (a) => { const u = om * vmDensity(a, 0, k1); return u / (u + (1 - om) * c2(a)); };
      const r = mulberry(seed), list = Array.from({ length: NN }, () => { const u = r(); return u < om ? vmSample(0, k1, r) : two ? vmSample(sep, k1, r) : vmSample(0, 0, r); });
      clear(dotsG);
      list.forEach((a) => { const [cx, cy] = P(a, RIM); el("circle", { cx, cy, r: 5.5, stroke: "var(--uw-surface-c-low)", "stroke-width": 0.8, style: `fill:color-mix(in srgb, var(--uw-fig-blue) ${Math.round(100 * resp(a))}%, var(--uw-fig-amber))` }, dotsG); });
      const [x1, y1] = P(probe, R0), [x2, y2] = P(probe, 2.28);
      [["x1", x1], ["y1", y1], ["x2", x2], ["y2", y2]].forEach(([k, v]) => ray.setAttribute(k, v));
      handle.place(probe, 2.28);
      ro.out.p.textContent = om === 0 ? "0.00" : resp(probe).toFixed(2); ro.out.R.textContent = R.toFixed(2);
      bU.setAttribute("aria-pressed", !two); bV.setAttribute("aria-pressed", two); ss.box.hidden = !two;
      key.innerHTML = keyed(`<span class="uw-key__dot uw-key__dot--blue"></span>component 1, von Mises <span class="uw-key__dot uw-key__dot--amber"></span>component 2, ${two ? "von Mises" : "uniform"} <span class="uw-key__line uw-key__line--dash"></span>one von Mises with the same mean resultant vector`);
      if (!two && Math.abs(R - 0.5) < 0.03) { if (om > 0.9) hit.a = true; if (om < 0.6) hit.b = true; }
      check();
    }
    update();
    [so, sk, ss].forEach((s) => s.sync());
  }

  // ====================================================================
  // Priors: simulate experiments before there are data
  // ====================================================================
  function priorLab(mount) {
    const { lab, body } = shell(mount, {
      title: "Simulate experiments from your priors",
      hint: "Each circle is one imaginary experiment with 20 headings without a cue (grey) and 20 with it (amber). Would you believe these experiments?",
    });
    body.classList.add("uw-lab__body--two");
    let c = 2, sd = 1, rot = 90, slope = 1, seed = 1;
    const NR = 9, NSIM = 1500, NH = 20;
    const left = h("div", { class: "uw-pane" }), grid = h("div", { class: "uw-mini" });
    const cells = Array.from({ length: NR }, () => { const s = el("svg", { viewBox: "-135 -135 270 270", "aria-hidden": "true" }), g = el("g", {}, s); el("circle", { r: 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1.2 }, g); grid.appendChild(s); return el("g", {}, g); });
    left.append(grid, row(button("Simulate again", () => { seed++; update(); }, true)));
    const right = h("div", { class: "uw-pane" });
    const sc = slider({ label: "Median concentration", min: 0.2, max: 10, step: 0.1, value: c, fmt: (v) => v.toFixed(1), onInput: (v) => { c = v; update(); } });
    const ssd = slider({ label: "SD of its predictor, before softplus", min: 0.1, max: 5, step: 0.1, value: sd, fmt: (v) => v.toFixed(1), onInput: (v) => { sd = v; update(); } });
    const sr = slider({ label: "SD of the rotation caused by the cue", min: 5, max: 360, step: 5, value: rot, fmt: (v) => `${v}°`, onInput: (v) => { rot = v; update(); } });
    const sl = slider({ label: "SD of the cue's effect on concentration", min: 0, max: 5, step: 0.1, value: slope, fmt: (v) => v.toFixed(1), onInput: (v) => { slope = v; update(); } });
    const W = 320, H = 105, hist = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Histogram of the mean resultant length without the cue over many simulated experiments" });
    const bars = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.55 }, hist);
    el("line", { x1: 10, x2: W - 10, y1: H - 28, y2: H - 28, stroke: "var(--uw-fig-axis)", "stroke-width": 0.8 }, hist);
    [0, 0.5, 1].forEach((v) => text(hist, 10 + v * (W - 20), H - 16, v, { "text-anchor": "middle", "font-size": 11 }));
    text(hist, W / 2, H - 1, "mean resultant length without the cue", { "text-anchor": "middle", "font-size": 11 });
    const say = h("p", { class: "uw-lab__hint", "aria-live": "polite" });
    right.append(sc.box, ssd.box, sr.box, sl.box, hist, say);
    const code = h("div", { class: "uw-pane uw-pane--full" });
    code.appendChild(h("p", { class: "uw-pane__title" }, "These priors in code"));
    const pre = h("pre", { class: "uw-code", tabindex: 0 });
    let lang = "py";
    const bP = button("Python", () => { lang = "py"; write(); }), bR = button("R", () => { lang = "r"; write(); });
    const copy = button("Copy", async () => { try { await navigator.clipboard.writeText(pre.textContent); copy.textContent = "Copied"; } catch (e) { copy.textContent = "Select the code to copy it"; } setTimeout(() => { copy.textContent = "Copy"; }, 1600); });
    code.append(row(bP, bR, copy), pre, h("p", { class: "uw-lab__hint" }, "Bambi and brms apply the priors of the intercepts at the average of the predictors. Here that is halfway between without and with the cue, as in the simulation."));
    body.append(left, right, code);
    let lo = 0, hi = 1, flat = 0;
    const check = tasks(lab, [
      { text: "Is a wide prior a neutral one? Set the SD of the concentration predictor to 5.", test: () => sd >= 5, why: "Not here. Many imaginary experiments are now almost uniform and many others have nearly identical headings, with little in between." },
      { text: "What if you expect only small rotations? Choose priors under which the cue rarely rotates headings by more than 45°.", test: () => rot <= 25, why: "With an SD of 25° or less, more than 90% of rotations are below 45°. Such a prior needs a reason from earlier work, because it pulls a large rotation in your data toward zero." },
      { text: "What if you expect very precise animals? Find priors under which every experiment is concentrated.", test: () => lo > 0.85, why: "Now even the least concentrated experiments are tight. If your animals could turn out to be scattered, this prior is too confident." },
    ]);
    const gauss = (r) => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(TAU * r());
    function update() {
      if (!code) return;
      const r = mulberry(seed * 7919), centre = invSoftplus(c), mrl = new Float64Array(NSIM);
      for (let s = 0; s < NSIM; s++) {
        // The cue is coded -1/2 and 1/2, since Bambi and brms center predictors.
        const b0 = r() * TAU, b1 = rad(rot) * gauss(r), a0 = centre + sd * gauss(r), a1 = slope * gauss(r), off = [], on = [];
        const k0 = Math.max(1e-6, softplus(a0 - a1 / 2)), k1 = Math.max(1e-6, softplus(a0 + a1 / 2));
        for (let j = 0; j < NH; j++) off.push(vmSample(b0 - b1 / 2, k0, r));
        mrl[s] = resultant(off).R;
        if (s >= NR) continue;
        for (let j = 0; j < NH; j++) on.push(vmSample(b0 + b1 / 2, k1, r));
        clear(cells[s]);
        [[off, 1.14, "obs", 0.55], [on, 0.86, "amber", 0.85]].forEach(([list, rr, col, o]) => {
          list.forEach((a) => { const [cx, cy] = P(a, rr); el("circle", { cx, cy, r: 6.5, fill: `var(--uw-fig-${col})`, "fill-opacity": o }, cells[s]); });
          const m = resultant(list), [x2, y2] = P(m.mean, m.R * 0.72);
          el("line", { x1: 0, y1: 0, x2, y2, stroke: `var(--uw-fig-${col})`, "stroke-width": 5, "stroke-linecap": "round" }, cells[s]);
        });
      }
      const sorted = Float64Array.from(mrl).sort();
      lo = sorted[Math.floor(0.05 * NSIM)]; hi = sorted[Math.floor(0.95 * NSIM)];
      const NB = 25, cnt = new Array(NB).fill(0); mrl.forEach((v) => { cnt[Math.min(NB - 1, Math.floor(v * NB))]++; });
      const top = Math.max(...cnt), w = (W - 20) / NB;
      bars.setAttribute("d", cnt.map((n, i) => `M${10 + i * w + 0.8} ${H - 28}v${-(n / top) * (H - 36)}h${w - 1.6}v${(n / top) * (H - 36)}Z`).join(""));
      say.textContent = `In 90% of ${NSIM.toLocaleString("en")} simulated experiments it is between ${lo.toFixed(2)} and ${hi.toFixed(2)}.`;
      write(); check();
    }
    function write() {
      const b = rad(rot).toFixed(2), a = invSoftplus(c).toFixed(2), s = sd.toFixed(1), t = Math.max(slope, 0.1).toFixed(1);
      pre.textContent = lang === "py" ? `import bambi as bmb
from unwrap.prior import CircularUniformPrior

priors = {
    "Intercept": CircularUniformPrior(),
    # ${rot}° in radians
    "cue": bmb.Prior("Normal", mu=0, sigma=${b}),
    # before softplus, with a median kappa of ${c.toFixed(1)} at the average cue
    "kappa": {
        "Intercept": bmb.Prior("Normal", mu=${a}, sigma=${s}),
        "cue": bmb.Prior("Normal", mu=0, sigma=${t}),
    },
}` : `priors <-
  prior("unwrap_von_mises(0, 2.220446049250313e-16)",
        class = "Intercept", dpar = "mu") +
  # ${rot}° in radians
  prior("normal(0, ${b})", class = "b", dpar = "mu") +
  # before softplus, with a median kappa of ${c.toFixed(1)} at the average cue
  prior("normal(${a}, ${s})", class = "Intercept", dpar = "kappa") +
  prior("normal(0, ${t})", class = "b", dpar = "kappa")`;
      bP.setAttribute("aria-pressed", lang === "py"); bR.setAttribute("aria-pressed", lang === "r");
    }
    update();
    [sc, ssd, sr, sl].forEach((s) => s.sync());
  }

  // ====================================================================
  // Classical tests: a p-value beside an estimate
  // ====================================================================
  function testsLab(mount) {
    const { lab, body } = shell(mount, {
      title: "A p-value and an estimate from the same headings",
      hint: "Two groups of independent animals, without (grey) and with (amber) a treatment. Each experiment adds a row: the estimated rotation with its 90% HDI, and the p-value of the Watson-Williams test.",
    });
    body.classList.add("uw-lab__body--two");
    let n = 15, d = 30, k = 2, rows = [];
    const rng = mulberry(12);
    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    left.appendChild(h("p", { class: "uw-pane__title" }, "Latest experiment"));
    const ring = el("svg", { viewBox: "-150 -150 300 300", role: "img", "aria-label": "Headings of both groups in the latest experiment" }), rg = el("g", {}, ring);
    compass(rg, 1, true, 10);
    const dots = el("g", {}, rg);
    left.appendChild(ring);
    right.appendChild(h("p", { class: "uw-pane__title" }, "Last 20 experiments"));
    const W = 420, H = 440, pad = { l: 18, r: 74, t: 24, b: 42 }, X = (a) => pad.l + ((a + Math.PI) / TAU) * (W - pad.l - pad.r), Y = (i) => pad.t + ((i + 0.5) / 20) * (H - pad.t - pad.b);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Estimated rotation and p-value of the last 20 experiments" });
    [-180, -90, 0, 90, 180].forEach((v) => { el("line", { x1: X(rad(v)), x2: X(rad(v)), y1: pad.t, y2: H - pad.b, stroke: "var(--uw-fig-axis)", "stroke-width": v ? 0.5 : 1, "stroke-opacity": v ? 0.3 : 0.8 }, svg); text(svg, X(rad(v)), H - pad.b + 17, `${String(v).replace("-", "−")}°`, { "text-anchor": "middle" }); });
    text(svg, (pad.l + W - pad.r) / 2, H - 2, "rotation caused by the treatment", { "text-anchor": "middle" });
    text(svg, W - 4, 15, "p-value", { "text-anchor": "end" });
    const truth = el("line", { y1: pad.t, y2: H - pad.b, stroke: "var(--uw-fig-amber)", "stroke-width": 2, "stroke-dasharray": "5 3" }, svg), rowsG = el("g", {}, svg);
    right.append(svg, h("p", { class: "uw-key" }, keyed('<span class="uw-key__bar"></span>90% HDI <span class="uw-key__line uw-key__line--amber uw-key__line--dash"></span>true rotation. Bold: p &lt; 0.05')));
    const ctl = h("div", { class: "uw-pane uw-pane--full uw-split" }), c1 = h("div"), c2 = h("div");
    const again = () => { rows = []; run(20); };
    const sn = slider({ label: "Animals per group", min: 5, max: 200, step: 5, value: n, fmt: String, onInput: (v) => { n = v; again(); } });
    const sd = slider({ label: "True rotation", min: 0, max: 180, step: 1, value: d, fmt: (v) => `${v}°`, onInput: (v) => { d = v; again(); } });
    const sk = slider({ label: "Concentration κ of both groups", min: 0.5, max: 10, step: 0.1, value: k, fmt: (v) => v.toFixed(1), onInput: (v) => { k = v; again(); } });
    const ro = readouts([["sig", "Experiments with p < 0.05"], ["w", "Typical width of the 90% HDI", "key"]]);
    c1.append(sn.box, sd.box, sk.box);
    c2.append(ro.wrap, row(button("One more experiment", () => run(1), true), button("20 new experiments", again)), h("p", { class: "uw-lab__hint" }, "The test assumes the same concentration in both groups and is approximate below κ ≈ 2. The estimate comes from a model with a concentration for each group."));
    ctl.append(c1, c2);
    body.append(left, right, ctl);
    const sig = () => rows.filter((r) => r.p < 0.05).length;
    let ready = false;
    const check = tasks(lab, [
      { text: "How often does a small study detect a real effect? Keep the rotation at 30°, and use 10 animals per group or fewer.", test: () => d === 30 && n <= 10, why: "The treatment has the same real effect in all 20 experiments, yet only some give p below 0.05. The intervals show why: with so few animals, rotations of very different sizes are all plausible." },
      { text: "Does a small p-value mean a large effect? Find a rotation of at most 10° that is significant in at least 15 of 20 experiments. It takes many animals and a high concentration.", test: () => d > 0 && d <= 10 && sig() >= 15, why: "No. With enough animals a tiny rotation is significant. The p-value does not say that it is tiny. The estimate does, and you can judge whether it matters to the animal." },
      { text: "What does the test say if there is no effect? Set the true rotation to 0°.", test: () => d === 0, why: "About 1 experiment in 20 still gives p below 0.05. A large p-value does not show that there is no rotation either. The interval shows how large a rotation the headings still allow." },
    ]);
    function run(m) {
      if (!ready) return;
      let a, b;
      for (let j = 0; j < m; j++) {
        a = Array.from({ length: n }, () => vmSample(0, k, rng)); b = Array.from({ length: n }, () => vmSample(rad(d), k, rng));
        rows.unshift({ ...rotationPosterior(a, b), p: watsonWilliams(a, b).p });
      }
      rows = rows.slice(0, 20);
      clear(dots);
      const s = clamp(40 / Math.sqrt(n * 2), 2.2, 5.5);
      [[a, 1.1, "obs"], [b, 0.9, "amber"]].forEach(([list, rr, col]) => {
        list.forEach((v) => { const [cx, cy] = P(v, rr); el("circle", { cx, cy, r: s, fill: `var(--uw-fig-${col})`, "fill-opacity": 0.6 }, dots); });
        const q = resultant(list), [x2, y2] = P(q.mean, q.R * 0.8);
        el("line", { x1: 0, y1: 0, x2, y2, stroke: `var(--uw-fig-${col})`, "stroke-width": 3.4, "stroke-linecap": "round" }, dots);
      });
      clear(rowsG);
      truth.setAttribute("x1", X(rad(d))); truth.setAttribute("x2", X(rad(d)));
      rows.forEach((r, i) => {
        const g = el("g", {}, rowsG), y = Y(i);
        [-1, 0, 1].forEach((t) => { const lo = Math.max(-Math.PI, r.lo + t * TAU), hi = Math.min(Math.PI, r.hi + t * TAU); if (lo < hi) el("line", { x1: X(lo), x2: X(hi), y1: y, y2: y, stroke: "var(--uw-fig-blue)", "stroke-width": 3.4, "stroke-opacity": i ? 0.4 : 0.8, "stroke-linecap": "round" }, g); });
        el("circle", { cx: X(r.mean), cy: y, r: 4, fill: "var(--uw-fig-blue)" }, g);
        text(g, W - 4, y, r.p < 0.001 ? "<0.001" : r.p.toFixed(3), { "text-anchor": "end", "dominant-baseline": "middle", ...(r.p < 0.05 ? { "font-weight": 700, fill: "var(--uw-on-surface)" } : {}) });
      });
      const w = rows.map((r) => r.hi - r.lo).sort((u, v) => u - v);
      ro.out.sig.textContent = `${sig()} of ${rows.length}`; ro.out.w.textContent = half(w[Math.floor(w.length / 2)]);
      check();
    }
    [sn, sd, sk].forEach((s) => s.sync());
    ready = true; run(20);
  }

  // ====================================================================
  // A question to answer before reading on. The paragraph after the mount is
  // the question and the list after it holds the answers, each a bold lead
  // and an explanation. data-answer is the number of the right one. Without
  // JavaScript the page shows the question and the explained answers.
  // ====================================================================
  function questionLab(mount) {
    const q = mount.nextElementSibling, list = q && q.nextElementSibling;
    if (!q || !list || !list.matches("ul, ol")) { mount.remove(); return; }
    const right = Number(mount.dataset.answer) - 1;
    const box = h("section", { class: "uw-question", "aria-label": "Question" });
    mount.replaceWith(box);
    box.appendChild(q);
    const opts = h("div", { class: "uw-question__options" }), out = h("div", { class: "uw-question__out", role: "status" });
    const btns = [...list.children].map((li, i) => {
      const lead = li.querySelector("strong"), b = h("button", { class: "uw-question__option", type: "button" }, lead.innerHTML.replace(/\.$/, ""));
      lead.remove();
      b.addEventListener("click", () => {
        btns.forEach((o, j) => { o.setAttribute("aria-pressed", j === i); o.classList.toggle("is-right", j === right && i === right); });
        out.replaceChildren(h("p", {}, `<strong>${i === right ? "Yes." : "Not quite."}</strong> ${li.innerHTML.trim()}`));
      });
      opts.appendChild(b);
      return b;
    });
    list.remove();
    box.append(opts, out);
  }

  U.register({ bayes: bayesLab, regression: regressionLab, pooling: poolingLab, steps: stepsLab, mixture: mixtureLab, prior: priorLab, tests: testsLab, question: questionLab });
})();
