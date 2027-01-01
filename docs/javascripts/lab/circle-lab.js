/* Interactive circular-statistics figures for the unwrap docs.

   Mount points are plain HTML in the Markdown pages:
     <div class="uw-lab-mount" data-lab="hero"></div>
     <div class="uw-lab-mount" data-lab="resultant"></div>
     <div class="uw-lab-mount" data-lab="vonmises"></div>
     <div class="uw-lab-mount" data-lab="window"></div>
     <div class="uw-lab-mount" data-lab="workflow"></div>
     <div class="uw-lab-mount" data-lab="pick"></div>
   The figures of the guide pages (data-lab="bayes", "regression" and so on)
   are in lessons.js, and those of the example studies in studies.js. Each
   file is loaded only by a page that needs it.

   Conventions follow the static figures: compass bearings in degrees, zero
   at the top, clockwise; ring plots draw density outward from a ring at
   radius 1; observations sit as dots on an outer rim. Colours come from the
   figure roles in expressive.css. The maths is exact von Mises (Bessel
   ratios from series/asymptotic forms), not an approximation of the shape. */
(() => {
  const SELF = document.currentScript && document.currentScript.src;
  const M = () => window.uwMotion;
  const TAU = Math.PI * 2;
  const NS = "http://www.w3.org/2000/svg";
  const deg = (r) => (r * 180) / Math.PI;
  const rad = (d) => (d * Math.PI) / 180;
  const wrapPi = (a) => Math.atan2(Math.sin(a), Math.cos(a));
  const bearing = (a) => ((deg(a) % 360) + 360) % 360; // 0..360 compass
  const fmtDeg = (a) => `${Math.round(bearing(a)) % 360}°`;
  const fmtSigned = (a) => { const d = Math.round(deg(wrapPi(a))); return `${d === -180 ? 180 : d}°`; };

  // ---------- von Mises maths ----------
  // log I0 and the ratio A1 = I1/I0 (mean resultant length of a von Mises).
  function logI0(k) {
    if (k < 15) { // power series
      let s = 1, t = 1;
      for (let j = 1; j < 60; j++) { t *= (k * k) / (4 * j * j); s += t; if (t < 1e-16 * s) break; }
      return Math.log(s);
    }
    const x = 1 / (8 * k); // asymptotic expansion
    return k - 0.5 * Math.log(TAU * k) + Math.log(1 + x + (9 / 2) * x * x + (225 / 6) * x * x * x);
  }
  function A1(k) {
    if (k < 1e-8) return k / 2;
    if (k < 15) {
      let s0 = 1, s1 = k / 2, t0 = 1, t1 = k / 2;
      for (let j = 1; j < 60; j++) {
        t0 *= (k * k) / (4 * j * j); s0 += t0;
        t1 *= (k * k) / (4 * j * (j + 1)); s1 += t1;
        if (t0 < 1e-16 * s0) break;
      }
      return s1 / s0;
    }
    const x = 1 / (8 * k); // I1/I0 asymptotic ratio
    return (1 - 3 * x - (15 / 2) * x * x) / (1 + x + (9 / 2) * x * x);
  }
  const vmDensity = (theta, mu, k) => Math.exp(k * Math.cos(theta - mu) - logI0(k)) / TAU;

  // Inverse CDF table for quantile-placed dots (centred on 0).
  function vmQuantiles(k, us) {
    const N = 1440, cdf = new Float64Array(N + 1);
    const lc = logI0(k);
    let acc = 0; cdf[0] = 0;
    for (let i = 1; i <= N; i++) {
      const a = -Math.PI + (TAU * (i - 0.5)) / N;
      acc += Math.exp(k * Math.cos(a) - lc) / N;
      cdf[i] = acc;
    }
    for (let i = 0; i <= N; i++) cdf[i] /= acc;
    return us.map((u) => {
      let lo = 0, hi = N;
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (cdf[m] < u) lo = m; else hi = m; }
      const f = (u - cdf[lo]) / Math.max(1e-12, cdf[hi] - cdf[lo]);
      return -Math.PI + (TAU * (lo + f)) / N;
    });
  }

  // Best & Fisher (1979) von Mises sampler.
  function vmSample(mu, k, rng) {
    if (k < 1e-6) return rng() * TAU - Math.PI;
    const tau = 1 + Math.sqrt(1 + 4 * k * k), rho = (tau - Math.sqrt(2 * tau)) / (2 * k), r = (1 + rho * rho) / (2 * rho);
    for (;;) {
      const u1 = rng(), z = Math.cos(Math.PI * u1), f = (1 + r * z) / (r + z), c = k * (r - f), u2 = rng();
      if (c * (2 - c) - u2 > 0 || Math.log(c / u2) + 1 - c >= 0) {
        const th = Math.sign(rng() - 0.5) * Math.acos(f);
        return wrapPi(mu + th);
      }
    }
  }
  function mulberry(seed) {
    return () => { seed |= 0; seed = (seed + 0x6d2b79f5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  }
  function resultant(angles) {
    if (!angles.length) return { C: 0, S: 0, R: 0, mean: NaN };
    let C = 0, S = 0;
    angles.forEach((a) => { C += Math.cos(a); S += Math.sin(a); });
    C /= angles.length; S /= angles.length;
    // compass: x = sin, y = cos
    return { C, S, R: Math.hypot(C, S), mean: Math.atan2(S, C) };
  }

  // ---------- SVG helpers ----------
  const P = (a, r, s = 100) => [r * s * Math.sin(a), -r * s * Math.cos(a)];
  function el(name, attrs = {}, parent) {
    const n = document.createElementNS(NS, name);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
    if (parent) parent.appendChild(n);
    return n;
  }
  function h(tag, attrs = {}, html = "") {
    const n = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs)) n.setAttribute(k, v);
    if (html) n.innerHTML = html;
    return n;
  }
  function ringPath(fn, r0, scale, n = 240) {
    let d = "";
    for (let i = 0; i <= n; i++) {
      const a = (TAU * i) / n, [x, y] = P(a, r0 + scale * fn(a));
      d += (i ? "L" : "M") + x.toFixed(2) + " " + y.toFixed(2);
    }
    return d + "Z";
  }
  function ringArea(fn, r0, scale, n = 240) {
    // band between the base ring and the density curve
    let outer = "", inner = "";
    for (let i = 0; i <= n; i++) {
      const a = (TAU * i) / n, [x, y] = P(a, r0 + scale * fn(a));
      outer += (i ? "L" : "M") + x.toFixed(2) + " " + y.toFixed(2);
    }
    for (let i = n; i >= 0; i--) {
      const a = (TAU * i) / n, [x, y] = P(a, r0);
      inner += "L" + x.toFixed(2) + " " + y.toFixed(2);
    }
    return outer + inner + "Z";
  }
  function compass(g, r, labels = true, fs = 11) {
    el("circle", { r: r * 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 0.9 }, g);
    for (let d = 0; d < 360; d += 30) {
      const a = rad(d), big = d % 90 === 0;
      const [x1, y1] = P(a, r), [x2, y2] = P(a, r - (big ? 0.07 : 0.04));
      el("line", { x1, y1, x2, y2, stroke: "var(--uw-fig-axis)", "stroke-width": big ? 1 : 0.6 }, g);
    }
    if (labels) {
      [[0, "0°"], [90, "90°"], [180, "180°"], [270, "270°"]].forEach(([d, t]) => {
        const [x, y] = P(rad(d), r - 0.08 - fs / 100);
        const tx = el("text", { x, y, "text-anchor": "middle", "dominant-baseline": "middle", "font-size": fs, fill: "var(--uw-on-surface-variant)" }, g);
        tx.textContent = t;
      });
    }
  }
  function svgPoint(svg, evt) {
    const pt = svg.createSVGPoint();
    pt.x = evt.clientX; pt.y = evt.clientY;
    const p = pt.matrixTransform(svg.getScreenCTM().inverse());
    return { x: p.x / 100, y: -p.y / 100, angle: Math.atan2(p.x, -p.y), r: Math.hypot(p.x, p.y) / 100 };
  }
  function readouts(defs) {
    const wrap = h("div", { class: "uw-readouts", "aria-live": "polite" });
    const out = {};
    defs.forEach(([key, label, cls]) => {
      const box = h("div", { class: "uw-readout" + (cls ? " uw-readout--" + cls : "") });
      box.appendChild(h("div", { class: "uw-readout__label" }, label));
      out[key] = h("div", { class: "uw-readout__value" }, "–");
      box.appendChild(out[key]);
      out[key + "Box"] = box;
      wrap.appendChild(box);
    });
    return { wrap, out };
  }
  function shell(mount, { tag, title, hint, wide }) {
    const lab = h("figure", { class: "uw-lab" + (wide ? " uw-lab--wide" : "") });
    const head = h("div", { class: "uw-lab__head" });
    head.appendChild(h("span", { class: "uw-lab__title" }, title));
    lab.appendChild(head);
    if (hint) lab.appendChild(h("p", { class: "uw-lab__hint" }, hint));
    const body = h("div", { class: "uw-lab__body" });
    lab.appendChild(body);
    mount.replaceWith(lab);
    return { lab, body };
  }
  function slider({ label, min, max, step, value, fmt, onInput }) {
    const id = "uw-s-" + Math.random().toString(36).slice(2, 8);
    const box = h("div", { class: "uw-slider" });
    const row = h("div", { class: "uw-slider__row" });
    row.appendChild(h("label", { for: id }, label));
    const out = h("output", { for: id });
    row.appendChild(out);
    const input = h("input", { type: "range", id, min, max, step, value });
    box.append(row, input);
    const sync = () => {
      const v = parseFloat(input.value);
      input.style.setProperty("--p", ((v - input.min) / (input.max - input.min)) * 100 + "%");
      out.textContent = fmt(v);
      onInput(v);
    };
    input.addEventListener("input", sync);
    return { box, input, sync, set(v) { input.value = v; sync(); } };
  }

  // =====================================================================
  // The mark winding up into two closed rings and unbending into the logo.
  // Shared by the wordmark in the hero and the mark in the header. markG is
  // the group the mark turns in; its transform must put the ring centres at
  // its origin.
  // =====================================================================
  const UNWIND_HOLD = 0.35;
  function markUnwinder(strokes, markG, clip) {
    const { Spring } = M();
    // Each stroke as a chain of short segments with a heading at every
    // point. Wound up, the heading keeps turning at the rate of the
    // stroke's first arc, which closes it into a ring. Blending the
    // headings toward those of the logo unbends the ring into the stroke.
    // While it moves, the stroke is drawn as a filled ribbon around the
    // chain. The logo cuts its tails off level, so each edge of the
    // ribbon stops where that edge meets the cut in the finished logo.
    // The ribbon then ends in the same slanted tip throughout, with no
    // clipping, and the original clipped strokes return once it settles.
    const N = 320;
    const band = strokes[0].parentNode;
    const half = parseFloat(band.getAttribute("stroke-width") || "17") / 2;
    const cutPath = clip && clip.querySelector("path");
    const cutY = cutPath ? Math.min(...(cutPath.getAttribute("d").match(/-?[\d.]+/g) || []).filter((_, i) => i % 2).map(Number)) : -Infinity;
    const ribbons = el("g", {}, band.parentNode);
    const chains = strokes.map((p) => {
      const len = p.getTotalLength(), ds = len / N, th = [];
      let prev = p.getPointAtLength(0), last = 0;
      for (let i = 0; i < N; i++) {
        const q = p.getPointAtLength((i + 1) * ds);
        let a = Math.atan2(q.y - prev.y, q.x - prev.x);
        if (i) { while (a - last > Math.PI) a -= 2 * Math.PI; while (a - last < -Math.PI) a += 2 * Math.PI; }
        th.push(a); last = a; prev = q;
      }
      const rate = (th[8] - th[0]) / 8;
      const start = p.getPointAtLength(0);
      const c = { p, ds, th, wound: th.map((_, i) => th[0] + rate * i), x0: start.x, y0: start.y,
        node: el("path", { fill: p.getAttribute("stroke"), stroke: "none" }, ribbons) };
      // Where each edge of the finished stroke meets the level cut.
      c.stop = edges(c, 1).map((e) => {
        for (let i = Math.floor(N / 2); i < N; i++) {
          if (e[i + 1][1] < cutY) return i + (e[i][1] - cutY) / (e[i][1] - e[i + 1][1]);
        }
        return N;
      });
      // Wound up, the ribbon has to reach a little more than once round
      // to close the ring. The extra length slips back as it unwinds.
      const once = Math.min(N, (2 * Math.PI * 1.05) / Math.abs(rate));
      c.slack = c.stop.map((k) => Math.max(0, once - k));
      return c;
    });
    // The two edges of the ribbon at blend u, as lists of points.
    function edges(c, u) {
      const ang = (i) => c.wound[i] + u * (c.th[i] - c.wound[i]);
      const L = [], R = [];
      let x = c.x0, y = c.y0;
      for (let i = 0; i <= N; i++) {
        const a = i === 0 ? ang(0) : i === N ? ang(N - 1) : (ang(i - 1) + ang(i)) / 2;
        const nx = -Math.sin(a) * half, ny = Math.cos(a) * half;
        L.push([x + nx, y + ny]); R.push([x - nx, y - ny]);
        if (i < N) { const s = ang(i); x += c.ds * Math.cos(s); y += c.ds * Math.sin(s); }
      }
      return [L, R];
    }
    const shape = (c, u) => {
      const run = (e, stop) => {
        const k = Math.min(N - 1, Math.floor(stop)), f = stop - k, pts = e.slice(0, k + 1);
        pts.push([e[k][0] + f * (e[k + 1][0] - e[k][0]), e[k][1] + f * (e[k + 1][1] - e[k][1])]);
        return pts;
      };
      const [L, R] = edges(c, u);
      const w = Math.max(0, 1 - u);
      const pts = run(L, c.stop[0] + w * c.slack[0]).concat(run(R, c.stop[1] + w * c.slack[1]).reverse());
      return "M" + pts.map((q) => q[0].toFixed(2) + " " + q[1].toFixed(2)).join("L") + "Z";
    };
    const unwind = chains.map((_, i) => new Spring(0, { damping: 0.62, stiffness: i ? 34 : 26 }));
    // The mark also turns as it unwinds and settles with a small overshoot.
    const rot = new Spring(-300, { damping: 0.5, stiffness: 90 });
    const markBase = markG.getAttribute("transform") || "";
    return {
      reset() { unwind.forEach((sp) => sp.jump(0)); rot.jump(-300); },
      step(dt, t) {
        let busy = t < UNWIND_HOLD;
        if (!busy) { rot.set(0); busy = rot.step(dt) || busy; }
        if (t >= UNWIND_HOLD) unwind.forEach((sp, i) => {
          if (t < UNWIND_HOLD + i * 0.12) { busy = true; return; }
          sp.set(1); busy = sp.step(dt) || busy;
        });
        return busy;
      },
      paint(settled) {
        band.style.display = settled ? "" : "none";
        ribbons.style.display = settled ? "none" : "";
        markG.setAttribute("transform", settled ? markBase : `${markBase} rotate(${rot.value.toFixed(2)})`);
        if (!settled) chains.forEach((c, i) => c.node.setAttribute("d", shape(c, unwind[i].value)));
      },
    };
  }

  // =====================================================================
  // Wordmark: the mark starts as two closed rings. Each ring then unbends
  // along its length into the stroke of the logo, so the tails unwind from
  // the circle, and the letters spring out from the mark into place as the
  // tails let go. Clicking the logo replays it. With reduced motion the
  // static logo is kept.
  // =====================================================================
  function animateBrand(brand) {
    const { Spring, loop, reduced } = M();
    const img = brand.querySelector("img");
    if (!img || reduced() || !window.fetch) return;
    // The static logo stays hidden until the animated one replaces it.
    brand.classList.add("uw-brand--pending");
    const reveal = () => brand.classList.remove("uw-brand--pending");
    // Wait for the site typeface, but not for long on a slow connection.
    const fontLoad = document.fonts && document.fonts.load ? document.fonts.load('650 112px "Google Sans Flex"', "unwrap").catch(() => {}) : Promise.resolve();
    const fontReady = Promise.race([fontLoad, new Promise((ok) => setTimeout(ok, 1500))]);
    Promise.all([fetch(img.getAttribute("src")).then((r) => (r.ok ? r.text() : Promise.reject(r.status))), fontReady]).then(([txt]) => {
      const src = new DOMParser().parseFromString(txt, "image/svg+xml").documentElement;
      if (!src || src.nodeName !== "svg") return reveal();
      const svg = document.importNode(src, true);
      svg.removeAttribute("width"); svg.removeAttribute("height");
      svg.setAttribute("class", "uw-brand-svg");
      svg.setAttribute("aria-label", "unwrap");
      svg.removeAttribute("aria-labelledby");
      svg.querySelectorAll("title, desc").forEach((n) => n.remove());
      const clip = svg.querySelector("clipPath");
      if (clip) { clip.id = "uw-brand-cut"; svg.querySelectorAll("[clip-path]").forEach((n) => n.setAttribute("clip-path", "url(#uw-brand-cut)")); }
      const strokes = [...svg.querySelectorAll("path[stroke]")];
      const word = svg.querySelector("path[fill]");
      const markG = strokes[0] && strokes[0].closest("g[transform^='translate']");
      if (strokes.length < 2 || !word || !markG) return reveal();
      strokes[0].setAttribute("stroke", "var(--uw-brand-a)");
      strokes[1].setAttribute("stroke", "var(--uw-brand-b)");
      brand.replaceChildren(svg);

      // Set the wordmark in the site typeface, one letter at a time, so
      // each letter can move on its own spring.
      const wordG = el("g", {}, svg);
      const attrs = { x: 228, y: 139, class: "uw-brand-word" };
      const whole = el("text", attrs, wordG);
      whole.textContent = "unwrap";
      const letters = [...whole.textContent].map((ch, i) => ({ ch, off: i ? whole.getSubStringLength(0, i) : 0 }));
      whole.remove();
      word.remove();
      const markX = 113;
      letters.forEach((L) => {
        L.g = el("g", {}, wordG);
        const tx = el("text", { ...attrs, x: attrs.x + L.off }, L.g);
        tx.textContent = L.ch;
        L.from = -(attrs.x + L.off - markX) * 0.75;
        L.x = new Spring(L.from, { damping: 0.62, stiffness: 150 });
        L.y = new Spring(0, { damping: 0.45, stiffness: 240 });
        L.o = new Spring(0, { token: "defaultEffects", stiffness: 300 });
      });
      const mark = markUnwinder(strokes, markG, clip);
      let t = 0;
      const paint = (settled) => {
        mark.paint(settled);
        letters.forEach((L) => {
          L.g.setAttribute("transform", `translate(${L.x.value.toFixed(2)} ${L.y.value.toFixed(2)})`);
          L.g.setAttribute("opacity", Math.max(0, Math.min(1, L.o.value)).toFixed(3));
        });
      };
      const lp = loop((dt) => {
        t += dt;
        let busy = mark.step(dt, t);
        letters.forEach((L, i) => {
          if (t < UNWIND_HOLD + 0.3 + i * 0.07) { busy = true; return; }
          if (!L.go) { L.go = true; L.x.set(0); L.y.velocity = -160; L.o.set(1); }
          busy = L.x.step(dt) || busy; busy = L.y.step(dt) || busy; busy = L.o.step(dt) || busy;
        });
        paint(!busy);
        return busy;
      });
      const play = () => {
        t = 0;
        mark.reset();
        letters.forEach((L) => { L.go = false; L.x.jump(L.from); L.y.jump(0); L.o.jump(0); });
        paint(false); lp.kick();
      };
      svg.style.cursor = "pointer";
      svg.addEventListener("click", play);
      play();
      reveal();
    }).catch(reveal);
  }

  // =====================================================================
  // Header brand. On the overview the hero carries the logo, so the header's
  // mark and name stay out of sight while the hero's logo is on screen. They
  // spring in once it scrolls under the header, and out again (with the
  // hero's logo settling back into place) when it returns. The first time a
  // reader leaves the overview with the header empty, the header mark plays
  // the hero's unwinding animation and the name springs out of it; later
  // arrivals spring in. The head script in website/hooks/site_visuals.py sets
  // data-uw-brand before the first paint, so the header never flashes.
  // =====================================================================
  const BRAND_STATE = "uw-brand";        // sessionStorage: "away" while the header is empty on the overview
  const BRAND_PLAYED = "uw-brand-intro"; // sessionStorage: "done" once the header intro has played
  const store = {
    get(k) { try { return sessionStorage.getItem(k); } catch (e) { return null; } },
    set(k, v) { try { if (v == null) sessionStorage.removeItem(k); else sessionStorage.setItem(k, v); } catch (e) { /* storage unavailable */ } },
  };
  const headerLogo = () => document.querySelector(".md-header__button.md-logo");
  const headerName = () => document.querySelector(".md-header__title .md-header__topic:first-child");
  let headerShow = null;   // { p: spatial spring, o: opacity spring, lp }
  let brandWatch = null;   // IntersectionObserver on the hero's logo
  let introRun = 0;        // bumps to cancel an intro that is still running

  // Spring the header mark and name in (show=true) or out. The springs keep
  // their momentum when the hero crosses back mid-flight.
  function springHeader(show) {
    const { Spring, loop } = M();
    const root = document.documentElement;
    if (!headerShow) {
      const start = root.hasAttribute("data-uw-brand") ? 0 : 1;
      headerShow = { p: new Spring(start, { token: "fastSpatial", stiffness: 520 }), o: new Spring(start, { token: "defaultEffects" }) };
      headerShow.lp = loop((dt) => {
        const { p, o } = headerShow;
        let busy = p.step(dt);
        busy = o.step(dt) || busy;
        const logo = headerLogo(), name = headerName();
        if (busy) {
          const s = p.value, op = Math.max(0, Math.min(1, o.value)).toFixed(3);
          if (logo) { logo.style.transition = "none"; logo.style.opacity = op; logo.style.transform = `scale(${(0.55 + 0.45 * s).toFixed(4)}) rotate(${(-40 * (1 - s)).toFixed(2)}deg)`; }
          if (name) { name.style.opacity = op; name.style.transform = `translateX(${(-14 * (1 - s)).toFixed(2)}px)`; }
        } else {
          [logo, name].forEach((n) => { if (n) { n.style.opacity = ""; n.style.transform = ""; n.style.transition = ""; } });
          if (p.target < 0.5) root.setAttribute("data-uw-brand", "away");
        }
        return busy;
      });
    }
    const { p, o } = headerShow;
    if (show) root.removeAttribute("data-uw-brand");
    p.set(show ? 1 : 0); o.set(show ? 1 : 0);
    headerShow.lp.kick();
  }

  // The hero's logo settles back into place on a spring when it returns.
  function settleHeroBrand(brand) {
    if (M().reduced() || !brand.animate) return;
    brand.style.transformOrigin = "0 50%";
    brand.animate([{ transform: "scale(.9)", opacity: 0.4 }, { transform: "none", opacity: 1 }],
      { duration: 550, easing: M().springEasing("fastSpatial", 0.55) });
  }

  // The header mark unwinds as in the hero, and the name springs out of it.
  function introHeader() {
    const { Spring, loop, reduced } = M();
    const root = document.documentElement;
    const logo = headerLogo(), name = headerName();
    let img = logo && logo.querySelector("img");
    const label = name && name.querySelector(".md-ellipsis");
    const plain = () => { root.removeAttribute("data-uw-brand"); headerShow = null; };
    if (!img || !label || reduced() || !window.fetch) return plain();
    const run = ++introRun;
    fetch(img.getAttribute("src")).then((r) => (r.ok ? r.text() : Promise.reject(r.status))).then((txt) => {
      if (run !== introRun || !img.isConnected) return plain();
      const src = new DOMParser().parseFromString(txt, "image/svg+xml").documentElement;
      if (!src || src.nodeName !== "svg") return plain();
      const svg = document.importNode(src, true);
      svg.removeAttribute("width"); svg.removeAttribute("height");
      svg.setAttribute("class", "uw-header-mark");
      svg.setAttribute("aria-hidden", "true");
      svg.querySelectorAll("title, desc").forEach((n) => n.remove());
      const clip = svg.querySelector("clipPath");
      if (clip) { clip.id = "uw-header-cut"; svg.querySelectorAll("[clip-path]").forEach((n) => n.setAttribute("clip-path", "url(#uw-header-cut)")); }
      const strokes = [...svg.querySelectorAll("path[stroke]")];
      if (strokes.length < 2) return plain();
      strokes[0].setAttribute("stroke", "var(--uw-brand-a)");
      strokes[1].setAttribute("stroke", "var(--uw-brand-b)");
      // The plain mark has its ring centres at the origin: turn it in a new group.
      const band = strokes[0].parentNode;
      const markG = el("g", {});
      band.parentNode.insertBefore(markG, band);
      markG.appendChild(band);
      img.after(svg);
      img.style.display = "none";
      // The name, one letter at a time, each on its own springs.
      const text = label.textContent.trim();
      label.textContent = "";
      const spans = [...text].map((ch) => { const s = document.createElement("span"); s.className = "uw-header-letter"; s.textContent = ch; label.appendChild(s); return s; });
      root.removeAttribute("data-uw-brand");
      headerShow = null;
      const mr = svg.getBoundingClientRect(), mx = mr.left + mr.width * (70 / 196);
      const letters = spans.map((s) => {
        const r = s.getBoundingClientRect();
        const from = -(r.left - mx) * 0.75;
        return { s, from, x: new Spring(from, { damping: 0.62, stiffness: 150 }), y: new Spring(0, { damping: 0.45, stiffness: 240 }), o: new Spring(0, { token: "defaultEffects", stiffness: 300 }) };
      });
      const mark = markUnwinder(strokes, markG, clip);
      mark.reset();
      let t = 0;
      // Always leaves the plain mark and name, whatever stopped the intro.
      const finish = () => {
        svg.remove(); img.style.display = "";
        const cur = headerLogo(), curImg = cur && cur.querySelector("img");
        if (curImg) curImg.style.display = "";
        label.textContent = text;
      };
      // An in-place page load swaps the header logo but keeps the site
      // name, so the mark moves into the new logo and the intro carries on.
      // Without this the letters stopped where they were, bunched up.
      const follow = () => {
        if (svg.isConnected) return true;
        const cur = headerLogo(), curImg = cur && cur.querySelector("img");
        if (!curImg || !label.isConnected) return false;
        img = curImg;
        img.after(svg);
        img.style.display = "none";
        return true;
      };
      const paint = (settled) => {
        mark.paint(settled);
        letters.forEach((L) => {
          // Offsets rather than transforms: the letters stay inline, so they keep their kerning.
          L.s.style.left = settled ? "" : `${L.x.value.toFixed(2)}px`;
          L.s.style.top = settled ? "" : `${L.y.value.toFixed(2)}px`;
          L.s.style.opacity = settled ? "" : Math.max(0, Math.min(1, L.o.value)).toFixed(3);
        });
      };
      paint(false);
      loop((dt) => {
        try {
          // A newer intro owns the header now: only take this mark away.
          if (run !== introRun) { svg.remove(); return false; }
          if (!follow()) { finish(); return false; }
          t += dt;
          let busy = mark.step(dt, t);
          letters.forEach((L, i) => {
            if (t < UNWIND_HOLD + 0.3 + i * 0.07) { busy = true; return; }
            // In header units: the hero's upward flick, scaled to the smaller type.
            if (!L.go) { L.go = true; L.x.set(0); L.y.velocity = -40; L.o.set(1); }
            busy = L.x.step(dt) || busy; busy = L.y.step(dt) || busy; busy = L.o.step(dt) || busy;
          });
          paint(!busy);
          if (!busy) finish();
          return busy;
        } catch (err) {
          console.error("[unwrap header]", err);
          finish();
          return false;
        }
      }).kick();
    }).catch(plain);
  }

  function headerBrand() {
    if (!M()) return;
    const root = document.documentElement;
    if (brandWatch) { brandWatch.disconnect(); brandWatch = null; }
    const heroBrand = document.querySelector(".uw-hero .unwrap-brand");
    if (heroBrand && window.IntersectionObserver) {
      // The overview: the header is empty while the hero's logo shows.
      let seen = null;
      const header = document.querySelector(".md-header");
      const top = header ? Math.round(header.getBoundingClientRect().height) : 0;
      brandWatch = new IntersectionObserver(([e]) => {
        const visible = e.isIntersecting && e.intersectionRatio >= 0.4;
        if (visible === seen) return;
        if (visible && seen === false) settleHeroBrand(heroBrand);
        seen = visible;
        store.set(BRAND_STATE, visible ? "away" : null);
        // Retarget on every change: while the header is still springing out it
        // has no data-uw-brand yet, so a test on the attribute would miss a
        // reversal mid-flight and leave the header empty.
        springHeader(!visible);
      }, { rootMargin: `-${top}px 0px 0px 0px`, threshold: [0, 0.4, 1] });
      brandWatch.observe(heroBrand);
      return;
    }
    // Any other page: bring the header mark and name back if they are away.
    store.set(BRAND_STATE, null);
    if (!root.hasAttribute("data-uw-brand")) return;
    if (store.get(BRAND_PLAYED) !== "done" && !M().reduced()) {
      store.set(BRAND_PLAYED, "done");
      introHeader();
    } else springHeader(true);
  }

  // =====================================================================
  // Hero: one figure that morphs between the kinds of model the package
  // fits. Every curve is a spring-driven mixture density, so a curve that
  // is not part of the next model merges back into the main one. Each main
  // curve is drawn with a soft fill and two inner contours of the same
  // density at one and two thirds of its height. The headings are a rug of
  // fine rays on an outer rim, which flow to their new places. It advances
  // on its own, and holds still with reduced motion.
  // =====================================================================
  function hero(mount) {
    const { Spring, loop, reduced } = M();
    // Motion follows Material 3 Expressive. What moves or changes shape
    // rides a spatial spring, which overshoots and settles, so a curve
    // snaps to its place like a rubber band: fast for the small parts
    // (curves, arrows, headings, the sampler), default for parts that travel
    // (the tree), slow for the whole view (the stack). Colour rides an
    // effects spring, which never overshoots. Nothing fades in or out: a
    // curve that the next model does not use merges into one that it does,
    // and a curve that it needs splits out of one.
    const N = 96, R0 = 1, SCALE = 0.62, RIM = 1.98;
    const ECHO = [1 / 3, 2 / 3];
    const us = Array.from({ length: N }, (_, i) => (i + 0.5) / N);
    const d2r = rad;
    // A curve: s * {(1 - u) * [w * vM(m1, k1) + (1 - w) * vM(m2, k2)] + u / (2 pi)}, shown at opacity o.
    // s < 1 draws one weighted component of a mixture.
    const C = (m1, k1, o = 1, w = 1, m2 = m1, k2 = k1, u = 0) => ({ m1: d2r(m1), k1, w, m2: d2r(m2), k2, u, o, s: 1 });
    const part = (c, s) => ({ ...c, s });
    const IND = [[-34, 5], [-12, 9], [6, 3.5], [24, 7], [47, 4.5]];
    // Hues by name. Reference and treatment keep their figure roles (grey and
    // amber); groups and individuals take the extra hero hues.
    const HUE = {
      blue: "var(--uw-fig-blue)", ref: "var(--uw-fig-ref)", primary: "var(--uw-primary)", amber: "var(--uw-fig-amber)", obs: "var(--uw-fig-obs)",
      teal: "var(--uw-hero-teal)", coral: "var(--uw-hero-coral)", violet: "var(--uw-hero-violet)",
      sky: "var(--uw-hero-sky)", rose: "var(--uw-hero-rose)",
    };
    const IND_HUES = ["sky", "violet", "teal", "rose", "coral"];
    // Continuous predictors, drawn as a stack of rings along the predictor:
    // direction and concentration both change, only concentration changes,
    // only direction changes, or concentration rises and falls again (a
    // curved effect) while the direction holds.
    const K = IND.length + 1, DEPTH = 2.4, CAM = 9;
    const ALONG = {
      both: (t) => C(-55 + 120 * t, Math.exp(Math.log(1.6) + t * Math.log(9 / 1.6))),
      kappa: (t) => C(15, Math.exp(Math.log(0.7) + t * Math.log(16 / 0.7))),
      mean: (t) => C(-80 + 150 * t, 6),
      peak: (t) => C(-25 + 30 * t, Math.exp(Math.log(1.4) + Math.sin(Math.PI * t) * Math.log(9 / 1.4))),
    };
    // Each stack opens on its own camera move, and runs its own colour ramp
    // along the predictor (far end, middle, near end).
    const VIEWS = {
      // This stack also samples: posterior draws of the regression line appear one by one.
      both: { yaw: 58, tilt: -13, depth: 1, sample: true, ramp: ["blue", "primary", "amber"] },
      kappa: { yaw: -64, tilt: 18, depth: 1, ramp: ["violet", "rose", "amber"] },
      mean: { yaw: 34, tilt: -40, depth: 1, ramp: ["teal", "sky", "blue"] },
      peak: { yaw: -50, tilt: -16, depth: 1, ramp: ["coral", "rose", "violet"] },
    };
    // A stack model: its nearest ring is the main curve and the rest take the individual slots.
    const stackModel = (key) => {
      const f = ALONG[key], st = Array.from({ length: K }, (_, k) => f(k / (K - 1)));
      return { main: st[K - 1], ind: st.slice(0, K - 1).map((c, k) => ({ ...c, o: 0.5 + 0.08 * k })), stack: key, hold: key === "both" ? 4200 : 3600 };
    };
    // Slots: 0 main, 1 reference, 2 treatment, 3-7 individuals or groups.
    // col names a hue; groups are drawn bold with their own hue, individuals thin.
    // rug: the groups the headings come from, with their share and hue.
    // arrows: each bold curve's mean resultant vector, from the centre toward
    // its mean direction with length R = I1(kappa) / I0(kappa), so a tighter
    // curve has a longer arrow. Arrows that point the same way are turned a
    // few degrees apart, so a short one is not hidden under a long one.
    // Every curve is a draw from its posterior: its direction and
    // concentration keep sampling, so the curve and its arrow are never still.
    // draws: in a few models a curve also leaves its draws behind, one point
    // per draw at the arrow's tip (angle mu, radius R(kappa)) and the density
    // of every few draws on the ring, and samples faster and wider:
    // [mu, kappa, sd of mu in degrees, sd of log kappa, hue, slot].
    const MODELS = [
      { main: C(20, 4), arrows: true, draws: [[20, 4, 9, 0.22, "blue", 0]], hold: 3800 },
      // A continuous predictor: the curves slide to their places along the
      // predictor, then the ring opens into a stack of rings, turns, and closes.
      stackModel("both"),
      { main: C(10, 2.2, 0), ref: C(-35, 4), trt: C(55, 4), arrows: true },
      stackModel("kappa"),
      { main: C(-20, 3, 0), ref: C(-20, 1.2), trt: C(-20, 10), arrows: true, draws: [[-20, 1.2, 16, 0.3, "ref", 1], [-20, 10, 6, 0.25, "amber", 2]], hold: 3800 },
      { main: C(0, 3, 0), groups: [[C(-70, 6), "blue"], [C(-10, 3), "teal"], [C(45, 9), "coral"], [C(110, 4.5), "violet"]], arrows: true },
      // Direction and concentration both differ between the conditions.
      { main: C(-40, 3, 0), ref: C(-75, 1.6), trt: C(-10, 9), arrows: true, draws: [[-75, 1.6, 14, 0.3, "ref", 1], [-10, 9, 6, 0.22, "amber", 2]], hold: 3800 },
      stackModel("peak"),
      // Individual differences as a hierarchy: the population curve splits
      // into copies that spread out beneath it, joined to it by lines, and each
      // takes its own direction and concentration. They fold back in as the
      // next model morphs in.
      { main: C(8, 2.6), ind: IND.map(([m, k]) => C(m, k, 0.75)), indHues: IND_HUES, hier: true, arrows: true, hold: 4200 },
      // Two directions: a mixture, drawn as its weighted components, each on
      // the ring in its own hue, and the mixture (their sum, `mix` names their
      // slots) as an outline of its own over them.
      { main: C(35, 3, 0), mix: [3, 4], groups: [[part(C(-55, 7), 0.58), "violet"], [part(C(125, 7), 0.42), "teal"]], rug: [[C(-55, 7), 0.58, "violet"], [C(125, 7), 0.42, "teal"]] },
      stackModel("mean"),
      { main: C(40, 1.5, 0), groups: [[C(-25, 14), "sky"], [C(40, 5), "rose"], [C(-140, 2), "amber"]], arrows: true },
      // Directed and undirected headings: a tight von Mises component and a
      // larger uniform one, under the mixture's own outline.
      { main: C(30, 3, 0), mix: [3, 4], groups: [[part(C(30, 20), 0.3), "sky"], [part(C(0, 1e-6), 0.7), "ref"]], rug: [[C(30, 20), 0.3, "sky"], [C(0, 1e-6), 0.7, "ref"]] },
    ];
    // Where each slot sits in the hierarchy's tree, as [x, y, scale]: the
    // population above, the individuals in a row below.
    const TREE = { 0: [0, -96, 0.46] };
    IND.forEach((_, k) => { TREE[3 + k] = [(k - (IND.length - 1) / 2) * 86, 112, 0.29]; });
    // Depth of each slot in the stack, from -0.5 (far) to 0.5 (near).
    const zOf = (j) => (j === 0 ? 0.5 : j >= 3 ? (j - 3) / (K - 1) - 0.5 : 0);
    // A slot's curve, then its depth z in the stack and its place (px, py) and scale ps in the tree.
    const KEYS = ["m1", "k1", "w", "m2", "k2", "u", "o", "b", "s", "a", "z", "px", "py", "ps"];
    // Each slot as { c: curve with bold b and arrow a, col: hue name, par }.
    // A slot the model does not use lies inside one that it does (its
    // parent, `par`): the same curve, depth and place, drawn thin in the same
    // hue, so it cannot be seen. It gets there by morphing into its parent,
    // and comes back by splitting out of it.
    const slotsOf = (M_) => {
      const ar = M_.arrows ? 1 : 0;
      const use = new Array(3 + IND.length).fill(null);
      if (M_.main.o > 0) use[0] = { c: { ...M_.main, b: 1, a: ar }, col: M_.col || "blue" };
      if (M_.ref) use[1] = { c: { ...M_.ref, b: 1, a: ar }, col: "ref" };
      if (M_.trt) use[2] = { c: { ...M_.trt, b: 1, a: ar }, col: "amber" };
      (M_.groups || []).forEach(([c, col], k) => { use[3 + k] = { c: { ...c, b: 1, a: ar }, col }; });
      (M_.ind || []).forEach((c, k) => { use[3 + k] = { c: { ...c, b: M_.hier ? 1 : 0, a: M_.hier ? ar : 0 }, col: M_.indHues ? M_.indHues[k] : M_.col || "blue" }; });
      const shown = use.map((x, j) => (x ? j : -1)).filter((j) => j >= 0);
      let n = 0;
      return use.map((x, j) => {
        const par = x ? j : shown[n++ % shown.length], src = use[par];
        const t = M_.hier && TREE[par] ? TREE[par] : [0, 0, 1];
        return { c: { ...src.c, ...(x ? {} : { b: 0, a: 0 }), z: zOf(par), px: t[0], py: t[1], ps: t[2] }, col: src.col, par };
      });
    };
    const dens = (c, a) => c.s * ((1 - c.u) * (c.w * vmDensity(a, c.m1, c.k1) + (1 - c.w) * vmDensity(a, c.m2, c.k2)) + c.u / TAU);
    // Headings follow the model's data, as [curve, share, hue]: both
    // conditions, each group or individual, each component, or the single curve.
    const dataOf = (M_) => {
      if (M_.rug) return M_.rug;
      if (M_.ref) return [[M_.ref, 0.5, "ref"], [M_.trt, 0.5, "amber"]];
      if (M_.groups) return M_.groups.map(([c, col]) => [c, 1 / M_.groups.length, col]);
      if (M_.ind) return M_.ind.map((c, k) => [c, 1 / M_.ind.length, M_.indHues ? M_.indHues[k] : M_.col || "blue"]);
      return [[M_.main, 1, M_.col || "blue"]];
    };
    // Each heading's group: a fixed scatter of the headings over the shares,
    // so a heading keeps a steady place in the order from model to model.
    const RANK = us.map((_, i) => (((i * 61) % N) + 0.5) / N);
    function rugOf(parts) {
      const cum = []; let acc = 0;
      parts.forEach(([, share]) => { acc += share; cum.push(acc); });
      const who = RANK.map((r) => { const g = cum.findIndex((x) => r * acc <= x); return g < 0 ? parts.length - 1 : g; });
      const angles = new Array(N), hues = new Array(N);
      parts.forEach(([c, , col], g) => {
        const idx = who.map((w, i) => (w === g ? i : -1)).filter((i) => i >= 0);
        const q = quantiles([c], idx.map((_, k) => (k + 0.5) / idx.length));
        idx.forEach((i, k) => { angles[i] = q[k]; hues[i] = col; });
      });
      return { angles, hues, who };
    }
    function quantiles(curves, ps = us) {
      const n = 720, cdf = new Float64Array(n + 1);
      // cut the circle opposite the densest point so sorted headings stay together
      let peak = 0, best = -1;
      for (let i = 0; i < n; i++) { const a = (TAU * i) / n, v = curves.reduce((s_, c) => s_ + dens(c, a), 0); if (v > best) { best = v; peak = a; } }
      const start = peak - Math.PI;
      for (let i = 1; i <= n; i++) cdf[i] = cdf[i - 1] + curves.reduce((s_, c) => s_ + dens(c, start + (TAU * (i - 0.5)) / n), 0);
      return ps.map((u) => {
        const t = u * cdf[n];
        let lo = 0, hi = n;
        while (hi - lo > 1) { const m = (lo + hi) >> 1; if (cdf[m] < t) lo = m; else hi = m; }
        return start + (TAU * (lo + (t - cdf[lo]) / Math.max(1e-12, cdf[hi] - cdf[lo]))) / n;
      });
    }

    // The stack's headings: each one is observed at its own value of the
    // predictor, with a direction drawn from the density there.
    const RUG_T = us.map((_, i) => (((i * 37) % N) + 0.5) / N);
    const stackRugs = {};
    const rugOfStack = (key) => stackRugs[key] || (stackRugs[key] = RUG_T.map((t, i) => quantiles([ALONG[key](t)])[(i * 53) % N]));
    let along = ALONG.both; // the predictor of the stack on show

    const root = h("div", { class: "uw-hero" });
    const left = h("div", { class: "uw-hero__text" });
    // The page's own wordmark (light and dark variants) moves into the hero.
    const brand = document.querySelector(".md-typeset .unwrap-brand");
    if (brand) { left.appendChild(brand); animateBrand(brand); }
    // Two fixed lines, so the break never falls inside "circular regression".
    const lede = h("p", { class: "uw-hero__lede" });
    lede.append(h("span", {}, "Bayesian circular regression"), " ", h("span", {}, "in Python and R"));
    left.appendChild(lede);
    const cta = h("div", { class: "uw-hero__cta" });
    cta.innerHTML = `<a class="md-button md-button--primary" href="#get-started">Get started</a><a class="md-button" href="choose-a-model/">Choose a model</a>`;
    left.appendChild(cta);

    const right = h("div", { class: "uw-hero__figure" });
    const svg = el("svg", { class: "uw-hero__svg", viewBox: "-222 -222 444 444", role: "img", "aria-label": "Ring plots of the models unwrap fits, each in its own colours: one direction with its mean resultant arrow and an MCMC chain sampling the posterior, each draw a point at angle mu and a distance set by kappa; continuous predictors drawn as stacks of rings that open in depth and close again, where direction and concentration change, only concentration changes, only direction changes, or concentration rises and falls again; a shift in direction; a change in concentration, where the tighter group has the longer arrow and its draws sit further out; several groups; a change in both direction and concentration, each condition with its own draws; individual differences, where the population ring spreads into a tree of individual rings joined to it by lines, each with its own direction, concentration and arrow, then folds back; two directions drawn as a mixture of two components; and directed with undirected headings, a tight von Mises component over a larger uniform component. Fine rays on the outer rim mark the headings, coloured by the group they come from." });
    const g = el("g", {}, svg);
    const SLOTS = slotsOf(MODELS[0]).length;
    // Fills and inner contours for the bold curves, under every line.
    const bands = Array.from({ length: SLOTS }, () => el("path", { "fill-opacity": 0, "fill-rule": "evenodd", stroke: "none" }, g));
    // The hierarchy's links, from the population ring to each individual's.
    const links = IND.map(() => el("line", { stroke: "var(--uw-fig-axis)", "stroke-width": 0.8, "stroke-linecap": "round", "stroke-opacity": 0.6, display: "none" }, g));
    const echoes = bands.map(() => ECHO.map(() => el("path", { fill: "none", "stroke-width": 0.9, "stroke-linejoin": "round", "vector-effect": "non-scaling-stroke" }, g)));
    const RING = "color-mix(in srgb, var(--uw-fig-axis) 55%, var(--md-default-bg-color))"; // opaque, so rings that lie on one another look like one ring
    const baseRing = el("path", { fill: "none", stroke: RING, "stroke-width": 0.8, "vector-effect": "non-scaling-stroke" }, g);
    // Each individual's own base ring, shown as the hierarchy spreads out.
    const indRings = IND.map(() => el("path", { fill: "none", stroke: RING, "stroke-width": 0.8, "vector-effect": "non-scaling-stroke" }, g));
    // The stack's base rings and predictor axis. Closed, the rings lie on the
    // base ring and the axis has no length.
    const g3 = el("g", { display: "none" }, g);
    const axis3 = el("path", { fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 0.8, "stroke-opacity": 0.6 }, g3);
    // Between the rings, the surface the density sweeps out along the
    // predictor: fine contours, lines along the predictor, and the mean direction.
    // Colour runs along the predictor, from blue at the far end through teal
    // to amber at the near end.
    let RAMP = ["blue", "primary", "amber"].map((k) => HUE[k]);
    // A share for color-mix(), which is invalid outside 0% to 100%: an
    // invalid colour draws nothing, so a curve whose spring overshoots the
    // end of the ramp would blink out.
    const pct = (f) => (100 * Math.min(1, Math.max(0, f))).toFixed(1) + "%";
    const ramp = (t) => (t < 0.5
      ? `color-mix(in oklab, ${RAMP[1]} ${pct(2 * t)}, ${RAMP[0]})`
      : `color-mix(in oklab, ${RAMP[2]} ${pct(2 * t - 1)}, ${RAMP[1]})`);
    // A curve's colour when it has taken the fraction `f` of its predictor colour.
    const tint = (base, t, f) => (f < 0.004 ? base : `color-mix(in oklab, ${ramp(t)} ${pct(f)}, ${base})`);
    const gradId = "uw-hero-ramp-" + Math.random().toString(36).slice(2, 8);
    const grad = el("linearGradient", { id: gradId, gradientUnits: "userSpaceOnUse" }, el("defs", {}, svg));
    const stops = RAMP.map((c, i) => el("stop", { offset: i / 2, style: `stop-color: ${c}` }, grad));
    const setRamp = (names) => {
      RAMP = names.map((k) => HUE[k]);
      stops.forEach((n, i) => n.setAttribute("style", `stop-color: ${RAMP[i]}`));
      contours3.forEach((node, i) => { if (node) node.style.stroke = ramp(i / T); });
    };
    const FINE = 4, T = (K - 1) * FINE;
    const mesh3 = el("path", { fill: "none", stroke: `url(#${gradId})`, "stroke-width": 0.5, "stroke-opacity": 0.3, "stroke-linejoin": "round" }, g3);
    const contours3 = Array.from({ length: T + 1 }, (_, i) => (i % FINE ? el("path", { fill: "none", "stroke-width": 0.5, "stroke-opacity": 0.3, "stroke-linejoin": "round", style: `stroke: ${ramp(i / T)}` }, g3) : null));
    // Posterior draws of the stack's regression line (the ridge), left
    // behind by the ridge as it samples.
    const NSAMP = 14;
    const samples3 = el("path", { fill: "none", stroke: `url(#${gradId})`, "stroke-width": 0.7, "stroke-opacity": 0.22, "stroke-linejoin": "round" }, g3);
    const ridge3 = el("path", { fill: "none", stroke: `url(#${gradId})`, "stroke-width": 1.8, "stroke-opacity": 0.9, "stroke-linejoin": "round" }, g3);
    const rings3 = Array.from({ length: K }, () => el("path", { fill: "none", stroke: RING, "stroke-width": 0.7 }, g3));
    const paths = bands.map(() => el("path", { fill: "none", "stroke-linejoin": "round", "vector-effect": "non-scaling-stroke" }, g));
    g.appendChild(paths[0]); // main curve on top
    // A mixture's own outline, the sum of its components, over them all.
    const mixPath = el("path", { fill: "none", stroke: "var(--uw-fig-obs)", "stroke-width": 2, "stroke-linejoin": "round", "stroke-opacity": 0 }, g);
    // Mean resultant arrows, one per slot.
    const arrows = bands.map(() => {
      const ag = el("g", { "stroke-linecap": "round", "stroke-linejoin": "round", opacity: 0 }, g);
      return { g: ag, line: el("line", { x1: 0, y1: 0, "stroke-width": 2.2, "vector-effect": "non-scaling-stroke" }, ag), head: el("path", { stroke: "none" }, ag) };
    });
    // What a sampled curve leaves behind it: its draws as dots at the arrow's
    // tip, a trail through the last few, and the density of every KEEPth draw.
    const TRAIL = 6, CHAINS = 2, KEEP = 3;
    const chains = Array.from({ length: CHAINS }, () => {
      const cg = el("g", { opacity: 0 }, g);
      g.insertBefore(cg, arrows[0].g); // under the arrows
      return {
        g: cg, marks: [], hue: "blue", slot: 0, on: false,
        trace: el("path", { fill: "none", "stroke-width": 0.8, "stroke-linejoin": "round", "stroke-linecap": "round", "stroke-opacity": 0.45 }, cg),
        dots: el("path", { stroke: "none", "fill-opacity": 0.5 }, cg),
        pdfs: el("path", { fill: "none", "stroke-width": 0.6, "stroke-opacity": 0.16, "stroke-linejoin": "round" }, cg),
        // The last model's draws, folding back into their curve.
        goneDots: el("path", { stroke: "none", "fill-opacity": 0.5 }, cg),
        gonePdfs: el("path", { fill: "none", "stroke-width": 0.6, "stroke-opacity": 0.16, "stroke-linejoin": "round" }, cg),
        gone: null,
      };
    });
    // A seeded generator, so the draws are the same on every visit.
    const rng = (seed) => () => { seed = (seed + 0x6d2b79f5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const normal = (r) => Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(TAU * r());
    // How far each chain's marks are out of its curve: 0 folded into the
    // curve and the arrow's tip, 1 out where they were sampled.
    const chainS = chains.map(() => new Spring(0, { token: "defaultSpatial" }));
    // The stack's regression line, as its four offsets from the fitted one:
    // intercept and slope of the direction (degrees) and of log concentration.
    const sampS = [0, 1, 2, 3].map(() => new Spring(0, { token: "fastSpatial" }));
    const LINE_SD = [6, 10, 0.12, 0.2];
    let kept = []; // the draws the ridge has left behind, as { v, age }
    let stackV = null, driftT = 0; // the open stack's view, which keeps turning slowly, and for how long it has
    const hub = el("circle", { r: 2.6, fill: "var(--uw-fig-axis)", opacity: 0 }, g);
    const raysG = el("g", { stroke: "var(--uw-fig-obs)", "stroke-linecap": "round" }, g);
    // Ray lengths and weights vary in a fixed pattern, so the rug reads as texture.
    const rays = us.map((_, i) => {
      const t = ((i * 37) % N) / N;
      return { len: 0.07 + 0.11 * t, node: el("line", { "stroke-width": (1 + 0.9 * (1 - t)).toFixed(2), "stroke-opacity": (0.45 + 0.45 * t).toFixed(2) }, raysG) };
    });
    right.appendChild(svg);
    // Previous and next buttons, shown while the pointer is over the figure
    // (or for a while after a touch). The figure itself can be dragged: an
    // open stack turns in depth, a flat plot turns about its centre.
    const chev = (d) => `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="${d}" fill="none" stroke="currentColor" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round"/></svg>`;
    const prevBtn = h("button", { type: "button", class: "uw-hero__nav uw-hero__nav--prev", "aria-label": "Previous model" }, chev("M14.5 5.5 8 12l6.5 6.5"));
    const nextBtn = h("button", { type: "button", class: "uw-hero__nav uw-hero__nav--next", "aria-label": "Next model" }, chev("M9.5 5.5 16 12l-6.5 6.5"));
    right.append(prevBtn, nextBtn);
    root.append(left, right);
    mount.replaceWith(root);

    // Springs. Shape and position are spatial, and opacity, weight and colour are effects.
    const first = slotsOf(MODELS[0]);
    const TOKEN = { m1: "fastSpatial", m2: "fastSpatial", k1: "fastSpatial", k2: "fastSpatial", w: "fastSpatial", u: "fastSpatial", s: "fastSpatial", a: "defaultSpatial", z: "defaultSpatial", px: "defaultSpatial", py: "defaultSpatial", ps: "defaultSpatial", o: "slowEffects", b: "slowEffects" };
    const S = first.map(({ c }) => {
      const o = {};
      KEYS.forEach((k) => { o[k] = new Spring(k === "k1" || k === "k2" ? Math.log(c[k]) : c[k], { token: TOKEN[k], angular: k === "m1" || k === "m2" }); });
      return o;
    });
    // The headings are light, and each a little different, so they whip to their places.
    const dotS = us.map((_, i) => new Spring(0, { angular: true, damping: 0.5 + 0.2 * ((i * 37) % N) / N, stiffness: 420 + 380 * ((i * 53) % N) / N }));
    // Which slot's place in the tree each heading follows.
    const rayPar = us.map(() => 0);
    // The view of the stack: how far it is opened along the predictor, and
    // the two angles it is seen from.
    const depthS = new Spring(0, { token: "slowSpatial", damping: 0.7 });
    const yawS = new Spring(0, { token: "slowSpatial", damping: 0.7 });
    const tiltS = new Spring(0, { token: "slowSpatial", damping: 0.7 });
    // How far the curves and headings have taken the colours of the predictor.
    const hueS = new Spring(0, { token: "slowEffects" });
    const VIEW = [depthS, yawS, tiltS, hueS];
    // What the reader has done with a drag: turned a flat plot about its
    // centre (turnS), or an open stack in depth (userYaw, userTilt). The
    // next model springs back from it.
    const turnS = new Spring(0, { token: "defaultSpatial", angular: true });
    let userYaw = 0, userTilt = 0;
    // Hues of the curves and headings: each fades from its last hue to its
    // new one as a model comes in.
    const slotHue = first.map(({ col }) => ({ from: col || "blue", to: col || "blue" }));
    const rayHue = us.map(() => ({ from: "blue", to: "blue" }));
    const slotMix = new Spring(1, { token: "slowEffects" });
    const rayMix = new Spring(1, { token: "slowEffects" });
    const COLOURS = [slotMix, rayMix];
    const mixHue = (hh, f) => (f > 0.996 || hh.from === hh.to ? HUE[hh.to] : `color-mix(in oklab, ${HUE[hh.to]} ${pct(f)}, ${HUE[hh.from]})`);
    const retarget = (list, targets, mix, jump) => {
      list.forEach((hh, j) => { hh.from = hh.to; if (targets[j]) hh.to = targets[j]; });
      if (jump) { list.forEach((hh) => { hh.from = hh.to; }); mix.jump(1); } else { mix.jump(0); mix.set(1); }
    };
    // The sampler. Each curve the model uses draws its direction and
    // concentration again every `every` seconds, as an AR(1) chain round its
    // own curve (`base`), and the springs carry the curve from draw to draw.
    // A curve that lies inside another (its parent, `par`) takes its draws.
    // In a stack the curves do not sample one by one: the regression line does.
    const SD = [5, 0.12], PHI = 0.8, PQ = Math.sqrt(1 - PHI * PHI);
    const base = first.map(({ c }) => c), par = first.map((x) => x.par), sd = first.map(() => SD);
    const noise = S.map((_, j) => ({ r: rng(31 + 17 * j), a: [0, 0, 0, 0], off: [0, 0, 0, 0], t: 0.04 * j, every: 0.22 }));
    const lineNoise = { r: rng(101), a: [0, 0, 0, 0], v: [0, 0, 0, 0], t: 0, every: 0.2 };
    // A mixture's components, kept while its outline settles back onto the
    // main curve, and how far the outline is out of it (mixS).
    let mixOf = [3, 4];
    const mixS = new Spring(0, { token: "fastSpatial" });
    const aim = (j) => {
      const c = base[j], off = stackV ? [0, 0, 0, 0] : noise[par[j]].off, s_ = S[j];
      s_.m1.set(c.m1 + off[0]); s_.k1.set(Math.log(c.k1) + off[1]); s_.m2.set(c.m2 + off[2]); s_.k2.set(Math.log(c.k2) + off[3]);
    };
    function sample(dt) {
      chains.forEach((ch) => { ch.marks.forEach((mk) => { mk.age += dt; }); if (ch.gone && (ch.gone.t += dt) > 1) ch.gone = null; });
      kept.forEach((kp) => { kp.age += dt; });
      noise.forEach((n, p_) => {
        n.t -= dt;
        if (n.t > 0) return;
        n.t += n.every;
        if (par[p_] !== p_ || stackV) return; // not in use, or the line samples instead
        // The draw the curve is leaving stays behind as a mark.
        chains.forEach((ch) => { if (ch.on && ch.slot === p_) ch.marks.push({ m: base[p_].m1 + n.off[0], lk: Math.log(base[p_].k1) + n.off[1], age: 0 }); });
        n.a = n.a.map((a) => PHI * a + PQ * normal(n.r));
        n.off = [rad(sd[p_][0]) * n.a[0], sd[p_][1] * n.a[1], rad(sd[p_][0]) * n.a[2], sd[p_][1] * n.a[3]];
        par.forEach((q, j) => { if (q === p_) aim(j); });
      });
      const L = lineNoise;
      L.t -= dt;
      if (L.t <= 0) {
        L.t += L.every;
        if (stackV) {
          if (stackV.sample && kept.length < NSAMP && L.v.some((v) => v)) kept.push({ v: L.v, age: 0 });
          L.a = L.a.map((a) => PHI * a + PQ * normal(L.r));
          L.v = L.a.map((a, k) => a * LINE_SD[k]);
        } else L.v = [0, 0, 0, 0];
        sampS.forEach((sp, k) => sp.set(L.v[k]));
      }
    }
    let current = -1, visible = true;

    function show(i, jump) {
      if (!jump && reduced()) return;
      if (i === current) return;
      current = i;
      const M_ = MODELS[i], sl = slotsOf(M_), dr = M_.draws || [];
      depthS.set(0); yawS.set(0); tiltS.set(0); hueS.set(M_.stack ? 1 : 0);
      userYaw = 0; userTilt = 0; turnS.set(0);
      if (M_.mix) mixOf = M_.mix;
      mixS.set(M_.mix ? 1 : 0);
      if (jump) mixS.jump(M_.mix ? 1 : 0);
      stackV = null;
      if (jump) VIEW.forEach((v) => v.jump(0));
      else if (M_.stack) {
        // The stack opens as the curves snap to their places, keeps turning
        // slowly while it is open, and closes as the next model morphs in.
        stackV = VIEWS[M_.stack]; driftT = 0;
        depthS.set(stackV.depth); tiltS.set(rad(stackV.tilt));
        kept = [];
      }
      if (!M_.stack) { lineNoise.v = [0, 0, 0, 0]; sampS.forEach((sp) => sp.set(0)); }
      if (M_.stack) { along = ALONG[M_.stack]; setRamp(VIEWS[M_.stack].ramp); }
      retarget(slotHue, sl.map((x) => x.col), slotMix, jump);
      // Every part sets off at once, so nothing appears late.
      sl.forEach((x, j) => {
        const c = x.c, go = () => {
          base[j] = c; par[j] = x.par;
          KEYS.forEach((k) => {
            const v = k === "k1" || k === "k2" ? Math.log(c[k]) : c[k];
            if (jump) S[j][k].jump(v); else S[j][k].set(v);
          });
          if (!jump) aim(j);
        };
        go(); // all at once, so nothing waits its turn
      });
      // Curves that leave their draws behind sample faster and wider.
      sd.forEach((_, j) => { sd[j] = SD; noise[j].every = 0.22; });
      chains.forEach((ch, j) => {
        const spec = dr[j];
        if (spec) {
          // Draws a curve left in the last model fold back into it, rather than vanish.
          if (ch.marks.length && chainS[j].value > 0.004) ch.gone = { marks: ch.marks, slot: ch.slot, hue: ch.hue, out: chainS[j].value, t: 0 };
          ch.marks = []; ch.hue = spec[4]; ch.slot = spec[5]; ch.on = true; chainS[j].jump(1);
          sd[ch.slot] = [spec[2], spec[3]]; noise[ch.slot].every = 0.1;
        } else { ch.on = false; chainS[j].set(0); if (jump) chainS[j].jump(0); }
      });
      const rug = M_.stack ? { angles: rugOfStack(M_.stack), hues: us.map(() => M_.col || "blue") } : rugOf(dataOf(M_));
      // In the hierarchy each heading goes with its individual.
      if (M_.hier) rug.who.forEach((g_, j) => { rayPar[j] = 3 + g_; });
      rug.angles.forEach((a, j) => { if (jump) dotS[j].jump(a); else dotS[j].set(a); });
      retarget(rayHue, rug.hues, rayMix, jump);
      lp.kick();
    }
    function draw() {
      const depth = depthS.value, open = Math.min(1, Math.max(0, depth)), hue = Math.min(1, Math.max(0, hueS.value));
      const flat = Math.abs(depth) < 1e-3 && Math.abs(yawS.value) < 1e-3 && Math.abs(tiltS.value) < 1e-3;
      const cy = Math.cos(yawS.value), sy = Math.sin(yawS.value), ct = Math.cos(tiltS.value), st = Math.sin(tiltS.value);
      const zoom = 1 - 0.2 * open;
      // Each slot's place in the tree: where it is, and how large.
      const at = (j) => [S[j].px.value, S[j].py.value, S[j].ps.value];
      const moved = ([x, y, sc]) => Math.abs(x) > 0.05 || Math.abs(y) > 0.05 || Math.abs(sc - 1) > 5e-4;
      const tfOf = (q) => (moved(q) ? `translate(${q[0].toFixed(2)} ${q[1].toFixed(2)}) scale(${q[2].toFixed(4)})` : null);
      const setTf = (n, tf) => (tf ? n.setAttribute("transform", tf) : n.removeAttribute("transform"));
      const p0 = at(0);
      const turn = turnS.value;
      setTf(g, Math.abs(turn) > 1e-4 ? `rotate(${(turn * 180 / Math.PI).toFixed(3)})` : null);
      setTf(baseRing, tfOf(p0));
      setTf(g3, tfOf(p0)); // what is left of a closing stack goes with the main curve
      indRings.forEach((ring, k) => {
        // An individual's ring lies on the base ring until it leaves with its
        // curve, and a link stretches from the population's ring to it.
        const pk = at(3 + k), link = links[k];
        const dx = pk[0] - p0[0], dy = pk[1] - p0[1], L = Math.hypot(dx, dy), ux = dx / (L || 1), uy = dy / (L || 1);
        setTf(ring, tfOf(pk));
        const r0 = 100 * p0[2] + 4, r1 = 100 * pk[2] + 4;
        if (L <= r0 + r1) { link.setAttribute("display", "none"); return; }
        link.removeAttribute("display");
        link.setAttribute("stroke-opacity", (0.6 * Math.min(1, (L - r0 - r1) / 60)).toFixed(3)); // grows in from nothing
        link.setAttribute("x1", (p0[0] + ux * r0).toFixed(2)); link.setAttribute("y1", (p0[1] + uy * r0).toFixed(2));
        link.setAttribute("x2", (pk[0] - ux * r1).toFixed(2)); link.setAttribute("y2", (pk[1] - uy * r1).toFixed(2));
      });
      // A point of a ring plot at depth z, turned and seen in perspective.
      // With the view closed this is the flat plot.
      const projN = (x, y, z) => {
        const x1 = x * cy + z * sy, z1 = -x * sy + z * cy;
        const y2 = y * ct - z1 * st, z2 = y * st + z1 * ct;
        const f = (CAM / (CAM - z2)) * zoom * 100;
        return [x1 * f, y2 * f];
      };
      const proj = (x, y, z) => { const q = projN(x, y, z); return q[0].toFixed(2) + " " + q[1].toFixed(2); };
      const ring3 = (fn, scale, z, n = 180) => {
        let d = "";
        for (let i = 0; i <= n; i++) {
          const a = (TAU * i) / n, r = R0 + scale * fn(a);
          d += (i ? "L" : "M") + proj(r * Math.sin(a), -r * Math.cos(a), z);
        }
        return d + "Z";
      };
      const zero = () => 0;
      // The stack's regression line as it is now: the fitted line shifted by
      // the current draw, at the place t along the predictor.
      const lv = sampS.map((sp) => sp.value);
      const shift = (c, t) => {
        const dm = rad(lv[0] + lv[1] * (t - 0.5)), dk = Math.exp(lv[2] + lv[3] * (t - 0.5));
        return { ...c, m1: c.m1 + dm, m2: c.m2 + dm, k1: c.k1 * dk, k2: c.k2 * dk };
      };
      // A slot's curve as drawn.
      const curveOf = (j) => {
        const s_ = S[j];
        return shift({ s: Math.max(0, s_.s.value), m1: s_.m1.value, k1: Math.exp(s_.k1.value), w: Math.min(1, Math.max(0, s_.w.value)), m2: s_.m2.value, k2: Math.exp(s_.k2.value), u: Math.min(1, Math.max(0, s_.u.value)) }, s_.z.value + 0.5);
      };
      let arrowOn = 0;
      // Arrows that point the same way are turned a few degrees apart, so a
      // short one is not hidden under a long one. The turn fades in and out
      // with how close the directions are.
      const aOn = S.map((s_) => Math.min(1, Math.max(0, s_.a.value)));
      const aOff = S.map((s_, j) => {
        let off = 0;
        S.forEach((t_, k) => {
          if (k === j || aOn[j] < 0.002 || aOn[k] < 0.002) return;
          const d = Math.abs(Math.atan2(Math.sin(s_.m1.value - t_.m1.value), Math.cos(s_.m1.value - t_.m1.value)));
          const near = Math.max(0, 1 - d / rad(24));
          // Only arrows that share a ring: in the tree each has its own.
          const apart = Math.hypot(s_.px.value - t_.px.value, s_.py.value - t_.py.value), same = Math.max(0, 1 - apart / 20);
          off += (j < k ? -1 : 1) * rad(6) * near * near * (3 - 2 * near) * Math.min(aOn[j], aOn[k]) * same;
        });
        return off;
      });
      S.forEach((s_, j) => {
        const b = Math.min(1, Math.max(0, s_.b.value));
        const zs = s_.z.value, z = zs * DEPTH * depth;
        const c = curveOf(j);
        const o = Math.min(1, Math.max(0, s_.o.value));
        const fn = (a) => dens(c, a);
        paths[j].setAttribute("d", ring3(fn, SCALE, z));
        paths[j].setAttribute("stroke-opacity", o.toFixed(3));
        // On a continuous predictor the curves take the colour of their place along it.
        const base = mixHue(slotHue[j], slotMix.value), col = tint(base, zs + 0.5, hue);
        paths[j].style.stroke = col;
        paths[j].setAttribute("stroke-width", (1.1 + 1.1 * b).toFixed(2));
        // In the hierarchy the slot moves to its place in the tree.
        const tf = tfOf(at(j));
        [paths[j], bands[j], ...echoes[j], arrows[j].g].forEach((n) => setTf(n, tf));
        // Bold curves (the main curve, conditions and groups) carry a soft fill and inner contours.
        const ob = o * b;
        if (ob > 0.002) {
          bands[j].style.fill = col;
          bands[j].setAttribute("d", ring3(fn, SCALE, z) + ring3(zero, 0, z));
          ECHO.forEach((f, e) => {
            echoes[j][e].style.stroke = col;
            echoes[j][e].setAttribute("d", ring3(fn, SCALE * f, z));
          });
        }
        bands[j].setAttribute("fill-opacity", (0.1 * ob).toFixed(3));
        echoes[j].forEach((e) => e.setAttribute("stroke-opacity", (0.38 * ob).toFixed(3)));
        // The mean resultant arrow: length R = A1(kappa) of the ring's radius.
        // It grows out of the hub and shrinks back into it.
        const ao = aOn[j];
        arrowOn = Math.max(arrowOn, ao);
        const A_ = arrows[j];
        A_.g.setAttribute("opacity", ao > 0.01 ? 1 : 0);
        if (ao > 0.01) {
          // Drawn in the plane of its ring, so it turns with the stack.
          const len = 0.9 * R0 * A1(c.k1) * Math.max(0, s_.a.value), m = c.m1 + aOff[j], sn = Math.sin(m), cs = -Math.cos(m);
          const hl = Math.min(0.09, 0.45 * len), hw = 0.55 * hl, x = sn * len, y = cs * len;
          const [x1, y1] = projN(0, 0, z), [x2, y2] = projN(x - sn * hl * 0.6, y - cs * hl * 0.6, z);
          A_.line.setAttribute("x1", x1.toFixed(2)); A_.line.setAttribute("y1", y1.toFixed(2));
          A_.line.setAttribute("x2", x2.toFixed(2)); A_.line.setAttribute("y2", y2.toFixed(2));
          A_.line.style.stroke = col;
          A_.line.setAttribute("stroke-width", (2.2 * (0.35 + 0.65 * Math.min(1, s_.ps.value))).toFixed(2)); // lighter in the tree's small rings
          A_.head.style.fill = col;
          A_.head.setAttribute("d", "M" + proj(x, y, z) + "L" + proj(x - sn * hl - cs * hw, y - cs * hl + sn * hw, z) + "L" + proj(x - sn * hl + cs * hw, y - cs * hl - sn * hw, z) + "Z");
        }
      });
      // The stack's rings, surface and axis. Closed, all of it lies on the
      // base ring and the main curve, so it opens out of them and closes
      // into them, and is neither shown nor hidden at any other time.
      const ring0 = ring3(zero, 0, 0.5 * DEPTH * depth);
      baseRing.setAttribute("d", ring0);
      indRings.forEach((ring) => ring.setAttribute("d", ring0));
      // The closed stack lies on the main curve. It thins out over the last
      // few per cent of closing, so it never blinks on or off.
      const g3o = Math.min(1, Math.max(Math.abs(depth), Math.abs(yawS.value), Math.abs(tiltS.value)) * 8);
      if (flat || g3o < 0.004) g3.setAttribute("display", "none");
      else {
        g3.removeAttribute("display");
        g3.setAttribute("opacity", g3o.toFixed(3));
        rings3.forEach((ring, k) => ring.setAttribute("d", ring3(zero, 0, (k / (K - 1) - 0.5) * DEPTH * depth)));
        const zt = (t) => (t - 0.5) * DEPTH * depth;
        // The surface's curve at t: the regression line's, drawn toward the
        // main curve as the stack closes.
        const main = curveOf(0), dAng = (a, b) => Math.atan2(Math.sin(b - a), Math.cos(b - a));
        const surf = (t, v) => {
          const c = v ? { ...along(t), m1: along(t).m1 + rad(v[0] + v[1] * (t - 0.5)), k1: along(t).k1 * Math.exp(v[2] + v[3] * (t - 0.5)) } : shift(along(t), t);
          if (v) { c.m2 = c.m1; c.k2 = c.k1; }
          if (open > 0.999) return c;
          const mix = (a, b) => a + (b - a) * open, lmix = (a, b) => Math.exp(mix(Math.log(a), Math.log(b)));
          return { s: mix(main.s, c.s), w: mix(main.w, c.w), u: mix(main.u, c.u), m1: main.m1 + dAng(main.m1, c.m1) * open, m2: main.m2 + dAng(main.m2, c.m2) * open, k1: lmix(main.k1, c.k1), k2: lmix(main.k2, c.k2) };
        };
        let mesh = "", ridge = "";
        contours3.forEach((node, i) => {
          if (!node) return;
          const c = surf(i / T);
          node.setAttribute("d", ring3((a) => dens(c, a), SCALE, zt(i / T), 72));
        });
        const [gx1, gy1] = proj(0, 0, zt(0)).split(" "), [gx2, gy2] = proj(0, 0, zt(1)).split(" ");
        grad.setAttribute("x1", gx1); grad.setAttribute("y1", gy1); grad.setAttribute("x2", gx2); grad.setAttribute("y2", gy2);
        const TS = 3 * T, cs_ = Array.from({ length: TS + 1 }, (_, i) => surf(i / TS));
        for (let j = 0; j < 48; j++) {
          const a = (TAU * j) / 48, sn = Math.sin(a), cn = -Math.cos(a);
          cs_.forEach((c, i) => { const r = R0 + SCALE * dens(c, a); mesh += (i ? "L" : "M") + proj(r * sn, r * cn, zt(i / TS)); });
        }
        const lineOf = (cs) => cs.map((c, i) => { const r = R0 + SCALE * dens(c, c.m1); return (i ? "L" : "M") + proj(r * Math.sin(c.m1), -r * Math.cos(c.m1), zt(i / TS)); }).join("");
        ridge = lineOf(cs_);
        mesh3.setAttribute("d", mesh);
        ridge3.setAttribute("d", ridge);
        // The draws the ridge has left behind. Each leaves the ridge where
        // the ridge is and springs out to its own place.
        samples3.setAttribute("d", kept.map(({ v, age }) => {
          const g_ = 1 - Math.exp(-9 * age) * Math.cos(14 * age), now = v.map((x, k) => lv[k] + (x - lv[k]) * g_);
          return lineOf(Array.from({ length: TS + 1 }, (_, i) => surf(i / TS, now)));
        }).join(""));
        const half = (0.5 * DEPTH + 0.3) * depth;
        axis3.setAttribute("d", "M" + proj(0, 0, -half) + "L" + proj(0, 0, half));
      }
      // The mixture outline grows out of the main curve into the sum of the
      // components, and folds back into it as the next model comes in.
      const mo = mixS.value;
      if (Math.abs(mo) > 1e-3) {
        const main = curveOf(0), parts = mixOf.map(curveOf);
        mixPath.setAttribute("d", ring3((a) => dens(main, a) + mo * (parts.reduce((t_, c_) => t_ + dens(c_, a), 0) - dens(main, a)), SCALE, 0));
      }
      mixPath.setAttribute("stroke-opacity", Math.min(1, Math.max(0, mo)).toFixed(3));
      hub.setAttribute("r", (2.6 * Math.min(1, 4 * arrowOn) * (1 - open)).toFixed(2)); hub.setAttribute("opacity", 0.8);
      setTf(hub, tfOf(p0)); // in the tree it stays with the population's arrow
      // What a sampled curve has left behind. Each mark leaves the curve
      // where the curve is (a dot from the arrow's tip, a density from the
      // curve) and springs out to its own place. When the model moves on, the
      // marks fold back the same way.
      const dot = ([x, y], rr) => `M${(x - rr).toFixed(2)} ${y.toFixed(2)}a${rr} ${rr} 0 1 0 ${2 * rr} 0a${rr} ${rr} 0 1 0 ${-2 * rr} 0`;
      // A chain's marks, placed `f` of the way out from their curve's arrow tip.
      // A direction spring can carry whole turns, so each mark goes out the
      // short way round from the tip, never the long way round the circle.
      const marksOf = (marks, slot, f) => {
        const sl_ = S[slot], z = sl_.z.value * DEPTH * depth, home = [sl_.m1.value, sl_.k1.value];
        const pts = marks.map(({ m, lk, age }) => { const g_ = f * (1 - Math.exp(-9 * age) * Math.cos(14 * age)); return [home[0] + Math.atan2(Math.sin(m - home[0]), Math.cos(m - home[0])) * g_, home[1] + (lk - home[1]) * g_]; });
        const xy = ([m, lk]) => { const len = 0.9 * R0 * A1(Math.exp(lk)); return projN(len * Math.sin(m), -len * Math.cos(m), z); };
        return {
          pts, home, xy,
          dots: pts.map((q) => dot(xy(q), 1.5)).join(""),
          pdfs: pts.filter((_, k) => k % KEEP === 0).map(([m, lk]) => { const k = Math.exp(lk); return ring3((a) => vmDensity(a, m, k), SCALE, z, 96); }).join(""),
        };
      };
      chains.forEach((ch, j) => {
        const out = chainS[j].value, gn = ch.gone;
        // The last model's draws spring back into their curve.
        if (gn) {
          const fold = Math.exp(-9 * gn.t) * Math.cos(14 * gn.t), mk = marksOf(gn.marks, gn.slot, gn.out * Math.max(0, fold));
          ch.goneDots.style.fill = HUE[gn.hue]; ch.gonePdfs.style.stroke = HUE[gn.hue];
          ch.goneDots.setAttribute("d", mk.dots); ch.gonePdfs.setAttribute("d", mk.pdfs);
        } else { ch.goneDots.setAttribute("d", ""); ch.gonePdfs.setAttribute("d", ""); }
        const live = ch.marks.length && (ch.on || out >= 0.004);
        if (!live && !gn) { ch.g.setAttribute("opacity", 0); return; }
        ch.g.setAttribute("opacity", 1);
        if (!live) { ch.dots.setAttribute("d", ""); ch.pdfs.setAttribute("d", ""); ch.trace.setAttribute("d", ""); return; }
        const col = HUE[ch.hue], { pts, home, xy, dots, pdfs } = marksOf(ch.marks, ch.slot, out);
        ch.dots.style.fill = col; ch.trace.style.stroke = col; ch.pdfs.style.stroke = col;
        ch.dots.setAttribute("d", dots);
        ch.pdfs.setAttribute("d", pdfs);
        // The trail runs through the last few draws to the arrow's tip.
        ch.trace.setAttribute("d", [...pts.slice(-TRAIL), home].map(xy).map(([x, y], k) => (k ? "L" : "M") + x.toFixed(2) + " " + y.toFixed(2)).join(""));
      });
      rays.forEach((ray, i) => {
        const a = dotS[i].value, sn = Math.sin(a), cs = -Math.cos(a);
        // Open, each heading moves to its place along the predictor.
        const z = (RUG_T[i] - 0.5) * DEPTH * depth;
        const [x1, y1] = proj(RIM * sn, RIM * cs, z).split(" "), [x2, y2] = proj((RIM + ray.len) * sn, (RIM + ray.len) * cs, z).split(" ");
        // In the hierarchy a heading goes with its individual's ring.
        const q = at(rayPar[i]);
        ray.node.setAttribute("x1", (q[0] + q[2] * x1).toFixed(2)); ray.node.setAttribute("y1", (q[1] + q[2] * y1).toFixed(2));
        ray.node.setAttribute("x2", (q[0] + q[2] * x2).toFixed(2)); ray.node.setAttribute("y2", (q[1] + q[2] * y2).toFixed(2));
        ray.node.style.stroke = tint(mixHue(rayHue[i], rayMix.value), RUG_T[i], hue);
      });
    }
    const lp = loop((dt) => {
      let busy = false;
      // Every curve keeps sampling while the figure is on screen.
      if (visible && !reduced()) { sample(dt); busy = true; }
      [...VIEW, ...COLOURS, ...chainS, ...sampS].forEach((v) => { busy = v.step(dt) || busy; });
      // An open stack keeps turning slowly, so it is never left standing still.
      if (stackV && !reduced()) {
        driftT += dt;
        const way = Math.sign(stackV.yaw);
        yawS.set(rad(stackV.yaw) + way * rad(-11 + 5.5 * driftT) + userYaw);
        tiltS.set(rad(stackV.tilt) + userTilt);
        busy = true;
      }
      busy = turnS.step(dt) || busy;
      busy = mixS.step(dt) || busy;
      S.forEach((s_) => KEYS.forEach((k) => { busy = s_[k].step(dt) || busy; }));
      dotS.forEach((s_) => { busy = s_.step(dt) || busy; });
      draw();
      return busy;
    });

    show(0, true);
    draw();
    // The reader's controls. While the pointer is over the figure, or a
    // drag is under way, the figure stays on the model on show.
    let hold = false, reschedule = () => {};
    const go = (step) => { show((current + step + MODELS.length) % MODELS.length, reduced()); reschedule(); lp.kick(); };
    prevBtn.addEventListener("click", () => go(-1));
    nextBtn.addEventListener("click", () => go(1));
    let touchTimer;
    const touched = () => { right.classList.add("is-touched"); clearTimeout(touchTimer); touchTimer = setTimeout(() => right.classList.remove("is-touched"), 4000); };
    right.addEventListener("pointerenter", (e) => { if (e.pointerType === "mouse") hold = true; });
    right.addEventListener("pointerleave", (e) => { if (e.pointerType === "mouse") { hold = false; reschedule(); } });
    // A point of the figure in its own units, the plot's centre at 0, 0.
    const local = (e) => { const m = svg.getScreenCTM(); if (!m) return [0, 0]; const q = new DOMPoint(e.clientX, e.clientY).matrixTransform(m.inverse()); return [q.x, q.y]; };
    let drag = null;
    svg.addEventListener("pointerdown", (e) => {
      if (e.button) return;
      if (e.pointerType !== "mouse") touched();
      const [x, y] = local(e);
      drag = { id: e.pointerId, x0: e.clientX, y0: e.clientY, x: e.clientX, y: e.clientY, a: Math.atan2(x, -y), t0: performance.now(), turn0: turnS.target, moved: false };
      svg.setPointerCapture(e.pointerId);
      hold = true;
    });
    svg.addEventListener("pointermove", (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      drag.x = e.clientX; drag.y = e.clientY;
      if (Math.hypot(e.clientX - drag.x0, e.clientY - drag.y0) > 4) { drag.moved = true; svg.classList.add("is-dragging"); }
      if (!drag.moved) return;
      if (stackV) {
        // An open stack turns in depth.
        userYaw += dx * 0.012;
        userTilt = Math.max(rad(-75) - rad(stackV.tilt), Math.min(rad(75) - rad(stackV.tilt), userTilt - dy * 0.012));
      } else if (!MODELS[current].hier) {
        // A flat plot turns about its centre, following the pointer round.
        const [x, y] = local(e), a = Math.atan2(x, -y);
        turnS.set(turnS.target + Math.atan2(Math.sin(a - drag.a), Math.cos(a - drag.a)));
        drag.a = a;
      }
      lp.kick();
    });
    const end = (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const dx = e.clientX - drag.x0, dy = e.clientY - drag.y0, quick = performance.now() - drag.t0 < 400;
      svg.classList.remove("is-dragging");
      // A quick sideways swipe on a touch screen moves to the next or previous model.
      if (e.pointerType !== "mouse" && quick && Math.abs(dx) > 40 && Math.abs(dx) > 1.5 * Math.abs(dy)) go(dx < 0 ? 1 : -1);
      drag = null;
      if (e.pointerType !== "mouse") hold = false;
      reschedule();
    };
    svg.addEventListener("pointerup", end);
    svg.addEventListener("pointercancel", end);
    // Move on to the next model while on screen. With reduced motion show()
    // holds the current model, so the motion button takes effect at once.
    if ("IntersectionObserver" in window) {
      visible = false;
      new IntersectionObserver(([en]) => { visible = en.isIntersecting; if (visible) lp.kick(); }, { threshold: 0.3 }).observe(svg);
      let advanceTimer, wasReduced = reduced();
      const schedule = () => {
        clearTimeout(advanceTimer);
        advanceTimer = setTimeout(advance, MODELS[current].hold || 2800);
      };
      const advance = () => {
        if (!root.isConnected) { motionObserver.disconnect(); return; }
        if (visible && !document.hidden && !hold) show((current + 1) % MODELS.length);
        schedule();
      };
      const motionObserver = new MutationObserver(() => {
        if (!root.isConnected) { motionObserver.disconnect(); return; }
        const nowReduced = reduced();
        if (nowReduced === wasReduced) return;
        wasReduced = nowReduced;
        if (nowReduced) {
          [...VIEW, ...COLOURS, ...chainS, ...sampS, ...S.flatMap(Object.values), ...dotS].forEach((spring) => spring.jump(spring.value));
          stackV = null;
        } else {
          const i = current;
          if (MODELS[i].stack) {
            VIEW.forEach(spring => spring.jump(0));
            current = -1;
            show(i, false);
          }
          schedule();
        }
      });
      motionObserver.observe(document.documentElement, { attributes: true, attributeFilter: ["data-uw-motion"] });
      reschedule = schedule;
      schedule();
    }
  }

  // =====================================================================
  // Mean resultant vector playground.
  // =====================================================================
  function resultantLab(mount) {
    const { Spring, loop } = M();
    const { body } = shell(mount, {
      title: "Mean resultant vector",
      hint: "A click on the circle adds a heading. Headings can be dragged, and a double-click removes one.",
    });
    const SVGR = 1;
    const svg = el("svg", { class: "uw-stage", viewBox: "-150 -150 300 300", role: "application", "aria-label": "Headings on a compass circle. The arrow is their mean resultant vector." });
    const g = el("g", {}, svg);
    compass(g, SVGR);
    const spokes = el("g", {}, g);
    const arithTick = el("g", {}, g);
    const arithLine = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-amber)", "stroke-width": 2, "stroke-dasharray": "5 4" }, arithTick);
    const arithLbl = el("text", { "font-size": 10, fill: "var(--uw-fig-amber)", "text-anchor": "middle", "dominant-baseline": "middle" }, arithTick);
    const arrow = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-blue)", "stroke-width": 3.4, "stroke-linecap": "round" }, g);
    const head = el("path", { fill: "var(--uw-fig-blue)" }, g);
    el("circle", { r: 3, fill: "var(--uw-fig-blue)" }, g);
    const dotsG = el("g", {}, g);

    const right = h("div");
    const ro = readouts([["n", "Headings"], ["mean", "Circular mean", "key"], ["R", "Mean resultant length R̄"], ["arith", "Arithmetic mean", "warn"]]);
    right.appendChild(ro.wrap);
    const note = h("p", { class: "uw-lab__hint" });
    right.appendChild(note);
    const ctr = h("div", { class: "uw-controls", role: "group", "aria-label": "Presets" });
    const presets = {
      "350° and 10°": [350, 10],
      "±60°": [-60, 60],
      "Opposite clusters": [-8, 2, 9, 172, 181, 190],
      "One cluster": [-25, -14, -6, 0, 5, 12, 21, 33],
      Scattered: [12, 75, 140, 200, 262, 318],
    };
    Object.keys(presets).forEach((name) => {
      const b = h("button", { class: "uw-btn", type: "button" }, name);
      b.addEventListener("click", () => load(presets[name]));
      ctr.appendChild(b);
    });
    const clear = h("button", { class: "uw-btn", type: "button" }, "Clear");
    clear.addEventListener("click", () => load([]));
    ctr.appendChild(clear);
    right.appendChild(ctr);
    body.append(svg, right);

    let items = []; // {angle, spring(angle), node, spoke}
    let leaving = []; // headings retracting to the center before removal
    let sel = -1;
    const ax = new Spring(0, { token: "defaultSpatial" }), ay = new Spring(0, { token: "defaultSpatial" });
    const am = new Spring(0, { token: "defaultSpatial", angular: true });

    function add(angle, fromCentre = false) {
      const node = el("g", { class: "uw-handle", tabindex: 0, role: "slider", "aria-valuemin": 0, "aria-valuemax": 359 }, dotsG);
      el("circle", { r: 13, fill: "transparent" }, node);
      el("circle", { class: "uw-handle-ring", r: 6.5, fill: "var(--uw-fig-obs)", stroke: "var(--uw-surface-c-low)", "stroke-width": 1.5 }, node);
      const spoke = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-ref)", "stroke-width": 0.8, "stroke-opacity": 0.7 }, spokes);
      const it = { angle, s: new Spring(fromCentre ? angle - 0.6 : angle, { token: "fastSpatial", angular: true }), r: new Spring(fromCentre ? 0 : 1, { token: "fastSpatial" }), node, spoke };
      it.s.set(angle); it.r.set(1);
      items.push(it);
      node.addEventListener("pointerdown", (e) => { e.stopPropagation(); startDrag(it, e); });
      node.addEventListener("dblclick", (e) => { e.stopPropagation(); remove(it); });
      node.addEventListener("focus", () => { sel = items.indexOf(it); });
      node.addEventListener("keydown", (e) => {
        const step = e.shiftKey ? 15 : 5;
        if (e.key === "ArrowLeft" || e.key === "ArrowDown") { e.preventDefault(); move(it, it.angle - rad(step)); }
        else if (e.key === "ArrowRight" || e.key === "ArrowUp") { e.preventDefault(); move(it, it.angle + rad(step)); }
        else if (e.key === "Delete" || e.key === "Backspace") { e.preventDefault(); remove(it); }
      });
      return it;
    }
    function remove(it) {
      items = items.filter((x) => x !== it);
      leaving.push(it);
      it.r.damping = 1; it.r.set(0);
      it.node.style.pointerEvents = "none";
      update();
    }
    function move(it, angle) { it.angle = wrapPi(angle); it.s.set(it.angle); update(); }
    // Headings already on the circle travel to the new set. Extra ones
    // split off from a neighbour, and surplus ones retract to the center.
    function load(list) {
      const targets = list.map(rad);
      const keep = items.slice(0, targets.length), drop = items.slice(targets.length);
      keep.forEach((it, i) => move(it, targets[i]));
      for (let i = keep.length; i < targets.length; i++) {
        const seed = keep.length ? keep[keep.length - 1] : null;
        const it = add(targets[i], !seed);
        if (seed) { it.s.jump(seed.s.value); it.s.set(targets[i]); }
      }
      drop.forEach((it) => {
        items = items.filter((x) => x !== it);
        leaving.push(it);
        it.r.damping = 1; it.r.set(0);
        it.node.style.pointerEvents = "none";
      });
      update();
    }
    function update() {
      const angles = items.map((it) => it.angle);
      const res = resultant(angles);
      // compass coordinates: x = mean of sin, y = mean of cos
      ax.set(res.S); ay.set(res.C);
      if (angles.length && res.R > 1e-6) am.set(res.mean);
      ro.out.n.textContent = angles.length;
      ro.out.R.textContent = angles.length ? res.R.toFixed(2) : "–";
      ro.out.mean.textContent = angles.length && res.R > 1e-3 ? fmtDeg(Math.atan2(res.S, res.C)) : angles.length ? "undefined" : "–";
      const arith = angles.length ? angles.reduce((s, a) => s + bearing(a), 0) / angles.length : NaN;
      ro.out.arith.textContent = angles.length ? `${Math.round(arith)}°` : "–";
      const off = angles.length && res.R > 1e-3 ? Math.abs(deg(wrapPi(rad(arith) - Math.atan2(res.S, res.C)))) : 0;
      ro.out.arithBox.style.opacity = off > 3 ? 1 : 0.55;
      if (angles.length && off > 3) {
        const [x, y] = P(rad(arith), 0.88), [lx, ly] = P(rad(arith), 1.22);
        arithLine.setAttribute("x2", x); arithLine.setAttribute("y2", y);
        arithLbl.setAttribute("x", lx); arithLbl.setAttribute("y", ly); arithLbl.textContent = "arithmetic";
        arithTick.style.display = "";
      } else arithTick.style.display = "none";
      note.innerHTML = !angles.length ? "No headings." :
        res.R < 0.05 ? "The vectors nearly cancel. A mean resultant length near zero can come from scattered headings or from opposite clusters." :
        off > 3 ? `The arithmetic mean of the 0–360° values is ${Math.round(off)}° from the circular mean. It changes with where the circle is cut, and the circular mean does not.` :
        "The arrow's direction is the circular mean and its length is the mean resultant length.";
      items.forEach((it) => it.node.setAttribute("aria-valuenow", Math.round(bearing(it.angle))));
      items.forEach((it) => it.node.setAttribute("aria-label", `Heading at ${fmtDeg(it.angle)}`));
      lp.kick();
    }
    function draw() {
      [...items, ...leaving].forEach((it) => {
        const [x, y] = P(it.s.value, Math.max(0, it.r.value));
        it.node.setAttribute("transform", `translate(${x} ${y})`);
        it.spoke.setAttribute("x2", x); it.spoke.setAttribute("y2", y);
      });
      const x = ax.value * 100, y = -ay.value * 100, L = Math.hypot(x, y);
      arrow.setAttribute("x2", x); arrow.setAttribute("y2", y);
      if (L > 8) {
        const ux = x / L, uy = y / L, b = 9, w = 5;
        head.setAttribute("d", `M${x + ux * 4} ${y + uy * 4}L${x - ux * b - uy * w} ${y - uy * b + ux * w}L${x - ux * b + uy * w} ${y - uy * b - ux * w}Z`);
      } else head.setAttribute("d", "");
    }
    const lp = loop((dt) => {
      let busy = false;
      [ax, ay, am].forEach((s) => { busy = s.step(dt) || busy; });
      items.forEach((it) => { busy = it.s.step(dt) || busy; busy = it.r.step(dt) || busy; });
      leaving = leaving.filter((it) => {
        it.s.step(dt);
        if (it.r.step(dt) && it.r.value > 0.03) { busy = true; return true; }
        it.node.remove(); it.spoke.remove();
        return false;
      });
      draw();
      return busy;
    });

    let drag = null;
    function startDrag(it, e) { drag = it; svg.setPointerCapture(e.pointerId); it.node.focus({ preventScroll: true }); }
    svg.addEventListener("pointerdown", (e) => {
      const p = svgPoint(svg, e);
      if (p.r < 0.55 || p.r > 1.45) return;
      const it = add(p.angle, true);
      update();
      startDrag(it, e);
    });
    svg.addEventListener("pointermove", (e) => { if (!drag) return; move(drag, svgPoint(svg, e).angle); });
    const end = () => { drag = null; };
    svg.addEventListener("pointerup", end); svg.addEventListener("pointercancel", end);

    load(presets["350° and 10°"]);
  }

  // =====================================================================
  // Von Mises explorer: drag the peak, set kappa, draw samples.
  // =====================================================================
  function vonMisesLab(mount) {
    const { Spring, loop } = M();
    const { body } = shell(mount, {
      title: "Mean direction and concentration",
      hint: "The handle on the peak sets μ, and the sliders set κ and the sample size n.",
    });
    const R0 = 1, SCALE = 0.9, RIM = 2.42;
    let NS_ = 20;
    const svg = el("svg", { class: "uw-stage", viewBox: "-255 -255 510 510", role: "img", "aria-label": "Von Mises density drawn outward from a ring, with sampled headings on an outer rim" });
    const g = el("g", {}, svg);
    const ref = el("path", { fill: "none", stroke: "var(--uw-fig-ref)", "stroke-width": 1.2, "stroke-dasharray": "4 3" }, g);
    const band = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.16 }, g);
    compass(g, R0, true, 15);
    const curve = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 3 }, g);
    const sArrow = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-obs)", "stroke-width": 2, "stroke-linecap": "round", "stroke-opacity": 0.75 }, g);
    const pArrow = el("line", { x1: 0, y1: 0, stroke: "var(--uw-fig-blue)", "stroke-width": 3, "stroke-linecap": "round" }, g);
    el("circle", { r: 3, fill: "var(--uw-fig-blue)" }, g);
    const dotsG = el("g", {}, g);
    const handle = el("g", { class: "uw-handle", tabindex: 0, role: "slider", "aria-label": "Mean direction", "aria-valuemin": 0, "aria-valuemax": 359 }, g);
    el("circle", { r: 22, fill: "transparent" }, handle);
    el("circle", { class: "uw-handle-ring", r: 11, fill: "var(--uw-primary)", stroke: "var(--uw-surface-c-low)", "stroke-width": 2 }, handle);
    const legend = el("text", { x: -250, y: 250, "font-size": 14, fill: "var(--uw-on-surface-variant)" }, g);
    legend.textContent = "dashed: uniform (κ = 0)";

    // R(kappa) inset on ordinary axes
    const right = h("div");
    const ro = readouts([["mu", "Mean direction μ", "key"], ["k", "Concentration κ"], ["R", "Mean resultant length R(κ)"], ["sd", "Circular SD √(−2 ln R)"]]);
    right.appendChild(ro.wrap);
    const W = 260, H = 150, pad = { l: 34, r: 10, t: 10, b: 30 };
    const plot = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Mean resultant length as a function of concentration, with the current value marked" });
    const KMIN = 0.05, KMAX = 12;
    const kx = (k) => pad.l + ((Math.log(k) - Math.log(KMIN)) / (Math.log(KMAX) - Math.log(KMIN))) * (W - pad.l - pad.r);
    const ry = (r) => H - pad.b - r * (H - pad.t - pad.b);
    el("line", { x1: pad.l, y1: H - pad.b, x2: W - pad.r, y2: H - pad.b, stroke: "var(--uw-fig-axis)", "stroke-width": 0.6 }, plot);
    el("line", { x1: pad.l, y1: pad.t, x2: pad.l, y2: H - pad.b, stroke: "var(--uw-fig-axis)", "stroke-width": 0.6 }, plot);
    [0.1, 1, 10].forEach((k) => {
      el("line", { x1: kx(k), x2: kx(k), y1: H - pad.b, y2: H - pad.b + 4, stroke: "var(--uw-fig-axis)", "stroke-width": 0.6 }, plot);
      const t = el("text", { x: kx(k), y: H - pad.b + 13, "font-size": 9, "text-anchor": "middle", fill: "var(--uw-on-surface-variant)" }, plot); t.textContent = k;
    });
    [0, 0.5, 1].forEach((r) => {
      el("line", { x1: pad.l - 4, x2: pad.l, y1: ry(r), y2: ry(r), stroke: "var(--uw-fig-axis)", "stroke-width": 0.6 }, plot);
      const t = el("text", { x: pad.l - 7, y: ry(r) + 3, "font-size": 9, "text-anchor": "end", fill: "var(--uw-on-surface-variant)" }, plot); t.textContent = r;
    });
    const xl = el("text", { x: (pad.l + W - pad.r) / 2, y: H - 2, "font-size": 9.5, "text-anchor": "middle", fill: "var(--uw-on-surface-variant)" }, plot); xl.textContent = "concentration κ (log scale)";
    const yl = el("text", { x: 9, y: (pad.t + H - pad.b) / 2, "font-size": 9.5, "text-anchor": "middle", fill: "var(--uw-on-surface-variant)", transform: `rotate(-90 9 ${(pad.t + H - pad.b) / 2})` }, plot); yl.textContent = "R(κ)";
    let d = "";
    for (let i = 0; i <= 120; i++) { const k = Math.exp(Math.log(KMIN) + (i / 120) * (Math.log(KMAX) - Math.log(KMIN))); d += (i ? "L" : "M") + kx(k).toFixed(1) + " " + ry(A1(k)).toFixed(1); }
    el("path", { d, fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 1.6 }, plot);
    const sampleMarks = el("g", {}, plot);
    const guideV = el("line", { stroke: "var(--uw-fig-ref)", "stroke-width": 0.8, "stroke-dasharray": "3 3" }, plot);
    const guideH = el("line", { stroke: "var(--uw-fig-ref)", "stroke-width": 0.8, "stroke-dasharray": "3 3" }, plot);
    const pt = el("circle", { r: 5, fill: "var(--uw-fig-blue)", stroke: "var(--uw-surface-c-low)", "stroke-width": 1.5 }, plot);
    right.appendChild(plot);

    const sl = slider({ label: "Concentration κ", min: Math.log(KMIN), max: Math.log(KMAX), step: 0.01, value: Math.log(2), fmt: (v) => Math.exp(v).toFixed(Math.exp(v) < 1 ? 2 : 1), onInput: (v) => { setK(Math.exp(v)); } });
    right.appendChild(sl.box);
    const ctr = h("div", { class: "uw-controls" });
    const nsl = slider({ label: "Sample size n", min: 5, max: 200, step: 5, value: NS_, fmt: (v) => String(v), onInput: (v) => { NS_ = v; } });
    right.appendChild(nsl.box);
    const draw40 = h("button", { class: "uw-btn uw-btn--filled", type: "button" }, "Draw a sample");
    const clearB = h("button", { class: "uw-btn", type: "button" }, "Clear sample");
    ctr.append(draw40, clearB);
    right.appendChild(ctr);
    right.appendChild(h("p", { class: "uw-lab__hint" }, "Each sample adds its mean resultant length R̄ to the plot as a grey dot. Larger samples fall closer to R(κ)."));
    body.append(svg, right);

    const mu = new Spring(0, { token: "defaultSpatial", angular: true });
    const lk = new Spring(Math.log(2), { token: "defaultSpatial" });
    let tMu = 0, tK = 2, sample = [], old = [], seed = 7;

    function setK(k) { tK = k; lk.set(Math.log(k)); refreshText(); lp.kick(); }
    function setMu(a) { tMu = wrapPi(a); mu.set(tMu); refreshText(); lp.kick(); }
    function refreshText() {
      ro.out.mu.textContent = fmtDeg(tMu);
      ro.out.k.textContent = tK.toFixed(tK < 1 ? 2 : 1);
      const R = A1(tK);
      ro.out.R.textContent = R.toFixed(2);
      ro.out.sd.textContent = `${Math.round(deg(Math.sqrt(-2 * Math.log(Math.max(R, 1e-9)))))}°`;
      handle.setAttribute("aria-valuenow", Math.round(bearing(tMu)));
      handle.setAttribute("aria-valuetext", fmtDeg(tMu));
    }
    function draw() {
      const m = mu.value, k = Math.exp(lk.value);
      const fn = (a) => vmDensity(a, m, k);
      band.setAttribute("d", ringArea(fn, R0, SCALE));
      curve.setAttribute("d", ringPath(fn, R0, SCALE));
      ref.setAttribute("d", ringPath(() => 1 / TAU, R0, SCALE));
      const [hx, hy] = P(m, R0 + SCALE * vmDensity(m, m, k));
      handle.setAttribute("transform", `translate(${hx} ${hy})`);
      const R = A1(k), [px, py] = P(m, R);
      pArrow.setAttribute("x2", px); pArrow.setAttribute("y2", py);
      pt.setAttribute("cx", kx(k)); pt.setAttribute("cy", ry(R));
      guideV.setAttribute("x1", kx(k)); guideV.setAttribute("x2", kx(k)); guideV.setAttribute("y1", ry(R)); guideV.setAttribute("y2", H - pad.b);
      guideH.setAttribute("x1", pad.l); guideH.setAttribute("x2", kx(k)); guideH.setAttribute("y1", ry(R)); guideH.setAttribute("y2", ry(R));
      [...sample, ...old].forEach((s) => { const [x, y] = P(s.a, s.r.value); s.n.setAttribute("cx", x); s.n.setAttribute("cy", y); });
      if (sample.length) {
        const res = resultant(sample.map((s) => s.a));
        const [sx, sy] = P(res.mean, res.R);
        sArrow.setAttribute("x2", sx); sArrow.setAttribute("y2", sy); sArrow.style.display = "";
      } else sArrow.style.display = "none";
    }
    const lp = loop((dt) => {
      let busy = mu.step(dt);
      busy = lk.step(dt) || busy;
      sample.forEach((s) => { busy = s.r.step(dt) || busy; });
      old = old.filter((s) => {
        if (s.r.step(dt) && s.r.value > R0 + 0.06) { busy = true; return true; }
        s.n.remove();
        return false;
      });
      draw();
      return busy;
    });

    // A sample leaves the way it arrived: back onto the density ring.
    function retire() {
      sample.forEach((s) => { s.r.damping = 1; s.r.set(R0); old.push(s); });
      sample = [];
    }
    function drawSample() {
      retire();
      const rng = mulberry(seed++);
      sample = Array.from({ length: NS_ }, (_, i) => {
        const a = vmSample(tMu, tK, rng);
        const n = el("circle", { r: 5.5, fill: "var(--uw-fig-obs)", "fill-opacity": 0.8 }, dotsG);
        const r = new (M().Spring)(R0, { token: "fastSpatial", stiffness: 300 + (i * 240) / NS_ });
        r.set(RIM);
        return { a, n, r };
      });
      const res = resultant(sample.map((s) => s.a));
      const mark = el("circle", { cx: kx(tK), cy: ry(res.R), r: 2.6, fill: "var(--uw-fig-obs)", "fill-opacity": 0.45 }, sampleMarks);
      mark.setAttribute("aria-hidden", "true");
      if (sampleMarks.childNodes.length > 60) sampleMarks.firstChild.remove();
      lp.kick();
    }
    draw40.addEventListener("click", drawSample);
    clearB.addEventListener("click", () => { retire(); sampleMarks.innerHTML = ""; lp.kick(); });

    let dragging = false;
    handle.addEventListener("pointerdown", (e) => { dragging = true; svg.setPointerCapture(e.pointerId); handle.focus({ preventScroll: true }); e.stopPropagation(); });
    svg.addEventListener("pointerdown", (e) => { const p = svgPoint(svg, e); if (p.r > 0.4) { dragging = true; svg.setPointerCapture(e.pointerId); setMu(p.angle); } });
    svg.addEventListener("pointermove", (e) => { if (dragging) setMu(svgPoint(svg, e).angle); });
    const end = () => { dragging = false; };
    svg.addEventListener("pointerup", end); svg.addEventListener("pointercancel", end);
    handle.addEventListener("keydown", (e) => {
      const step = rad(e.shiftKey ? 15 : 5);
      if (e.key === "ArrowLeft" || e.key === "ArrowDown") { e.preventDefault(); setMu(tMu - step); }
      if (e.key === "ArrowRight" || e.key === "ArrowUp") { e.preventDefault(); setMu(tMu + step); }
    });

    sl.sync(); nsl.sync();
    refreshText(); draw();
  }

  /* Sector probability: the share of headings within ±h of a fixed goal. */
  function windowLab(mount) {
    const { Spring, loop } = M();
    const { body } = shell(mount, {
      title: "Probability of heading toward a goal",
      hint: "The goal stays at the top. The handle on the peak sets the aim μ, and the sliders set κ and the half-width of the sector.",
    });
    const R0 = 1, SCALE = 0.9;
    const svg = el("svg", { class: "uw-stage", viewBox: "-255 -255 510 510", role: "img", "aria-label": "Von Mises density drawn outward from a ring, with the sector around the goal shaded" });
    const g = el("g", {}, svg);
    const ref = el("path", { fill: "none", stroke: "var(--uw-fig-ref)", "stroke-width": 1.2, "stroke-dasharray": "4 3" }, g);
    const band = el("path", { fill: "var(--uw-fig-blue)", "fill-opacity": 0.12 }, g);
    const win = el("path", { fill: "var(--uw-fig-amber)", "fill-opacity": 0.55, stroke: "var(--uw-fig-amber)", "stroke-width": 1.2, "stroke-linejoin": "round" }, g);
    compass(g, R0, true, 15);
    const curve = el("path", { fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 3 }, g);
    const tick = el("line", { stroke: "var(--uw-fig-amber)", "stroke-width": 2.5, "stroke-linecap": "round" }, g);
    const [tx1, ty1] = P(0, R0 - 0.12), [tx2, ty2] = P(0, R0);
    tick.setAttribute("x1", tx1); tick.setAttribute("y1", ty1); tick.setAttribute("x2", tx2); tick.setAttribute("y2", ty2);
    const handle = el("g", { class: "uw-handle", tabindex: 0, role: "slider", "aria-label": "Mean direction", "aria-valuemin": -180, "aria-valuemax": 180 }, g);
    el("circle", { r: 22, fill: "transparent" }, handle);
    el("circle", { class: "uw-handle-ring", r: 11, fill: "var(--uw-primary)", stroke: "var(--uw-surface-c-low)", "stroke-width": 2 }, handle);
    const legend = el("text", { x: -250, y: 250, "font-size": 14, fill: "var(--uw-on-surface-variant)" }, g);
    legend.textContent = "dashed: uniform (κ = 0)";

    const right = h("div");
    const ro = readouts([["p", "Probability within the sector", "key"], ["u", "Same sector under uniform headings"], ["f", "Density at the goal, per radian"], ["mu", "Aim μ from the goal"], ["k", "Concentration κ"]]);
    right.appendChild(ro.wrap);
    const KMIN = 0.05, KMAX = 100;
    const ksl = slider({ label: "Concentration κ", min: Math.log(KMIN), max: Math.log(KMAX), step: 0.01, value: Math.log(4), fmt: (v) => Math.exp(v).toFixed(Math.exp(v) < 1 ? 2 : 1), onInput: (v) => set({ k: Math.exp(v) }) });
    const hsl = slider({ label: "Half-width of the sector", min: 1, max: 90, step: 1, value: 30, fmt: (v) => `±${v}°`, onInput: (v) => set({ half: rad(v) }) });
    right.append(ksl.box, hsl.box);
    const ctr = h("div", { class: "uw-controls" });
    const PRESETS = [["On target, consistent", 0, 4], ["Aim 40° off", 40, 4], ["Scattered", 0, 1], ["Both", 40, 1]];
    PRESETS.forEach(([name, m, k]) => {
      const b = h("button", { class: "uw-btn", type: "button" }, name);
      b.addEventListener("click", () => { set({ mu: rad(m), k }); ksl.set(Math.log(k)); });
      ctr.appendChild(b);
    });
    right.appendChild(ctr);
    body.append(svg, right);

    const mu = new Spring(0, { token: "defaultSpatial", angular: true });
    const lk = new Spring(Math.log(4), { token: "defaultSpatial" });
    const hw = new Spring(rad(30), { token: "defaultSpatial", damping: 1 });
    const T = { mu: 0, k: 4, half: rad(30) };

    // Simpson's rule over offsets from the target, so a window across ±180° needs no special case.
    function mass(m, k, half) {
      const n = 128, dx = (2 * half) / n;
      let sum = vmDensity(-half, m, k) + vmDensity(half, m, k);
      for (let i = 1; i < n; i++) sum += (i % 2 ? 4 : 2) * vmDensity(-half + i * dx, m, k);
      return (sum * dx) / 3;
    }
    function set(v) {
      Object.assign(T, v);
      T.mu = wrapPi(T.mu);
      mu.set(T.mu); lk.set(Math.log(T.k)); hw.set(T.half);
      refreshText(); lp.kick();
    }
    function refreshText() {
      ro.out.p.textContent = `${(100 * mass(T.mu, T.k, T.half)).toFixed(1)}%`;
      ro.out.u.textContent = `${(100 * T.half / Math.PI).toFixed(1)}%`;
      ro.out.f.textContent = vmDensity(0, T.mu, T.k).toFixed(3);
      ro.out.mu.textContent = fmtSigned(T.mu);
      ro.out.k.textContent = T.k.toFixed(T.k < 1 ? 2 : 1);
      handle.setAttribute("aria-valuenow", Math.round(deg(T.mu)));
      handle.setAttribute("aria-valuetext", fmtSigned(T.mu));
    }
    function draw() {
      const m = mu.value, k = Math.exp(lk.value), half = Math.max(rad(0.5), hw.value);
      const fn = (a) => vmDensity(a, m, k);
      band.setAttribute("d", ringArea(fn, R0, SCALE));
      curve.setAttribute("d", ringPath(fn, R0, SCALE));
      ref.setAttribute("d", ringPath(() => 1 / TAU, R0, SCALE));
      // the sector: from the ring out to the curve, between −h and +h
      let d = "";
      const n = 40;
      for (let i = 0; i <= n; i++) { const a = -half + (2 * half * i) / n; const [x, y] = P(a, R0 + SCALE * fn(a)); d += (i ? "L" : "M") + x.toFixed(1) + " " + y.toFixed(1); }
      for (let i = n; i >= 0; i--) { const a = -half + (2 * half * i) / n; const [x, y] = P(a, R0); d += "L" + x.toFixed(1) + " " + y.toFixed(1); }
      win.setAttribute("d", d + "Z");
      const [hx, hy] = P(m, R0 + SCALE * fn(m));
      handle.setAttribute("transform", `translate(${hx} ${hy})`);
    }
    const lp = loop((dt) => {
      let busy = mu.step(dt);
      busy = lk.step(dt) || busy;
      busy = hw.step(dt) || busy;
      draw();
      return busy;
    });

    let dragging = false;
    handle.addEventListener("pointerdown", (e) => { dragging = true; svg.setPointerCapture(e.pointerId); handle.focus({ preventScroll: true }); e.stopPropagation(); });
    svg.addEventListener("pointerdown", (e) => { const p = svgPoint(svg, e); if (p.r > 0.4) { dragging = true; svg.setPointerCapture(e.pointerId); set({ mu: p.angle }); } });
    svg.addEventListener("pointermove", (e) => { if (dragging) set({ mu: svgPoint(svg, e).angle }); });
    const end = () => { dragging = false; };
    svg.addEventListener("pointerup", end); svg.addEventListener("pointercancel", end);
    handle.addEventListener("keydown", (e) => {
      const step = rad(e.shiftKey ? 15 : 5);
      if (e.key === "ArrowLeft" || e.key === "ArrowDown") { e.preventDefault(); set({ mu: T.mu - step }); }
      if (e.key === "ArrowRight" || e.key === "ArrowUp") { e.preventDefault(); set({ mu: T.mu + step }); }
    });

    ksl.sync(); hsl.sync();
    refreshText(); draw();
  }

  // =====================================================================
  // Workflow: the four stages of an analysis as a row of steps. Choosing a
  // step shows what happens in it and where the docs cover it. The mount's
  // data-root is the path from the page to the site root, and data-more is
  // the page that describes each stage in full.
  // =====================================================================
  const FLOW = [
    { id: "design", slug: "1-design-collect-and-preprocess", title: "Design, collect and preprocess",
      text: "Decide what one heading is, which animals and conditions you measure, and how often each animal is measured. For tracked animals, each track is resampled at a fixed step length and the direction of each step is one heading.",
      links: [["Circular data basics", "circular-data-basics/"], ["Rediscretizing trajectories", "rediscretization/"], ["Choose a circular model", "choose-a-model/"]] },
    { id: "model", slug: "2-specify-the-model-and-fit-it", title: "Specify the model and fit it",
      text: "Write one formula for the mean direction and one for the concentration, with individual effects when animals are measured more than once. Choose priors, then sample the posterior with MCMC.",
      links: [["Visual guide to circular regression", "regression-basics/"], ["Choosing priors", "priors/"], ["MCMC explorer", "mcmc/"]] },
    { id: "check", slug: "3-check-evaluate-and-compare", title: "Check, evaluate and compare",
      text: "Check that the chains agree, using the circular R-hat for angles. Compare what the model predicts with the headings you observed, and compare candidate models by how well they predict animals left out of the fit. If a check fails, go back and change the model.",
      links: [["Circular diagnostics", "math/diagnostics/"], ["Predictive checks", "bayes-basics/#check-what-the-model-can-reproduce"], ["Leave-one-individual-out", "math/multilevel-circular-glms/#leave-one-individual-out"]] },
    { id: "interpret", slug: "4-summarize-and-interpret", title: "Summarize and interpret",
      text: "Report effects on scales a reader can use: mean directions in degrees, concentration as mean resultant length, and predictions for the population and for individual animals, each with an interval. The results then suggest the next experiment.",
      links: [["Report your analysis", "reporting/"], ["Probability of heading toward a goal", "heading-toward-a-goal/"], ["Worked examples", "examples/"]] },
  ];
  function flowArt(i) {
    const svg = el("svg", { class: "uw-flow__art", viewBox: "-60 -40 120 80", "aria-hidden": "true" });
    const ring = (cx, r, fn, color, fill) => {
      const g = el("g", { transform: `translate(${cx} 0) scale(${r / 100})` }, svg);
      if (fill) el("path", { d: ringArea(fn, 1, 0.5, 90), fill: color, "fill-opacity": 0.14 }, g);
      el("circle", { r: 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 100 / r }, g);
      el("path", { d: ringPath(fn, 1, 0.5, 90), fill: "none", stroke: color, "stroke-width": 180 / r, "stroke-linejoin": "round" }, g);
      return g;
    };
    const vm = (mu, k) => (a) => Math.exp(k * (Math.cos(a - mu) - 1));
    if (i === 0) {
      // A track, and the headings of its steps on a ring.
      const pts = [[-50, 26], [-42, 12], [-46, -2], [-34, -12], [-30, -28]];
      el("path", { d: "M" + pts.map((q) => q.join(" ")).join("L"), fill: "none", stroke: "var(--uw-fig-obs)", "stroke-width": 1.6, "stroke-linejoin": "round", "stroke-linecap": "round" }, svg);
      pts.forEach((q) => el("circle", { cx: q[0], cy: q[1], r: 2.2, fill: "var(--uw-fig-obs)" }, svg));
      el("path", { d: "M-14 0H2M-3 -5L2 0L-3 5", fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1.4, "stroke-linecap": "round", "stroke-linejoin": "round" }, svg);
      el("circle", { cx: 30, r: 20, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1 }, svg);
      [-0.5, -0.15, 0.1, 0.3, 0.62].forEach((a) => el("circle", { cx: 30 + 26 * Math.sin(a), cy: -26 * Math.cos(a), r: 2.4, fill: "var(--uw-fig-obs)" }, svg));
    } else if (i === 1) {
      // A broad prior and a narrower posterior density.
      ring(0, 22, vm(0.2, 0.6), "var(--uw-fig-ref)", false);
      ring(0, 22, vm(0.2, 6), "var(--uw-fig-blue)", true);
    } else if (i === 2) {
      // Three chains that agree, and a tick.
      [0, 1, 2].forEach((c) => {
        let d = "";
        for (let k = 0; k <= 40; k++) {
          const y = -14 + 14 * c + 4.5 * Math.sin(k * (1.3 + 0.37 * c) + c) * Math.cos(k * 0.61 + 2 * c);
          d += (k ? "L" : "M") + (-52 + k * 1.9).toFixed(1) + " " + y.toFixed(1);
        }
        el("path", { d, fill: "none", stroke: "var(--uw-fig-blue)", "stroke-opacity": 0.45 + 0.25 * c, "stroke-width": 1.3, "stroke-linejoin": "round" }, svg);
      });
      el("path", { d: "M34 2L41 9L53 -8", fill: "none", stroke: "var(--uw-fig-blue)", "stroke-width": 2.6, "stroke-linecap": "round", "stroke-linejoin": "round" }, svg);
    } else {
      // Two conditions compared: reference and treatment densities.
      ring(0, 22, vm(-0.5, 3), "var(--uw-fig-ref)", true);
      ring(0, 22, vm(0.7, 5), "var(--uw-fig-amber)", true);
    }
    return svg;
  }
  function workflowLab(mount) {
    const root = mount.dataset.root || "";
    const more = mount.dataset.more;
    const fig = h("figure", { class: "uw-flow" });
    const steps = h("div", { class: "uw-flow__steps", role: "tablist", "aria-label": "Stages of an analysis" });
    const panel = h("div", { class: "uw-flow__panel", role: "tabpanel", id: "uw-flow-panel", "aria-live": "polite" });
    const tabs = FLOW.map((f, i) => {
      if (i) steps.appendChild(h("span", { class: "uw-flow__arrow" + (i === 2 ? " uw-flow__arrow--both" : ""), "aria-hidden": "true" }));
      const b = h("button", { class: "uw-flow__step", type: "button", role: "tab", id: "uw-flow-tab-" + f.id, "aria-controls": "uw-flow-panel" });
      b.appendChild(flowArt(i));
      b.appendChild(h("span", { class: "uw-flow__num" }, String(i + 1)));
      b.appendChild(h("span", { class: "uw-flow__title" }, f.title));
      steps.appendChild(b);
      return b;
    });
    const show = (i, focus) => {
      tabs.forEach((b, j) => { b.setAttribute("aria-selected", j === i ? "true" : "false"); b.tabIndex = j === i ? 0 : -1; });
      const f = FLOW[i];
      panel.setAttribute("aria-labelledby", tabs[i].id);
      panel.replaceChildren();
      panel.appendChild(h("p", { class: "uw-flow__heading" }, `${i + 1}. ${f.title}`));
      panel.appendChild(h("p", { class: "uw-flow__text" }, f.text));
      const row = h("div", { class: "uw-btn-row" });
      // With data-more, the workflow page has these links, so only the link to it shows.
      if (!more) f.links.forEach(([label, href]) => row.appendChild(h("a", { class: "uw-btn", href: root + href }, label)));
      if (!more && document.getElementById(f.slug)) row.appendChild(h("a", { class: "uw-btn uw-btn--filled", href: "#" + f.slug }, "Read this section"));
      if (more) row.appendChild(h("a", { class: "uw-btn uw-btn--filled", href: root + more + "#" + f.slug }, "More on this stage"));
      panel.appendChild(row);
      if (focus) tabs[i].focus();
    };
    tabs.forEach((b, i) => {
      b.addEventListener("click", () => show(i));
      b.addEventListener("keydown", (ev) => {
        const step = ev.key === "ArrowRight" || ev.key === "ArrowDown" ? 1 : ev.key === "ArrowLeft" || ev.key === "ArrowUp" ? -1 : 0;
        if (!step) return;
        ev.preventDefault();
        show((i + step + FLOW.length) % FLOW.length, true);
      });
    });
    fig.append(steps, panel);
    fig.appendChild(h("p", { class: "uw-flow__loop" }, "Checking can send you back to the model, and results lead to the next experiment."));
    mount.replaceWith(fig);
    show(0);
  }

  // =====================================================================
  // Picker: turns the table or list that follows the mount into a row of
  // choices with one detail panel. The text stays in the page's Markdown,
  // so it is written once and is still there without JavaScript. A table
  // gives one choice per row, named by its first cell. A list gives one
  // choice per item, named by the item's bold lead or by data-titles.
  // data-art names a small drawing per choice, and data-ordered numbers
  // the choices.
  // =====================================================================
  function pickArt(key, root) {
    if (key.startsWith("img:")) {
      const box = h("span", { class: "uw-flow__art uw-pick__img" });
      const name = key.slice(4);
      box.appendChild(h("img", { src: `${root}assets/${name}.svg#only-light`, alt: "", loading: "lazy" }));
      box.appendChild(h("img", { src: `${root}assets/${name}-dark.svg#only-dark`, alt: "", loading: "lazy" }));
      return box;
    }
    const svg = el("svg", { class: "uw-flow__art", viewBox: "-60 -40 120 80", "aria-hidden": "true" });
    const R = 24;
    const ringAt = (cx) => el("circle", { cx, r: R, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1 }, svg);
    // Dots on the rim at compass angles (degrees, zero at the top).
    const dots = (cx, degs, color, r = R + 6) => degs.forEach((d) => {
      const a = (d * Math.PI) / 180;
      el("circle", { cx: cx + r * Math.sin(a), cy: -r * Math.cos(a), r: 2.3, fill: color }, svg);
    });
    const arrow = (cx, deg, len, color, w = 1.8) => {
      const a = (deg * Math.PI) / 180, x = cx + len * Math.sin(a), y = -len * Math.cos(a);
      el("path", { d: `M${cx} 0L${x.toFixed(1)} ${y.toFixed(1)}`, stroke: color, "stroke-width": w, "stroke-linecap": "round", fill: "none" }, svg);
      el("circle", { cx: x, cy: y, r: w * 1.1, fill: color }, svg);
    };
    const OBS = "var(--uw-fig-obs)", REF = "var(--uw-fig-ref)", AMB = "var(--uw-fig-amber)", BLUE = "var(--uw-fig-blue)";
    if (key === "directed") {
      ringAt(0); dots(0, [-38, -20, -8, 4, 15, 30, 52], OBS); arrow(0, 3, 17, BLUE);
    } else if (key === "target") {
      ringAt(0); dots(0, [5, 18, 28, 36, 47, 60], OBS); arrow(0, 32, 17, BLUE);
      el("path", { d: `M0 ${-R - 13}L-4 ${-R - 20}H4Z`, fill: AMB }, svg);
    } else if (key === "groups") {
      ringAt(0); dots(0, [-70, -55, -45, -32, -20], REF); dots(0, [22, 35, 46, 58, 72], AMB);
      arrow(0, -45, 16, REF); arrow(0, 46, 16, AMB);
    } else if (key === "spread") {
      ringAt(0); dots(0, [-75, -40, -10, 25, 60, 95], REF); dots(0, [-12, -4, 4, 12, 20], AMB, R + 12);
    } else if (key === "animals") {
      ringAt(0); [-48, -22, -6, 12, 30, 55].forEach((d, i) => arrow(0, d, 13 + (i % 3) * 3, BLUE, 1.3));
    } else if (key === "slope") {
      el("path", { d: "M-40 30V-30M-40 30H44", fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1 }, svg);
      el("path", { d: "M-34 20C-10 16 10 -8 40 -22", fill: "none", stroke: BLUE, "stroke-width": 1.8, "stroke-linecap": "round" }, svg);
      [[-30, 14], [-18, 22], [-8, 8], [4, 4], [14, -14], [26, -10], [36, -26]].forEach((q) => el("circle", { cx: q[0], cy: q[1], r: 2.2, fill: OBS }, svg));
    } else if (key === "book") {
      // An open book: someone starting from the beginning.
      el("path", { d: "M0 -18C-12 -26 -30 -26 -42 -20V22C-30 16 -12 16 0 24C12 16 30 16 42 22V-20C30 -26 12 -26 0 -18Z", fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1.2, "stroke-linejoin": "round" }, svg);
      el("path", { d: "M0 -18V24", fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1.2 }, svg);
      // Lines of text follow the curve of each page.
      [-11, -2].forEach((y) => [-1, 1].forEach((sgn) => el("path", { d: `M${sgn * 35} ${y}Q${sgn * 21} ${y - 6} ${sgn * 7} ${y + 1}`, stroke: REF, "stroke-width": 1.4, "stroke-linecap": "round", fill: "none" }, svg)));
      el("path", { d: "M-35 7Q-21 1 -7 8", stroke: REF, "stroke-width": 1.4, "stroke-linecap": "round", fill: "none" }, svg);
      el("path", { d: "M7 8Q15 3.5 24 4.5", stroke: BLUE, "stroke-width": 1.8, "stroke-linecap": "round", fill: "none" }, svg);
    } else if (key === "agent") {
      // A small robot: the coding agent.
      const AX = "var(--uw-fig-axis)";
      el("path", { d: "M0 -17V-26", stroke: AX, "stroke-width": 1.2, "stroke-linecap": "round", fill: "none" }, svg);
      el("circle", { cx: 0, cy: -29, r: 2.8, fill: AMB }, svg);
      el("rect", { x: -25, y: -17, width: 50, height: 38, rx: 10, fill: "none", stroke: AX, "stroke-width": 1.2 }, svg);
      [-1, 1].forEach((sgn) => {
        el("rect", { x: sgn > 0 ? 25 : -31, y: -4, width: 6, height: 13, rx: 2.5, fill: "none", stroke: AX, "stroke-width": 1.2 }, svg);
        el("circle", { cx: sgn * 10, cy: -2, r: 3.8, fill: BLUE }, svg);
      });
      el("path", { d: "M-8 11H8", stroke: REF, "stroke-width": 2, "stroke-linecap": "round", fill: "none" }, svg);
    } else if (key === "modes") {
      ringAt(0); dots(0, [-20, -8, 4, 16], OBS); dots(0, [160, 172, 184, 196], OBS); dots(0, [80, 265], OBS);
    }
    return svg;
  }
  function pickLab(mount) {
    let src = mount.nextElementSibling;
    if (!src) return;
    const table = src.matches("table") ? src : src.querySelector("table");
    const list = src.matches("ul, ol") ? src : null;
    if (!table && !list) return;
    const root = mount.dataset.root || "";
    const arts = (mount.dataset.art || "").split(",").map((v) => v.trim()).filter(Boolean);
    const titles = (mount.dataset.titles || "").split("|").map((v) => v.trim()).filter(Boolean);
    const ordered = "ordered" in mount.dataset;
    const asButtons = mount.dataset.links === "buttons";
    let items;
    if (table) {
      const heads = [...table.querySelectorAll("thead th")].map((th) => th.textContent.trim());
      items = [...table.querySelectorAll("tbody tr")].map((tr) => {
        const cells = [...tr.children];
        const body = h("dl", { class: "uw-pick__facts" });
        cells.slice(1).forEach((td, k) => { body.appendChild(h("dt", {}, heads[k + 1] || "")); body.appendChild(h("dd", {}, td.innerHTML)); });
        return { title: cells[0].textContent.trim(), body };
      });
    } else {
      items = [...list.children].map((li, k) => {
        const copy = li.cloneNode(true);
        const lead = copy.firstElementChild && copy.firstElementChild.matches("strong") ? copy.firstElementChild : null;
        let title = titles[k] || (lead ? lead.textContent.trim().replace(/\.$/, "") : `Step ${k + 1}`);
        if (lead && !titles[k]) lead.remove();
        // data-links="buttons": the links of an item become a row of buttons
        // under its text. The text ends where the first link starts, and a
        // closing "Next:" label is dropped.
        const first = asButtons ? copy.querySelector("a") : null;
        if (first) {
          const links = [...copy.querySelectorAll("a")];
          let node = first;
          while (node.parentNode !== copy) node = node.parentNode;
          while (node) { const next = node.nextSibling; node.remove(); node = next; }
          const body = h("div", {});
          body.appendChild(h("p", { class: "uw-flow__text" }, copy.innerHTML.replace(/\s*Next:\s*$/, "").trim()));
          const row = h("div", { class: "uw-btn-row" });
          links.forEach((a2) => { const t = a2.textContent.trim(); row.appendChild(h("a", { class: "uw-btn", href: a2.getAttribute("href") }, t.charAt(0).toUpperCase() + t.slice(1))); });
          body.appendChild(row);
          return { title, body };
        }
        return { title, body: h("p", { class: "uw-flow__text" }, copy.innerHTML.trim()) };
      });
    }
    if (items.length < 2) return;
    const uid = "uw-pick-" + Math.random().toString(36).slice(2, 8);
    const fig = h("figure", { class: "uw-flow uw-pick" + (arts.length ? "" : " uw-pick--plain") });
    const steps = h("div", { class: "uw-flow__steps", role: "tablist", "aria-label": mount.dataset.label || "Choices" });
    const panel = h("div", { class: "uw-flow__panel", role: "tabpanel", id: uid, "aria-live": "polite" });
    const tabs = items.map((it, i) => {
      const b = h("button", { class: "uw-flow__step", type: "button", role: "tab", id: `${uid}-${i}`, "aria-controls": uid });
      if (arts[i]) b.appendChild(pickArt(arts[i], root));
      if (ordered) b.appendChild(h("span", { class: "uw-flow__num" }, String(i + 1)));
      const t = h("span", { class: "uw-flow__title" }); t.textContent = it.title; b.appendChild(t);
      steps.appendChild(b);
      return b;
    });
    // Every answer shares one grid cell, so the panel keeps the height of the
    // longest one and nothing moves when the answer changes.
    // data-panel="top" puts the panel above the choices.
    const top = mount.dataset.panel === "top";
    if (top) fig.classList.add("uw-pick--top");
    if (items.length <= 4) steps.style.setProperty("--uw-pick-n", items.length);
    const slides = items.map((it, i) => {
      const head = h("p", { class: "uw-flow__heading" }); head.textContent = (ordered ? `${i + 1}. ` : "") + it.title;
      const d = h("div", { class: "uw-pick__slide" }); d.append(head, it.body); panel.appendChild(d); return d;
    });
    const show = (i, focus) => {
      tabs.forEach((b, j) => { b.setAttribute("aria-selected", j === i ? "true" : "false"); b.tabIndex = j === i ? 0 : -1; });
      panel.setAttribute("aria-labelledby", tabs[i].id);
      slides.forEach((d, j) => { d.classList.toggle("is-shown", j === i); d.setAttribute("aria-hidden", j === i ? "false" : "true"); });
      if (focus) tabs[i].focus();
    };
    tabs.forEach((b, i) => {
      b.addEventListener("click", () => show(i));
      b.addEventListener("keydown", (ev) => {
        const step = ev.key === "ArrowRight" || ev.key === "ArrowDown" ? 1 : ev.key === "ArrowLeft" || ev.key === "ArrowUp" ? -1 : 0;
        if (!step) return;
        ev.preventDefault();
        show((i + step + items.length) % items.length, true);
      });
    });
    if (top) fig.append(panel, steps); else fig.append(steps, panel);
    src.hidden = true;
    src.classList.add("uw-pick__source");
    mount.replaceWith(fig);
    show(0);
  }

  // Copyable boxes: every code box on the site (citations, install
  // commands, snippets, notebook inputs) copies its text on a click or tap
  // anywhere on the box, and a "Copied" label springs in and fades to
  // confirm it. Notebook outputs and boxes marked .no-copy are left alone.
  function copyBoxes() {
    document.querySelectorAll(".md-content .md-typeset pre").forEach((pre) => {
      if (pre.dataset.uwCopy) return;
      if (pre.closest(".no-copy, .jp-OutputArea, .jp-OutputArea-output, .uw-lab, .uw-lab-mount, .mermaid")) return;
      const code = pre.querySelector("code");
      const text = () => (code || pre).innerText.replace(/\n$/, "");
      // Not text(): innerText lays the page out again for every box.
      if (!(code || pre).textContent.trim()) return;
      pre.dataset.uwCopy = "1";
      pre.classList.add("uw-cite");
      pre.tabIndex = 0;
      // A button hides the buttons inside it from screen readers, so a box
      // with helper names in it (helper-source.js) is a group instead.
      pre.setAttribute("role", pre.querySelector(".uw-src-ref") ? "group" : "button");
      const isCite = pre.closest(".tabbed-set") && /(Plain text|BibTeX|RIS)/.test(
        (pre.closest(".tabbed-set").querySelector(".tabbed-labels") || {}).textContent || "");
      pre.setAttribute("aria-label", isCite ? "Copy this citation" : "Copy this code");
      const badge = h("span", { class: "uw-cite__badge", "aria-live": "polite" });
      pre.appendChild(badge);
      let timer = 0;
      const confirm = () => {
        badge.textContent = "Copied";
        pre.classList.remove("is-copied");
        void pre.offsetWidth;
        pre.classList.add("is-copied");
        clearTimeout(timer);
        timer = setTimeout(() => { pre.classList.remove("is-copied"); badge.textContent = ""; }, 1600);
      };
      const fallback = (value) => {
        const area = document.createElement("textarea");
        area.value = value;
        area.setAttribute("readonly", "");
        area.style.position = "fixed";
        area.style.opacity = "0";
        document.body.appendChild(area);
        area.select();
        let ok = false;
        try { ok = document.execCommand("copy"); } catch (err) { ok = false; }
        area.remove();
        if (ok) confirm();
      };
      const copy = () => {
        const value = text().replace(/Copied$/, "");
        if (navigator.clipboard && navigator.clipboard.writeText) {
          navigator.clipboard.writeText(value).then(confirm, () => fallback(value));
        } else fallback(value);
      };
      pre.addEventListener("click", (ev) => {
        if (ev.target.closest(".md-clipboard")) { confirm(); return; }   // Material's own button copies
        if (ev.target.closest("a, .uw-src-ref")) return;                 // a link or helper name inside the box
        if (String(window.getSelection()) !== "") return;                // the reader is selecting text
        copy();
      });
      pre.addEventListener("keydown", (ev) => {
        if (ev.target !== pre || (ev.key !== "Enter" && ev.key !== " ")) return;
        ev.preventDefault();
        copy();
      });
    });
  }

  const LABS = { hero, resultant: resultantLab, vonmises: vonMisesLab, window: windowLab, workflow: workflowLab, pick: pickLab };
  // Files with more figures, loaded in order by a page that needs them.
  const asked = {};
  const load = (file) => (asked[file] = asked[file] || new Promise((done) => {
    const s = h("script", { src: SELF.replace("circle-lab.js", file) });
    s.addEventListener("load", done);
    document.head.appendChild(s);
  }));
  function mountLabs() {
    document.querySelectorAll(".uw-lab-mount[data-lab]").forEach((m) => {
      const fn = LABS[m.dataset.lab];
      if (fn) { try { fn(m); } catch (err) { console.error("[unwrap lab]", err); } }
      else if (SELF) load("lessons.js").then(() => { if (m.dataset.lab.startsWith("study-")) load("studies.js"); });
    });
  }
  // What lessons.js and studies.js use from this file. They add their figures
  // with register().
  window.uwLab = {
    // The folder with the data of the example studies.
    data: SELF ? new URL("../../assets/explorers/", SELF).href : "",
    TAU, deg, rad, wrapPi, bearing, fmtDeg, fmtSigned, logI0, A1, vmDensity, vmQuantiles, vmSample, mulberry, resultant,
    P, el, h, ringPath, ringArea, compass, svgPoint, readouts, shell, slider,
    register(labs) { Object.assign(LABS, labs); mountLabs(); },
  };
  function mountAll() {
    try { copyBoxes(); } catch (err) { console.error("[unwrap copy]", err); }
    if (!M()) { document.documentElement.removeAttribute("data-uw-brand"); return; }
    mountLabs();
    try { headerBrand(); } catch (err) { console.error("[unwrap header]", err); document.documentElement.removeAttribute("data-uw-brand"); }
  }
  if (window.document$ && window.document$.subscribe) window.document$.subscribe(mountAll);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", mountAll);
  else mountAll();
})();
