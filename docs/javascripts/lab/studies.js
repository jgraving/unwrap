/* The interactive example studies, one at the end of a section of each study
   page (website/hooks/notebook_opening.py). circle-lab.js loads this file
   after lessons.js, on a page that has one of these mounts:
     data-lab="study-beetles"   the dung beetle study
     data-lab="study-bats"      the bat homing study
     data-lab="study-locusts"   the locust marching study
     data-lab="study-bears"     the bear activity study

   The figures show the saved posterior of each study. Its means and
   intervals are in docs/assets/explorers/, written from all draws by
   website/diagrams/export_explorers.py. Only the locust figure calculates
   its own, from 1,000 of the draws, because order and density can take any
   value. tests/test_docs_studies.py checks both against the study pages. */
(() => {
  const U = window.uwLab;
  if (!U || !U.parts) return;
  const { TAU, deg, rad, wrapPi, fmtDeg, fmtSigned, logI0, A1, vmQuantiles, mulberry, P, el, h, compass, ringPath, svgPoint, readouts, shell, slider } = U;
  const { clamp, text, clear, button, row, minus, keyed, glide, ringFn, tasks, ringHandle } = U.parts;
  const { softplus } = U.math;
  const M = () => window.uwMotion;

  // ====================================================================
  // Shared pieces
  // ====================================================================
  const BLUE = "var(--uw-fig-blue)", AMBER = "var(--uw-fig-amber)", OBS = "var(--uw-fig-obs)", REF = "var(--uw-fig-ref)";
  const UNIFORM = 1 / TAU;

  // Buttons of which one is pressed. Each option is a key, a label and, if it has one, an icon.
  function choice(options, value, onPick) {
    const all = options.map(([key, label, icon]) => { const b = button(label, () => { set(key); onPick(key); }); if (icon) b.insertAdjacentHTML("afterbegin", icon); b.dataset.key = key; return b; });
    const set = (v) => all.forEach((b) => b.setAttribute("aria-pressed", b.dataset.key === String(v)));
    set(value);
    return { box: row(...all), set };
  }
  // The band between two curves round a ring of radius r0.
  function ringBand(low, high, r0, scale, at = P, n = 240) {
    let out = "", back = "";
    for (let i = 0; i <= n; i++) {
      const a = (TAU * i) / n, [x1, y1] = at(a, r0 + scale * high(a)), [x2, y2] = at(a, r0 + scale * low(a));
      out += `${i ? "L" : "M"}${x1.toFixed(1)} ${y1.toFixed(1)}`; back = `L${x2.toFixed(1)} ${y2.toFixed(1)}${back}`;
    }
    return `${out}${back}Z`;
  }
  // Whether a figure is as narrow as on a phone, where wide drawings get a
  // smaller drawing area so that their text stays readable.
  const narrow = (lab) => lab.clientWidth > 0 && lab.clientWidth < 520;
  // A mean with its interval, for bearings in degrees and for other numbers.
  const arc = ([m, lo, hi]) => `${fmtDeg(rad(m))} [${fmtDeg(rad(lo))}, ${fmtDeg(rad(hi))}]`;
  // The same for a signed angle, with an interval that does not jump at 180°.
  const turn = ([m, lo, hi]) => { const near = (v) => Math.round(m + deg(wrapPi(rad(v - m)))); return minus(`${Math.round(m)}° [${near(lo)}°, ${near(hi)}°]`); };
  // The estimates of a figure as text, closed until the reader asks for them.
  function estimates(defs, title = "Show the numbers (posterior mean and 90% HDI)") {
    const ro = readouts(defs), box = h("details", { class: "uw-own" });
    box.append(h("summary", {}, title), ro.wrap);
    return { out: ro.out, wrap: box };
  }
  const span = ([m, lo, hi], d = 2) => `${m.toFixed(d)} [${lo.toFixed(d)}, ${hi.toFixed(d)}]`;
  const line = (v, X, Y) => v.map((y, i) => `${i ? "L" : "M"}${X(i).toFixed(1)} ${Y(y).toFixed(1)}`).join("");

  /* A figure that fetches its data when the reader gets near it. */
  const store = {};
  const study = (name, build) => (mount) => {
    if (mount.dataset.ready) return;
    mount.dataset.ready = "1";
    const start = () => {
      store[name] = store[name] || fetch(`${U.data}${name}.json`).then((r) => { if (!r.ok) throw new Error(`${r.status}`); return r.json(); });
      store[name].then((data) => { if (mount.isConnected) build(mount, data); }).catch((err) => {
        delete store[name];
        console.error("[unwrap study]", err);
        mount.classList.add("uw-lab-mount--failed");
        mount.textContent = "The data of this figure could not be loaded. Reload the page to try again.";
      });
    };
    if (!("IntersectionObserver" in window)) { start(); return; }
    const io = new IntersectionObserver((seen) => { if (seen.some((e) => e.isIntersecting)) { io.disconnect(); start(); } }, { rootMargin: "1000px 0px" });
    io.observe(mount);
  };

  // ====================================================================
  // Beetles: one individual at a time, with the light off and on
  // ====================================================================
  // The floodlight of the study's figure, a ring with five rays.
  const wheel = (on) => `<circle r="7.5" fill="none" stroke="${on ? AMBER : REF}" stroke-width="5" stroke-dasharray="7.6 1.82"/><circle r="3" fill="${on ? "#fff" : "none"}" stroke="${on ? OBS : REF}" stroke-width="1"/>`;
  const wheelIcon = (on) => `<svg class="uw-icon" viewBox="-11 -11 22 22" aria-hidden="true">${wheel(on)}</svg>`;

  function beetles(mount, data) {
    const { lab, body } = shell(mount, {
      title: "Ten beetles and a floodlight",
      hint: "Choose a beetle, and compare its exits with the light off and on. Dots are its observed exit directions, and the curves are what the model expects from it, with a 90% HDI. Population level is the prediction for a new beetle from the same population, based on the fit to all ten.",
    });
    body.classList.add("uw-lab__body--two");
    lab.classList.add("uw-lab--study");
    const R0 = 1, SC = 0.85, RIM = 2.15, N = data.individuals.length, LIGHTS = ["off", "on"], TINT = { off: BLUE, on: AMBER };
    let light = "both", who = data.individuals.findIndex((b) => Math.abs(b.rotation[0]) < 90 && Math.abs(b.rotation[0]) > 45), picked = false, seed = 1, sim = { off: [], on: [] };
    const seen = {}, visible = (l) => light === "both" || light === l, none = () => { sim = { off: [], on: [] }; };

    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    const lights = choice([["both", "Both", wheelIcon(false) + wheelIcon(true)], ["off", "Light off", wheelIcon(false)], ["on", "Light on", wheelIcon(true)]], light, (v) => { light = v; seen[v] = true; update(); });
    const svg = el("svg", { viewBox: "-250 -250 500 500", role: "img", "aria-label": "Observed directions of the chosen beetle and the density that the model predicts, by compass bearing, with the light off and on" }), g = el("g", {}, svg);
    const layer = {};
    LIGHTS.forEach((l) => { layer[l] = { band: el("path", { fill: TINT[l], "fill-opacity": 0.28 }, g) }; });
    compass(g, R0, true, 15);
    LIGHTS.forEach((l) => { layer[l].curve = el("path", { fill: "none", stroke: TINT[l], "stroke-width": 2.6 }, g); });
    const [lx, ly] = P(rad(data.floodlight), 2.38), lamp = el("g", { transform: `translate(${lx} ${ly}) scale(1.7)` }, g);
    LIGHTS.forEach((l) => { layer[l].arrow = el("line", { x1: 0, y1: 0, stroke: TINT[l], "stroke-width": 4.5, "stroke-linecap": "round" }, g); });
    LIGHTS.forEach((l) => { layer[l].dots = el("g", {}, g); });
    const key = h("p", { class: "uw-key" });
    left.append(lights.box, svg, key);

    right.appendChild(h("p", { class: "uw-pane__title" }, "Choose a beetle, or the population"));
    const grid = h("div", { class: "uw-animals" });
    const minis = data.individuals.map((b, i) => {
      const btn = h("button", { class: "uw-animal", type: "button", "aria-label": `Beetle ${b.name}` }), s = el("svg", { viewBox: "-60 -60 120 120", "aria-hidden": "true" }, btn);
      el("circle", { r: 46, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1.4 }, s);
      const ln = Object.fromEntries(LIGHTS.map((l) => [l, el("line", { x1: 0, y1: 0, stroke: TINT[l], "stroke-width": 6, "stroke-linecap": "round" }, s)]));
      btn.appendChild(h("span", {}, b.name));
      btn.addEventListener("click", () => { who = i; picked = true; none(); update(); });
      grid.appendChild(btn);
      return { btn, ln };
    });
    const newB = button("Population level", () => { who = -1; none(); update(); });
    const ro = estimates([["mu-off", "Mean direction, light off"], ["mu-on", "Mean direction, light on"], ["k-off", "Concentration, light off"], ["k-on", "Concentration, light on"], ["rot", "Rotation from light off to on", "key"], ["R-off", "Mean resultant length between beetles, light off"], ["R-on", "Mean resultant length between beetles, light on"]]);
    right.append(grid, row(newB, button("Simulate ten exits", () => { seed++; simulate(); update(); })), ro.wrap);
    body.append(left, right);

    const dens = (l) => (who < 0 ? data.population[l] : data.individuals[who][l]).density;
    function simulate() {
      const r = mulberry(seed * 104729);
      LIGHTS.forEach((l) => {
        const d = dens(l).mean, total = d.reduce((a, b) => a + b, 0);
        sim[l] = Array.from({ length: 10 }, () => { let u = r() * total, i = 0; while (u > d[i] && i < d.length - 1) u -= d[i++]; return -Math.PI + ((i + r() - 0.5) * TAU) / d.length; });
      });
    }
    const check = tasks(lab, [
      { text: "Does the floodlight attract the beetles? Compare light off with light on.", test: () => seen.off && seen.on, why: "Yes. With the light off, each of the ten beetles keeps to a direction of its own, and these directions are spread round the compass. With the light on, nearly all of them go toward the floodlight." },
      { text: "Is a beetle less precise when the light changes its direction? Find one that the light rotated by more than 150°.", test: () => picked && who >= 0 && Math.abs(data.individuals[who].rotation[0]) > 150, why: "No. This beetle went almost directly away from the floodlight before, and it repeats its new direction about as consistently as the old one. The light changed where it goes, not how precisely it goes there." },
      { text: "Could you predict where a new beetle goes? Choose the population level.", test: () => who < 0, why: "Only with the light on. With the light off, the beetles share no direction, so a new beetle could go anywhere. The model expects it to repeat one direction, but cannot say which." },
    ]);
    const swing = glide(new Float64Array(4 * (N + 1)), (v) => {
      const put = (n, i, f = 1) => { n.setAttribute("x2", (v[2 * i] * f).toFixed(2)); n.setAttribute("y2", (v[2 * i + 1] * f).toFixed(2)); };
      LIGHTS.forEach((l, k) => { minis.forEach((m, i) => put(m.ln[l], k * (N + 1) + i, 0.42)); put(layer[l].arrow, k * (N + 1) + N); });
    });
    const shape = glide(new Float64Array(1080).fill(UNIFORM), (v) => LIGHTS.forEach((l, k) => {
      const f = [0, 1, 2].map((j) => ringFn(v.slice(k * 540 + j * 180, k * 540 + (j + 1) * 180)));
      layer[l].curve.setAttribute("d", ringPath(f[0], R0, SC)); layer[l].band.setAttribute("d", ringBand(f[1], f[2], R0, SC));
    }));
    function update(first) {
      const one = who < 0 ? null : data.individuals[who], tip = (o) => P(rad(o.direction[0]), o.length[0]);
      // A new beetle has no expected direction without the light.
      const pop = (o) => (o.direction ? P(rad(o.direction[0]), o.between[0] * o.within[0]) : [0, 0]);
      swing.set(LIGHTS.flatMap((l) => [...data.individuals.flatMap((b) => tip(b[l])), ...(one ? tip(one[l]) : pop(data.population[l]))]), first);
      shape.set(LIGHTS.flatMap((l) => { const d = dens(l); return [...d.mean, ...d.low, ...d.high]; }), first);
      lamp.innerHTML = wheel(light !== "off");
      const stack = {};
      LIGHTS.forEach((l) => {
        const y = layer[l], on = visible(l);
        [y.band, y.curve, y.arrow, y.dots, ...minis.map((m) => m.ln[l])].forEach((n) => { n.style.display = on ? "" : "none"; });
        clear(y.dots);
        if (!on) return;
        (one ? one[l].headings : []).forEach((a) => { const n = (stack[a] = (stack[a] || 0) + 1), [cx, cy] = P(rad(a), RIM - (n - 1) * 0.11); el("circle", { cx, cy, r: 5.2, fill: TINT[l] }, y.dots); });
        sim[l].forEach((a) => { const [cx, cy] = P(a, 0.9); el("circle", { cx, cy, r: 4.6, fill: "none", stroke: TINT[l], "stroke-width": 2 }, y.dots); });
      });
      minis.forEach((m, i) => m.btn.setAttribute("aria-pressed", i === who));
      newB.setAttribute("aria-pressed", who < 0);
      LIGHTS.forEach((l) => {
        const o = one ? one[l] : data.population[l];
        ro.out[`mu-${l}`].textContent = o.direction ? arc(o.direction) : "any direction";
        ro.out[`k-${l}`].textContent = span(o.concentration, 1);
      });
      ro.out.rot.textContent = one ? turn(one.rotation) : "–";
      ro.out["R-off"].textContent = "0"; ro.out["R-on"].textContent = span(data.population.on.between);
      key.innerHTML = keyed(`${visible("off") ? '<span class="uw-key__line"></span>light off ' : ""}${visible("on") ? '<span class="uw-key__line uw-key__line--amber"></span>light on ' : ""}${one ? '<span class="uw-key__dot uw-key__dot--obs"></span>observed ' : ""}${sim.off.length ? '<span class="uw-key__dot uw-key__dot--open"></span>simulated ' : ""}`) + `<span class="uw-key__item">${wheelIcon(light !== "off")} floodlight</span> Each arrow is a mean direction, and it is longer when the exits agree more closely.`;
      check();
    }
    update(true);
  }

  // ====================================================================
  // Bats: where along a flight do the headings point to the goal?
  // ====================================================================
  // The senses that a bat could use: sight, the magnetic compass, smell and hearing.
  const SENSES = [
    '<path d="M2 12c5-8 15-8 20 0-5 8-15 8-20 0Z"/><circle cx="12" cy="12" r="3"/>',
    '<circle cx="12" cy="12" r="9.5"/><path d="M16.5 7.5 14 14l-6.500 2.500L10 10Z"/>',
    '<path d="M12 3c0 5-5 9-5 13 0 2 2 3 3.500 2 1 2 4 2 5 0 2 1 3-1 2-3"/>',
    '<path d="M6 10a6 6 0 1 1 12 0c0 5-5 5-5 9a3 3 0 0 1-6 0M9.500 10a2.500 2.500 0 1 1 5 0c0 2-2.500 2-2.500 4"/>',
  ];
  function bats(mount, data) {
    const { lab, body } = shell(mount, {
      title: "Follow one flight",
      hint: "Each flight is cut into steps of 20 m. The color of a step is its posterior directedness: how well its bearing agrees with directed flight rather than with a uniform distribution.",
    });
    body.classList.add("uw-lab__body--two");
    lab.classList.add("uw-lab--study");
    const R0 = 1, SC = 0.95, NB = 24, W = narrow(lab) ? 380 : 720, H = 210, pad = { l: 46, r: 14, t: 16, b: 40 };
    const points = (flat) => { let x = 0, y = 0; const out = []; for (let i = 0; i < flat.length; i += 2) { x += flat[i]; y += flat[i + 1]; out.push([x, y]); } return out; };
    const lake = points(data.lake), B = data.individuals, tracks = new Map();
    let who = B.findIndex((b) => b.name === "7599"), at = 0, shown = false, playing = false;
    if (who < 0) who = 0;
    const color = (p) => `color-mix(in srgb, ${BLUE} ${p}%, ${AMBER})`;

    const top = h("div", { class: "uw-pane uw-pane--full" }), id = "uw-bat-" + Math.random().toString(36).slice(2, 8);
    // The flights to choose from, by treatment and by goal.
    const pick = h("select", { id, class: "uw-select" });
    let treat = -1, goal = "both", order = [];
    const fits = (b, k = treat) => (k < 0 || b.treatment === k) && (goal === "both" || b.goal === goal);
    const groups = h("div", { class: "uw-animals uw-groups", role: "group", "aria-label": "Treatment" });
    const cards = [-1, ...data.treatments.keys()].map((k) => {
      const t = data.treatments[k], btn = h("button", { class: "uw-animal", type: "button" }), s = el("svg", { viewBox: "-60 -60 120 96", "aria-hidden": "true" }, btn);
      (t ? [t] : data.treatments).forEach((o) => el("path", { d: ringPath(ringFn(o.density), 0.3, 0.28), fill: "none", stroke: BLUE, "stroke-width": t ? 3 : 1.6 }, s));
      el("circle", { r: 30, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1 }, s);
      btn.appendChild(h("span", {}, t ? t.name : "All"));
      // Each treatment takes away one more sense.
      if (t) btn.insertAdjacentHTML("beforeend", `<span class="uw-senses" aria-hidden="true">${SENSES.map((d, q) => `<svg viewBox="0 0 24 24"${q < k ? ' class="is-lost"' : ""}>${d}</svg>`).join("")}</span>`);
      const count = h("span", { class: "uw-groups__count" }); btn.appendChild(count);
      btn.addEventListener("click", () => { treat = k; filter(); });
      groups.appendChild(btn);
      return { k, btn, count };
    });
    const goals = choice([["both", "Both goals"], ["roost", "To the roost"], ["lake", "To the lake"]], goal, (v) => { goal = v; filter(); });
    function list() {
      clear(pick);
      data.treatments.forEach((t, k) => {
        const mine = B.map((b, i) => i).filter((i) => B[i].treatment === k && fits(B[i]));
        if (!mine.length) return;
        const grp = h("optgroup", { label: t.name });
        mine.forEach((i) => grp.appendChild(h("option", { value: i }, `Bat ${B[i].name}, to the ${B[i].goal}`)));
        pick.appendChild(grp);
      });
      order = [...pick.querySelectorAll("option")].map((o) => +o.value);
      cards.forEach(({ k, btn, count }) => { btn.setAttribute("aria-pressed", k === treat); count.textContent = `${B.filter((b) => fits(b, k)).length} bats`; });
    }
    function filter() { list(); if (order.includes(who)) pick.value = who; else go(order[0]); }
    list();
    const go = (i) => { who = i; pick.value = i; at = B[i].directed.length - 1; shown = playing = false; guessed = null; fresh(); };
    const hop = (d) => go(order[(order.indexOf(who) + d + order.length) % order.length]);
    pick.addEventListener("change", () => go(+pick.value));
    const bar = row(h("label", { for: id, class: "uw-select__label" }, "Flight"), pick, button("Previous", () => hop(-1)), button("Next", () => hop(1)));
    bar.classList.add("uw-select__row");
    top.append(h("p", { class: "uw-pane__title" }, "Choose a treatment and a goal"), groups, h("p", { class: "uw-key" }, "Each ring shows the headings of a typical bat relative to its goal, at the top. Faded senses were taken away: sight, magnetic compass and smell."), goals.box, bar);

    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    left.appendChild(h("p", { class: "uw-pane__title" }, "The flight, north up"));
    const map = el("svg", { viewBox: "0 0 400 400", class: "uw-clip", role: "img", "aria-label": "Map of the flight, colored by directedness, with the goal" });
    const water = el("path", { fill: REF, "fill-opacity": 0.3, stroke: REF, "stroke-width": 1 }, map), goalG = el("g", {}, map), hole = el("path", { fill: "none", stroke: REF, "stroke-width": 1.6, "stroke-dasharray": "2 5" }, map), rest = el("path", { fill: "none", stroke: REF, "stroke-width": 1.2, "stroke-opacity": 0.8 }, map), pathG = el("g", { fill: "none", "stroke-width": 3.6, "stroke-linecap": "round" }, map);
    const startD = el("circle", { r: 5, fill: "var(--uw-surface-c-low)", stroke: OBS, "stroke-width": 2 }, map), onsetG = el("g", {}, map), here = el("circle", { r: 7, fill: OBS, stroke: "var(--uw-surface-c-low)", "stroke-width": 2 }, map), scaleG = el("g", {}, map);
    left.appendChild(map);
    const mapKey = h("p", { class: "uw-key" });
    left.appendChild(mapKey);
    right.appendChild(h("p", { class: "uw-pane__title" }, "Bearings relative to the goal (0°)"));
    const ring = el("svg", { viewBox: "-245 -245 490 490", role: "img", "aria-label": "Bearings of the steps so far relative to the goal, and the density that the model fits to the whole flight" }), g = el("g", {}, ring);
    const bars = el("path", { fill: OBS, "fill-opacity": 0.3 }, g), band = el("path", { fill: BLUE, "fill-opacity": 0.25 }, g);
    compass(g, R0, false);
    [[0, "0°"], [90, "90°"], [180, "180°"], [270, "−90°"]].forEach(([d, t]) => text(g, ...P(rad(d), 0.74), t, { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 15 }));
    const curve = el("path", { fill: "none", stroke: BLUE, "stroke-width": 2.6 }, g), ray = el("line", { "stroke-width": 5, "stroke-linecap": "round" }, g);
    right.append(ring, h("p", { class: "uw-key" }, keyed('<span class="uw-key__bar" style="background:var(--uw-fig-obs);opacity:.35"></span>observed so far <span class="uw-key__line"></span>model of the whole flight')));

    const low = h("div", { class: "uw-pane uw-pane--full" });
    low.appendChild(h("p", { class: "uw-pane__title" }, "Cumulative directedness, the running sum of the log odds"));
    const plot = el("svg", { viewBox: `0 0 ${W} ${H}`, class: "uw-stage--pan", role: "img", "aria-label": "Running sum of the evidence for directed flight along the flight" });
    const axis = el("g", {}, plot), onsetBars = el("path", { fill: BLUE, "fill-opacity": 0.75 }, plot), cumBand = el("path", { fill: OBS, "fill-opacity": 0.18 }, plot), cum = el("path", { fill: "none", stroke: OBS, "stroke-width": 2.4, "stroke-linejoin": "round" }, plot), mark = el("line", { y1: pad.t, y2: H - pad.b, stroke: "var(--uw-primary)", "stroke-width": 2 }, plot);
    const pos = slider({ label: "Position along the flight", min: 0, max: 1, step: 1, value: 0, fmt: (v) => `${(v * data.stepLength / 1000).toFixed(2)} km`, onInput: (v) => { at = v; if (xy.length) draw(); } });
    const seek = (v) => { playing = false; guessed = v; pos.set(v); };
    pos.input.addEventListener("input", () => { playing = false; guessed = +pos.input.value; });
    const show = button("Show the model's onset", () => { shown = !shown; draw(); });
    const plotKey = h("p", { class: "uw-key" }, keyed('<span class="uw-key__line uw-key__line--obs"></span>posterior mean <span class="uw-key__bar" style="background:var(--uw-fig-obs);opacity:.25"></span>90% HDI'));
    low.append(plot, plotKey, pos.box, row(button("Play the flight", () => { if (M().reduced()) return; playing = true; at = 0; raf.kick(); }, true), show));
    const say = h("p", { class: "uw-lab__hint", "aria-live": "polite" });
    low.appendChild(say);
    const ro = estimates([["w", "Mixture weight, p(directed)", "key"], ["k", "Concentration"], ["mu", "Mean direction"], ["now", "Directedness of this step"]]);
    low.appendChild(ro.wrap);
    body.append(top, left, right, low);

    let xy = [], Q = null, X = null, guessed = null;
    const best = () => B[who].onset.reduce((a, b) => (b[1] > a[1] ? b : a));
    const km = (i) => `${((i * data.stepLength) / 1000).toFixed(1)} km`;
    const check = tasks(lab, [
      { text: "Where does directed flight start? Move the slider to your answer, and then show the model's.", test: () => shown && guessed !== null, why: () => `You said ${km(guessed)}, and the most probable onset is at ${km(best()[0])}. It lies where the cumulative directedness is lowest: before it, most steps count against directed flight, and after it, most count for it.` },
      { text: "Bat 7547 flies toward its goal, turns back, and then approaches again. Which approach does the model count as the start of directed flight? Open its flight and show the onset.", test: () => B[who].name === "7547" && shown, why: "The second one. This change point allows a single switch from undirected to directed flight, and the undirected steps before the second turn outweigh the first approach." },
      { text: "Can the model tell from a single step whether a bat is heading for its goal? Open bat 7736, whose bearings are widely spread.", test: () => B[who].name === "7736", why: "Hardly. The concentration of this bat is low, so most of its steps fit directed and undirected flight about equally well. The cumulative directedness still rises in the second half, because many small differences add up." },
    ]);
    const shape = glide(new Float64Array(360).fill(UNIFORM), (v) => {
      const f = [0, 1, 2].map((j) => ringFn(v.slice(j * 120, (j + 1) * 120)));
      curve.setAttribute("d", ringPath(f[0], R0, SC)); band.setAttribute("d", ringBand(f[1], f[2], R0, SC));
    });
    const raf = M().loop((dt) => {
      if (!playing) return false;
      const n = B[who].directed.length - 1;
      at = Math.min(n, at + dt * Math.max(20, n / 7));
      const exact = at;
      pos.set(Math.round(at)); at = exact;
      if (at >= n) playing = false;
      return playing;
    });
    const point = (e) => seek(clamp(Math.round(((svgPoint(plot, e).x * 100 - pad.l) / (W - pad.l - pad.r)) * (xy.length - 1)), 0, xy.length - 1));
    let held = false;
    plot.addEventListener("pointerdown", (e) => { held = true; point(e); });
    plot.addEventListener("pointermove", (e) => { if (held) point(e); });
    ["pointerup", "pointerleave", "pointercancel"].forEach((t) => plot.addEventListener(t, () => { held = false; }));

    // A new flight: the map, the curves and everything that stays still.
    function fresh() {
      const b = B[who], n = b.directed.length;
      if (!tracks.has(who)) tracks.set(who, points(b.track));
      xy = tracks.get(who);
      const frame = b.goal === "roost" ? [...xy, [0, 0]] : xy, xs = frame.map((p) => p[0]), ys = frame.map((p) => p[1]);
      const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys), z = 350 / Math.max(x1 - x0, y1 - y0);
      Q = ([x, y]) => [200 + (x - (x0 + x1) / 2) * z, 200 - (y - (y0 + y1) / 2) * z];
      const trace = (pts) => pts.map((p, i) => { const [x, y] = Q(p); return `${i ? "L" : "M"}${x.toFixed(1)} ${y.toFixed(1)}`; }).join("");
      water.setAttribute("d", `${trace(lake)}Z`);
      const gaps = new Set(b.gaps);
      hole.setAttribute("d", b.gaps.filter((i) => i).map((i) => trace([xy[i - 1], xy[i]])).join(""));
      rest.setAttribute("d", xy.map((p, i) => { const [x, y] = Q(p); return `${i && !gaps.has(i) ? "L" : "M"}${x.toFixed(1)} ${y.toFixed(1)}`; }).join(""));
      clear(goalG); clear(scaleG); clear(onsetG); clear(pathG);
      if (b.goal === "roost") { const [x, y] = Q([0, 0]); el("path", { d: `M${x} ${y - 9}l8 15h-16Z`, fill: "var(--uw-primary)" }, goalG); }
      mapKey.innerHTML = keyed('<span class="uw-key__dot uw-key__dot--amber"></span>undirected <span class="uw-key__dot uw-key__dot--blue"></span>directed <span class="uw-key__dot uw-key__dot--open"></span>first position <span class="uw-key__line uw-key__line--dash"></span>not recorded ')
        + (b.goal === "roost" ? '<span class="uw-key__item"><svg class="uw-icon" viewBox="0 0 18 17" aria-hidden="true"><path d="M9 1l8 15H1Z" fill="var(--uw-primary)"/></svg> roost, the goal</span> ' : "")
        + `<span class="uw-key__item"><span class="uw-key__bar" style="background:var(--uw-fig-ref);opacity:.45"></span>lake${b.goal === "lake" ? ", the goal" : ""}</span>`;
      const unit = [5000, 2000, 1000, 500, 200].find((u) => u * z < 150) || 100;
      el("path", { d: `M12 388h${unit * z}`, stroke: OBS, "stroke-width": 2.5 }, scaleG);
      text(scaleG, 12, 381, unit >= 1000 ? `${unit / 1000} km` : `${unit} m`, { "font-size": 13 });
      const [sx, sy] = Q(xy[0]); startD.setAttribute("cx", sx); startD.setAttribute("cy", sy);
      // Steps of similar directedness share one path.
      const groups = {};
      for (let i = 1; i < n; i++) { if (b.directed[i] === null) continue; (groups[Math.round(b.directed[i] / 10) * 10] ||= []).push(i); }
      pathG.parts = Object.entries(groups).map(([p, list]) => ({ list, node: el("path", { style: `stroke:${color(p)}` }, pathG) }));
      b.onset.filter((o) => o[1] >= 0.02).forEach(([i, p]) => { const [cx, cy] = Q(xy[i]); el("circle", { cx, cy, r: 5 + 9 * Math.sqrt(p), fill: "none", stroke: "var(--uw-primary)", "stroke-width": 2 }, onsetG); });
      const ev = b.evidence, lo = Math.min(0, ...ev.low), hi = Math.max(0, ...ev.high), Y = (v) => H - pad.b - ((v - lo) / (hi - lo || 1)) * (H - pad.t - pad.b);
      X = (i) => pad.l + (i / (n - 1)) * (W - pad.l - pad.r);
      clear(axis);
      el("line", { x1: pad.l, x2: W - pad.r, y1: Y(0), y2: Y(0), stroke: "var(--uw-fig-axis)", "stroke-width": 0.8 }, axis);
      text(axis, pad.l - 6, Y(0), "0", { "text-anchor": "end", "dominant-baseline": "middle" });
      if (Y(0) - Y(hi) > 18) text(axis, pad.l - 6, Y(hi), Math.round(hi), { "text-anchor": "end", "dominant-baseline": "middle" });
      if (Y(lo) - Y(0) > 18) text(axis, pad.l - 6, Y(lo), minus(String(Math.round(lo))), { "text-anchor": "end", "dominant-baseline": "middle" });
      const len = ((n - 1) * data.stepLength) / 1000, tick = [0.25, 0.5, 1, 2, 5].find((t) => len / t <= (W < 500 ? 5 : 7)) || 5;
      for (let t = 0; t <= len; t += tick) text(axis, X((t * 1000) / data.stepLength), H - pad.b + 18, t, { "text-anchor": "middle" });
      text(axis, (pad.l + W - pad.r) / 2, H - 4, "Distance flown (km)", { "text-anchor": "middle" });
      cum.setAttribute("d", line(ev.mean, X, Y));
      cumBand.setAttribute("d", `${line(ev.high, X, Y)}${ev.low.map((y, i) => `L${X(i).toFixed(1)} ${Y(y).toFixed(1)}`).reverse().join("")}Z`);
      const peak = best()[1], bw = Math.max(1.5, ((W - pad.l - pad.r) / n) * 0.8);
      onsetBars.setAttribute("d", b.onset.map(([i, p]) => `M${(X(i) - bw / 2).toFixed(1)} ${H - pad.b}v${(-(p / peak) * (H - pad.t - pad.b) * 0.8).toFixed(1)}h${bw.toFixed(1)}V${H - pad.b}Z`).join(""));
      shape.set([...b.density.mean, ...b.density.low, ...b.density.high]);
      ro.out.w.textContent = span(b.weight); ro.out.k.textContent = span(b.concentration, 1); ro.out.mu.textContent = turn(b.direction);
      pos.input.max = n - 1;
      pos.set(at);
    }
    function draw() {
      const b = B[who], n = b.directed.length, i = clamp(Math.round(at), 0, n - 1), gaps = new Set(b.gaps);
      (pathG.parts || []).forEach(({ list, node }) => node.setAttribute("d", list.filter((j) => j <= i && !gaps.has(j)).map((j) => { const [x1, y1] = Q(xy[j - 1]), [x2, y2] = Q(xy[j]); return `M${x1.toFixed(1)} ${y1.toFixed(1)}L${x2.toFixed(1)} ${y2.toFixed(1)}`; }).join("")));
      const [cx, cy] = Q(xy[i]); here.setAttribute("cx", cx); here.setAttribute("cy", cy);
      const c = new Array(NB).fill(0); let m = 0;
      for (let j = 0; j <= i; j++) if (b.heading[j] !== null) { c[Math.round((((b.heading[j] + 360) % 360) / 360) * NB) % NB]++; m++; }
      let d = "";
      c.forEach((k, q) => { if (!k) return; const a = (q * TAU) / NB, w = TAU / NB / 2, r = R0 + (SC * k * NB) / (m * TAU), [x1, y1] = P(a - w, R0), [x2, y2] = P(a - w, r), [x3, y3] = P(a + w, r), [x4, y4] = P(a + w, R0); d += `M${x1} ${y1}L${x2} ${y2}A${r * 100} ${r * 100} 0 0 1 ${x3} ${y3}L${x4} ${y4}A100 100 0 0 0 ${x1} ${y1}Z`; });
      bars.setAttribute("d", d);
      const has = b.heading[i] !== null, [x1, y1] = P(rad(b.heading[i] || 0), 0.1), [x2, y2] = P(rad(b.heading[i] || 0), 0.6);
      [["x1", x1], ["y1", y1], ["x2", x2], ["y2", y2], ["stroke-opacity", has ? 1 : 0], ["style", `stroke:${color(b.directed[i] || 0)}`]].forEach(([k, v]) => ray.setAttribute(k, v));
      mark.setAttribute("x1", X(i)); mark.setAttribute("x2", X(i));
      onsetBars.style.display = onsetG.style.display = shown ? "" : "none";
      show.setAttribute("aria-pressed", shown);
      ro.out.now.textContent = has ? span([b.directed[i], b.directedLow[i], b.directedHigh[i]].map((v) => v / 100)) : "–";
      const o = best();
      say.textContent = shown ? `The bars are the probability that directed flight starts at each step. The most probable onset is ${((o[0] * data.stepLength) / 1000).toFixed(2)} km into the flight.` : "The line falls during undirected steps and rises during directed steps.";
      check();
    }
    go(who);
  }

  // ====================================================================
  // Locusts: agreement within and between individuals for any group
  // ====================================================================
  /* Summaries of the two von Mises distributions at one order and density:
     the mean directions of different locusts ("between", kappa_mu) and the
     headings of a typical one ("within", kappa). */
  function locustModel(data) {
    const K = data.parameters.length, S = data.draws.length / K, col = (s, j) => data.draws[s * K + j], j = Object.fromEntries(data.parameters.map((p, i) => [p, i]));
    const hdi = (v, prob = 0.9) => { const s = Float64Array.from(v).sort(), m = Math.floor(prob * s.length); let b = 0; for (let i = 0; i + m < s.length; i++) if (s[i + m] - s[i] < s[b + m] - s[b]) b = i; return [s[b], s[b + m]]; };
    function concentrations(order, density) {
      const o = 2 * order - 1, d = Math.log2(density) / 3 - 1, x = [d, o, d * o].map((v, i) => v - data.centres[i]), out = {};
      [["within", "kappa", Math.exp], ["between", "kmu", softplus]].forEach(([level, p, inverse]) => {
        const a = j[`${p}_intercept`];
        out[level] = Float64Array.from({ length: S }, (_, s) => inverse(col(s, a) + col(s, a + 1) * x[0] + col(s, a + 2) * x[1] + col(s, a + 3) * x[2]));
      });
      return out;
    }
    const mean = (v) => v.reduce((a, b) => a + b, 0) / v.length;
    const length = (k) => { const R = k.map(A1); return [mean(R), ...hdi(R)]; };
    function density(k, n = 72) {
      const out = new Float64Array(3 * n), norm = k.map((v) => logI0(v)), v = new Float64Array(S);
      for (let i = 0; i < n; i++) {
        const a = -Math.PI + (TAU * i) / n;
        for (let s = 0; s < S; s++) v[s] = Math.exp(k[s] * Math.cos(a - col(s, j.mu)) - norm[s]) / TAU;
        const [lo, hi] = hdi(v);
        out[i] = mean(v); out[n + i] = lo; out[2 * n + i] = hi;
      }
      return out;
    }
    return { concentrations, length, density, draw: (s) => ({ mu: col(s, j.mu), sigma: col(s, j.sigma) }), size: S };
  }
  U.math.locustModel = locustModel;

  function locusts(mount, data) {
    const { lab, body } = shell(mount, {
      title: "How a locust responds to the group",
      hint: "The top figure releases 24 simulated locusts into a virtual group that marches to the right. Density changes how close together the virtual locusts are, not how many there are. Below are the two distributions behind it, calculated from 1,000 draws of the posterior.",
    });
    body.classList.add("uw-lab__body--two");
    lab.classList.add("uw-lab--study");
    const model = locustModel(data), LEVELS = [0, 0.2, 0.4, 0.6, 0.8, 1], DENS = [1, 4, 8, 16, 32, 64];
    const NL = 24, NS = 26, W = narrow(lab) ? 400 : 720, H = narrow(lab) ? 340 : 420, STEP = narrow(lab) ? 8 : 13, R0 = 1, SC = 0.95;
    let order = 0.5, dens = 16, seed = 3, seen = {};
    // Angles as on the page: 0 to the right, counterclockwise.
    const at = (a, r) => P(Math.PI / 2 - a, r), flip = (f) => (a) => f(Math.PI / 2 - a);
    const top = h("div", { class: "uw-pane uw-pane--full" });
    const field = el("svg", { viewBox: `0 0 ${W} ${H}`, class: "uw-clip", role: "img", "aria-label": "Tracks of 24 simulated locusts from one starting point. The virtual group marches to the right." });
    const swarm = el("g", { fill: "none", stroke: REF, "stroke-width": 2, "stroke-linecap": "round", "stroke-opacity": 0.55 }, field);
    const ways = el("g", { fill: "none", stroke: BLUE, "stroke-width": 1.8, "stroke-linejoin": "round", "stroke-opacity": 0.85 }, field), heads = el("g", { fill: BLUE }, field);
    el("circle", { cx: W / 2, cy: H / 2, r: 5, fill: OBS }, field);
    const lines = Array.from({ length: NL }, () => [el("path", {}, ways), el("circle", { r: 3.6 }, heads)]);
    top.append(field, h("p", { class: "uw-key" }, keyed('<span class="uw-key__dot uw-key__dot--blue"></span>simulated locusts, 26 steps each <span class="uw-key__line" style="border-color:var(--uw-fig-ref)"></span>virtual group, distances not to scale')));
    const ctl = h("div", { class: "uw-split" }), c1 = h("div"), c2 = h("div");
    const so = slider({ label: "Order of the group", min: 0, max: 1, step: 0.01, value: order, fmt: (v) => v.toFixed(2), onInput: (v) => { order = v; later(); } });
    const sd = slider({ label: "Density of the group", min: 0, max: 6, step: 0.05, value: Math.log2(dens), fmt: (v) => `${Math.round(2 ** v)} per m²`, onInput: (v) => { dens = 2 ** v; later(); } });
    c1.appendChild(so.box); c2.appendChild(sd.box); ctl.append(c1, c2);
    top.append(ctl, row(button("New locusts", () => { seed++; update(); }, true)));
    const pane = (title, level, color) => {
      const p = h("div", { class: "uw-pane" }), s = el("svg", { viewBox: "-245 -245 490 490", role: "img", "aria-label": title }), g = el("g", {}, s);
      const band = el("path", { fill: color, "fill-opacity": 0.28 }, g);
      el("circle", { r: 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 0.9 }, g);
      [[0, "0°"], [90, "90°"], [180, "180°"], [270, "−90°"]].forEach(([d, t]) => text(g, at(rad(d), 0.78)[0], at(rad(d), 0.78)[1] + (d ? 0 : 20), t, { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 15 }));
      const curve = el("path", { fill: "none", stroke: color, "stroke-width": 2.6 }, g), dots = el("g", { fill: OBS, "fill-opacity": 0.75 }, g), range = el("line", { y1: 0, y2: 0, stroke: color, "stroke-width": 13, "stroke-opacity": 0.3 }, g), arrow = el("line", { x1: 0, y1: 0, y2: 0, stroke: color, "stroke-width": 4.5, "stroke-linecap": "round" }, g), cap = h("p", { class: "uw-key" });
      p.append(h("p", { class: "uw-pane__title" }, title), s, cap);
      const shape = glide(new Float64Array(216).fill(UNIFORM), (v) => { const f = [0, 1, 2].map((j) => flip(ringFn(v.slice(j * 72, (j + 1) * 72)))); curve.setAttribute("d", ringPath(f[0], R0, SC)); band.setAttribute("d", ringBand(f[1], f[2], R0, SC)); });
      // The arrow is as long as the mean resultant length, and the circle has a radius of 1.
      const arrows = glide(new Float64Array(3), ([m, low, high]) => { arrow.setAttribute("x2", 100 * m); range.setAttribute("x1", 100 * low); range.setAttribute("x2", 100 * high); });
      return { p, shape, dots, cap, arrows };
    };
    const between = pane("Between: mean directions", "between", AMBER), within = pane("Within: headings of one locust", "within", BLUE);
    body.append(top, between.p, within.p);
    const ro = estimates([["between", "Mean resultant length between locusts", "warn"], ["within", "Mean resultant length within a typical locust", "key"]]);
    const end = h("div", { class: "uw-pane uw-pane--full" }); end.appendChild(ro.wrap); body.appendChild(end);
    let RB = [0], RW = [0];
    const check = tasks(lab, [
      { text: "Does a locust keep a direction when the group has none? Set the order to 0.", test: () => order <= 0.01, why: "To some degree, but not the same one as the others. The locusts spread out in all directions, and the mean resultant length is higher within a locust than between locusts." },
      { text: "How ordered must the group be before the locusts agree with each other as closely as each one keeps to its own direction? Change the order until the mean resultant lengths between and within locusts are equal.", test: () => order > 0.02 && order < 0.8 && Math.abs(RB[0] - RW[0]) < 0.03, why: "Below this order, a locust agrees better with itself than with the other locusts. Above it, the locusts agree on a direction more closely than a typical locust keeps to its own. A model with a single concentration would mix the two." },
      { text: "Does a denser group align the locusts better? Compare 1 with 64 locusts per m² at order 1, and then at order 0.", test: () => ["1-1", "1-64", "0-1", "0-64"].every((k) => seen[k]), why: "Only if the group is ordered. Then a higher density makes the locusts more consistent, both between and within individuals. In a disordered group, the locusts still go in different directions, and each one keeps to its own slightly less." },
    ]);
    const tables = new Map(), PR = Array.from({ length: 65 }, (_, i) => i / 64);
    function quantile(k, u) {
      const key = Math.round(Math.log(clamp(k, 1e-3, 400)) * 12);
      if (!tables.has(key)) tables.set(key, vmQuantiles(Math.exp(key / 12), PR));
      const q = tables.get(key), t = u * 64, i = Math.min(63, Math.floor(t));
      return q[i] + (t - i) * (q[i + 1] - q[i]);
    }
    const ends = glide(new Float64Array(NL * (NS + 1) * 2), (v) => lines.forEach(([p, c], i) => {
      const o = i * (NS + 1) * 2; let d = "";
      for (let s = 0; s <= NS; s++) d += `${s ? "L" : "M"}${v[o + 2 * s].toFixed(1)} ${v[o + 2 * s + 1].toFixed(1)}`;
      p.setAttribute("d", d); c.setAttribute("cx", v[o + 2 * NS].toFixed(1)); c.setAttribute("cy", v[o + 2 * NS + 1].toFixed(1));
    }));
    // A cartoon of the virtual group. The same locusts are drawn at every density and only their
    // distances change, so that they slide in from outside the figure. NEAR and FAR are the
    // distances at 64 and 1 per m². They are not to scale, so that the group always fills the figure.
    const NEAR = narrow(lab) ? 22 : 25, FAR = 3 * NEAR, g64 = mulberry(77);
    const virtual = Array.from({ length: Math.ceil(Math.PI * ((W / 2 + 10) ** 2 + (H / 2 + 10) ** 2) / NEAR ** 2) }, (_, i) => {
      const d = Math.sqrt((i + 1) / Math.PI), a = i * 2.39996 + 0.9 * (g64() - 0.5) / Math.max(1, d);
      return { x: d * Math.cos(a), y: d * Math.sin(a), u: g64() };
    });
    const marks = el("path", {}, swarm);
    const group = glide(new Float64Array(virtual.length * 3), (v) => {
      let out = "";
      for (let i = 0; i < v.length; i += 3) {
        const x = v[i], y = v[i + 1], c = 7 * Math.cos(v[i + 2]), d = 7 * Math.sin(v[i + 2]);
        if (x > -8 && x < W + 8 && y > -8 && y < H + 8) out += `M${(x - c).toFixed(1)} ${(y + d).toFixed(1)}L${(x + c).toFixed(1)} ${(y - d).toFixed(1)}`;
      }
      marks.setAttribute("d", out);
    });
    let waiting = false;
    function later() { if (!ready || waiting) return; waiting = true; requestAnimationFrame(() => { waiting = false; update(); }); }
    let ready = false;
    function update() {
      const k = model.concentrations(order, dens);
      RB = model.length(k.between); RW = model.length(k.within);
      between.shape.set(model.density(k.between)); within.shape.set(model.density(k.within));
      between.arrows.set(RB); within.arrows.set(RW);
      ro.out.between.textContent = span(RB); ro.out.within.textContent = span(RW);
      // The same random numbers at every setting, so that each track bends smoothly.
      const r = mulberry(seed * 6151), s = Math.floor(r() * model.size), { mu, sigma } = model.draw(s), pts = [];
      for (let i = 0; i < NL; i++) {
        const own = mu + quantile(k.between[s], r()), z = Math.sqrt(-2 * Math.log(1 - r())) * Math.cos(TAU * r()), ki = k.within[s] * Math.exp(sigma * z);
        let x = W / 2, y = H / 2; pts.push(x, y);
        for (let t = 0; t < NS; t++) { const a = own + quantile(ki, r()); x += STEP * Math.cos(a); y -= STEP * Math.sin(a); pts.push(x, y); }
      }
      ends.set(pts);
      // The same locusts at every setting: density scales their distances, order their headings.
      const kg = order >= 0.995 ? Infinity : U.math.A1inv(order), spread = FAR * (NEAR / FAR) ** (Math.log2(dens) / 6);
      group.set(virtual.flatMap(({ x, y, u }) => [W / 2 + spread * x, H / 2 + spread * y, kg === Infinity ? 0 : quantile(kg, u)]));
      const near = (list, v, f) => list.reduce((a, b) => (Math.abs(f(b) - f(v)) < Math.abs(f(a) - f(v)) ? b : a)), lo = near(LEVELS, order, (v) => v), ld = near(DENS, dens, Math.log2);
      const tested = data.individuals.filter(([o, d]) => o === lo && d === ld);
      clear(between.dots);
      tested.forEach(([, , a]) => { const [cx, cy] = at(rad(a), 2.15); el("circle", { cx, cy, r: 5.5 }, between.dots); });
      between.cap.innerHTML = keyed(`<span class="uw-key__line uw-key__line--amber"></span>model, 90% HDI <span class="uw-key__bar" style="background:var(--uw-fig-amber)"></span>mean resultant length <span class="uw-key__dot uw-key__dot--obs"></span>the ${tested.length} real locusts tested at order ${lo} and ${ld} per m²`);
      within.cap.innerHTML = keyed('<span class="uw-key__line"></span>model, 90% HDI <span class="uw-key__bar"></span>mean resultant length');
      [0, 1].forEach((o) => [1, 64].forEach((d) => { if (Math.abs(order - o) < 0.015 && Math.abs(Math.log2(dens / d)) < 0.1) seen[`${o}-${d}`] = true; }));
      check();
    }
    so.sync(); sd.sync(); ready = true; update();
  }

  // ====================================================================
  // Bears: three models of the same day
  // ====================================================================
  function bears(mount, data) {
    const { lab, body } = shell(mount, {
      title: "One day, three models",
      hint: "The same rates are drawn round a ring, with midnight at the top, and along a line. The figure starts with the model that predicts best. Change the model and the season, and drag the time on either drawing.",
    });
    body.classList.add("uw-lab__body--two");
    lab.classList.add("uw-lab--study");
    const HR = data.hours, N = HR.length, R0 = 0.95, TOP = 6, SC = 1.25 / TOP, W = 420, H = 300, pad = { l: 34, r: 12, t: 36, b: 46 };
    const NAMES = { hour: "Hour as a number", one: "One daily cycle", two: "Two cycles" };
    let model = "two", season = "Spring", t = 8, touched = false;
    const ones = {};
    const ang = (v) => (v / 24) * TAU, clock = (v) => { const m = Math.round(v * 60) % 1440; return `${String(Math.floor(m / 60)).padStart(2, "0")}:${String(m % 60).padStart(2, "0")}`; };
    const top = h("div", { class: "uw-pane uw-pane--full uw-split" });
    const pm = choice(Object.entries(NAMES), model, (v) => { model = v; update(); }), ps = choice([["Spring", "Spring"], ["Autumn", "Autumn"]], season, (v) => { season = v; update(); });
    top.append(pm.box, ps.box);
    const left = h("div", { class: "uw-pane" }), right = h("div", { class: "uw-pane" });
    const svg = el("svg", { class: "uw-stage--pan", viewBox: "-245 -245 490 490", role: "img", "aria-label": "Detections of bears per 1,000 camera-hours, drawn outward from a ring of 24 hours with midnight at the top" }), g = el("g", {}, svg);
    [2, 4, 6].forEach((v) => { el("circle", { r: (R0 + SC * v) * 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 0.5, "stroke-opacity": 0.35 }, g); text(g, ...P(rad(187.5), R0 + SC * v), v, { "font-size": 12, "text-anchor": "middle", "dominant-baseline": "middle" }); });
    const bars = el("path", { fill: OBS, "fill-opacity": 0.26 }, g), band = el("path", { fill: BLUE, "fill-opacity": 0.28 }, g);
    el("circle", { r: R0 * 100, fill: "none", stroke: "var(--uw-fig-axis)", "stroke-width": 1 }, g);
    [[0, "midnight"], [6, "6:00"], [12, "noon"], [18, "18:00"]].forEach(([v, name]) => text(g, ...P(ang(v), R0 - (v % 12 ? 0.25 : 0.17)), name, { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 15 }));
    const face = text(g, 0, 0, "", { "text-anchor": "middle", "dominant-baseline": "middle", "font-size": 27, "font-weight": 600 });
    const curve = el("path", { fill: "none", stroke: BLUE, "stroke-width": 2.8 }, g), hand = el("line", { stroke: "var(--uw-primary)", "stroke-width": 2 }, g);
    const handle = ringHandle(svg, g, { label: "Time of day", onMove: (a) => { t = (Math.round((((a / TAU) * 24 + 24) % 24) * 12) / 12) % 24; update(); } });
    left.append(svg, h("p", { class: "uw-key" }, keyed('<span class="uw-key__bar" style="background:var(--uw-fig-obs);opacity:.35"></span>observed <span class="uw-key__line"></span>model, 90% HDI. Detections per 1,000 camera-hours.')));
    const flat = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", class: "uw-stage--pan", "aria-label": "The same rates on a line from midnight to midnight" }), X = (v) => pad.l + (v / 24) * (W - pad.l - pad.r), Y = (v) => H - pad.b - (v / TOP) * (H - pad.t - pad.b);
    [0, 2, 4, 6].forEach((v) => { el("line", { x1: pad.l, x2: W - pad.r, y1: Y(v), y2: Y(v), stroke: "var(--uw-fig-axis)", "stroke-width": v ? 0.4 : 1, "stroke-opacity": v ? 0.4 : 1 }, flat); text(flat, pad.l - 7, Y(v), v, { "text-anchor": "end", "dominant-baseline": "middle" }); });
    for (let v = 0; v <= 24; v += 6) text(flat, X(v), H - pad.b + 19, v, { "text-anchor": "middle" });
    text(flat, (pad.l + W - pad.r) / 2, H - 5, "Hour of the day", { "text-anchor": "middle" });
    const fbars = el("path", { fill: OBS, "fill-opacity": 0.26 }, flat), fband = el("path", { fill: BLUE, "fill-opacity": 0.28 }, flat), fcurve = el("path", { fill: "none", stroke: BLUE, "stroke-width": 2.6 }, flat), fhand = el("line", { y1: pad.t, y2: H - pad.b, stroke: "var(--uw-primary)", "stroke-width": 2 }, flat);
    const fgrip = el("circle", { cy: pad.t, r: 9, fill: "var(--uw-primary)", stroke: "var(--uw-surface-c-low)", "stroke-width": 2 }, flat);
    const flag = text(flat, 0, pad.t - 18, "", { "text-anchor": "middle", "font-weight": 600 });
    flat.style.cursor = "ew-resize";
    let held = false;
    const reach = (e) => { t = clamp(Math.round(((svgPoint(flat, e).x * 100 - pad.l) / (W - pad.l - pad.r)) * 24 * 12) / 12, 0, 24 - 1 / 12); touched = true; update(); };
    flat.addEventListener("pointerdown", (e) => { held = true; if (e.pointerId !== undefined && flat.setPointerCapture) flat.setPointerCapture(e.pointerId); reach(e); });
    flat.addEventListener("pointermove", (e) => { if (held) reach(e); });
    ["pointerup", "pointercancel"].forEach((n) => flat.addEventListener(n, () => { held = false; }));
    const ro = estimates([["t", "Time"], ["m", "Model, per 1,000 camera-hours", "key"], ["o", "Observed"]]);
    right.append(flat, ro.wrap);
    body.append(top, left, right);
    const rate = (i) => { const o = data.observed[season]; return (1000 * o.count[i]) / o.trials[i]; };
    const c = () => data.models[model][season];
    const check = tasks(lab, [
      { text: "When are the bears most active in spring? With two cycles, drag the time to the highest rate.", test: () => { const m = data.models.two.Spring.mean; return model === "two" && season === "Spring" && touched && m[Math.round(t * 4)] > 0.985 * Math.max(...m); }, why: "In the evening, shortly after 19:00, when the model expects several times as many detections as around midday. A second, lower peak is in the morning." },
      { text: "What goes wrong if the hour is an ordinary number? Choose that model in autumn, and compare the rates just before and just after midnight.", test: () => model === "hour" && season === "Autumn", why: "The model predicts far more detections just before midnight than just after it, although the two moments are minutes apart. The ring shows this as a step. On the line, the two moments are at opposite ends and the step is easy to miss." },
      { text: "One daily cycle follows the autumn well. Does it follow the spring? Compare the two seasons.", test: () => ones.Spring && ones.Autumn, why: "No. In autumn, the bears have one peak, in the evening, and one cycle is enough. In spring, they have one peak in the morning and one in the evening. One cycle can only have one, so its curve is almost flat and misses both." },
    ]);
    ["pointerdown", "keydown"].forEach((e) => handle.node.addEventListener(e, () => { touched = true; }));
    const shape = glide(new Float64Array(3 * N), (v) => {
      const [m, lo, hi] = [0, 1, 2].map((j) => Array.from(v.slice(j * N, (j + 1) * N)));
      const out = (a) => a.map((y, i) => { const [x, z] = P(ang(HR[i]), R0 + SC * y); return `${i ? "L" : "M"}${x.toFixed(1)} ${z.toFixed(1)}`; }).join("");
      const back = (a) => a.map((y, i) => { const [x, z] = P(ang(HR[i]), R0 + SC * y); return `L${x.toFixed(1)} ${z.toFixed(1)}`; }).reverse().join("");
      curve.setAttribute("d", out(m)); band.setAttribute("d", `${out(hi)}${back(lo)}Z`);
      const px = (i) => X(HR[i]);
      fcurve.setAttribute("d", line(m, px, Y)); fband.setAttribute("d", `${line(hi, px, Y)}${lo.map((y, i) => `L${px(i).toFixed(1)} ${Y(y).toFixed(1)}`).reverse().join("")}Z`);
    });
    function update() {
      if (model === "one") ones[season] = true;
      const d = c(), i = Math.min(N - 1, Math.round(t * 4)), o = data.observed[season], hr = Math.round(t) % 24;
      shape.set([...d.mean, ...d.low, ...d.high]);
      let a = "", f = "";
      // Each rate belongs to the time at which the model was fitted to it, the start of its hour.
      for (let v = 0; v < 24; v++) { const y = rate(v), r = R0 + SC * y, a1 = ang(v - 0.47), a2 = ang(v + 0.47), [x1, y1] = P(a1, R0), [x2, y2] = P(a1, r), [x3, y3] = P(a2, r), [x4, y4] = P(a2, R0); a += `M${x1} ${y1}L${x2} ${y2}A${r * 100} ${r * 100} 0 0 1 ${x3} ${y3}L${x4} ${y4}A${R0 * 100} ${R0 * 100} 0 0 0 ${x1} ${y1}Z`; f += `M${X(Math.max(0, v - 0.47))} ${Y(0)}V${Y(y)}H${X(v + 0.47)}V${Y(0)}Z`; }
      f += `M${X(23.53)} ${Y(0)}V${Y(rate(0))}H${X(24)}V${Y(0)}Z`;
      bars.setAttribute("d", a); fbars.setAttribute("d", f);
      const rr = R0 + SC * TOP + 0.02, [hx1, hy1] = P(ang(t), R0), [hx2, hy2] = P(ang(t), rr);
      [["x1", hx1], ["y1", hy1], ["x2", hx2], ["y2", hy2]].forEach(([k, v]) => hand.setAttribute(k, v));
      fhand.setAttribute("x1", X(t)); fhand.setAttribute("x2", X(t)); fgrip.setAttribute("cx", X(t)); face.textContent = flag.textContent = clock(t); flag.setAttribute("x", clamp(X(t), pad.l + 12, W - pad.r - 12));
      handle.place(wrapPi(ang(t)), rr); handle.node.setAttribute("aria-valuetext", clock(t));
      ro.out.t.textContent = clock(t); ro.out.m.textContent = span([d.mean[i], d.low[i], d.high[i]], 1); ro.out.o.textContent = rate(hr).toFixed(1);
      ro.out.oBox.firstChild.textContent = `Observed in the hour from ${hr}:00 (${o.count[hr]} detections)`;
      check();
    }
    update();
  }

  U.register({
    "study-beetles": study("beetles", beetles), "study-bats": study("bats", bats),
    "study-locusts": study("locusts", locusts), "study-bears": study("bears", bears),
  });
})();
