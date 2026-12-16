/* Shared motion for circularstats.org: physical springs (Material 3
   Expressive motion scheme). Springs keep their velocity
   when retargeted, so a drag that is interrupted mid-flight carries its
   momentum instead of restarting an easing curve. Honors reduced motion. */
(() => {
  // Reduced motion follows the system setting until the header button is
  // used. The button's choice is remembered and wins over the system setting.
  const MOTION_KEY = "uw-motion";
  const osMotion = window.matchMedia("(prefers-reduced-motion: reduce)");
  const storedMotion = () => { try { return localStorage.getItem(MOTION_KEY); } catch (e) { return null; } };
  const reduced = () => { const m = storedMotion(); return m ? m === "reduce" : osMotion.matches; };
  const MOTION_ICONS = {
    // Shown while motion is on (press to reduce it), and while it is reduced (press to turn it on).
    pause: "M13,16V8H15V16H13M9,16V8H11V16H9M12,2A10,10 0 0,1 22,12A10,10 0 0,1 12,22A10,10 0 0,1 2,12A10,10 0 0,1 12,2M12,4A8,8 0 0,0 4,12A8,8 0 0,0 12,20A8,8 0 0,0 20,12A8,8 0 0,0 12,4Z",
    play: "M12,20C7.59,20 4,16.41 4,12C4,7.59 7.59,4 12,4C16.41,4 20,7.59 20,12C20,16.41 16.41,20 12,20M12,2A10,10 0 0,0 2,12A10,10 0 0,0 12,22A10,10 0 0,0 22,12A10,10 0 0,0 12,2M10,16.5L16,12L10,7.5V16.5Z",
  };
  function applyMotion() {
    const off = reduced();
    if (off) document.documentElement.setAttribute("data-uw-motion", "reduce");
    else document.documentElement.removeAttribute("data-uw-motion");
    const btn = document.querySelector(".uw-motion-toggle");
    if (!btn) return;
    const label = off ? "Turn motion on" : "Reduce motion";
    btn.setAttribute("aria-pressed", String(off));
    btn.setAttribute("aria-label", label);
    btn.title = label;
    btn.querySelector("path").setAttribute("d", off ? MOTION_ICONS.play : MOTION_ICONS.pause);
  }
  function motionButton() {
    if (document.querySelector(".uw-motion-toggle")) return;
    const palette = document.querySelector(".md-header__inner [data-md-component='palette']");
    if (!palette) return;
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "md-header__button md-icon uw-motion-toggle";
    btn.innerHTML = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d=""/></svg>';
    btn.addEventListener("click", () => {
      const next = !reduced();
      try {
        // Matching the system setting again clears the stored choice.
        if (next === osMotion.matches) localStorage.removeItem(MOTION_KEY);
        else localStorage.setItem(MOTION_KEY, next ? "reduce" : "full");
      } catch (e) { /* storage unavailable: the system setting stays in charge */ }
      applyMotion();
    });
    palette.after(btn);
  }
  if (osMotion.addEventListener) osMotion.addEventListener("change", applyMotion);
  applyMotion();

  // M3 Expressive spring tokens (damping ratio, stiffness).
  const SPRINGS = {
    fastSpatial: { damping: 0.6, stiffness: 800 },
    defaultSpatial: { damping: 0.8, stiffness: 380 },
    slowSpatial: { damping: 0.8, stiffness: 200 },
    fastEffects: { damping: 1, stiffness: 3800 },
    defaultEffects: { damping: 1, stiffness: 1600 },
    slowEffects: { damping: 1, stiffness: 800 },
  };

  /* One scalar (or angular) spring. Set .target; read .value each frame.
     angular=true takes the short way round the circle. */
  class Spring {
    constructor(value, opts = {}) {
      const tok = SPRINGS[opts.token || "defaultSpatial"];
      this.value = value;
      this.target = value;
      this.velocity = 0;
      this.damping = opts.damping ?? tok.damping;
      this.stiffness = opts.stiffness ?? tok.stiffness;
      this.angular = !!opts.angular;
    }
    set(target) {
      if (this.angular) {
        // keep target within pi of value so the spring travels the short arc
        let d = target - this.value;
        d = Math.atan2(Math.sin(d), Math.cos(d));
        this.target = this.value + d;
      } else this.target = target;
    }
    jump(v) { this.value = this.target = v; this.velocity = 0; }
    step(dt) {
      if (reduced()) { this.value = this.target; this.velocity = 0; return false; }
      const k = this.stiffness, c = 2 * this.damping * Math.sqrt(k);
      const n = Math.max(1, Math.ceil(dt / 0.004)), h = dt / n;
      for (let i = 0; i < n; i++) {
        const a = -k * (this.value - this.target) - c * this.velocity;
        this.velocity += a * h;
        this.value += this.velocity * h;
      }
      const settled = Math.abs(this.value - this.target) < 1e-4 && Math.abs(this.velocity) < 1e-3;
      if (settled) { this.value = this.target; this.velocity = 0; }
      return !settled;
    }
  }

  /* Frame loop that sleeps when every registered spring has settled. */
  function loop(tick) {
    let raf = 0, last = 0;
    const frame = (t) => {
      const dt = Math.min(0.05, last ? (t - last) / 1000 : 1 / 60);
      last = t;
      const busy = tick(dt);
      raf = busy ? requestAnimationFrame(frame) : 0;
      if (!busy) last = 0;
    };
    return { kick() { if (!raf) raf = requestAnimationFrame(frame); } };
  }

  /* CSS linear() easing sampled from a spring's step response. */
  function springEasing(token, seconds) {
    if (!(window.CSS && CSS.supports && CSS.supports("animation-timing-function", "linear(0, 1)"))) return "cubic-bezier(.2, 0, 0, 1)";
    const { damping: z, stiffness: k } = SPRINGS[token], w = Math.sqrt(k);
    const f = (t) => {
      if (z >= 1) return 1 - (1 + w * t) * Math.exp(-w * t);
      const d = w * Math.sqrt(1 - z * z);
      return 1 - Math.exp(-z * w * t) * (Math.cos(d * t) + ((z * w) / d) * Math.sin(d * t));
    };
    const end = f(seconds), n = 40;
    return "linear(" + Array.from({ length: n + 1 }, (_, i) => (i === n ? 1 : f((i / n) * seconds) / end).toFixed(4)).join(", ") + ")";
  }

  /* Navigation highlights (sidebar link and top-bar section). Each is one
     object: when a page loads in place, it is held where it was on the
     previous page and then travels to the current link on a spring. */
  const PILLS = [
    { cls: "uw-nav-pill", find: () => {
      const links = [...document.querySelectorAll(".md-sidebar--primary a.md-nav__link--active")].filter((a) => !a.closest(".md-nav--secondary"));
      return links[links.length - 1] || null;
    } },
    { cls: "uw-tab-pill", find: () => document.querySelector(".md-tabs__item--active > .md-tabs__link") },
  ];
  const last = {}; // viewport rect of each highlight before the page changed
  function rememberPills() {
    PILLS.forEach(({ cls }) => {
      const el = document.querySelector("." + cls);
      const r = el && el.getBoundingClientRect();
      last[cls] = r && r.width ? { x: r.left, y: r.top, w: r.width, h: r.height } : null;
    });
  }
  function placePill({ cls, find }) {
    document.querySelectorAll("." + cls).forEach((n) => n.remove());
    const link = find();
    if (!link) return;
    const pill = document.createElement("span");
    pill.className = cls;
    pill.setAttribute("aria-hidden", "true");
    link.prepend(pill);
    const from = last[cls];
    last[cls] = null;
    if (!from || reduced() || !pill.animate) return;
    const hold = () => {
      pill.style.transform = "none";
      const r = pill.getBoundingClientRect();
      if (!r.width || !r.height) return null;
      if (Math.abs(from.x - r.left) < 0.5 && Math.abs(from.y - r.top) < 0.5 && Math.abs(from.w - r.width) < 0.5) { pill.style.transform = ""; return null; }
      const t = `translate(${from.x - r.left}px, ${from.y - r.top}px) scale(${from.w / r.width}, ${from.h / r.height})`;
      pill.style.transformOrigin = "0 0";
      pill.style.transform = t;
      return t;
    };
    hold();
    // Let the theme lay out and scroll the sidebar, then release.
    requestAnimationFrame(() => requestAnimationFrame(() => {
      if (!pill.isConnected) return;
      const t = hold();
      pill.style.transform = "";
      if (t) pill.animate([{ transform: t }, { transform: "none" }], { duration: 500, easing: springEasing("defaultSpatial", 0.5) });
    }));
  }
  const navPill = () => PILLS.forEach(placePill);
  /* Navigation drawer on narrow screens. The sheet follows a sideways drag
     (on the sheet or on the scrim), and when let go it springs open or shut
     with the drag's speed, so a flick closes it however far it moved. A drag
     can catch the sheet mid-flight. */
  const NARROW = window.matchMedia("(max-width: 76.234375em)");
  function drawerDrag() {
    const toggle = document.getElementById("__drawer");
    const side = document.querySelector(".md-sidebar--primary");
    const scrim = document.querySelector(".md-overlay");
    if (!toggle || !side || !scrim || side.dataset.uwDrag) return;
    side.dataset.uwDrag = "1";
    let drag = null, spring = null, swallowClick = false;
    const width = () => side.getBoundingClientRect().width || 1;
    const offset = () => { // how far the sheet is from fully open, in px (<= 0 when shutting)
      const t = getComputedStyle(side).transform;
      const x = t && t !== "none" ? new DOMMatrix(t).m41 : 0;
      return x - width();
    };
    const show = (p, w) => {
      side.style.transform = `translateX(${w + p}px)`;
      scrim.style.opacity = String(Math.max(0, Math.min(1, 1 + p / w)));
    };
    const release = (open) => {
      // Hand the sheet back to the stylesheet exactly where the spring left it.
      side.style.transition = scrim.style.transition = "none";
      if (toggle.checked !== open) {
        toggle.checked = open;
        toggle.dispatchEvent(new Event("change", { bubbles: true }));
      }
      side.style.transform = scrim.style.opacity = "";
      void side.offsetWidth;
      requestAnimationFrame(() => { side.style.transition = scrim.style.transition = ""; });
    };
    const ticker = loop((dt) => {
      if (!spring) return false;
      const busy = spring.s.step(dt);
      show(spring.s.value, spring.w);
      if (!busy) { const open = spring.open; spring = null; release(open); }
      return busy;
    });
    const down = (e) => {
      if (!NARROW.matches || !toggle.checked || e.pointerType === "mouse" || e.button) return;
      drag = { id: e.pointerId, x0: e.clientX, y0: e.clientY, on: false, el: e.currentTarget };
    };
    const move = (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const dx = e.clientX - drag.x0, dy = e.clientY - drag.y0;
      if (!drag.on) {
        if (Math.hypot(dx, dy) < 8) return;
        if (Math.abs(dy) > Math.abs(dx)) { drag = null; return; } // a scroll, not a drag
        drag.on = true;
        drag.w = width();
        drag.p0 = spring ? spring.s.value : offset();
        spring = null;
        drag.samples = [];
        side.style.transition = scrim.style.transition = "none";
        try { drag.el.setPointerCapture(e.pointerId); } catch (err) { /* already released */ }
      }
      let p = drag.p0 + e.clientX - drag.x0;
      if (p > 0) p = drag.w * 0.06 * Math.tanh(p / (drag.w * 0.06)); // resists past fully open
      drag.p = Math.max(-drag.w, p);
      drag.samples.push([e.timeStamp, drag.p]);
      if (drag.samples.length > 6) drag.samples.shift();
      show(drag.p, drag.w);
    };
    const up = (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const d = drag; drag = null;
      if (!d.on) return;
      swallowClick = true;
      setTimeout(() => { swallowClick = false; }, 0);
      // Speed over the last 100 ms of the drag, in px/s.
      const [t1, p1] = d.samples[d.samples.length - 1];
      const [t0, p0] = d.samples.find(([t]) => t1 - t <= 100) || d.samples[0];
      const v = e.type === "pointercancel" || t1 - t0 < 1 || e.timeStamp - t1 > 80 ? 0 : ((p1 - p0) / (t1 - t0)) * 1000;
      // A flick decides by its direction; a slow release by where the sheet is.
      const open = Math.abs(v) > 300 ? v > 0 : d.p > -d.w / 2;
      const s = new Spring(d.p, { token: "defaultSpatial" });
      s.velocity = v;
      s.set(open ? 0 : -d.w);
      spring = { s, w: d.w, open };
      ticker.kick();
    };
    [side, scrim].forEach((el) => {
      el.addEventListener("pointerdown", down);
      el.addEventListener("pointermove", move);
      el.addEventListener("pointerup", up);
      el.addEventListener("pointercancel", up);
    });
    // The scrim is a label for the drawer's checkbox: a drag on it is not a tap.
    scrim.addEventListener("click", (e) => { if (swallowClick) { e.preventDefault(); e.stopPropagation(); } }, true);
    // Any other way of opening or shutting it takes over from a running spring.
    toggle.addEventListener("change", () => { if (spring) { spring = null; side.style.transform = scrim.style.opacity = ""; side.style.transition = scrim.style.transition = ""; } });
  }
  /* The rows' entrance plays as the sheet opens, and only then: the class
     that starts it is on the sheet for the length of the entrance. */
  let enterTimer = 0;
  document.addEventListener("change", (e) => {
    if (!e.target || e.target.id !== "__drawer") return;
    const side = document.querySelector(".md-sidebar--primary");
    if (!side) return;
    clearTimeout(enterTimer);
    side.classList.remove("uw-drawer-enter");
    if (!e.target.checked || !NARROW.matches || reduced()) return;
    void side.offsetWidth; // restart the entrance if it was still playing
    side.classList.add("uw-drawer-enter");
    enterTimer = setTimeout(() => side.classList.remove("uw-drawer-enter"), 1000);
  });

  // The article is the only thing that changes between pages: a short fade.
  let firstPage = true;
  function pageArrived() {
    motionButton();
    drawerDrag();
    applyMotion();
    applyLanguage();
    navPill();
    // A press on the Python | R switch keeps the page steady: no fade.
    const viaSwitch = !!langSlide;
    langPill();
    langSlide = null;
    const article = document.querySelector(".md-content__inner");
    if (!firstPage && !viaSwitch && article && article.animate && !reduced()) {
      article.animate([{ opacity: 0 }, { opacity: 1 }], { duration: 160, easing: "cubic-bezier(.3, 0, 0, 1)" });
    }
    firstPage = false;
  }
  document.addEventListener("click", (e) => { if (e.target.closest && e.target.closest("a[href]")) rememberPills(); }, true);
  window.addEventListener("popstate", rememberPills);

  window.uwMotion = { Spring, SPRINGS, loop, reduced, springEasing };

  // Examples overview: a tag button dims the cards whose model lacks every
  // pressed tag. Cards keep their place, so nothing jumps.
  document.addEventListener("click", (e) => {
    const button = e.target.closest && e.target.closest(".uw-filter__tag");
    if (!button) return;
    button.setAttribute("aria-pressed", button.getAttribute("aria-pressed") === "true" ? "false" : "true");
    const filter = button.closest(".uw-filter");
    const wanted = [...filter.querySelectorAll('.uw-filter__tag[aria-pressed="true"]')].map((b) => b.dataset.tag);
    const cards = filter.nextElementSibling;
    if (!cards) return;
    cards.querySelectorAll(".uw-card").forEach((card) => {
      const tags = (card.dataset.tags || "").split(" ");
      card.classList.toggle("uw-card--dim", !wanted.every((t) => tags.includes(t)));
    });
  });

  // Examples exist in Python and in R. A reader who opens an R version is
  // remembered, and the sidebar entries and the previous and next links,
  // which point at the Python versions, are pointed at R for them.
  const LANG_KEY = "uw-example-lang";
  const PY = /\/notebooks\/([^/]+\/)$/, R = /\/notebooks_r\/([^/]+\/)$/;
  const storedLang = () => { try { return localStorage.getItem(LANG_KEY); } catch (err) { return null; } };
  function applyLanguage() {
    const lang = storedLang() === "r" ? "r" : "python";
    document.querySelectorAll(".md-nav a[href], .md-footer a[href]").forEach((a) => {
      const url = new URL(a.href, location.href);
      if (lang === "r" && PY.test(url.pathname)) url.pathname = url.pathname.replace(PY, "/notebooks_r/$1");
      else if (lang === "python" && R.test(url.pathname)) url.pathname = url.pathname.replace(R, "/notebooks/$1");
      else return;
      a.href = url.href;
    });
  }
  document.addEventListener("click", (e) => {
    const a = e.target.closest && e.target.closest(".md-content a[href]");
    if (!a) return;
    const path = new URL(a.href, location.href).pathname;
    const lang = R.test(path) ? "r" : PY.test(path) ? "python" : null;
    if (!lang) return;
    try { localStorage.setItem(LANG_KEY, lang); } catch (err) { /* private mode */ }
  }, true);

  /* Python | R switch on an example. One highlight sits under the current
     language. A press slides it to the other language at once, on a spring,
     while the other version loads, and the new page carries the slide on from
     where it was. Example pages are large, so the other version starts
     loading as soon as the pointer or focus reaches its tab. */
  const SLIDE_MS = 500;
  let langSlide = null; // { dx, dw, at }: the slide in progress when the page changed
  function langPill() {
    const nav = document.querySelector(".uw-lang-switch");
    if (!nav) return;
    const tab = nav.querySelector(".uw-lang-switch__tab.is-active");
    nav.querySelectorAll(".uw-lang-pill").forEach((n) => n.remove());
    if (!tab) return;
    const pill = document.createElement("span");
    pill.className = "uw-lang-pill";
    pill.setAttribute("aria-hidden", "true");
    tab.prepend(pill);
    const sl = langSlide, elapsed = sl ? performance.now() - sl.at : SLIDE_MS;
    if (!sl || elapsed >= SLIDE_MS || reduced() || !pill.animate) return;
    const w = pill.getBoundingClientRect().width || 1;
    const anim = pill.animate(
      [{ transform: `translateX(${sl.dx}px) scaleX(${(w + sl.dw) / w})` }, { transform: "none" }],
      { duration: SLIDE_MS, easing: springEasing("defaultSpatial", SLIDE_MS / 1000) }
    );
    anim.currentTime = elapsed;
  }
  const warmed = new Set();
  function warm(e) {
    const a = e.target.closest && e.target.closest(".uw-lang-switch__tab:not(.is-active)");
    if (!a || warmed.has(a.href) || !window.fetch) return;
    warmed.add(a.href);
    fetch(a.href, { credentials: "same-origin" }).catch(() => warmed.delete(a.href));
  }
  document.addEventListener("pointerenter", warm, true);
  document.addEventListener("focusin", warm);
  document.addEventListener("touchstart", warm, { passive: true, capture: true });
  document.addEventListener("click", (e) => {
    const a = e.target.closest && e.target.closest(".uw-lang-switch__tab");
    if (!a || a.classList.contains("is-active") || e.metaKey || e.ctrlKey || e.shiftKey || e.button) return;
    const nav = a.closest(".uw-lang-switch"), old = nav.querySelector(".uw-lang-switch__tab.is-active");
    if (!old) return;
    const from = old.getBoundingClientRect(), to = a.getBoundingClientRect();
    old.classList.remove("is-active"); old.removeAttribute("aria-current");
    a.classList.add("is-active"); a.setAttribute("aria-current", "page");
    langSlide = { dx: from.left - to.left, dw: from.width - to.width, at: performance.now() };
    langPill();
  }, true);

  if (window.document$ && window.document$.subscribe) window.document$.subscribe(pageArrived);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", pageArrived);
  else pageArrived();
})();
