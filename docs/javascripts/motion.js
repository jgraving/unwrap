/* Shared motion for circularstats.org: physical springs (Material 3
   Expressive motion scheme) and scroll reveal. Springs keep their velocity
   when retargeted, so a drag that is interrupted mid-flight carries its
   momentum instead of restarting an easing curve. Honors reduced motion. */
(() => {
  const reduced = () => window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  // M3 Expressive spring tokens (damping ratio, stiffness).
  const SPRINGS = {
    fastSpatial: { damping: 0.6, stiffness: 800 },
    defaultSpatial: { damping: 0.8, stiffness: 380 },
    slowSpatial: { damping: 0.8, stiffness: 200 },
    fastEffects: { damping: 1, stiffness: 3800 },
    defaultEffects: { damping: 1, stiffness: 1600 },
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

  /* Scroll reveal for figures, tables, labs and code. */
  function reveal(root = document) {
    if (reduced() || !("IntersectionObserver" in window)) return;
    const sel = ".md-content .md-typeset > p > img, .md-content .md-typeset > table, .md-content .md-typeset > .uw-lab, .md-content .md-typeset > .highlight, .md-content .md-typeset > .admonition, .md-content .md-typeset > p > object";
    const items = [...root.querySelectorAll(sel)].map((el) => (el.tagName === "IMG" || el.tagName === "OBJECT" ? el.parentElement : el));
    const io = new IntersectionObserver((entries) => {
      entries.forEach((e) => {
        if (!e.isIntersecting) return;
        e.target.classList.add("uw-in");
        io.unobserve(e.target);
      });
    }, { rootMargin: "0px 0px -8% 0px", threshold: 0.08 });
    const vh = window.innerHeight;
    items.forEach((el) => {
      // anything already on screen at load stays put
      if (el.getBoundingClientRect().top < vh * 0.9) return;
      el.classList.add("uw-reveal");
      io.observe(el);
    });
  }

  window.uwMotion = { Spring, SPRINGS, loop, reduced };

  const start = () => reveal();
  if (window.document$ && window.document$.subscribe) window.document$.subscribe(start);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
  else start();
})();
