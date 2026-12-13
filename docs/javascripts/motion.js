/* Shared motion for circularstats.org: physical springs (Material 3
   Expressive motion scheme). Springs keep their velocity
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

  /* Navigation highlight: the page head left it held at the previous
     page's position. Once the theme has laid out and scrolled the sidebar,
     let it travel to the current link. */
  function releaseNavPill() {
    const p = window.uwNavPill;
    if (!p || !p.from || !p.el.isConnected) return;
    const go = () => {
      const from = window.uwNavPillHold && window.uwNavPillHold();
      p.from = null;
      p.el.style.transform = "";
      if (!from || reduced() || !p.el.animate) return;
      p.el.animate([{ transform: from }, { transform: "none" }], { duration: 500, easing: springEasing("defaultSpatial", 0.5) });
    };
    requestAnimationFrame(() => requestAnimationFrame(go));
  }

  window.uwMotion = { Spring, SPRINGS, loop, reduced, springEasing };

  if (window.document$ && window.document$.subscribe) window.document$.subscribe(releaseNavPill);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", releaseNavPill);
  else releaseNavPill();
})();
