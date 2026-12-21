/* Full-screen viewer for notebook figures (images marked .uw-nbfig by
   website/hooks/notebook_figures.py). Click or press Enter on a figure to open
   it; then zoom with the wheel, a pinch, double-click or the buttons, and
   pan by dragging or with the arrow keys. Escape or the close button
   closes it. Zooming resizes the image rather than scaling it with a
   transform, so the browser redraws an SVG sharp at every zoom level. */
(() => {
  const MAX_ZOOM = 12;  // relative to the opening size
  const MAX_OPEN = 3;   // open small figures at most this many times their page size
  const STEP = 1.5;     // one button press or key press
  const ICONS = {
    in: "M19,13H13V19H11V13H5V11H11V5H13V11H19V13Z",
    out: "M19,13H5V11H19V13Z",
    fit: "M5,5H10V7H7V10H5V5M14,5H19V10H17V7H14V5M17,14H19V19H14V17H17V14M10,17V19H5V14H7V17H10Z",
    close: "M19,6.41L17.59,5L12,10.59L6.41,5L5,6.41L10.59,12L5,17.59L6.41,19L12,13.41L17.59,19L19,17.59L13.41,12L19,6.41Z",
  };
  const svg = (d) => `<svg viewBox="0 0 24 24" aria-hidden="true"><path d="${d}"/></svg>`;

  let view = null;  // the open viewer's state, or null

  function decorate() {
    document.querySelectorAll("img.uw-nbfig:not([data-uw-zoom])").forEach((img) => {
      img.setAttribute("data-uw-zoom", "");
      img.tabIndex = 0;
      img.setAttribute("role", "button");
      img.setAttribute("aria-label", "Open the figure full screen to zoom and pan");
      img.title = "Click to zoom";
    });
  }

  function build() {
    const root = document.createElement("div");
    root.className = "uw-figview";
    root.setAttribute("role", "dialog");
    root.setAttribute("aria-modal", "true");
    root.setAttribute("aria-label", "Figure viewer");
    root.innerHTML =
      '<div class="uw-figview__stage"><img class="uw-figview__img" alt="" draggable="false"></div>' +
      '<div class="uw-figview__bar">' +
      `<button type="button" class="uw-figview__btn" data-act="out" aria-label="Zoom out" title="Zoom out (-)">${svg(ICONS.out)}</button>` +
      '<span class="uw-figview__level" aria-live="polite">100%</span>' +
      `<button type="button" class="uw-figview__btn" data-act="in" aria-label="Zoom in" title="Zoom in (+)">${svg(ICONS.in)}</button>` +
      `<button type="button" class="uw-figview__btn" data-act="fit" aria-label="Reset zoom" title="Reset zoom (0)">${svg(ICONS.fit)}</button>` +
      `<button type="button" class="uw-figview__btn" data-act="close" aria-label="Close" title="Close (Esc)">${svg(ICONS.close)}</button>` +
      "</div>";
    return root;
  }

  // Layout: the image is width x height CSS px, its top-left at (x, y) in
  // the stage. fit is the opening size; zoom is relative to it.
  function layout() {
    const { img, stage, level } = view;
    const w = view.fitW * view.zoom, h = view.fitH * view.zoom;
    img.style.width = `${w}px`;
    img.style.height = `${h}px`;
    img.style.transform = `translate(${view.x}px, ${view.y}px)`;
    level.textContent = `${Math.round(view.zoom * 100)}%`;
    stage.classList.toggle("is-zoomed", view.zoom > 1.001);
  }

  function clampPan() {
    const sw = view.stage.clientWidth, sh = view.stage.clientHeight;
    const w = view.fitW * view.zoom, h = view.fitH * view.zoom;
    // Centred when smaller than the stage; otherwise no gap at either edge.
    view.x = w <= sw ? (sw - w) / 2 : Math.min(0, Math.max(sw - w, view.x));
    view.y = h <= sh ? (sh - h) / 2 : Math.min(0, Math.max(sh - h, view.y));
  }

  function fit() {
    const sw = view.stage.clientWidth, sh = view.stage.clientHeight;
    const nw = view.natW || sw, nh = view.natH || sh;
    // Fit the screen, but do not blow a small figure up past MAX_OPEN times
    // its own size: it opens readable, and zooming goes further.
    const s = Math.min(sw / nw, sh / nh, MAX_OPEN);
    view.fitW = nw * s;
    view.fitH = nh * s;
  }

  // Zoom to z, keeping the stage point (px, py) fixed under the pointer.
  function zoomTo(z, px, py) {
    z = Math.min(MAX_ZOOM, Math.max(1, z));
    if (px === undefined) { px = view.stage.clientWidth / 2; py = view.stage.clientHeight / 2; }
    const k = z / view.zoom;
    view.x = px - (px - view.x) * k;
    view.y = py - (py - view.y) * k;
    view.zoom = z;
    clampPan();
    layout();
  }

  function reset() {
    fit();
    view.zoom = 1;
    clampPan();
    layout();
  }

  function stagePoint(e) {
    const r = view.stage.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }

  function open(fig) {
    if (view) return;
    const root = build();
    const img = root.querySelector(".uw-figview__img");
    const stage = root.querySelector(".uw-figview__stage");
    img.src = fig.currentSrc || fig.src;
    img.alt = fig.alt || "";
    view = {
      root, img, stage, fig,
      level: root.querySelector(".uw-figview__level"),
      natW: fig.naturalWidth, natH: fig.naturalHeight,
      zoom: 1, x: 0, y: 0, fitW: 0, fitH: 0,
      pointers: new Map(), pinch: null, drag: null, moved: false,
      scrollY: window.scrollY,
    };
    document.body.appendChild(root);
    document.documentElement.classList.add("uw-figview-open");
    reset();
    requestAnimationFrame(() => root.classList.add("is-open"));
    root.querySelector('[data-act="close"]').focus({ preventScroll: true });

    root.addEventListener("click", (e) => {
      const btn = e.target.closest(".uw-figview__btn");
      if (btn) {
        const act = btn.dataset.act;
        if (act === "in") zoomTo(view.zoom * STEP);
        else if (act === "out") zoomTo(view.zoom / STEP);
        else if (act === "fit") reset();
        else close();
        return;
      }
      // A click on the backdrop (not on the figure, and not the end of a drag) closes.
      if (!view.moved && e.target === stage) close();
    });
    stage.addEventListener("dblclick", (e) => {
      const [px, py] = stagePoint(e);
      if (view.zoom > 1.001) reset(); else zoomTo(3, px, py);
    });
    stage.addEventListener("wheel", (e) => {
      e.preventDefault();
      const [px, py] = stagePoint(e);
      // Trackpad pinches arrive as ctrl+wheel with small deltas.
      const dy = e.deltaMode === 1 ? e.deltaY * 16 : e.deltaY;
      zoomTo(view.zoom * Math.exp(-dy * (e.ctrlKey ? 0.01 : 0.0015)), px, py);
    }, { passive: false });
    stage.addEventListener("pointerdown", (e) => {
      if (e.button) return;
      // Capture on the element pressed, not the stage: capturing on the stage
      // retargets the click to it, which reads as a backdrop click and closes.
      e.target.setPointerCapture(e.pointerId);
      view.pointers.set(e.pointerId, stagePoint(e));
      view.moved = false;
      if (view.pointers.size === 2) {
        const [a, b] = [...view.pointers.values()];
        view.pinch = { d: Math.hypot(a[0] - b[0], a[1] - b[1]), zoom: view.zoom };
        view.drag = null;
      } else {
        const [px, py] = stagePoint(e);
        view.drag = { px, py, x: view.x, y: view.y };
      }
    });
    stage.addEventListener("pointermove", (e) => {
      if (!view.pointers.has(e.pointerId)) return;
      view.pointers.set(e.pointerId, stagePoint(e));
      if (view.pinch && view.pointers.size >= 2) {
        const [a, b] = [...view.pointers.values()];
        const d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        view.moved = true;
        zoomTo(view.pinch.zoom * d / view.pinch.d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2);
      } else if (view.drag) {
        const [px, py] = stagePoint(e);
        if (Math.abs(px - view.drag.px) + Math.abs(py - view.drag.py) > 3) view.moved = true;
        view.x = view.drag.x + px - view.drag.px;
        view.y = view.drag.y + py - view.drag.py;
        clampPan();
        layout();
      }
    });
    const lift = (e) => {
      view.pointers.delete(e.pointerId);
      if (view.pointers.size < 2) view.pinch = null;
      if (view.pointers.size === 1) {
        const [[px, py]] = [...view.pointers.values()];
        view.drag = { px, py, x: view.x, y: view.y };
      } else if (!view.pointers.size) view.drag = null;
    };
    stage.addEventListener("pointerup", lift);
    stage.addEventListener("pointercancel", lift);
    if (!img.complete) img.addEventListener("load", () => {
      if (!view) return;
      view.natW = img.naturalWidth; view.natH = img.naturalHeight; reset();
    }, { once: true });
  }

  function close() {
    if (!view) return;
    const { root, fig } = view;
    view = null;
    document.documentElement.classList.remove("uw-figview-open");
    root.classList.remove("is-open");
    const done = () => root.remove();
    if (document.documentElement.getAttribute("data-uw-motion") === "reduce") done();
    else { root.addEventListener("transitionend", done, { once: true }); setTimeout(done, 400); }
    if (fig.isConnected) fig.focus({ preventScroll: true });
  }

  document.addEventListener("click", (e) => {
    const fig = e.target.closest && e.target.closest("img.uw-nbfig");
    if (fig && !view) open(fig);
  });
  document.addEventListener("keydown", (e) => {
    if (!view) {
      if ((e.key === "Enter" || e.key === " ") && e.target.matches && e.target.matches("img.uw-nbfig")) {
        e.preventDefault();
        open(e.target);
      }
      return;
    }
    const pan = 80;
    const keys = {
      Escape: close,
      "+": () => zoomTo(view.zoom * STEP), "=": () => zoomTo(view.zoom * STEP),
      "-": () => zoomTo(view.zoom / STEP), _: () => zoomTo(view.zoom / STEP),
      0: reset,
      ArrowLeft: () => { view.x += pan; clampPan(); layout(); },
      ArrowRight: () => { view.x -= pan; clampPan(); layout(); },
      ArrowUp: () => { view.y += pan; clampPan(); layout(); },
      ArrowDown: () => { view.y -= pan; clampPan(); layout(); },
    };
    if (e.key === "Tab") {
      // Keep focus inside the dialog.
      const btns = [...view.root.querySelectorAll(".uw-figview__btn")];
      const i = btns.indexOf(document.activeElement);
      const next = e.shiftKey ? (i <= 0 ? btns.length - 1 : i - 1) : (i + 1) % btns.length;
      btns[next].focus();
      e.preventDefault();
      return;
    }
    const act = keys[e.key];
    if (act) { e.preventDefault(); act(); }
  });
  window.addEventListener("resize", () => {
    if (!view) return;
    const z = view.zoom;
    fit();
    view.zoom = z;
    clampPan();
    layout();
  });

  function pageArrived() {
    if (view) close();
    decorate();
  }
  if (window.document$ && window.document$.subscribe) window.document$.subscribe(pageArrived);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", pageArrived);
  else pageArrived();
})();
