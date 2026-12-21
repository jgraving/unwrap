/* Helper source on notebook pages (see website/hooks/helper_source.py).
 *
 * The build attaches the source of every example helper a page uses as a
 * <template id="uw-src-..."> at the end of the page. This script
 *
 * - fills a cell's "Helper code" block from those templates when it is
 *   first opened, and
 * - opens a popover with a helper's source when its name (a .uw-src-ref
 *   button in the code) is pressed. Names inside the popover open the
 *   helpers they call in the same popover, with a Back button.
 *
 * Listeners sit on the document, so they keep working across instant
 * page loads.
 */
(function () {
  "use strict";

  function template(key) {
    var t = document.getElementById(key);
    return t && t.content ? t.content.firstElementChild : null;
  }

  // ---- "Helper code" blocks under the cells
  document.addEventListener("toggle", function (event) {
    var details = event.target;
    if (!details.classList || !details.classList.contains("uw-src-details") || !details.open) return;
    details.querySelectorAll(".uw-src-slot:not(.is-filled)").forEach(function (slot) {
      var block = template(slot.getAttribute("data-uw-src"));
      if (!block) return;
      slot.textContent = "";
      slot.appendChild(block.cloneNode(true));
      slot.classList.add("is-filled");
    });
  }, true);

  // ---- popover
  var pop = null, stack = [], anchor = null;

  function build() {
    pop = document.createElement("div");
    pop.className = "uw-src-pop md-typeset jupyter-wrapper";
    pop.setAttribute("role", "dialog");
    pop.setAttribute("aria-label", "Helper source");
    pop.innerHTML =
      '<div class="uw-src-pop__bar">' +
      '<button type="button" class="uw-src-pop__back" aria-label="Back" title="Back">\u2190</button>' +
      '<span class="uw-src-pop__crumbs"></span>' +
      '<button type="button" class="uw-src-pop__close" aria-label="Close" title="Close (Esc)">\u00d7</button>' +
      "</div><div class=\"uw-src-pop__body\"></div>";
    pop.querySelector(".uw-src-pop__back").addEventListener("click", function () {
      stack.pop();
      show();
    });
    pop.querySelector(".uw-src-pop__close").addEventListener("click", close);
    document.body.appendChild(pop);
  }

  function show() {
    var key = stack[stack.length - 1];
    var block = key && template(key);
    if (!block) { close(); return; }
    var body = pop.querySelector(".uw-src-pop__body");
    body.textContent = "";
    body.appendChild(block.cloneNode(true));
    body.scrollTop = 0;
    pop.querySelector(".uw-src-pop__back").hidden = stack.length < 2;
    pop.querySelector(".uw-src-pop__crumbs").textContent = stack.map(function (k) {
      var b = template(k);
      return b ? b.getAttribute("data-uw-name") + "()" : "";
    }).join(" \u203a ");
    place();
  }

  function place() {
    if (!pop || !anchor) return;
    var r = anchor.getBoundingClientRect();
    var vw = document.documentElement.clientWidth, vh = window.innerHeight;
    pop.style.maxHeight = "";
    var w = pop.offsetWidth, h = pop.offsetHeight, gap = 6;
    var left = Math.min(Math.max(8, r.left), vw - w - 8);
    var below = vh - r.bottom - gap - 8, above = r.top - gap - 8;
    var top;
    if (h <= below || below >= above) {
      top = r.bottom + gap;
      if (h > below) pop.style.maxHeight = Math.max(160, below) + "px";
    } else {
      if (h > above) pop.style.maxHeight = Math.max(160, above) + "px";
      top = r.top - gap - pop.offsetHeight;
    }
    pop.style.left = Math.max(8, left) + "px";
    pop.style.top = Math.max(8, top) + "px";
  }

  function open(button) {
    if (!pop) build();
    var key = button.getAttribute("data-uw-src");
    if (pop.contains(button)) {
      stack.push(key);
    } else {
      anchor = button;
      stack = [key];
    }
    pop.classList.add("is-open");
    show();
    pop.querySelector(".uw-src-pop__close").focus({ preventScroll: true });
  }

  function close() {
    if (!pop || !pop.classList.contains("is-open")) return;
    pop.classList.remove("is-open");
    stack = [];
    var back = anchor;
    anchor = null;
    if (back && document.contains(back)) back.focus({ preventScroll: true });
  }

  document.addEventListener("click", function (event) {
    var button = event.target.closest && event.target.closest(".uw-src-ref");
    if (button) {
      event.preventDefault();
      open(button);
      return;
    }
    if (pop && pop.classList.contains("is-open") && !pop.contains(event.target)) close();
  });
  document.addEventListener("keydown", function (event) {
    if (event.key === "Escape") close();
  });
  window.addEventListener("resize", place);
  window.addEventListener("scroll", function () {
    // Follow the name it opened from; close once that is off screen.
    if (!pop || !anchor || !pop.classList.contains("is-open")) return;
    var r = anchor.getBoundingClientRect();
    if (r.bottom < 0 || r.top > window.innerHeight) close(); else place();
  }, { passive: true });
  if (window.document$ && window.document$.subscribe) window.document$.subscribe(close);
})();
