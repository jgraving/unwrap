/* Helper source in code (see website/hooks/helper_source.py for the notebook
 * pages and website/hooks/docs_source.py for the others).
 *
 * The build writes the source of every function to a file of its own. This
 * script opens a popover when a helper's name (a .uw-src-ref button in the
 * code) is pressed, and loads the file then. Names inside the popover open
 * the helpers they call in the same popover, with a Back button. If a file
 * cannot be loaded, the popover links to the function on GitHub.
 *
 * Listeners sit on the document, so they keep working across instant
 * page loads.
 */
(function () {
  "use strict";

  // Sources loaded so far, by the address of their file.
  var loaded = {};

  // The page says where the files are (a .uw-src-store element).
  function store(name) {
    var el = document.querySelector(".uw-src-store");
    return el ? el.getAttribute(name) || "" : "";
  }

  // What a button opens: its name, file and place on GitHub.
  function target(button) {
    return {
      name: button.textContent.replace(/["']/g, ""),
      url: new URL(store("data-uw-files") + button.getAttribute("data-uw-src") + ".html", location.href).href,
      at: button.getAttribute("data-uw-at") || ""
    };
  }

  function load(item) {
    if (!loaded[item.url]) {
      loaded[item.url] = fetch(item.url).then(function (response) {
        if (!response.ok) throw new Error(response.status);
        return response.text();
      }).then(function (text) {
        var block = new DOMParser().parseFromString(text, "text/html").querySelector(".uw-src-block");
        if (!block) throw new Error("no source");
        return block;
      });
      // Try again the next time it is opened.
      loaded[item.url].catch(function () { delete loaded[item.url]; });
    }
    return loaded[item.url];
  }

  function note(text) {
    var p = document.createElement("p");
    p.className = "uw-src-note";
    p.setAttribute("role", "status");
    p.textContent = text;
    return p;
  }

  function failed(item) {
    var p = note("The source could not be loaded. ");
    var a = document.createElement("a");
    a.href = store("data-uw-blob") + item.at;
    a.target = "_blank";
    a.rel = "noopener";
    a.textContent = "Open " + item.at.split("#")[0] + " on GitHub";
    p.appendChild(a);
    return p;
  }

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
    var item = stack[stack.length - 1];
    if (!item) { close(); return; }
    var body = pop.querySelector(".uw-src-pop__body");
    function fill(content) {
      // The reader may have closed the popover or opened another function.
      if (stack[stack.length - 1] !== item) return;
      body.textContent = "";
      body.appendChild(content);
      body.scrollTop = 0;
      crumbs();
      place();
    }
    body.textContent = "";
    var waiting = setTimeout(function () { fill(note("Loading\u2026")); }, 150);
    load(item).then(function (block) {
      clearTimeout(waiting);
      item.name = block.getAttribute("data-uw-name") || item.name;
      fill(document.importNode(block, true));
    }, function () {
      clearTimeout(waiting);
      fill(failed(item));
    });
    crumbs();
    place();
  }

  function crumbs() {
    pop.querySelector(".uw-src-pop__back").hidden = stack.length < 2;
    pop.querySelector(".uw-src-pop__crumbs").textContent = stack.map(function (item) {
      return item.name;
    }).join(" \u203a ");
  }

  function place() {
    if (!pop || !anchor) return;
    var r = anchor.getBoundingClientRect();
    var vw = document.body.clientWidth, vh = window.innerHeight;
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
    var item = target(button);
    if (pop.contains(button)) {
      stack.push(item);
    } else {
      anchor = button;
      stack = [item];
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
