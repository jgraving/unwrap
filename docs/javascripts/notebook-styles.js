/* Keeps the stylesheet of the notebooks loaded while the reader moves between
   pages. navigation.instant replaces the links in the head, and a new link takes a
   moment to apply even when the file is cached, so a notebook would first show
   without its styles. This copy stays in the body and is switched on for the
   notebook pages. website/hooks/notebook_css.py writes the file and its link. */
(() => {
  if (!(window.document$ && window.document$.subscribe)) return;
  let kept = null;
  const update = () => {
    if (kept) kept.media = document.querySelector(".jupyter-wrapper") ? "all" : "not all";
  };
  function keep() {
    const link = document.querySelector("link[data-uw-notebook-styles]");
    if (kept || !link) return;
    kept = document.createElement("link");
    kept.rel = "stylesheet";
    kept.media = "not all";
    kept.href = link.href;
    kept.addEventListener("load", update, { once: true });
    document.body.appendChild(kept);
  }
  window.document$.subscribe(update);
  if (document.readyState === "complete") keep();
  else window.addEventListener("load", keep);
})();
