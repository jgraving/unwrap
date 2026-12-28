/* Loads MathJax on the first page that has an equation, and typesets each page
   as it arrives (navigation.instant swaps pages in without a reload). Pages
   without equations do not download MathJax. Until a page is typeset, its math
   is kept out of sight (html.uw-math-pending in expressive.css) so raw TeX
   does not flash. The class always comes off, typeset or not. */
(() => {
  // The build with every TeX extension in one file. The smaller builds fetch some of
  // them, such as \boldsymbol, separately, and if that fails no equation is drawn.
  // website/hooks/math_pages.py reads this address.
  const SOURCE = "https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml-full.js";
  if (!(window.document$ && window.document$.subscribe)) return;
  const root = document.documentElement;
  let loading = null;  // the promise of a loaded MathJax
  let first = true;

  function load() {
    loading = loading || new Promise((resolve, reject) => {
      const script = document.createElement("script");
      script.src = SOURCE;
      script.onload = () => resolve(window.MathJax.startup.promise);
      script.onerror = () => { loading = null; reject(new Error("MathJax did not load")); };
      document.head.appendChild(script);
    });
    return loading;
  }

  function typeset() {
    const mj = window.MathJax;
    if (!first) {
      if (mj.startup.output && mj.startup.output.clearCache) mj.startup.output.clearCache();
      if (mj.typesetClear) mj.typesetClear();
      if (mj.texReset) mj.texReset();
    }
    first = false;
    return mj.typesetPromise();
  }

  window.document$.subscribe(() => {
    if (!document.querySelector(".arithmatex")) return;
    root.classList.add("uw-math-pending");
    const done = () => root.classList.remove("uw-math-pending");
    setTimeout(done, 2500);
    load().then(typeset).then(done, done);
  });
})();
