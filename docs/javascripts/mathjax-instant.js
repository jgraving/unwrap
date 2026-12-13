/* Redesign preview: with in-place page loads (navigation.instant) MathJax
   has to typeset each page as it arrives. Until it has, untypeset math is
   kept out of sight (html.uw-math-pending in expressive.css) so raw TeX
   does not flash. The class always comes off, typeset or not. */
(() => {
  if (!(window.document$ && window.document$.subscribe)) return;
  const root = document.documentElement;
  let first = true;
  window.document$.subscribe(() => {
    const mj = window.MathJax;
    if (!mj || !mj.startup) return;
    root.classList.add("uw-math-pending");
    const done = () => root.classList.remove("uw-math-pending");
    setTimeout(done, 2500);
    const typeset = () => {
      if (!first) {
        if (mj.startup.output && mj.startup.output.clearCache) mj.startup.output.clearCache();
        if (mj.typesetClear) mj.typesetClear();
        if (mj.texReset) mj.texReset();
      }
      first = false;
      return mj.typesetPromise ? mj.typesetPromise() : null;
    };
    Promise.resolve(mj.startup.promise).then(typeset).then(done, done);
  });
})();
