/* Draws equations with MathJax, for website/hooks/math_pages.py.

   Reads {"scale": percent, "fonts": address, "equations": [{"tex", "display"}, ...]}
   from standard input and writes {"html": [...], "css": "..."}. The output is what
   MathJax draws in a browser, with the hidden MathML that screen readers use. */
const input = JSON.parse(require("fs").readFileSync(0, "utf8"));

require("mathjax").init({
  loader: { load: ["input/tex-full", "output/chtml", "a11y/assistive-mml"] },
  // An equation with a mistake or an unknown command stops the build instead of
  // showing an error on the page.
  tex: { packages: { "[-]": ["noundefined"] }, formatError: (jax, error) => { throw error; } },
  chtml: { fontURL: input.fonts },
  startup: { typeset: false },
}).then((MathJax) => {
  const adaptor = MathJax.startup.adaptor;
  const html = input.equations.map(({ tex, display }) => {
    try {
      const node = MathJax.tex2chtml(tex, { display, em: 16, ex: 8, containerWidth: 1280 });
      adaptor.setStyle(node, "font-size", `${input.scale}%`);
      return adaptor.outerHTML(node);
    } catch (error) {
      throw new Error(`${error.message} in the equation ${tex}`);
    }
  });
  const css = adaptor.textContent(MathJax.chtmlStylesheet());
  process.stdout.write(JSON.stringify({ html, css }));
}).catch((error) => {
  console.error(error.message || error);
  process.exit(1);
});
