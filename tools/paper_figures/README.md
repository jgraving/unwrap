# Paper-figure example notebooks

The notebook here reproduces worked-example figures from the *unwrap*
paper (eLife supplement). It lives in `tools/paper_figures/`
rather than `notebooks/` on purpose: it documents the paper, not the
library API, so it is not synced to the docs site.

| Notebook | Reproduces |
|---|---|
| [`von_mises_gaussian_comparison.ipynb`](von_mises_gaussian_comparison.ipynb) | `vonmises_gaussian.pdf` (von Mises vs Normal density) and `link-functions-and-gradients.pdf` |

The periwinkle rotation example (`periwinkles_multipanel.pdf`) moved to its
own study folder,
[`notebooks/periwinkle_rotation/`](../../notebooks/periwinkle_rotation/), with
pinned data and fits.

The authoritative PDFs live in the paper repository. Running the notebook
regenerates them into `tools/paper_figures/figures/`, which is gitignored (see the root
`.gitignore`); treat those files as scratch output, not as artifacts.

## Running

Any environment with numpy, scipy, matplotlib and
[Jupyter](https://jupyter.org/):

```sh
jupyter notebook tools/paper_figures/von_mises_gaussian_comparison.ipynb
```

The notebook is pure plotting (no fits) and fully deterministic: seconds to
rerun.
