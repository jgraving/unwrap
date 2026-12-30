"""Where do the divergent transitions of the sandhopper fits happen?

The mean direction is the direction of a vector (Rivest and Kato's equation 11), so
it is undefined where the vector has length zero. The gradient grows without limit
near such a point, and a sampler step that passes close to it diverges. The saved
draws cannot show this, because a divergence happens on the way to a draw.

This script repeats the main fits with the same seeds and keeps the step at which each
divergence happened. It computes the shortest vector, over all headings, along that
step, and compares it with the same steps taken from ordinary draws::

    python paper_figures/sandhopper/divergences.py
"""
import numpy as np
import pandas as pd
import pymc as pm

from data import load
from fit import HERE, MODELS, SAMPLER, SEEDS, build


def shortest_vector(b, d):
    """Shortest mean-direction vector over all headings, for each row of ``b``."""
    b = np.atleast_2d(b)[..., None, None]
    x = (np.cos(d["sun"]) + b[:, 0] * np.cos(d["wind"]) + b[:, 1]
         + b[:, 2] * d["speed"] * np.cos(d["wind"]) + b[:, 3] * d["eye"])
    y = (np.sin(d["sun"]) + b[:, 0] * np.sin(d["wind"])
         + b[:, 2] * d["speed"] * np.sin(d["wind"]) + b[:, 4] * d["eye"] + b[:, 5] * d["trial"])
    return np.hypot(*np.broadcast_arrays(x, y)).reshape(len(b), -1).min(1)


def along_step(start, end, d, n=1000):
    """Shortest vector on the straight line from ``start`` to ``end``."""
    t = np.linspace(0, 1, n)[:, None]
    return shortest_vector(start + t * (end - start), d).min()


def main():
    d, rows = load(), []
    for name in MODELS:
        for seed in SEEDS:
            with build(name, d):
                trace = pm.sample(**SAMPLER, random_seed=seed, progressbar=False,
                                  return_inferencedata=False)
            draws = trace["b"]
            rng = np.random.default_rng(seed)
            print(name, seed, "divergences:", int(trace.get_sampler_stats("diverging").sum()),
                  "shortest vector at the draws, 1st, 50th percentile:",
                  np.percentile(shortest_vector(draws, d), [1, 50]).round(4), flush=True)
            for warning in np.ravel(trace.get_sampler_stats("warning")):
                source = getattr(warning, "divergence_point_source", None)
                if source is None:
                    continue
                start, end = source["b"], warning.divergence_point_dest["b"]
                step = end - start
                ordinary = np.array([along_step(p, p + step, d, 200)
                                     for p in draws[rng.choice(len(draws), 2000)]])
                here = along_step(start, end, d)
                rows.append({"model": name, "seed": seed, "shortest_vector": here,
                             "at_start": shortest_vector(start, d)[0],
                             "ordinary_median": np.median(ordinary),
                             "share_of_ordinary_steps_shorter": np.mean(ordinary <= here),
                             "message": str(warning.message)[:80]})
                print(rows[-1], flush=True)
    out = HERE / "results" / "divergences"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "divergences.csv", index=False, float_format="%.5g")


if __name__ == "__main__":
    main()
