# Simulations

These scripts simulate headings with known parameters, fit the paper's models
to them and compare the estimates with the true values.

| Script | What it does |
| --- | --- |
| `fit.py` | Runs the simulation recovery check of the two basic model forms |
| `figures.py` | Draws its figure from the saved results |
| `scenarios.py` | Simulates and fits harder conditions: individuals with their own mean directions, few individuals, two directions, headings that are only partly directed, correlated steps, and effects of density and order in the design of the locust study |
| `scenario_summary.py` | Writes the tables of those results |
| `scenario_figures.py` | Draws their figures |
| `locust_steps.py` | Compares the steps of the simulated and the real locusts |

The results, the figures and a description of every design are in
[`assets/simulations/`](../assets/simulations/README.md).

`python tools/reproduce_paper.py --only simulation-recovery simulation-scenarios`
redraws the figures from the saved results, without refitting.
