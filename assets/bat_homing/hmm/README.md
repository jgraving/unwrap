# The bat flights with a hidden Markov model

[PDF](bat_hmm.pdf) · [PNG](bat_hmm.png) · [Data](../../../notebooks/bat_homing/checks/hmm/results)

The study's von Mises–uniform mixture (vMU, open dots) treats successive steps as independent. In the
hidden Markov model (HMM, filled dots), a step can keep the component of the previous one.

**(a)** Effect of each treatment, and of covered eyes with the three treatments pooled: posterior mean and
90% highest-density interval (HDI) of the difference from the control.
**(b)** Prediction of left-out bats, HMM minus vMU, in total and by treatment, with one standard error.
**(c)** The same for models with different treatment terms, each compared with the pooled one.
**(d)** Autocorrelation of the residuals of each model, with 90% intervals over bats. The dotted line,
"Random", is the upper limit of the 90% interval expected if the steps of each bat were in random order.
**(e)** Directedness of the steps around the onset of directed flight in the vMU: from each heading alone,
and in the HMM also from the whole sequence of headings. Means and 90% HDIs.
**(f)** The onset of each bat in both models.

What the models are and how they were fitted: [`checks/hmm`](../../../notebooks/bat_homing/checks/hmm/README.md).

```bash
python notebooks/bat_homing/checks/hmm/figure.py --font-dir /path/to/arial-fonts
```
