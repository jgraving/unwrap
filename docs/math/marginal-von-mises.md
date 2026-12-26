# Marginal von Mises models

Many experiments record several headings from each animal. Two questions then
matter: how consistently does each animal keep to its own direction, and how
closely do the animals agree on a direction? A treatment can change one without
the other. If all headings are pooled, the two cannot be separated, because either
change makes the pooled headings more or less concentrated.

A [multilevel model](multilevel-circular-glms.md#circular-offsets-between-animal-concentration)
separates the two. Each animal has its own mean direction, and the model has a
concentration at each level:

- $\kappa$ is the concentration of the headings **within** an animal. It is
  high when the headings of an animal vary little around its own mean
  direction.
- $\kappa_\mu$ is the concentration of the mean directions **between**
  animals. It is high when different animals move in similar directions.

In the figure below, the animals on the left each move in a consistent
direction, but do not agree on one. The animals on the right agree on a
direction, but the headings of each animal vary a lot.

![Two ring plots, each with six animals. Left: each animal's heading density is narrow (within-animal concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (between-animal concentration 0.5). Right: each animal's headings are broad (within-animal concentration 2), but all six animals share almost the same mean direction (between-animal concentration 15). Simulated headings sit on the outer rim.](../assets/glmm-within-between.svg#only-light)
![Two ring plots, each with six animals. Left: each animal's heading density is narrow (within-animal concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (between-animal concentration 0.5). Right: each animal's headings are broad (within-animal concentration 2), but all six animals share almost the same mean direction (between-animal concentration 15). Simulated headings sit on the outer rim.](../assets/glmm-within-between-dark.svg#only-dark)

The difficulty is fitting this model. The usual way is to sample the mean
direction of every animal with MCMC, together with the other parameters. The
[locust example](../notebooks/locust_marching.ipynb) then has 454 directions to
sample, although the questions are only about the two concentrations. Such a
model can be slow to sample, and it may not converge when the animals move in
almost the same direction and $\kappa_\mu$ is very large.

A **marginal von Mises model** solves this by integrating the mean directions out
of the likelihood (marginalizing them): the likelihood averages over all
directions that an animal could have, weighted by their density in the
population. This has three consequences:

- **The result is the same.** The von Mises distribution is conjugate to itself
  for the mean direction, so the integral has an exact formula. The two
  concentrations have the same posterior as in the model that samples every
  mean direction.
- **Sampling is more efficient.** The model has one fewer parameter for each
  animal. In the locust example, this gave 23 to 41 times as many effective
  samples for the same number of gradient evaluations
  ([comparison](https://github.com/jgraving/unwrap/blob/main/notebooks/locust_marching/checks/integrated_directions.py)).
- **Nothing is lost.** The mean direction of each animal can be
  [calculated after sampling](#the-mean-direction-of-each-animal).

The `unwrap` packages have the model as a family for Bambi (`MarginalVonMises`)
and brms (`marginal_von_mises`). $\kappa$, $\kappa_\mu$ and the mean direction
of the population each have their own formula, and can depend on predictors such
as a treatment or the density of the group.

## When to use it

Use a marginal von Mises model when you have several headings per animal and

- you ask whether a predictor changes the **between-animal concentration**, for
  example whether animals agree more closely on a direction after a
  disturbance;
- you want to separate this agreement from how closely each animal keeps to its
  own direction;
- a model that samples a mean direction for each animal is slow or does not
  converge. This happens with many animals, and when the animals move in almost
  the same direction, so that $\kappa_\mu$ is very large.

The groups do not have to be animals. They can be recordings, colonies or
flocks, or each animal in each condition.

The data have **one row for each group**, which holds the number of its
headings and the sums of their cosines and sines. A predictor can differ
between rows, but not between the headings of one row. With one row per animal,
the integrated direction is an individual-level intercept. With one row per
animal and condition, each animal has a separate direction in every condition.
Other individual-level effects, such as slopes, are sampled as usual.

Use another model when

- a predictor changes from heading to heading, such as speed at each step: a
  [multilevel GLM](multilevel-circular-glms.md), or a model in PyMC or Stan if $\kappa_\mu$ also
  depends on a continuous predictor;
- there is only one heading per animal, which cannot separate $\kappa$ from
  $\kappa_\mu$: a [circular GLM](circular-glms.md);
- some headings are undirected, or animals choose between directions: a
  [mixture](mixtures.md).

## The model

Animal $i$ has $n_i$ headings $y_{ij}$, a mean direction $\phi_i$ and a
concentration $\kappa_i$:

$$
\phi_i\sim\operatorname{VM}(\mu_i,\kappa_{\mu,i}),
\qquad
y_{ij}\sim\operatorname{VM}(\phi_i,\kappa_i).
$$

The population direction $\mu_i$ and both concentrations can depend on
predictors with one value per animal. The equations below leave out the index
of $\mu$ and $\kappa_\mu$.

## The integral

The likelihood of all headings of animal $i$, without $\phi_i$, is

$$
p(\mathbf y_i\mid\mu,\kappa_i,\kappa_\mu)
=\int_{-\pi}^{\pi}\operatorname{VM}(\phi_i\mid\mu,\kappa_\mu)
\prod_{j=1}^{n_i}\operatorname{VM}(y_{ij}\mid\phi_i,\kappa_i)\,\mathrm d\phi_i .
$$

Let $C_i=\sum_j\cos y_{ij}$ and $S_i=\sum_j\sin y_{ij}$. The exponents of the
von Mises densities add up like vectors:

$$
\kappa_i\sum_j\cos(y_{ij}-\phi_i)+\kappa_\mu\cos(\phi_i-\mu)
=a_i\cos\phi_i+b_i\sin\phi_i,
$$

$$
a_i=\kappa_i C_i+\kappa_\mu\cos\mu,
\qquad
b_i=\kappa_i S_i+\kappa_\mu\sin\mu .
$$

The integral of $\exp(a_i\cos\phi_i+b_i\sin\phi_i)$ over the circle is
$2\pi I_0(r_i)$, where $r_i=\sqrt{a_i^2+b_i^2}$ is the length of the summed
vector. This gives

$$
p(\mathbf y_i\mid\mu,\kappa_i,\kappa_\mu)
=\frac{I_0(r_i)}{\bigl(2\pi I_0(\kappa_i)\bigr)^{n_i}\,I_0(\kappa_\mu)} .
$$

The likelihood has one term per animal instead of one per heading, and needs
only $n_i$, $C_i$ and $S_i$, which are calculated once before sampling.

## The mean direction of each animal

The mean directions are not lost. The conditional posterior of each one, given
the other parameters, is a von Mises distribution:

$$
\phi_i\mid\mathbf y_i,\mu,\kappa_i,\kappa_\mu
\sim\operatorname{VM}\bigl(\operatorname{atan2}(b_i,a_i),\,r_i\bigr).
$$

One draw of $\phi_i$ for each posterior draw of the other parameters gives its
exact posterior. The distribution also shows how a multilevel model combines
information. The animal's own headings contribute a vector of length
$\kappa_i\sqrt{C_i^2+S_i^2}$, and the population contributes one of length
$\kappa_\mu$. An animal with few or variable headings is pulled more strongly
towards $\mu$ ([partial pooling](../regression-basics.md)).

## In code

The `unwrap` packages have this likelihood as a model family for Bambi and
brms. The data have one row for each animal and condition, with the number of
headings $n$ and the sums $C$ and $S$. The formulas set the predictors of the
population direction, of the concentration of the headings within animals
(`kappa`) and of the concentration of the mean directions between animals
(`kappa_mu`, or `kappamu` in brms). `resultant_vectors` makes this
table from the headings, and its argument `by` has to include every predictor.
In this example, `y` holds the headings in radians, and both concentrations
depend on a predictor `order`.

=== "Python (Bambi)"

    ```python
    import bambi as bmb
    import numpy as np

    from unwrap.circular import resultant_vectors
    from unwrap.families import MarginalVonMises, draw_group_directions

    animals = resultant_vectors(df, "y", by=["animal", "order"])
    model = bmb.Model(
        bmb.Formula(
            "c(n, C, S) ~ 1",
            "kappa ~ order + (1 | animal)",
            "kappa_mu ~ order",
        ),
        animals,
        family=MarginalVonMises({"kappa": "log"}),  # kappa_mu has a softplus link
        priors={
            "Intercept": bmb.Prior("VonMises", mu=0, kappa=3),
            "kappa": {
                "Intercept": bmb.Prior("Normal", mu=np.log(2), sigma=0.5),
                "order": bmb.Prior("Normal", mu=0, sigma=1),
                "1|animal": bmb.Prior(
                    "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1)
                ),
            },
            "kappa_mu": {
                "Intercept": bmb.Prior("Normal", mu=2, sigma=1),
                "order": bmb.Prior("Normal", mu=0, sigma=2),
            },
        },
    )
    idata = model.fit(random_seed=1)

    # the mean direction of each animal, one draw per posterior draw
    model.predict(idata, kind="response_params")
    post = idata.posterior
    phi = draw_group_directions(
        post["mu"].values, post["kappa"].values, post["kappa_mu"].values,
        animals["C"], animals["S"], seed=1,
    )
    ```

=== "R (brms)"

    ```r
    library(brms)
    library(unwrap)

    animals <- resultant_vectors(df, "y", by = c("animal", "order"))

    fit <- brm(
      bf(n | vreal(C, S) ~ 1,
         kappa ~ order + (1 | animal),
         kappamu ~ order),
      data = animals,
      family = marginal_von_mises(link_kappa = "log"),  # kappamu has a softplus link
      stanvars = stan_marginal_von_mises,
      prior = c(
        prior(von_mises(0, 3), class = Intercept),
        prior(normal(log(2), 0.5), class = Intercept, dpar = kappa),
        prior(normal(0, 1), class = b, dpar = kappa),
        prior(normal(0, 1), class = sd, dpar = kappa),
        prior(normal(2, 1), class = Intercept, dpar = kappamu),
        prior(normal(0, 2), class = b, dpar = kappamu)
      ),
      init = 0,
      backend = "cmdstanr"
    )

    # the mean direction of each animal, one draw per posterior draw
    draws <- function(dpar) posterior_linpred(fit, dpar = dpar, transform = TRUE)
    phi <- draw_group_directions(draws("mu"), draws("kappa"), draws("kappamu"),
                                 animals$C, animals$S)
    ```

    brms warns that the prior `von_mises(0, 3)` has a lower and an upper bound that the
    parameter does not have. The warning has no effect on the fit.

The [Python](../reference/python/families.md#unwrap.families.MarginalVonMises) and
[R](../reference/r/families.md#marginal_von_mises) references describe the arguments.

For a model that the family does not cover, the likelihood can also be written in
PyMC or Stan. Here, `y` holds the headings in radians and `animal` the number
of the animal for each heading, from 0 in Python and from 1 in R.

=== "Python (PyMC)"

    ```python
    import numpy as np
    import pymc as pm
    import pytensor.tensor as pt

    from unwrap.distributions import log_i0

    n = np.bincount(animal)
    C = np.bincount(animal, np.cos(y))
    S = np.bincount(animal, np.sin(y))

    with pm.Model() as model:
        mu = pm.VonMises("mu", 0, 3)
        kappa_mu = pm.HalfNormal("kappa_mu", 5)
        intercept = pm.Normal("intercept", np.log(2), 0.5)
        sigma = pm.HalfNormal("sigma", 1)
        z = pm.Normal("z", 0, 1, shape=len(n))
        kappa = pt.exp(intercept + sigma * z)

        a = kappa * C + kappa_mu * pt.cos(mu)
        b = kappa * S + kappa_mu * pt.sin(mu)
        r = pt.sqrt(a**2 + b**2 + 1e-12)  # keeps the gradient finite at 0
        pm.Potential(
            "headings",
            log_i0(r) - log_i0(kappa_mu) - n * (log_i0(kappa) + np.log(2 * np.pi)),
        )
        idata = pm.sample()

    # the mean direction of each animal, one draw per posterior draw
    post = idata.posterior.to_dataset().stack(sample=("chain", "draw"))
    mu_, kappa_mu_ = post["mu"].values, post["kappa_mu"].values
    kappa_ = np.exp(post["intercept"].values + post["sigma"].values * post["z"].values)
    vector = kappa_ * (C + 1j * S)[:, None] + kappa_mu_ * np.exp(1j * mu_)
    phi = np.random.default_rng(1).vonmises(np.angle(vector), np.abs(vector))
    ```

=== "R (Stan)"

    ```r
    n <- as.vector(table(animal))
    C <- as.vector(tapply(cos(y), animal, sum))
    S <- as.vector(tapply(sin(y), animal, sum))
    ```

    ```stan
    transformed parameters {
      vector[I] kappa = exp(intercept + sigma * z);
      vector[I] a = kappa .* C + kappa_mu * cos(mu);
      vector[I] b = kappa .* S + kappa_mu * sin(mu);
    }
    model {
      // priors for mu, kappa_mu, intercept, sigma and z go here
      for (i in 1:I) {
        target += log_modified_bessel_first_kind(0, sqrt(a[i]^2 + b[i]^2 + 1e-12))
                  - log_modified_bessel_first_kind(0, kappa_mu)
                  - n[i] * (log_modified_bessel_first_kind(0, kappa[i]) + log(2 * pi()));
      }
    }
    generated quantities {
      vector[I] phi;
      for (i in 1:I) {
        phi[i] = von_mises_rng(atan2(b[i], a[i]), hypot(a[i], b[i]));
      }
    }
    ```

## Beyond the family

The exact integral also covers some models that the family does not have:

- Predictors that change between the headings of an animal. Write $\phi_i$ as
  an offset from the population direction $\mu_{ij}$, and replace
  $\kappa_i C_i$ and $\kappa_i S_i$ by
  $\sum_j\kappa_{ij}\cos(y_{ij}-\mu_{ij})$ and
  $\sum_j\kappa_{ij}\sin(y_{ij}-\mu_{ij})$. These sums depend on the
  parameters and are calculated at every step of the sampler, so this version
  needs PyMC or Stan.
- [Leave-one-individual-out](multilevel-circular-glms.md#leave-one-individual-out), which uses the
  same integral to score a new animal, however the model was fitted.

## Examples

- The zebra example ([Python](../notebooks/zebra_group_escape.ipynb) ·
  [R](../notebooks_r/zebra_group_escape.ipynb)) uses the family. It has one row
  per zebra and period, and compares both concentrations before and after an
  approach.
- The locust marching example ([Python](../notebooks/locust_marching.ipynb) ·
  [R](../notebooks_r/locust_marching.ipynb)) writes the same likelihood in PyMC
  and Stan. Both concentrations depend on the order and density of the group.
  The page also compares the results with a fit that samples the mean
  directions.
