# Marginal von Mises models

A marginal von Mises model describes repeated headings from many animals with
two concentrations:

- $\kappa$ is the concentration of the headings **within** an animal. It is
  high when the headings of an animal vary little around its own mean
  direction.
- $\kappa_\mu$ is the concentration of the mean directions **between**
  animals. It is high when different animals move in similar directions.

The figure below shows why a model needs both. On the left, each animal moves in
a consistent direction, but the animals do not agree on one. On the right, the
animals agree on a direction, but the headings of each animal vary a lot.

![Two ring plots, each with six animals. Left: each animal's heading density is narrow (concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (alignment 0.5). Right: each animal's headings are broad (concentration 2), but all six animals share almost the same mean direction (alignment 15). Simulated headings sit on the outer rim.](../assets/glmm-alignment.svg#only-light)
![Two ring plots, each with six animals. Left: each animal's heading density is narrow (concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (alignment 0.5). Right: each animal's headings are broad (concentration 2), but all six animals share almost the same mean direction (alignment 15). Simulated headings sit on the outer rim.](../assets/glmm-alignment-dark.svg#only-dark)

In a marginal model, $\kappa$, $\kappa_\mu$ and the mean direction of the
population can each depend on predictors, such as a treatment or the density of
the group. The `unwrap` packages have the model as a family for Bambi
(`MarginalVonMises`) and brms (`marginal_von_mises`), with one formula for each
of the three.

"Marginal" means that the mean direction of each animal is not a parameter that
the sampler has to estimate. The likelihood averages over all directions that
the animal could have. For von Mises distributions this average has an exact
formula, so nothing is approximated: the
[multilevel model](glmms.md#circular-offsets-between-animal-alignment) that
samples every mean direction has the same posterior. The marginal model has
fewer parameters and usually samples more efficiently. The mean direction of
each animal can still be calculated after sampling.

## When to use it

Use a marginal von Mises model when you have several headings per animal and

- you ask whether a predictor changes the **agreement between animals**, for
  example whether animals move in more similar directions after a disturbance;
- you want to separate this agreement from how closely each animal keeps to its
  own direction;
- a model that samples a mean direction for each animal is slow or does not
  converge. This happens with many animals, and when the animals move in almost
  the same direction, so that $\kappa_\mu$ is very large.

The groups do not have to be animals. They can be recordings, colonies or
flocks, or each animal in each condition.

The data have **one row for each group**, which holds the number of its
headings and the sums of their cosines and sines. This sets the limits of the
model: a predictor can differ between rows, but not between the headings of one
row.

| Your data or question | Marginal family? | Model |
| --- | --- | --- |
| Each animal is measured in one condition | Yes | One row per animal |
| Each animal is measured in several conditions | Yes | One row per animal and condition. See [random intercepts and slopes](#random-intercepts-and-slopes) for how the conditions of one animal are related |
| A continuous predictor with one value per animal or trial, such as group density | Yes | One row per animal or trial, with the predictor in any of the three formulas |
| A predictor that changes from heading to heading, such as speed at each step | No | A [multilevel GLM](glmms.md) with a sampled direction for each animal, such as `(1 | animal)` in the formula of the mean direction. If $\kappa_\mu$ also depends on a continuous predictor, write the model in PyMC or Stan |
| One heading per animal | No | A [circular GLM](glms.md). One heading per animal cannot separate $\kappa$ from $\kappa_\mu$ |
| Some headings are undirected, or animals choose between directions | No | A [mixture](mixtures.md) |

Like a multilevel GLM, the model assumes that the headings of an animal are
independent once its mean direction is known.

## Random intercepts and slopes

The family integrates out one mean direction for each row of the data. What
this means depends on the rows, and other individual effects can be added to
the formulas. They are sampled as in any multilevel GLM.

| Individual effect | How the family handles it |
| --- | --- |
| Random intercept of the mean direction | Integrated out, with one row per animal |
| Random slope of the mean direction for a condition | Integrated out, with one row per animal and condition. Each animal has a separate mean direction in every condition, so its change between conditions can differ from that of other animals. The directions of one animal in different conditions are independent of each other |
| Animals that keep part of their direction across conditions | Add `(1 | animal)` to the formula of the mean direction. This effect is sampled |
| Random slope of the mean direction for a continuous predictor | Add `(1 + x | animal)` to the formula of the mean direction, with one row for each animal and value of `x`. These effects are sampled |
| Random intercepts and slopes of $\kappa$ | Add them to the formula of `kappa`, such as `(1 + x | animal)`. They are sampled |

Adding an individual effect to the mean direction changes the meaning of
$\kappa_\mu$. Without it, $\kappa_\mu$ describes how closely different animals
agree. With `(1 | animal)`, the standard deviation of that effect describes the
differences between animals, and $\kappa_\mu$ describes how closely the mean
directions of one animal in different conditions follow its own prediction.
This needs at least two rows for most animals.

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

The mean directions are not lost. Given the other parameters, each one has a
von Mises distribution:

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
(`kappa_mu`, or `kappamu` in brms). In this example, `y` holds the headings in
radians, and both concentrations depend on a predictor `order`.

=== "Python (Bambi)"

    ```python
    import bambi as bmb
    from unwrap.families import MarginalVonMises, draw_group_directions

    animals = (
        df.assign(C=np.cos(df["y"]), S=np.sin(df["y"]))
        .groupby(["animal", "order"], as_index=False)
        .agg(n=("y", "size"), C=("C", "sum"), S=("S", "sum"))
    )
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

    animals <- aggregate(cbind(n = 1, C = cos(y), S = sin(y)) ~ animal + order,
                         data = df, FUN = sum)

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

The [Python](../api.md#bambi-families-unwrapfamilies) and
[R](../api-r.md) references describe the arguments.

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
- [Leave-one-individual-out](glmms.md#leave-one-individual-out), which uses the
  same integral to score a new animal, however the model was fitted.

The integral is exact only for one von Mises direction per group. Normal
effects on the mean direction, random slopes for a continuous predictor, and
differences between animals in $\kappa$ have no closed form, so they are
sampled.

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
