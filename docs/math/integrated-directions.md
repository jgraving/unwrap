# Integrating out individual mean directions

In a [multilevel model](glmms.md) with a mean direction for each animal, the
mean directions can be sampled with the other parameters or integrated out of
the likelihood. When they have a von Mises distribution, the integral has an
exact solution. Both versions are the same model with the same posterior, but
the integrated version usually samples more efficiently.

## The model

Animal $i$ has $n_i$ headings $y_{ij}$, a mean direction $\phi_i$ and a
concentration $\kappa_i$:

$$
\phi_i\sim\operatorname{VM}(\mu,\kappa_\mu),
\qquad
y_{ij}\sim\operatorname{VM}(\phi_i,\kappa_i).
$$

$\kappa_i$ is the concentration of the headings within animal $i$, and
$\kappa_\mu$ is the concentration of the mean directions between animals (see
[Circular offsets](glmms.md#circular-offsets-between-animal-alignment)).
Both can depend on predictors, and $\mu$ can too.

Sampling the model directly adds one parameter $\phi_i$ for each animal. This
can be slow when there are many animals, and when $\kappa_\mu$ is very large:
the mean directions are then almost identical, and the sampler has to move
$\kappa_\mu$ and all $\phi_i$ together.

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
    from unwrap.families import GroupedVonMises, draw_group_directions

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
        family=GroupedVonMises({"kappa": "log"}),  # kappa_mu has a softplus link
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

    df$C <- cos(df$y)
    df$S <- sin(df$y)
    df$n <- 1L
    animals <- aggregate(cbind(n, C, S) ~ animal + order, df, sum)

    fit <- brm(
      bf(n | vreal(C, S) ~ 1,
         kappa ~ order + (1 | animal),
         kappamu ~ order),
      data = animals,
      family = grouped_von_mises(link_kappa = "log"),  # kappamu has a softplus link
      stanvars = stan_grouped_von_mises,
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

For a model that needs other changes, the likelihood can also be written in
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

## When the exact integral applies

- The mean directions, or the offsets of the animals from the population
  direction, have a **von Mises** distribution. A Normal offset has no closed
  form.
- The concentrations and the population direction can have any predictors. If
  they change between the headings of one animal, write
  $\phi_i$ as an offset from the population direction $\mu_{ij}$, and replace
  $\kappa_i C_i$ and $\kappa_i S_i$ by
  $\sum_j\kappa_{ij}\cos(y_{ij}-\mu_{ij})$ and
  $\sum_j\kappa_{ij}\sin(y_{ij}-\mu_{ij})$. These sums then depend on the
  parameters and are calculated at every step of the sampler.
- Each heading depends on **one** integrated direction. If an animal has one
  direction in each condition and these are independent, each condition has its
  own integral.
- The differences between animals in concentration are still sampled, because
  their integral has no closed form.

A model with one mean direction per animal that samples without problems does
not need this. The same integral is used to score a new animal in
[leave-one-individual-out](glmms.md#leave-one-individual-out), however the
model was fitted.

## Examples

The full model of the locust marching example
([Python](../notebooks/locust_marching.ipynb) ·
[R](../notebooks_r/locust_marching.ipynb)) and the before and after model of
the zebra example ([Python](../notebooks/zebra_group_escape.ipynb) ·
[R](../notebooks_r/zebra_group_escape.ipynb)) integrate out the mean
directions. The locust page also compares the results with a fit that samples
them.
