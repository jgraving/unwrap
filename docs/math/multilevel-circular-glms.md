# Multilevel circular GLMs

Repeated observations can reveal whether each animal keeps a consistent
heading and whether different animals agree. A multilevel GLM (also called a
hierarchical model) extends the [GLM](circular-glms.md) with animal- or
group-specific departures from population effects.

## Add individual effects to the regression coefficients

Let $i$ identify an animal and $n$ an observation from that animal. The
coefficient vectors are

$$
\boldsymbol{\beta}_i=\boldsymbol{\beta}+\mathbf{b}_i,
\qquad
\boldsymbol{\alpha}_i=\boldsymbol{\alpha}+\mathbf{a}_i.
$$

$\boldsymbol{\beta}$ and $\boldsymbol{\alpha}$ are population-level
coefficients. $\mathbf{b}_i$ and $\mathbf{a}_i$ are individual-level effects:
animal-specific offsets for mean direction and concentration. The mixed-model
literature calls them random effects, but in a Bayesian model every parameter,
including $\boldsymbol{\beta}$ and $\boldsymbol{\alpha}$, is a random variable.
An offset can change a baseline intercept, a treatment response, or a continuous
slope. The observation model is

$$
\begin{aligned}
\eta_{\mu,in}&=\mathbf{x}_{in}^\top(\boldsymbol{\beta}+\mathbf{b}_i),\\
\eta_{\kappa,in}&=\mathbf{x}_{in}^\top(\boldsymbol{\alpha}+\mathbf{a}_i),\\
\mu_{in}&=g_\mu^{-1}(\eta_{\mu,in}),\\
\kappa_{in}&=g_\kappa^{-1}(\eta_{\kappa,in}),\\
y_{in}\mid\mathbf{x}_{in},\boldsymbol{\beta}_i,\boldsymbol{\alpha}_i
&\sim\mathcal{M}(\mu_{in},\kappa_{in}).
\end{aligned}
$$

The inverse links are the same identity (for $\mu$) and softplus functions
used in the GLM. The sampling unit can also be a trial, site, or social group, so choose
the grouping and varying effects to match the experiment.

## Partial pooling on the predictor scale

For offsets added to the linear predictors, which can take any real value, a
common construction is

$$
\mathbf{b}_i\sim\mathcal{N}(\mathbf{0},\Sigma_\beta),
\qquad
\mathbf{a}_i\sim\mathcal{N}(\mathbf{0},\Sigma_\alpha).
$$

The covariance matrices $\Sigma_\beta$ and $\Sigma_\alpha$ describe the spread
of animal effects and any modeled association among their intercepts and
slopes. Their unknown scales receive **hyperpriors**, priors on the parameters
of these shared distributions. Learning the spread from all animals induces
**partial pooling**: individual estimates share information while retaining
differences supported by the observations.

These multivariate Normal priors are one predictor-scale construction.
An angular offset can instead use the circular construction below.

## Circular offsets: between-animal concentration

For a genuinely angular effect, such as an animal's baseline directional
offset, a circular alternative is

$$
b_{i,0}\sim\mathcal{M}(0,\kappa_\mu),
\qquad
\mu_i(\mathbf{x}=\mathbf{x}_0)
=\beta_0+b_{i,0},
$$

where $\mathbf{x}_0=(1,0,\ldots,0)^\top$ is the baseline design vector.
This replaces the Normal prior for that angular offset. The remaining
offsets can still use appropriate predictor-scale distributions.

$\kappa_\mu$ is the between-animal concentration: how closely the animals'
mean directions cluster around the population direction. Give it a hyperprior
when estimating it from the data. It is different from $\kappa_{in}$, the
within-animal concentration:

| Quantity | Biological interpretation |
| --- | --- |
| $\kappa_{in}$, within-animal concentration | How closely the headings of an animal follow its own mean direction at the specified predictors |
| $\kappa_\mu$, between-animal concentration | How closely the animals' mean directions agree with the population direction |

Thus, each animal's headings can be concentrated around its own mean
direction (high $\kappa_{in}$) while the mean directions vary between animals
(low $\kappa_\mu$). The reverse is also possible: animals that agree on a
direction but individually wander around it.

![Two ring plots, each with six animals. Left: each animal's heading density is narrow (within-animal concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (between-animal concentration 0.5). Right: each animal's headings are broad (within-animal concentration 2), but all six animals share almost the same mean direction (between-animal concentration 15). Simulated headings sit on the outer rim.](../assets/glmm-within-between.svg#only-light)
![Two ring plots, each with six animals. Left: each animal's heading density is narrow (within-animal concentration 8), but the animals move in very different directions because their mean directions, marked by short grey ticks inside the ring, are spread widely (between-animal concentration 0.5). Right: each animal's headings are broad (within-animal concentration 2), but all six animals share almost the same mean direction (between-animal concentration 15). Simulated headings sit on the outer rim.](../assets/glmm-within-between-dark.svg#only-dark)
Angular treatment offsets can be modeled similarly when supported by the
experimental design.

Bambi's standard group-effect formulas, such as `(1 + cue | animal)`, specify
group effects on the predictor scale. They do not by themselves replace an
offset prior with a von Mises distribution. Circular offset constructions can
be specified explicitly in PyMC to match the intended model. A
[marginal von Mises model](marginal-von-mises.md) has von Mises offsets
that are integrated out of the likelihood. The `unwrap` packages have it as a
family for Bambi and brms formulas, and it often samples more efficiently.

## Predictors on both concentrations

$\kappa_\mu$ can depend on predictors, just as $\kappa$ does. Let
$\phi_i$ be the mean direction of animal $i$, and let $\mathbf{z}_i$
hold predictors that take one value per animal, such as a treatment given
to each animal once:

$$
\begin{aligned}
\phi_i&\sim\mathcal{M}(\mu,\kappa_{\mu,i}),
&\kappa_{\mu,i}&=g_{\kappa_\mu}^{-1}(\mathbf{z}_i^\top\boldsymbol{\gamma}),\\
y_{in}\mid\phi_i&\sim\mathcal{M}(\phi_i,\kappa_i),
&\kappa_i&=g_\kappa^{-1}(\mathbf{z}_i^\top\boldsymbol{\alpha}+a_i).
\end{aligned}
$$

$\boldsymbol{\gamma}$ describes how a predictor changes the agreement
between animals, and $\boldsymbol{\alpha}$ how it changes the consistency
of each animal. The same predictor can have a large effect on one and a
small effect on the other.

![Two panels plot the density at the mean direction against a standardized predictor from −2 to 2, with ring plots of the whole distribution at −2, 0 and 2. Between individuals, the density of the animals' mean directions rises steeply, from near the uniform value of 0.16 to about 0.8 per radian. Within individuals, the density of an animal's headings rises only slightly, from about 0.5 to 0.7 per radian.](../assets/glmm-two-concentrations.svg#only-light)
![Two panels plot the density at the mean direction against a standardized predictor from −2 to 2, with ring plots of the whole distribution at −2, 0 and 2. Between individuals, the density of the animals' mean directions rises steeply, from near the uniform value of 0.16 to about 0.8 per radian. Within individuals, the density of an animal's headings rises only slightly, from about 0.5 to 0.7 per radian.](../assets/glmm-two-concentrations-dark.svg#only-dark)

The [marginal von Mises family](marginal-von-mises.md#in-code) fits this
model with a Bambi or brms formula for each concentration.

Both panels show the density at the center of the distribution, so they
share a scale and can be compared directly. The dashed line is the density
of uniformly distributed directions, $1/(2\pi)$.

Each concentration has its own link. Both must be positive, and the link
for one does not have to be the link for the other. The
[links page](../links.md) compares the choices.

Headings pooled over animals mix the two levels. Their mean resultant
length is the product

$$
R(\kappa_\mu)\,R(\kappa),\qquad R(\kappa)=\frac{I_1(\kappa)}{I_0(\kappa)},
$$

for animals that share $\mu$, $\kappa_\mu$ and $\kappa$. From an increase in
the pooled value alone, we therefore cannot infer which concentration changed.

### Before and after an event

When the same animals are recorded before and after an event, give each
animal a mean direction in each period $p$:

$$
\phi_{ip}\sim\mathcal{M}(\mu_p,\kappa_{\mu,p}),\qquad
y_{ipn}\mid\phi_{ip}\sim\mathcal{M}(\phi_{ip},\kappa_{ip}),\qquad
\log\kappa_{ip}=\alpha_p+a_{ip}.
$$

Three changes can then be read separately:

| Change | What it means |
| --- | --- |
| $\mu_\text{after}-\mu_\text{before}$ | The population rotated |
| $\kappa_{\mu,\text{after}}$ against $\kappa_{\mu,\text{before}}$ | The animals agree more, or less, on a direction |
| $\kappa_{i,\text{after}}$ against $\kappa_{i,\text{before}}$ | Each animal holds its direction more, or less, closely |

![Two ring plots compare the same eight animals before (grey) and after (amber) an event. Between individuals, the density of mean directions rotates from −60° to 70° and becomes narrower, and the dots for the animals' mean directions move closer together. Within a typical individual, the density of its headings rotates the same way and becomes narrower.](../assets/glmm-before-after.svg#only-light)
![Two ring plots compare the same eight animals before (grey) and after (amber) an event. Between individuals, the density of mean directions rotates from −60° to 70° and becomes narrower, and the dots for the animals' mean directions move closer together. Within a typical individual, the density of its headings rotates the same way and becomes narrower.](../assets/glmm-before-after-dark.svg#only-dark)

In this simulated example all three change: the population rotates by 130°,
the animals agree more closely, and each animal's headings are more
concentrated.

The model above does not assume that an animal's direction before the event
says anything about its direction after it. The alternative, one offset per
animal plus a second offset for the change, builds in a limit. If the two
offsets are independent and von Mises, the agreement between animals after
the event, as a mean resultant length, is
$R(\kappa_{\mu,0})\,R(\kappa_{\mu,1})$, which can never be larger than the
agreement before it, $R(\kappa_{\mu,0})$. Use separate directions when an
event might bring animals together.

The [zebra example](../notebooks/zebra_group_escape.ipynb) fits this kind of
model to the headings of zebras before and after a person approaches, with
a separate population direction for each group filmed.

## Choose the level of prediction

The same fitted model supports different biological summaries:

| Target | Calculation |
| --- | --- |
| An observed animal | Use its population coefficients plus estimated offsets |
| The population relationship at zero offsets | Set $\mathbf{a}_i=\mathbf{b}_i=\mathbf{0}$ before applying the links |
| A new animal from the population | Draw new offsets from the fitted population distributions and propagate their uncertainty |

Setting offsets to zero describes a reference animal. It generally differs
from the prediction averaged over animal variation, because averaging
over animals spreads the predicted headings, and because softplus is curved,
so the average $\kappa$ is not softplus of the average predictor. In particular, the within- and between-animal concentrations
both shape the distribution of headings pooled across animals.
Posterior predictive checks at both levels help distinguish these patterns.

![One ring plot with the same population direction, 0°. The blue reference-animal density uses zero offsets and a within-animal concentration of 4, and its 90% highest density arc spans about ±51°. The grey new-animal density averages over offsets between animals with concentration 2: it is lower and broader, with a 90% arc of about ±96°.](../assets/glmm-prediction-levels.svg#only-light)
![One ring plot with the same population direction, 0°. The blue reference-animal density uses zero offsets and a within-animal concentration of 4, and its 90% highest density arc spans about ±51°. The grey new-animal density averages over offsets between animals with concentration 2: it is lower and broader, with a 90% arc of about ±96°.](../assets/glmm-prediction-levels-dark.svg#only-dark)

[`SimulatedGroups`](../reference/python/population.md#unwrap.population.SimulatedGroups) makes the
predictions for a new animal from a fitted Bambi model.

## Leave-one-individual-out

Model comparison by pointwise leave-one-out leaves out one heading. The
rest of that animal's headings stay in, so the score measures prediction
for an animal the model has already seen. To compare models by how well
they predict a **new** animal, leave out all of animal $i$'s headings
$\mathbf{y}_i$ and score them with the animal's offsets drawn from the
population ([Merkle et al., 2019](https://doi.org/10.1007/s11336-019-09679-0)):

$$
p(\mathbf{y}_i\mid\boldsymbol\theta)=\iint\prod_{j}
\operatorname{VM}\!\bigl(y_{ij}\mid \mu_{ij}+b,\ g(\eta_{ij}+a)\bigr)\,
p(b)\,p(a)\,\mathrm{d}b\,\mathrm{d}a,
$$

where $\mu_{ij}$ and $\eta_{ij}$ are the population-level predictors and
$g$ is the concentration inverse link. For a fixed $a$, write
$\kappa_{ij}=g(\eta_{ij}+a)$, $C=\sum_j\kappa_{ij}\cos(y_{ij}-\mu_{ij})$
and $S=\sum_j\kappa_{ij}\sin(y_{ij}-\mu_{ij})$. Then the product depends
on $b$ only through $C\cos b+S\sin b$. With a von Mises offset
$b\sim\operatorname{VM}(0,\kappa_b)$, the integral over $b$ is closed:

$$
\int_{-\pi}^{\pi}e^{C\cos b+S\sin b}\,
\frac{e^{\kappa_b\cos b}}{2\pi I_0(\kappa_b)}\,\mathrm{d}b
=\frac{I_0\!\left(\sqrt{(C+\kappa_b)^2+S^2}\right)}{I_0(\kappa_b)}.
$$

The concentration offset $a\sim\mathcal N(0,\sigma_a^2)$ has no closed
form, so its integral is computed numerically, as a weighted sum of the
integrand at a set of points ([Liu and Pierce, 1994](https://doi.org/10.1093/biomet/81.3.624)). For an animal
with many observations, the likelihood as a function of $a$ is much
narrower than the prior on $a$, so points spread over the prior can miss
it. The points are therefore placed around the value $\hat a$ where the
integrand peaks, found separately for each posterior draw and animal, with
a spacing $\tau$ set by how sharp the peak is.

The specific rules are these. With one concentration offset, the points
follow a trapezoid rule on $a=\hat a+\tau\sinh t$, which places more of
them in the long tail towards $\kappa\to0$. With group slopes on the
concentration, the offsets are integrated jointly with adaptive
Gauss–Hermite quadrature. A Normal offset on $b$ is integrated over the
circle on equally spaced angles, close enough together for the group's
headings.

These integrals give each animal's score under every posterior draw from
one fit to all the data. Pareto smoothed importance sampling (PSIS;
[Vehtari et al., 2017](https://doi.org/10.1007/s11222-016-9696-4),
[2024](https://arxiv.org/abs/1507.02646))
reweights those draws to approximate the fit that would result without that
animal, which avoids refitting the model once per animal. The
approximation is unreliable for an animal that strongly influences the
fit, and the Pareto $\hat k$ diagnostic flags those animals
($\hat k>0.7$): treat their scores with caution, and refit without such an
animal if its score matters. In Python this is
`unwrap.loo.loo_group_marginal`, and in R it is `loo_group_marginal`
from the `unwrap` R package.

**Next:** [Extend the observation model with mixtures](mixtures.md).
