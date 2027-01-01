# Mixture extensions

A single von Mises distribution has one preferred direction. Some data instead
combine directed and undirected headings, or contain competing preferred
directions. A mixture describes such data with two component distributions, and its
**mixture weight** $\omega$ is the probability that a heading comes from the first
of them. Mixtures extend the [GLM](circular-glms.md) and [multilevel
GLM](multilevel-circular-glms.md) framework: the weight gets its own linear
predictor, like the mean direction and the concentration. This chapter covers the
two mixtures used in the worked examples: a von Mises component with a uniform
component, and two von Mises components.

Here $\mathcal{M}$ denotes the [von Mises density](von-mises.md), $n$ indexes
observations, and $i$ identifies an animal.

## Directed and undirected headings: von Mises–uniform

The von Mises–uniform mixture (vMU) combines a **von Mises component**, which
describes the directed headings, and a **uniform component**, which describes
the undirected ones:

$$
p(y_n\mid\Theta)
=\omega_n\,\mathcal{M}(y_n\mid\mu_n,\kappa_n)
+(1-\omega_n)\frac{1}{2\pi}.
$$

$\omega_n$ is the mixture weight of the von Mises component: the probability
that an observation comes from it. The mixture weight of the uniform component
is $1-\omega_n$. At $\omega_n=1$ all headings are directed, and at $\omega_n=0$
all are uniform. $\mu_n$ and $\kappa_n$ are the mean direction and the
concentration **of the von Mises component**. The model can therefore separate
a change in how often headings are directed ($\omega_n$) from a change in their
precision ($\kappa_n$), rather than making one concentration absorb both.

Use the same identity and softplus links for $\mu_n$ and $\kappa_n$.
For the mixture weight, define a linear predictor with coefficients $\boldsymbol{\gamma}$:

$$
\begin{aligned}
\eta_{\omega,n}&=\mathbf{x}_n^\top\boldsymbol{\gamma},\\
\omega_n&=\operatorname{logit}^{-1}(\eta_{\omega,n})
=\frac{1}{1+\exp(-\eta_{\omega,n})}.
\end{aligned}
$$

The inverse-logit, also called the sigmoid, maps an unconstrained prediction
to a probability between zero and one. Its forward link is
$\operatorname{logit}(\omega)=\log[\omega/(1-\omega)]$.
Each predictor can therefore change the mean direction, the concentration and
the mixture weight of the von Mises component separately.

### Which component could have generated an observation?

Let $z_n=1$ denote the von Mises component and $z_n=0$ the uniform component.
For a particular parameter draw $\Theta$,

$$
P(z_n=1\mid y_n,\Theta)
=\frac{\omega_n\mathcal{M}(y_n\mid\mu_n,\kappa_n)}
{\omega_n\mathcal{M}(y_n\mid\mu_n,\kappa_n)+(1-\omega_n)/(2\pi)}.
$$

This is the **posterior component probability** of the von Mises component for
heading $y_n$: the probability that this one heading came from it, given its
angle. It is also called the **responsibility**. The mixture weight $\omega_n$ is
the same probability before the angle is known. For example, with $\omega_n=0.7$
and $\kappa_n=2$, a heading at the mean direction came from the von Mises component
with a probability of 0.88, and a heading in the opposite direction with a
probability of 0.12.

Evaluate this probability for each posterior draw and summarize across draws to
include parameter uncertainty. What a component means biologically depends on the
experiment: a high probability alone does not establish a behavioral mechanism.
If $\kappa_n$ is near zero, the von Mises component also becomes nearly uniform, so
the data cannot distinguish a low mixture weight from a low concentration.

![Left: a ring plot of a von Mises–uniform mixture. The blue von Mises component has mixture weight 0.6, mean direction 30° and concentration 6, stacked on the grey uniform component, a constant band with mixture weight 0.4. The black outline is the mixture density. Forty simulated headings sit on the rim. Right: the posterior component probability of the von Mises component, plotted against heading. It is near 0.9 around 30° and falls to almost zero beyond about 90° away.](../assets/mixture-vmu.svg#only-light)
![Left: a ring plot of a von Mises–uniform mixture. The blue von Mises component has mixture weight 0.6, mean direction 30° and concentration 6, stacked on the grey uniform component, a constant band with mixture weight 0.4. The light outline is the mixture density. Forty simulated headings sit on the rim. Right: the posterior component probability of the von Mises component, plotted against heading. It is near 0.9 around 30° and falls to almost zero beyond about 90° away.](../assets/mixture-vmu-dark.svg#only-dark)

Headings near the mean direction are most likely, but never certain, to come
from the von Mises component, because the uniform component has density in
every direction. Headings far from the mean direction almost certainly come
from the uniform component.

### Explore a mixture

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="mixture"></div>

### Directedness: equal prior odds

Animals with different mixture weights get different posterior component
probabilities for the same heading. To compare how directed single headings are
across animals, give the two components equal prior odds: use $\omega=0.5$
instead of the fitted weight,

$$
\frac{\mathcal{M}(y_n\mid\mu_n,\kappa_n)}
{\mathcal{M}(y_n\mid\mu_n,\kappa_n)+1/(2\pi)}.
$$

This **directedness** is 0.5 when both components explain the heading equally
well. It still depends on the animal's mean direction and concentration, but not
on how often the animal is directed. The
[bat homing notebook](../notebooks/bat_homing.ipynb) uses it to show where along
a flight the bats are directed.

## Two competing directions: a two-component von Mises mixture

For two von Mises components,

$$
\begin{aligned}
p(y_n\mid\Theta)
={}&\omega_n\,\mathcal{M}(y_n\mid\mu_{n1},\kappa_{n1})\\
&+(1-\omega_n)\,\mathcal{M}(y_n\mid\mu_{n2},\kappa_{n2}).
\end{aligned}
$$

$\omega_n$ is the mixture weight of component 1, and $1-\omega_n$ that of
component 2. Each component has a mean direction and concentration, with its own
predictor effects if needed. The weight uses the same inverse-logit mapping as
above. Two components need not produce two visibly separate peaks if they
overlap. They describe candidate directional processes, and the fitted density
should be checked against the observations. The mean direction of the whole
mixture can lie between its preferred directions, or be undefined when the
components cancel. Inspect the predictive density and component-specific
predictions as well.

![Two ring plots of two-component von Mises mixtures. Left: components at −60° and 90° with concentration 6 give a mixture with two clear peaks. Right: components at −25° and 25° with concentration 3 overlap, and the mixture has a single broad peak at 0°.](../assets/mixture-two-component.svg#only-light)
![Two ring plots of two-component von Mises mixtures. Left: components at −60° and 90° with concentration 6 give a mixture with two clear peaks. Right: components at −25° and 25° with concentration 3 overlap, and the mixture has a single broad peak at 0°.](../assets/mixture-two-component-dark.svg#only-dark)

## Add animal differences to a mixture

Mixture weights can vary among animals alongside component means and
concentrations. For example, a hierarchical weight model is

$$
\begin{aligned}
\eta_{\omega,in}&=\mathbf{x}_{in}^\top\boldsymbol{\gamma}+c_i,\\
c_i&\sim\mathcal{N}(0,\tau_\omega^2),\\
\omega_{in}&=\operatorname{logit}^{-1}(\eta_{\omega,in}).
\end{aligned}
$$

$c_i$ is an animal-specific offset and $\tau_\omega$ its population standard deviation,
with a suitable hyperprior. Component means and concentrations can have the same
partially pooled coefficients described for [multilevel
GLMs](multilevel-circular-glms.md).

Repeated observations help distinguish animals that each mix between two
directions from animals that consistently choose different directions. Priors
on the offsets $c_i$ matter: narrow distributions favor similar weights among
animals, while wider distributions allow weights close to zero or one. Check
what those priors imply on the probability scale. The mixture treats the
component of each observation as independent of the one before it, given
$\omega_{in}$. Temporal persistence or transitions between states require
additional structure.

## More than two components

Mixtures with three or more von Mises components are possible in principle,
but this guide does not cover them, and no example in this repository fits
or validates one. They are not a routine extension of the two-component
model. Problems that are manageable with two components become severe:

- **Label switching and identifiability.** The number of equivalent relabellings
  grows with the number of components, and components with similar means and
  concentrations are only weakly identified by the data.
- **Multimodal posteriors.** Chains can settle in different modes, so
  convergence diagnostics and posterior summaries become hard to trust.
- **Collapsing or overlapping components.** Two components can merge into
  one direction, or one can take almost no weight or a concentration near
  zero, leaving parameters the data barely inform.
- **Prior sensitivity.** Priors on weights, directions and concentrations shape which
  configurations the sampler explores, and their joint implications on the circle are
  hard to anticipate.
- **Exceptional data.** Even when such a model can be fitted, estimating
  more than two components reliably takes exceptionally good data: many
  headings, usually many animals, and components that are well separated in
  direction. The observations must inform the direction, concentration and
  weight of every extra component.

If an experiment seems to call for more than two directions, first check
whether a two-component or von Mises–uniform model, or a different design,
answers the scientific question. The [locust decision-making
example](../examples.md#testing-mechanistic-hypotheses-for-locust-marching)
is the worked two-component example.

## Component labels and interpretation

When two von Mises components have the same form and the same priors, swapping
their labels leaves the mixture density unchanged, so the labels are not
identified: the data contain no information about which one is "component 1".
A chain can swap the labels partway through, or two chains can use opposite
labels. This **label switching** can make posterior averages of a single
component misleading. Prevent it with a constraint that identifies the
components and has a scientific justification, such as ordering their mean
directions, or relabel the draws after fitting, and check the predictive
density. Ordering angles requires a stated reference direction, because on a
circle neither of two directions comes first.

Fixing one component to uniform removes the vMU model's label symmetry, but
the weight and the concentration are still weakly identified when the two
components are similar, for example when the directed component has a
concentration near zero. For either mixture, compare predictions with observed
angular distributions at both animal and population levels before assigning
biological meaning.

## Implementation

The von Mises–uniform mixture is a
[Bambi family](../reference/python/families.md#unwrap.families.VonMisesUniform). Its three
parameters are the mean direction, the concentration `kappa` and the mixture
weight `w` of the von Mises component. Each takes a formula with predictors and
animal-specific terms:

```python
import bambi as bmb
from unwrap.families import VonMisesUniform
from unwrap.link import inverse_softplus

def animal_offsets(sd):
    return bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=sd))

model = bmb.Model(
    bmb.Formula("heading ~ treatment + (1 | animal)",
                "kappa ~ treatment + (1 | animal)",
                "w ~ treatment + (1 | animal)"),
    data,
    family=VonMisesUniform(),
    priors={
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1),
        "treatment": bmb.Prior("VonMises", mu=0, kappa=2),
        "1|animal": animal_offsets(0.2),
        "kappa": {"Intercept": bmb.Prior("Normal", mu=inverse_softplus(5), sigma=1),
                  "treatment": bmb.Prior("Normal", mu=0, sigma=1),
                  "1|animal": animal_offsets(1)},
        "w": {"Intercept": bmb.Prior("Normal", mu=0, sigma=1),
              "treatment": bmb.Prior("Normal", mu=0, sigma=1),
              "1|animal": animal_offsets(1)},
    },
    center_predictors=False,
)
idata = model.fit()
```

[`summarize_directed`](../reference/python/mixture.md#unwrap.mixture.summarize_directed) then gives the
posterior component probability of the von Mises component for each heading:

```python
from unwrap.mixture import summarize_directed
from unwrap.posterior import stack_draws

model.predict(idata, kind="response_params")
mu, kappa, w = (stack_draws(idata.posterior[name]) for name in ("mu", "kappa", "w"))
table, draws = summarize_directed(data["heading"], mu, kappa, w)
```

Without `w`, it uses equal prior odds and gives the directedness of each heading.

The [bat homing notebook](../notebooks/bat_homing.ipynb) writes the same
kind of model out in PyMC.

The mixture of two von Mises components is a Bambi family too. It has a
formula for each component's mean direction and concentration and for the
mixture weight `w` of component 1:

```python
from unwrap.diagnostics import check_convergence
from unwrap.families import VonMisesMixture
from unwrap.mixture import sort_vonmises_mixture
from unwrap.prior import CircularUniformPrior

direction = {"Intercept": CircularUniformPrior(), "1|animal": animal_offsets(0.2)}
concentration = {"Intercept": bmb.Prior("Normal", mu=inverse_softplus(5), sigma=1)}

model = bmb.Model(
    bmb.Formula("heading ~ 1 + (1 | animal)",
                "mu2 ~ 1 + (1 | animal)",
                "kappa1 ~ 1",
                "kappa2 ~ 1",
                "w ~ 1 + (1 | animal)"),
    data,
    family=VonMisesMixture(),
    priors={
        **direction,
        "mu2": direction,
        "kappa1": concentration,
        "kappa2": concentration,
        "w": {"Intercept": bmb.Prior("Normal", mu=0, sigma=1),
              "1|animal": animal_offsets(1)},
    },
)
idata = sort_vonmises_mixture(model.fit())
print(check_convergence(idata, angles=["Intercept", "mu2_Intercept"]))
```

These priors are the same for both components, so the order of the components
can differ between chains. `sort_vonmises_mixture` puts the components in one
order in every draw, counterclockwise from a direction you choose. Check
convergence after that step.

For more components, or components that share parameters, use the
[`VonMisesMixture`](../reference/python/distributions.md#unwrap.distributions.VonMisesMixture)
distribution in PyMC and write the rest of the model yourself.

The [locust decision-making notebook](../notebooks/locust_decision.ipynb)
fits a two-component mixture to test optic flow against vectorial encoding in marching
locusts. Its data and execution requirements are listed under
[Testing mechanistic hypotheses for locust marching](../examples.md#testing-mechanistic-hypotheses-for-locust-marching).

**Next:** [Circular diagnostics](diagnostics.md).
