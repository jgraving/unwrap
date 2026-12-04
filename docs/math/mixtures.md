# 4. Mixture extensions

A single von Mises distribution has one preferred direction. Some data
instead combine directed and undirected headings, or contain competing
preferred directions. Mixtures extend the [GLM](glms.md) and [multilevel GLM](glmms.md)
framework by combining observation densities with estimated weights.

Here $\mathcal{M}$ denotes the [von Mises density](von-mises.md), $n$ indexes
observations, and $i$ identifies an animal.

## Directed and undirected headings: von Mises–uniform

The von Mises–uniform mixture (vMU) combines a directional component and a
uniform component:

$$
p(y_n\mid\Theta)
=\omega_n\,\mathcal{M}(y_n\mid\mu_n,\kappa_n)
+(1-\omega_n)\frac{1}{2\pi}.
$$

$\omega_n$ is the probability that an observation comes from the directed
component, and $1-\omega_n$ is the probability of the uniform component.
$\kappa_n$ describes consistency **within the directed component**. The model
can therefore separate a change in the prevalence of directed headings from
a change in their precision, rather than making one concentration absorb both.

Use the same circular-modulo and softplus links for $\mu_n$ and $\kappa_n$.
For the weight, define a linear predictor with coefficients $\boldsymbol{\gamma}$:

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
Predictors can change mean direction, directed-component concentration, and
the directed fraction separately.

### Which component could have generated an observation?

Let $w_n=1$ denote the directed component and $w_n=0$ the uniform component.
For a particular parameter draw $\Theta$,

$$
P(w_n=1\mid y_n,\Theta)
=\frac{\omega_n\mathcal{M}(y_n\mid\mu_n,\kappa_n)}
{\omega_n\mathcal{M}(y_n\mid\mu_n,\kappa_n)+(1-\omega_n)/(2\pi)}.
$$

This **responsibility** is a probability of component membership under the
model. Evaluate it for each posterior draw and summarize across draws to
include parameter uncertainty. A component's biological interpretation
depends on the experiment, and membership alone does not establish a behavioral
mechanism. If $\kappa_n$ is near zero, the directed component also becomes
nearly uniform, making its weight difficult to distinguish from concentration.

![Left: a ring plot of a von Mises–uniform mixture. The blue directed component has weight 0.6, mean 30° and concentration 6, stacked on the grey uniform component, a constant band of weight 0.4. The black outline is the mixture density. Forty simulated headings sit on the rim. Right: the probability that a heading came from the directed component, plotted against heading. It is near 0.9 around 30° and falls to almost zero beyond about 90° away.](../assets/mixture-vmu.svg)

Headings near the directed mean are most likely, but never certain, to come
from the directed component, because the uniform component has density in
every direction. Far from the mean, membership in the uniform component is
nearly certain.

## Two competing directions: a two-component von Mises mixture

For two directional components,

$$
\begin{aligned}
p(y_n\mid\Theta)
={}&\omega_n\,\mathcal{M}(y_n\mid\mu_{n1},\kappa_{n1})\\
&+(1-\omega_n)\,\mathcal{M}(y_n\mid\mu_{n2},\kappa_{n2}).
\end{aligned}
$$

Each component has a mean direction and concentration, with its own predictor
effects if needed. The weight uses the same inverse-logit mapping as above.
Two components need not produce two visibly separate peaks if they overlap.
They describe candidate directional processes, and the fitted density should
be checked against the observations. The mean of the whole mixture can lie
between its preferred directions or be undefined when their effects cancel.
Inspect the predictive density and component-specific predictions as well.

![Two ring plots of two-component von Mises mixtures. Left: components at −60° and 90° with concentration 6 give a mixture with two clear peaks. Right: components at −25° and 25° with concentration 3 overlap, and the mixture has a single broad peak at 0°.](../assets/mixture-two-component.svg)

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

$c_i$ is an animal-specific offset and $\tau_\omega$ its population standard
deviation, with a suitable hyperprior. Component means and concentrations
can have the same partially pooled coefficients described for [multilevel GLMs](glmms.md).

Repeated observations help distinguish animals that each mix between two
directions from animals that consistently choose different directions.
Priors on the weight offsets matter: narrow distributions favor similar
weights among animals, while wider distributions allow weights close to
zero or one. Check what those priors imply on the probability scale.
This mixture specifies component probabilities for observations. Temporal
persistence or transitions between states require additional structure.

## More than two components

For $K$ directional components, the general model is

$$
p(y_n\mid\Theta)
=\sum_{k=1}^{K}\pi_{nk}\,\mathcal{M}(y_n\mid\mu_{nk},\kappa_{nk}),
\qquad \sum_{k=1}^{K}\pi_{nk}=1.
$$

The weights $\pi_{nk}$ are positive probabilities. Each component can use
regressions for its mean and concentration, with the same links as before:

$$
\begin{aligned}
\mu_{nk}&=g_\mu^{-1}(\mathbf{x}_n^\top\boldsymbol{\beta}_k),\\
\kappa_{nk}&=g_\kappa^{-1}(\mathbf{x}_n^\top\boldsymbol{\alpha}_k).
\end{aligned}
$$

The **softmax** inverse link maps weight predictors to probabilities that sum
to one:

$$
\eta_{\pi,nk}=\mathbf{x}_n^\top\boldsymbol{\gamma}_k,
\qquad
\pi_{nk}=\frac{\exp(\eta_{\pi,nk})}
{\sum_{j=1}^{K}\exp(\eta_{\pi,nj})}.
$$

Adding the same constant to every weight predictor leaves all weights
unchanged. Fix one reference predictor, such as $\eta_{\pi,nK}=0$, or impose
a sum-to-zero constraint to remove this redundancy. This is separate from
the component-label issue below. For numerical stability, subtract the
largest weight predictor before evaluating the exponentials. The weights
are unchanged. The [optic-flow vs. vectorial encoding analysis in
marching locusts](../examples.md#testing-optic-flow-vs-vectorial-encoding-in-marching-locusts)
uses two components. Additional components require more data and careful evaluation.

## Component labels and interpretation

With exchangeable von Mises components, swapping component labels leaves the
mixture density unchanged. This **label switching** can make component-wise
posterior averages misleading. Use scientifically justified identifying
structure or appropriate posterior relabelling, and check the predictive
density. Ordering angles requires an explicit circular reference convention.

Fixing one component to uniform removes the vMU model's label symmetry, but
does not prevent weak identification when its components look similar.
For either mixture, compare predictions with observed angular distributions
at both animal and population levels before assigning biological meaning.

## Implementation

The
[`VonMisesMixture` helper](../api.md#distributions-unwrapdistributions)
combines von Mises components. Component regressions, weight links,
priors, and identifying structure belong in the model specification. The
vMU equation also requires a uniform component.

See the [biological examples](../examples.md) for the optic-flow vs.
vectorial encoding analysis in marching locusts, along with its data and
execution requirements.

**Next:** [Circular and positive link functions](../links.md).
