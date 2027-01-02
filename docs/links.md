# Links and wrapping

In a circular GLM, a linear predictor combines an intercept with
effects of treatment, density, or other predictors. An **inverse link** turns
that sum into a parameter of the von Mises distribution:

$$
\mu = g_\mu^{-1}(\eta_\mu),
\qquad
\kappa = g_\kappa^{-1}(\eta_\kappa).
$$

The mean direction uses the identity link: the linear predictor is used as
the mean direction without any transformation. The von Mises likelihood is
periodic, so it treats the predictor as a direction on the circle. The concentration link maps its predictor to positive
values. This lets the same regression
framework describe both reorientation and changes in directional
consistency. See the [visual regression guide](regression-basics.md) for what GLMs and
multilevel GLMs estimate, and the
[GLM chapter](math/circular-glms.md) for the equations.

## Why gradients matter

The posterior is sampled with Hamiltonian Monte Carlo (HMC) and its adaptive
variant, the No-U-Turn Sampler (NUTS). These samplers move through the
unconstrained coefficients by following the gradient of the log posterior.
Every gradient with respect to a coefficient passes through the inverse link
by the chain rule:

$$
\frac{\partial \log p}{\partial \beta_m}
= \frac{\partial \log p}{\partial \mu}\,
  \frac{\partial \mu}{\partial \eta_\mu}\, x_m,
\qquad
\frac{\partial \log p}{\partial \alpha_m}
= \frac{\partial \log p}{\partial \kappa}\,
  \frac{\partial \kappa}{\partial \eta_\kappa}\, x_m.
$$

The link derivative $\partial\mu/\partial\eta_\mu$ or
$\partial\kappa/\partial\eta_\kappa$ multiplies every gradient. If it
falls to zero, the likelihood stops informing the coefficient in that region and
the sampler drifts on the prior alone. A good inverse link therefore keeps this
derivative away from zero wherever the posterior puts its mass. Variational
inference and other methods built on automatic differentiation depend on the
same derivative.

## Mean direction: the identity link

The von Mises density depends on $\mu$ only through $\cos(y-\mu)$, which
repeats every $2\pi$ (360°). The likelihood therefore wraps the mean direction
itself, and the mean-direction predictor can stay **unwrapped** on the real
line. `unwrap` uses the identity link,

$$
g_\mu^{-1}(\eta) = \eta,
\qquad
\frac{\partial \mu}{\partial \eta_\mu} = 1,
$$

so the gradient is the same everywhere. It does not depend on how far the
predictor has travelled or how many multiples of $2\pi$ it has crossed. A mean-direction
coefficient can carry the prediction across the ±180° seam, and around the
circle any number of times, without any jump in the model. This also makes
the model invariant to where zero is placed on the circle: rotating every
observation by a constant shifts the intercept and leaves the fit otherwise
unchanged.

### Wrapping for reporting: the circular modulo

Because $\mu$ lives on the real line, a posterior draw or prediction can fall
outside $-\pi$ to $\pi$, and values that differ by a multiple of $2\pi$ are
the same direction. Wrap them before you summarize or plot them. The circular modulo
wraps any real value to $-\pi$ to $\pi$ (−180° to 180°):

$$
\operatorname{wrap}(\eta) = \bigl((\eta+\pi) \bmod 2\pi\bigr) - \pi
= \eta - 2\pi\left\lfloor \frac{\eta+\pi}{2\pi} \right\rfloor,
$$

which lies in $[-\pi,\pi)$. The function $\operatorname{atan2}(\sin\eta,\cos\eta)$ returns the same
direction, $\arg(e^{i\eta})$. It differs only in which end of the
interval it reports at $\pm\pi$, and it needs a sine, a cosine and an
arctangent where the modulo needs an addition, a remainder and a subtraction.

![Two panels plot the mean direction against the linear predictor from −540° to 540°. On the left, circular_modulo wraps it into −180° to 180°, and on the right modulo wraps it into 0° to 360°. Each is a rising line that leaves the top of the window and re-enters at the bottom every full turn. Three linear predictors, −300°, 60° and 420°, all give the same direction, 60°.](assets/link-circular.svg#only-light)
![Two panels plot the mean direction against the linear predictor from −540° to 540°. On the left, circular_modulo wraps it into −180° to 180°, and on the right modulo wraps it into 0° to 360°. Each is a rising line that leaves the top of the window and re-enters at the bottom every full turn. Three linear predictors, −300°, 60° and 420°, all give the same direction, 60°.](assets/link-circular-dark.svg#only-dark)

You can also wrap $\mu$ inside the model.
Because the likelihood is periodic, this gives exactly the same likelihood,
gradient and posterior as the identity link, so there is no reason to. Use
`circular_modulo` from `unwrap.link` (or `wrap_pi` from `unwrap.circular`)
on draws, predictions and contrasts instead.

The bounded link $2\arctan(\eta)$, used in older circular regressions, does
not wrap. It maps the predictor into $(-\pi,\pi)$ with derivative

$$
\frac{\partial \mu}{\partial \eta_\mu} = \frac{2}{1+\eta_\mu^2},
$$

which falls towards zero as $|\eta_\mu|$ grows. Directions near the seam
need large predictors, where the gradient vanishes and the posterior
flattens. A direction just past $\pi$ cannot be reached by a small step,
because the link has to travel back across the whole circle.

Whether results depend on where zero is placed on the circle depends on the
intercept. With the intercept inside the link, $\mu = 2\arctan(\alpha + \beta x)$,
they do. The default von Mises link of brms works this way, and so did Bambi's
before version 0.17. Fisher and Lee (1992) add a baseline direction outside the
link instead, $\mu = \mu_0 + 2\arctan(\beta x)$. Rotating the headings then only
shifts $\mu_0$, but predictions stay within half a turn of it.

## Concentration: softplus or log

Concentration must be positive, so a link function turns the linear predictor
into a positive value. The choice of link decides what a coefficient tells you.
With softplus, a coefficient is approximately a **difference**: how much higher
the concentration $\kappa$ is in one treatment than in another. With the log link,
it describes a **ratio**: how many times higher the concentration is, given by
the exponential of the coefficient. For a continuous predictor, the difference or
ratio is the one between two values of the predictor that are one unit apart.

Differences are easy to interpret and rarely lead to extreme values, so softplus
is a good place to start. The approximation is close once $\kappa$ is above about
2. At lower concentrations the curve bends to stay positive, and the difference
is smaller than the coefficient. You can then compute it from the concentrations
that the model predicts for each treatment.

Softplus is less suited to concentrations that vary widely, for example when
headings range from nearly uniform to tightly clustered. The log link describes
such changes well. However, ratios compound, so several strong effects or wide
priors can together imply implausibly high concentrations. The same can happen
when you predict beyond the range of the data. The priors on the coefficients
therefore need more care with the log link, and smaller standard deviations than
with softplus.

### Softplus

Softplus maps the concentration predictor to positive values:

$$
g_\kappa^{-1}(\eta) = \log\bigl(1+e^{\eta}\bigr).
$$

It behaves like $e^{\eta}$ for very negative predictors and approaches the
identity for large ones. A coefficient is therefore close to a difference in
$\kappa$ when $\kappa$ is above about 2. Its first two derivatives are

$$
\frac{\partial \kappa}{\partial \eta_\kappa}
= \frac{1}{1+e^{-\eta_\kappa}} \in (0,1),
\qquad
\frac{\partial^2 \kappa}{\partial \eta_\kappa^2}
= \frac{e^{-\eta_\kappa}}{\left(1+e^{-\eta_\kappa}\right)^2} \le \tfrac14.
$$

The first derivative is the logistic function. It is positive everywhere, so
every coefficient keeps a gradient, and it approaches 1 for large predictors.
Softplus can also be computed without numerical overflow for large predictors.

![Left: softplus, the exponential and the rectifier plotted against the linear predictor from −5 to 5. The exponential follows softplus for very negative predictors and climbs steeply above zero. Softplus is smooth and positive, close to zero for negative predictors and close to the identity for large ones. One unit from 0 to 1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. Right: the population mean resultant length implied by the softplus concentration rises along an S-shaped curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.](assets/link-positive.svg#only-light)
![Left: softplus, the exponential and the rectifier plotted against the linear predictor from −5 to 5. The exponential follows softplus for very negative predictors and climbs steeply above zero. Softplus is smooth and positive, close to zero for negative predictors and close to the identity for large ones. One unit from 0 to 1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. Right: the population mean resultant length implied by the softplus concentration rises along an S-shaped curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.](assets/link-positive-dark.svg#only-dark)

### Log

The log link has an exponential inverse, $\kappa=e^{\eta_\kappa}$, with
derivatives

$$
\frac{\partial \kappa}{\partial \eta_\kappa}
= \frac{\partial^2 \kappa}{\partial \eta_\kappa^2}
= e^{\eta_\kappa} = \kappa.
$$

The derivative is $\kappa$ itself. The exponential of a coefficient is the ratio
between two concentrations, and it is the same whether $\kappa$ is low or high.

### Which one to use

Start with the log link when you expect concentration to vary widely, or when
your question is about a ratio, such as whether a treatment doubles the
concentration. Otherwise, start with softplus.

When it is not clear which applies, fit the model with both links, using priors
that imply a similar range of $\kappa$. Then compare how well they
[predict held-out individuals](math/multilevel-circular-glms.md#leave-one-individual-out)
and reproduce the observed headings (posterior predictive checks). If one link
predicts clearly better, use it. If they predict equally well, choose the one
that answers your question more directly, and check that your conclusions hold
with both.

In our examples, the log link predicted held-out individuals much better for an earlier
model of the zebras
([Python](notebooks/zebra_group_escape.ipynb) ·
[R](notebooks_r/zebra_group_escape.ipynb)) and for the concentration of each
locust's headings in the marching example
([Python](notebooks/locust_marching.ipynb) ·
[R](notebooks_r/locust_marching.ipynb)), so those models use it. In both,
continuous predictors changed concentration strongly. For the other
concentrations the differences were small.

In Bambi, pass `"kappa": "log"` in place of `"kappa": LINKS["softplus"]`. In
PyMC, use `pm.math.exp`. In brms, the `unwrap_von_mises` family has the
softplus link built in, and the R zebra example defines the same family with a
log link.

### Rectifier

The rectifier $\kappa=\max(\eta_\kappa,\epsilon)$, with $\epsilon$ a small
positive floor, is the identity above the floor. It is not differentiable at
$\eta_\kappa=\epsilon$, and its gradient is zero below it:

$$
\frac{\partial \kappa}{\partial \eta_\kappa}
= \begin{cases} 1, & \eta_\kappa > \epsilon,\\ 0, & \eta_\kappa < \epsilon. \end{cases}
$$

A coefficient whose predictor falls below the floor receives no gradient from
the likelihood. This can be acceptable when the only aim is to keep $\kappa$
positive and the posterior stays well above $\epsilon$.

### Reading concentration effects

With either link, results are easiest to understand as predicted mean resultant
lengths at chosen predictor values. The same difference in $\kappa$ is much more
visible among scattered headings than among tightly clustered ones, as the
right-hand panel of the figure above shows.

### Placing a prior on the predictor scale

For positive $\kappa$, softplus has the inverse

$$
\eta_\kappa = \log\bigl(e^{\kappa}-1\bigr),
\qquad
\frac{\partial \eta_\kappa}{\partial \kappa} = \frac{1}{1-e^{-\kappa}},
$$

which maps a concentration back to the predictor scale. Use it to place a
prior: a concentration intercept centred at $\log(e^{2}-1)\approx1.85$ puts
the prior median of $\kappa$ at 2 at the intercept's reference predictor
values, because softplus is increasing and preserves medians. With the log
link, centre the intercept at $\log 2\approx0.69$ for the same median.

## Mixture weights: logit

A [mixture](math/mixtures.md) has a third kind of parameter, the mixture weight
$\omega$ of a component, which must lie between 0 and 1. The logit link maps a
weight to the predictor scale, and its inverse maps the predictor back:

$$
\operatorname{logit}(\omega) = \log\frac{\omega}{1-\omega},
\qquad
g_\omega^{-1}(\eta) = \operatorname{logit}^{-1}(\eta) = \frac{1}{1+e^{-\eta}}.
$$

The inverse logit is also called the logistic or sigmoid function. In the bat
example ([Python](notebooks/bat_homing.ipynb) · [R](notebooks_r/bat_homing.ipynb)),
$\omega$ is the probability that a step is directed and not random. In the
two-direction locust example ([Python](notebooks/locust_decision.ipynb) ·
[R](notebooks_r/locust_decision.ipynb)), it is the probability that a heading comes
from one direction and not the other. The logit link is not for $\kappa$, which can
be larger than 1.

The derivative is

$$
\frac{\partial \omega}{\partial \eta_\omega} = \omega(1-\omega) \le \tfrac14.
$$

It is largest at $\omega=0.5$, where $\eta_\omega=0$, and falls towards zero as
the weight approaches 0 or 1. When almost all headings come from one component,
the data contain little information about how large $\lvert\eta_\omega\rvert$
is, and the prior has more influence on the posterior. [Mixture weights for
individual animals](priors.md#mixture-weights-for-individual-animals) shows how
to choose it.

A coefficient adds to the log odds of the component, so it multiplies the odds
$\omega/(1-\omega)$ by its exponential. The same coefficient changes $\omega$ less near
0 or 1 than near 0.5, so report predicted weights at chosen predictor values. To place a
prior, centre the intercept at the logit of the weight you expect. For example,
$\operatorname{logit}(0.8)\approx1.39$ gives a prior median weight of 0.8.

`unwrap.link` has both functions, as `logit` and `inverse_logit` (alias
`inv_logit`). In R, use `qlogis` for the logit and `plogis` for its inverse, and
in Stan, `logit` and `inv_logit`.

## Summary

| Inverse link | $g^{-1}(\eta)$ | $\partial g^{-1}/\partial\eta$ | Range of the derivative | Behaviour |
| --- | --- | --- | --- | --- |
| Identity | $\eta$ | 1 | $\{1\}$ | Constant gradient everywhere. The default for $\mu$: the periodic likelihood wraps it |
| Circular modulo | $((\eta+\pi)\bmod 2\pi)-\pi$ | 1, undefined at wrap points | $\{1\}$ almost everywhere | Same likelihood as the identity. Use it to wrap reported angles |
| atan2 | $\operatorname{atan2}(\sin\eta,\cos\eta)$ | 1, undefined at wrap points | $\{1\}$ almost everywhere | Same direction as the circular modulo, with extra trigonometric steps. Same likelihood as the identity |
| $2\arctan$ | $2\arctan(\eta)$ | $2/(1+\eta^2)$ | $(0,2]$ | Vanishing gradient for large $\lvert\eta\rvert$. Not periodic |
| Softplus | $\log(1+e^{\eta})$ | $1/(1+e^{-\eta})$ | $(0,1)$ | Close to 1 for large $\eta$, so a coefficient is approximately a difference in $\kappa$. The default for $\kappa$ |
| Exponential (log link) | $e^{\eta}$ | $e^{\eta}$ | $(0,\infty)$ | Equals $\kappa$, so a coefficient describes a ratio. Suits concentrations that vary widely |
| Rectifier | $\max(\eta,\epsilon)$ | 1 above $\epsilon$, 0 below | $\{0,1\}$ almost everywhere | Not differentiable at $\epsilon$, with zero gradient below it |
| Inverse logit | $1/(1+e^{-\eta})$ | $\omega(1-\omega)$ | $(0,\tfrac14]$ | Smooth and bounded, with a small gradient near 0 and 1. The default for a mixture weight $\omega$ |

## Boundaries

The identity link has no boundaries: $\mu$ can take any real value. The circular wraps are many-to-one: every direction is reached by infinitely
many predictors, one per turn. They have no global inverse. A predictor can be
recovered from a direction only up to a whole number of turns. The endpoint is
a convention. The circular modulo reports $-\pi$ for both $-\pi$ and $\pi$,
and the plain modulo $\eta \bmod 2\pi$ reports directions in $[0,2\pi)$.

Softplus is one-to-one and its inverse is defined for every $\kappa>0$. The
inverse diverges to $-\infty$ as $\kappa\to0$, and in finite precision very
negative predictors give a $\kappa$ that underflows to zero. The exponential is
also one-to-one, with inverse $\log\kappa$, and overflows for predictors above
about 709. The rectifier has no inverse below its floor.

The logit is defined for $0<\omega<1$ and diverges to $\pm\infty$ at the ends. In
finite precision, predictors above about 37 give a weight of exactly 1.

The Python reference lists the [functions and names](reference/python/link.md) that
implement these links, and the R reference has [softplus and its
inverse](reference/r/link.md) and the [brms family](reference/r/families.md).

**Back to:** [the von Mises distribution](math/von-mises.md), the start of the mathematical guide.
