# 6. Links and wrapping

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
[GLM chapter](math/glms.md) for the equations.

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
grows without bound, the posterior becomes steep on the predictor scale and the
sampler needs very small steps. The results are divergences, which are steps
where the sampler's numerical approximation breaks down, and low effective
sample sizes. If it falls to zero, the likelihood stops informing the
coefficient in that region and the sampler drifts on the prior alone. A good
inverse link keeps this derivative bounded and away from zero wherever the
posterior puts its mass. Variational inference and other methods built on
automatic differentiation depend on the same derivative.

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
`circular_modulo` from `unwrap.link` (or `circ_mod` from `unwrap.circular`)
on draws, predictions and contrasts instead.

The bounded link $2\arctan(\eta)$, used in older circular regressions, does
not wrap. It maps the predictor into $(-\pi,\pi)$ with derivative

$$
\frac{\partial \mu}{\partial \eta_\mu} = \frac{2}{1+\eta_\mu^2},
$$

which falls towards zero as $|\eta_\mu|$ grows. Directions near the seam
need large predictors, where the gradient vanishes and the posterior
flattens. A direction just past $\pi$ cannot be reached by a small step,
because the link has to travel back across the whole circle. Results then
depend on where zero is placed on the circle.

## Concentration: softplus

Softplus maps the concentration predictor to positive values:

$$
g_\kappa^{-1}(\eta) = \log\bigl(1+e^{\eta}\bigr).
$$

It behaves like $e^{\eta}$ for very negative predictors and approaches the
identity for large ones. Its first two derivatives are bounded:

$$
\frac{\partial \kappa}{\partial \eta_\kappa}
= \frac{1}{1+e^{-\eta_\kappa}} \in (0,1),
\qquad
\frac{\partial^2 \kappa}{\partial \eta_\kappa^2}
= \frac{e^{-\eta_\kappa}}{\left(1+e^{-\eta_\kappa}\right)^2} \le \tfrac14.
$$

The first derivative is the logistic function. It is positive everywhere, so
every coefficient keeps a gradient, and it never exceeds 1, so the link
cannot make the posterior steeper on the predictor scale than it is on the
$\kappa$ scale. Softplus can also be computed without numerical overflow for large
predictors.

![Left: softplus and the rectifier plotted against the linear predictor from −5 to 5. Softplus is smooth and positive, close to zero for negative predictors and close to the identity for large ones. One unit from 0 to 1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. Right: the population mean resultant length implied by the softplus concentration rises along an S-shaped curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.](assets/link-positive.svg#only-light)
![Left: softplus and the rectifier plotted against the linear predictor from −5 to 5. Softplus is smooth and positive, close to zero for negative predictors and close to the identity for large ones. One unit from 0 to 1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. Right: the population mean resultant length implied by the softplus concentration rises along an S-shaped curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.](assets/link-positive-dark.svg#only-dark)

The exponential (log) link $\kappa=e^{\eta_\kappa}$ also keeps $\kappa$
positive, but

$$
\frac{\partial \kappa}{\partial \eta_\kappa}
= \frac{\partial^2 \kappa}{\partial \eta_\kappa^2}
= e^{\eta_\kappa} = \kappa.
$$

The gradient is multiplied by $\kappa$ itself. Where the data support tightly
concentrated headings, the likelihood already changes sharply with
$\kappa$, and the exponential link amplifies that curvature further. This
forces the sampler to take small steps, which raises the risk of divergences
and makes each draw take longer to compute.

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

Softplus is nonlinear, so equal steps on the predictor scale give unequal
changes in $\kappa$. In the figure, one unit from 0 to 1 raises $\kappa$ by
0.62, and one unit from 3 to 4 raises it by 0.97. The change in mean
resultant length is smaller still once concentration is high. A concentration
coefficient is therefore read on the predictor scale, not as a constant
additive change in $\kappa$. Report concentration effects as predicted
$\kappa$ or mean resultant length at chosen predictor values.

### Inverse softplus for priors

For positive $\kappa$, softplus has the inverse

$$
\eta_\kappa = \log\bigl(e^{\kappa}-1\bigr),
\qquad
\frac{\partial \eta_\kappa}{\partial \kappa} = \frac{1}{1-e^{-\kappa}},
$$

which maps a concentration back to the predictor scale. Use it to place a
prior: a concentration intercept centred at $\log(e^{2}-1)\approx1.85$ puts
the prior median of $\kappa$ at 2 at the intercept's reference predictor
values, because softplus is increasing and preserves medians.

## Summary

| Inverse link | $g^{-1}(\eta)$ | $\partial g^{-1}/\partial\eta$ | Range of the derivative | Behaviour for sampling |
| --- | --- | --- | --- | --- |
| Identity | $\eta$ | 1 | $\{1\}$ | Constant gradient everywhere. The default for $\mu$: the periodic likelihood wraps it |
| Circular modulo | $((\eta+\pi)\bmod 2\pi)-\pi$ | 1, undefined at wrap points | $\{1\}$ almost everywhere | Same likelihood as the identity. Use it to wrap reported angles |
| atan2 | $\operatorname{atan2}(\sin\eta,\cos\eta)$ | 1, undefined at wrap points | $\{1\}$ almost everywhere | Same direction as the circular modulo, with extra trigonometric steps. Same likelihood as the identity |
| $2\arctan$ | $2\arctan(\eta)$ | $2/(1+\eta^2)$ | $(0,2]$ | Vanishing gradient for large $\lvert\eta\rvert$. Not periodic |
| Softplus | $\log(1+e^{\eta})$ | $1/(1+e^{-\eta})$ | $(0,1)$ | Smooth and bounded. The default for $\kappa$ |
| Exponential | $e^{\eta}$ | $e^{\eta}$ | $(0,\infty)$ | Gradient grows with $\kappa$, so high concentrations become steep |
| Rectifier | $\max(\eta,\epsilon)$ | 1 above $\epsilon$, 0 below | $\{0,1\}$ almost everywhere | Not differentiable at $\epsilon$, with zero gradient below it |

## Boundaries

The identity link has no boundaries: $\mu$ can take any real value. The circular wraps are many-to-one: every direction is reached by infinitely
many predictors, one per turn. They have no global inverse. A predictor can be
recovered from a direction only up to a whole number of turns. The endpoint is
a convention. The circular modulo reports $-\pi$ for both $-\pi$ and $\pi$,
and the plain modulo $\eta \bmod 2\pi$ reports directions in $[0,2\pi)$.

Softplus is one-to-one and its inverse is defined for every $\kappa>0$. The
inverse diverges to $-\infty$ as $\kappa\to0$, and in finite precision very
negative predictors give a $\kappa$ that underflows to zero. The rectifier
has no inverse below its floor.

The [Python API guide](api.md#links-unwraplink) lists the functions,
registry names and aliases that implement these links, and the
[R API guide](api-r.md) the Stan and R versions.

**Back to:** [the von Mises distribution](math/von-mises.md), the start of the mathematical guide.
