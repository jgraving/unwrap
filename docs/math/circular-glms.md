# Circular GLMs

A treatment might cause animals to rotate toward a cue, make their headings more
consistent, or do both. A circular generalized linear model (GLM) describes
these as separate relationships with predictors, using the
[von Mises distribution](von-mises.md) for the observed angles.

## Two regression equations, one angular outcome

Let $n=1,\ldots,N$ index observations. The predictor vector
$\mathbf{x}_n=(1,x_{n1},\ldots,x_{nM})^\top$ includes an intercept and $M$
predictors, such as treatment, density, or an interaction. Define

$$
\begin{aligned}
\eta_{\mu,n}
&=\mathbf{x}_n^\top\boldsymbol{\beta}
=\beta_0+\sum_{m=1}^{M}\beta_m x_{nm},\\
\eta_{\kappa,n}
&=\mathbf{x}_n^\top\boldsymbol{\alpha}
=\alpha_0+\sum_{m=1}^{M}\alpha_m x_{nm}.
\end{aligned}
$$

$\boldsymbol{\beta}$ contains effects on the mean-direction predictor, and
$\boldsymbol{\alpha}$ contains effects on the concentration predictor.
The $\eta$ terms are **linear predictors**: intercepts plus weighted sums of
the explanatory variables, before conversion to distribution parameters.
Each equation can contain a different set of predictors, and concentration can
also be held constant.

## Map predictions onto the circle and positive values

The identity and softplus inverse links give

$$
\begin{aligned}
\mu_n
&=g_\mu^{-1}(\eta_{\mu,n})
=\eta_{\mu,n},\\
\kappa_n
&=g_\kappa^{-1}(\eta_{\kappa,n})
=\log\!\left(1+\exp(\eta_{\kappa,n})\right),\\
y_n\mid\mathbf{x}_n,\boldsymbol{\beta},\boldsymbol{\alpha}
&\sim\mathcal{M}(\mu_n,\kappa_n).
\end{aligned}
$$

The mean direction uses the identity link: the linear predictor is used as
the mean direction without any transformation. The von Mises density depends
on $\mu_n$ only through $\cos(y_n-\mu_n)$, so the likelihood treats the
unwrapped predictor as a direction on the circle. Softplus maps the concentration
predictor to positive values. A log link does too, and is
[worth comparing](../links.md#which-one-to-use). When you report $\mu$, wrap its draws and
predictions to $[-\pi,\pi)$ with the circular modulo,
$\operatorname{wrap}(\eta)=\bigl((\eta+\pi)\bmod 2\pi\bigr)-\pi$. The [link reference](../links.md)
describes the numerical functions and boundary behavior.

![A two-by-two grid against a predictor x from −2 to 2. Top row: the mean-direction linear predictor is a straight line from 30° to 270°. Wrapped with circular_modulo for display, the mean direction rises from 30° to 180°, leaves the top of the axis and continues from −180° to −90°. Bottom row: the concentration linear predictor is a straight line from −1.3 to 2.3, and after softplus the concentration curves upward from about 0.24 to 2.4 and stays positive.](../assets/glm-linear-predictors.svg#only-light)
![A two-by-two grid against a predictor x from −2 to 2. Top row: the mean-direction linear predictor is a straight line from 30° to 270°. Wrapped with circular_modulo for display, the mean direction rises from 30° to 180°, leaves the top of the axis and continues from −180° to −90°. Bottom row: the concentration linear predictor is a straight line from −1.3 to 2.3, and after softplus the concentration curves upward from about 0.24 to 2.4 and stays positive.](../assets/glm-linear-predictors-dark.svg#only-dark)

Each linear predictor is a straight line in the predictor. The mean direction
keeps rotating at a constant rate, even where its wrapped (reported) value passes the
±180° seam, while concentration bends upward and never reaches zero.

Including predictors for both parameters is **distributional regression**:
the experiment can explain directional consistency as well as mean direction.

## Example: a cue can affect direction and consistency separately

For cue absence $x=0$ and presence $x=1$,

$$
\begin{aligned}
\mu(x)&=g_\mu^{-1}(\beta_0+\beta_1x),\\
\kappa(x)&=g_\kappa^{-1}(\alpha_0+\alpha_1x).
\end{aligned}
$$

$\beta_1$ is the treatment's angular shift in radians. For a
continuous predictor, it is the change per predictor unit. $\alpha_1$ is a
change in the concentration predictor $\eta_\kappa$, before the softplus is
applied, so its biological size is best expressed as
the resulting difference in predicted concentrations. For either effect,
derive predictions and contrasts within each posterior draw to preserve
uncertainty.

With the specified links, the corresponding Bambi formula is
`bmb.Formula("heading ~ cue", "kappa ~ cue")`. The
[Python reference](../api.md#model-formulas-with-bambi) connects
this formula to Bambi and PyMC, and the
[circular regression tutorial](../notebooks/circular_regression.ipynb)
shows a complete model specification with priors.

## Bayesian fitting

Let $\Theta$ collect the unknown parameters and
$\mathcal{D}=\{(\mathbf{x}_n,y_n)\}_{n=1}^N$ be the data. Assuming observations
are conditionally independent given the model parameters,

$$
\begin{aligned}
p(\mathcal{D}\mid\Theta)
&=\prod_{n=1}^{N}\mathcal{M}(y_n\mid\mu_n,\kappa_n),\\
p(\Theta\mid\mathcal{D})
&\propto p(\mathcal{D}\mid\Theta)\,p(\Theta).
\end{aligned}
$$

Priors $p(\Theta)$ describe plausible parameters before fitting, and the posterior
describes uncertainty after combining those priors with the observations.
Check priors by simulating headings before fitting, then check sampling
diagnostics and posterior predictions afterward. For repeated observations,
the [multilevel extension](multilevel-circular-glms.md) adds shared animal or group effects. Additional
temporal dependence may require further structure.

**Next:** [Represent individual differences with a multilevel GLM](multilevel-circular-glms.md).
