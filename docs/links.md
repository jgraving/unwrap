# 5. Circular and positive links

In a circular GLM, a linear predictor combines an intercept with
effects of treatment, density, or other predictors. An **inverse link** turns
that sum into a parameter of the von Mises distribution. For example,
`circular_modulo` turns a predicted angle into a direction on the circle, and
`softplus` turns a concentration predictor into a positive `kappa`. This lets
the same regression framework describe both reorientation and changes in
directional consistency. See the [model guide](models.md) for GLM and multilevel GLM
formulas and their biological interpretation, and the
[GLM chapter](math/glms.md) for the equations.

## What the inverse links do

A circular inverse link wraps any real-valued prediction onto one turn of the
circle. Predictions that differ by whole turns give the same direction, so a
mean-direction coefficient can move the prediction across the ±180° seam
without any jump in the model itself. Only the displayed range wraps.
`circular_modulo` reports directions in $[-\pi,\pi)$, `modulo` in
$[0,2\pi)$, and `atan2` matches `circular_modulo` apart from the sign at the
boundary.

![Two panels plot the mean direction against the linear predictor from −540° to 540°. On the left, circular_modulo wraps it into −180° to 180°, and on the right modulo wraps it into 0° to 360°. Each is a rising line that leaves the top of the window and re-enters at the bottom every full turn. Three linear predictors, −300°, 60° and 420°, all give the same direction, 60°.](assets/link-circular.svg)

A positive inverse link turns the concentration predictor into a
positive `kappa`. Softplus is close to zero for very negative predictors and
close to the identity for large ones, so equal steps on the predictor scale
give unequal changes in `kappa`, and smaller still in mean resultant length
once concentration is high. Report concentration effects as predicted
`kappa` or mean resultant length at chosen predictor values. The reciprocal
softplus decreases as its predictor increases, and the rectifier has a kink
at zero and no gradient below it.

![Left: softplus, the reciprocal softplus and the rectifier plotted against the linear predictor from −5 to 5. Softplus is smooth and positive, close to zero for negative predictors and close to the identity for large ones. One unit from 0 to 1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. The reciprocal softplus falls as the predictor rises. Right: the population mean resultant length implied by the softplus concentration rises along an S-shaped curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.](assets/link-positive.svg)

In the API, `link` maps a response parameter to predictor scale, and `linkinv`
maps the linear predictor to response-parameter scale. Softplus is an inverse
link, and inverse softplus reverses that mapping for positive inputs. A
concentration coefficient is therefore interpreted before softplus, not as a
constant additive change in `kappa`.

## Backends

| Import | Provides |
| --- | --- |
| `unwrap.link` or `unwrap.link.numpy` | NumPy functions for scalars and arrays |
| `unwrap.link.pymc` | Functions usable in symbolic PyTensor expressions |
| `unwrap.link.bambi.LINKS` | Bambi Link objects combining both backends |

`NUMPY_LINKS`, `PYMC_LINKS`, and `BAMBI_LINKS` are also available from
`unwrap.link`. Importing that package currently loads all three backends.

```python
import numpy as np
from unwrap.link import circular_modulo
from unwrap.link.bambi import LINKS

angles = circular_modulo(np.deg2rad(np.array([179, 181])))
links = {"mu": LINKS["circular_modulo"], "kappa": LINKS["softplus"]}
# Pass links to bmb.Model(..., family="vonmises", link=links).
```

## Names and aliases

| Registry name | Inverse-link operation | Aliases |
| --- | --- | --- |
| `softplus` | `log(1 + exp(eta))` | `logexpm1`, `log1pexp` |
| `reciprocal_softplus` | `1 / softplus(eta)` | `inv_softplus` |
| `modulo` | Wrap to `[0, 2*pi)` | `mod` |
| `circular_modulo` | Wrap to `[-pi, pi)` | `circ_mod`, `shifted_modulo`, `shift_mod`, `rotated_modulo`, `rot_mod` |
| `rectifier` | Floor at float64 machine epsilon | `relu` |
| `atan2` | `atan2(sin(eta), cos(eta))` | None |

These are registry keys. Not every alias is exported as a standalone NumPy
function. Bambi exports Link objects under every registry name.

`inv_softplus` names the **reciprocal** softplus link. The function
`inverse_softplus` is the mathematical inverse of softplus. Their meanings differ.
`shifted_modulo` and `rotated_modulo` are exact aliases of `circular_modulo`,
without any adjustable shift or rotation argument.

## Boundaries and numerical limits

Both -pi and pi map to -pi under `circular_modulo`. `atan2` may give either boundary
sign because of floating-point rounding. All circular wrappers are many-to-one,
with discontinuities at the branch cut. They have no global mathematical inverse, so
the registries use the wrapper in both slots as a modeling convention.

The rectifier also has no inverse and floors at epsilon rather than zero.
Softplus and its inverse use stable formulas, but finite-precision limits still
apply: very negative inputs can underflow to zero. The inverse requires a positive
input for a finite real result, and the reciprocal can overflow near zero.

**Back to:** [the von Mises distribution](math/von-mises.md), the start of the mathematical guide.
