"""Simulated data with known parameters, to test a circular regression."""
import numpy as np
import pandas as pd
import pymc as pm
from typing import Tuple, Union
from unwrap.link.pymc import LINKS

__all__ = ["generate_circular_regression_data"]


def generate_circular_regression_data(
    num_samples: int,
    x_range: Tuple[Union[int, float], Union[int, float]],
    mean_intercept: float,
    mean_slope: float,
    conc_intercept: float,
    conc_slope: float,
    mean_link: str,
    conc_link: str,
    seed: int = 42,
) -> pd.DataFrame:
    """Simulate headings from a von Mises regression on one predictor.

    The predictor ``x`` is uniform within ``x_range``. The mean direction is
    ``mean_intercept + mean_slope * x`` and the concentration
    ``conc_intercept + conc_slope * x``, each after its inverse link.

    Parameters
    ----------
    num_samples : int
        Number of headings.
    x_range : tuple of float
        Lowest and highest value of the predictor.
    mean_intercept, mean_slope : float
        Coefficients of the mean direction, in radians.
    conc_intercept, conc_slope : float
        Coefficients of the concentration, on the scale of the predictor.
    mean_link : str
        Name of the link of the mean direction, such as ``"identity"``.
    conc_link : str
        Name of the link of the concentration, such as ``"softplus"``. The module
        :mod:`unwrap.link` lists the names.
    seed : int, default 42
        Seed of the random numbers.

    Returns
    -------
    pandas.DataFrame
        One row per heading, with the predictor ``x``, the heading ``y`` in radians,
        and the true ``mean`` and ``concentration`` of its distribution.

    Examples
    --------
    >>> from unwrap.simulate import generate_circular_regression_data
    >>> data = generate_circular_regression_data(
    ...     200, (-1, 1), mean_intercept=0.5, mean_slope=1.0,
    ...     conc_intercept=1.0, conc_slope=0.5,
    ...     mean_link="identity", conc_link="softplus")
    >>> data.round(2).head(3)
          x     y  mean  concentration
    0  0.83  2.01  1.33           1.63
    1  0.82  0.65  1.32           1.63
    2  0.75  0.19  1.25           1.60
    """

    with pm.Model() as model:
        x = pm.Uniform("x", lower=x_range[0], upper=x_range[1], shape=num_samples)

        mean = pm.Deterministic(
            "mean", LINKS[mean_link].linkinv(mean_intercept + mean_slope * x)
        )
        concentration = pm.Deterministic(
            "concentration", LINKS[conc_link].linkinv(conc_intercept + conc_slope * x)
        )

        y = pm.VonMises("y", mu=mean, kappa=concentration, shape=num_samples)

        trace = pm.sample_prior_predictive(draws=1, random_seed=seed)

    x_samples = trace.prior["x"].values.flatten()
    y_samples = trace.prior["y"].values.flatten()
    mean_values = trace.prior["mean"].values.flatten()
    concentration_values = trace.prior["concentration"].values.flatten()

    # Combine into a DataFrame
    df = pd.DataFrame(
        {
            "x": x_samples,
            "y": y_samples,
            "mean": mean_values,
            "concentration": concentration_values,
        }
    )

    return df


if __name__ == "__main__":
    data_df = generate_circular_regression_data(
        num_samples=1000,
        x_range=(-1, 1),
        mean_intercept=np.pi,
        mean_slope=np.pi,
        conc_intercept=1,
        conc_slope=0.5,
        mean_link="identity",
        conc_link="softplus",
    )
    print(data_df.head())
