"""Groups simulated from the population that a fitted model describes.

A multilevel model estimates an offset for each group (the sampling unit, such
as an individual) and how much the offsets vary between groups.
:class:`SimulatedGroups` draws the offsets of new groups from these
distributions and predicts their headings. The predictions then include both the
differences between groups and the uncertainty of the parameters.

It works with any Bambi model whose parameters are ``mu`` and ``kappa``, with or
without a mixture weight ``w``.
"""
import numpy as np
import xarray as xr

from unwrap.vonmises import resultant_length_from_concentration, log_i0

__all__ = ["SimulatedGroups"]


class SimulatedGroups:
    """Groups simulated from a fitted Bambi model, for every posterior draw.

    Every grouping factor of the model gets new levels, and their offsets are drawn
    from the fitted Normal or von Mises distributions. All predictions of one object
    use the same groups, so predictions under different conditions can be compared
    draw by draw.

    Parameters
    ----------
    model : bambi.Model
        The model.
    idata : DataTree
        Its fit.
    n : int
        Number of groups to simulate per posterior draw.
    n_draws : int, optional
        Number of posterior draws to use, chosen at random. ``None`` uses all.
    seed : int
        Seed for the choice of the draws and for the groups.

    Attributes
    ----------
    n : int
        Number of simulated groups.
    posterior : xarray.Dataset
        The posterior draws that are used, as one chain.
    offsets : dict
        The simulated offsets, per parameter of the model.

    Raises
    ------
    NotImplementedError
        If the offsets of a term have a prior other than a Normal with a fitted
        ``sigma`` or a von Mises with a fitted ``kappa``.

    See Also
    --------
    unwrap.mediation.split_effect : Uses the predictions to split an effect.

    Examples
    --------
    >>> import pandas as pd
    >>> from unwrap.population import SimulatedGroups
    >>> groups = SimulatedGroups(model, idata)  # doctest: +SKIP
    >>> table = pd.DataFrame({"treatment": ["control", "treated"]})
    >>> control, treated = groups.resultant_length(table).T  # doctest: +SKIP
    >>> difference = treated - control                       # doctest: +SKIP
    """

    def __init__(self, model, idata, n=50, *, n_draws=1000, seed=0):
        rng = np.random.default_rng(seed)
        self.model = model
        self.n = int(n)
        posterior = idata.posterior.to_dataset() if hasattr(
            idata.posterior, "to_dataset") else idata.posterior
        total = posterior.sizes["chain"] * posterior.sizes["draw"]
        pick = np.arange(total)
        if n_draws is not None and n_draws < total:
            pick = np.sort(rng.choice(total, n_draws, replace=False))
        # One chain that holds the chosen draws, in the layout Bambi expects.
        self.posterior = (posterior.stack(sample=("chain", "draw")).isel(sample=pick)
                          .drop_vars(["sample", "chain", "draw"])
                          .rename(sample="draw").expand_dims("chain")
                          .assign_coords(chain=[0], draw=np.arange(pick.size))
                          .transpose("chain", "draw", ...))
        self.offsets = {
            name: [(term, self._draw_offsets(term, rng))
                   for term in component.group_specific_terms.values()]
            for name, component in model.distributional_components.items()}

    def _draw_offsets(self, term, rng):
        """Offsets of the simulated groups on one term, (draw, group, column)."""
        name = term.alias or term.name
        scale = {"Normal": "sigma", "VonMises": "kappa"}.get(term.prior.name)
        if scale is None or f"{name}_{scale}" not in self.posterior:
            raise NotImplementedError(
                f"the offsets {name!r} need a Normal prior with a fitted sigma or a von "
                f"Mises prior with a fitted kappa, not {term.prior}")
        values = self.posterior[f"{name}_{scale}"].to_numpy()[0]
        values = values.reshape(len(values), 1, -1)                  # one scale per column
        columns = np.reshape(term.predictor, (len(term.predictor), -1)).shape[1]
        size = (len(values), self.n, columns)
        if scale == "sigma":
            return values * rng.standard_normal(size)
        return rng.vonmises(0.0, np.broadcast_to(values, size))

    def parameters(self, data):
        """Predict the parameters of each simulated group.

        Parameters
        ----------
        data : pandas.DataFrame
            The predictors of the model, one row per condition. The columns of the
            grouping factors are not needed.

        Returns
        -------
        dict of str to numpy.ndarray
            ``mu``, ``kappa`` and, for a mixture, ``w``, each with the shape
            ``(draws, groups, rows)``.
        """
        fit = xr.DataTree.from_dict({"posterior": self.posterior})
        common = self.model.predict(fit, kind="response_params", data=data,
                                    include_group_specific=False, inplace=False).posterior
        n_draws = self.posterior.sizes["draw"]
        out = {}
        for name in self.model.family.likelihood.params:
            component = self.model.parameters[name]
            value = common[component.alias or name].to_numpy()[0]
            value = np.broadcast_to(value.reshape(n_draws, 1, -1), (n_draws, self.n, len(data)))
            terms = self.offsets.get(name)
            if terms:
                link = self.model.family.link[name]
                eta = link.link(value.copy())    # some of Bambi's links write to their input
                for term, offsets in terms:
                    x = np.reshape(term.term.expr.eval_new_data(data), (len(data), -1))
                    eta = eta + offsets @ x.T
                value = link.linkinv(eta)
            out[name] = value
        return out

    def density(self, data, theta):
        """Predictive density of the headings of a new group.

        Parameters
        ----------
        data : pandas.DataFrame
            The predictors, one row per condition.
        theta : array_like
            Directions at which to compute the density, in radians.

        Returns
        -------
        numpy.ndarray
            The density averaged over the groups, ``(draws, rows, len(theta))``.
        """
        mu, kappa, w = self._mixture(data)
        log_norm = log_i0(kappa)
        directed = [np.mean(w * np.exp(kappa * np.cos(t - mu) - log_norm) + 1 - w, axis=1)
                    for t in np.atleast_1d(theta)]
        return np.stack(directed, axis=-1) / (2 * np.pi)

    def resultant(self, data):
        """Mean resultant vector of the simulated headings.

        It covers the scatter of the headings within groups and the differences between
        groups.

        Parameters
        ----------
        data : pandas.DataFrame
            The predictors, one row per condition.

        Returns
        -------
        numpy.ndarray
            Complex numbers, ``(draws, rows)``. The angle is the mean direction and the
            absolute value the mean resultant length.
        """
        mu, kappa, w = self._mixture(data)
        return np.mean(w * resultant_length_from_concentration(kappa) * np.exp(1j * mu), axis=1)

    def resultant_length(self, data):
        """Mean resultant length of the simulated headings of all groups together.

        Parameters
        ----------
        data : pandas.DataFrame
            The predictors, one row per condition.

        Returns
        -------
        numpy.ndarray
            The length of :meth:`resultant`, ``(draws, rows)``: 1 when all headings of
            all groups agree and 0 when they have no common direction.
        """
        return np.abs(self.resultant(data))

    def alignment(self, data, direction=0.0):
        """Expected cosine between the simulated headings and a direction.

        Parameters
        ----------
        data : pandas.DataFrame
            The predictors, one row per condition.
        direction : float or array_like
            The direction in radians, or one per row of ``data``.

        Returns
        -------
        numpy.ndarray
            The expected cosine, ``(draws, rows)``.
        """
        return np.real(self.resultant(data) * np.exp(-1j * np.asarray(direction, float)))

    def _mixture(self, data):
        parameters = self.parameters(data)
        return parameters["mu"], parameters["kappa"], parameters.get("w", 1.0)
