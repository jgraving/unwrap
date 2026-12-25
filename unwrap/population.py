"""Groups simulated from the population that a fitted model describes.

A multilevel model gives each group (the sampling unit, such as an individual)
its own offsets and estimates how they vary. :class:`SimulatedGroups` draws
the offsets of groups that were not in the data from those distributions and
predicts their headings, so the differences between groups and the parameters'
uncertainty both carry through. It works with any Bambi model whose parameters
are ``mu`` and ``kappa``, with or without a mixture weight ``w``.
"""
import numpy as np
import xarray as xr

from unwrap.vonmises import resultant_length_from_concentration, log_i0

__all__ = ["SimulatedGroups"]


class SimulatedGroups:
    """``n`` groups simulated from a fitted Bambi model, for every posterior draw.

    ``model`` is the ``bambi.Model`` and ``idata`` its fit. ``n_draws``
    posterior draws are used (all of them if there are fewer, or with
    ``None``), and ``seed`` fixes the draws and the groups. The same
    groups are used for every prediction of one object, so predictions
    under different conditions can be compared draw by draw.

    Every grouping factor of the model gets a new level, and its offsets come
    from their fitted Normal or von Mises distributions.

    Example
    -------
    >>> groups = SimulatedGroups(model, idata)                    # doctest: +SKIP
    >>> table = pd.DataFrame({"treatment": ["control", "treated"]})
    >>> groups.resultant_length(table)   # (draws, 2): agreement of all headings
    >>> groups.density(table, theta)     # (draws, 2, len(theta))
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
        """Each group's parameters at the rows of ``data``.

        A dictionary with ``mu``, ``kappa`` and, for a mixture, ``w``, each of
        shape ``(draws, groups, rows)``. ``data`` needs the model's
        predictors, but no column for the groups.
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
        """Predictive density of a simulated group's headings at ``theta``,
        ``(draws, rows, len(theta))``, averaged over the groups."""
        mu, kappa, w = self._mixture(data)
        log_norm = log_i0(kappa)
        directed = [np.mean(w * np.exp(kappa * np.cos(t - mu) - log_norm) + 1 - w, axis=1)
                    for t in np.atleast_1d(theta)]
        return np.stack(directed, axis=-1) / (2 * np.pi)

    def resultant(self, data):
        """Mean resultant vector of the simulated headings, as a complex
        number ``(draws, rows)``: its angle is their mean direction and its
        length their agreement, within and between groups together."""
        mu, kappa, w = self._mixture(data)
        return np.mean(w * resultant_length_from_concentration(kappa) * np.exp(1j * mu), axis=1)

    def resultant_length(self, data):
        """Length of :meth:`resultant`: 1 when all headings of all groups
        agree, 0 when they have no common direction."""
        return np.abs(self.resultant(data))

    def alignment(self, data, direction=0.0):
        """Expected cosine between the simulated headings and ``direction``."""
        return np.real(self.resultant(data) * np.exp(-1j * np.asarray(direction, float)))

    def _mixture(self, data):
        parameters = self.parameters(data)
        return parameters["mu"], parameters["kappa"], parameters.get("w", 1.0)
