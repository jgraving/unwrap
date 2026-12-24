"""Reading posterior draws as arrays."""

__all__ = [
    "stack_draws",
    "stack_posterior_1d",
]


def stack_draws(da, idx=None):
    """Posterior variable ``da`` as a float array with the draws of all chains
    along the first axis and its other dimensions after it.

    ``idx`` selects draws before the array is copied, so a long
    per-observation posterior is never copied whole.
    """
    draws = da.stack(sample=("chain", "draw"))
    if idx is not None:
        draws = draws.isel(sample=idx)
    return draws.transpose("sample", ...).values.astype(float)


def stack_posterior_1d(post, name):
    """Flatten an arviz posterior variable to a 1-D ``(chain*draw)`` array.

    ``post`` is the ``idata.posterior`` xarray; missing variables raise
    ``KeyError`` so a typo cannot silently zero out a panel.
    """
    if name not in post.data_vars:
        raise KeyError(f"Missing posterior variable '{name}'.")
    return post[name].stack(sample=("chain", "draw")).values.astype(float)
