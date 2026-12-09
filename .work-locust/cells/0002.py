%matplotlib inline
from importlib.metadata import version
from math import pi
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import arviz as az
import bambi as bmb
import pymc as pm

import unwrap
from unwrap.circular import circular_summary
from unwrap.datasets import load_density_order
from unwrap.link import inverse_softplus
from unwrap.link.bambi import softplus
from pymc.distributions.transforms import LogExpM1 as Softplus

# The preprocessing, post-hoc and figure code lives in sibling scripts next
# to this notebook (locust_density_preprocess.py, locust_density_posthoc.py,
# locust_density_plots.py); make them importable regardless of the kernel's
# working directory (the kernel may run from notebooks/ or from the
# repository root).
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(unwrap.__file__)), "notebooks"))
import fit_cache  # development fit cache (no-op unless UNWRAP_PY_FIT_CACHE=1)

from locust_density_preprocess import rediscretize_density_order
import locust_density_posthoc as posthoc
import locust_density_plots as plots

plots.set_style()

SEED = 123
{package: version(package) for package in (
    "unwrap", "pymc", "arviz",
    "numpy", "pandas", "scipy", "matplotlib",
)}