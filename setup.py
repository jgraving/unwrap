
import re

from setuptools import setup, find_packages

# Read the requirements from the requirements.txt file
with open('requirements.txt') as f:
    requirements = f.read().splitlines()

# The README doubles as the PyPI project description. PyPI cannot resolve
# repository-relative links, so point them at GitHub.
_GITHUB = 'https://github.com/jgraving/unwrap'
with open('README.md', encoding='utf-8') as f:
    long_description = f.read()
long_description = re.sub(
    r'src="(?!https?://)([^"]+)"',
    rf'src="{_GITHUB}/raw/main/\1"',
    long_description,
)
long_description = re.sub(
    r'\]\((?!https?://|#|mailto:)([^)\s]+)\)',
    rf']({_GITHUB}/blob/main/\1)',
    long_description,
)

setup(
    # distribution name on PyPI ("unwrap" is taken); the import name is
    # still `unwrap`
    name='unwrap-circular',
    version='0.0.1',
    author='Jake Graving, James Foster',
    author_email='5445636+jgraving@users.noreply.github.com',
    description=(
        'Bayesian circular regression of animal headings: von Mises GLMs, '
        'multilevel GLMs and mixtures with Bambi and PyMC'
    ),
    long_description=long_description,
    long_description_content_type='text/markdown',
    url='https://circularstats.org/unwrap/',
    project_urls={
        'Documentation': 'https://circularstats.org/unwrap/',
        'Source': 'https://github.com/jgraving/unwrap',
        'Issues': 'https://github.com/jgraving/unwrap/issues',
    },
    license='Apache-2.0',
    packages=find_packages(include=['unwrap', 'unwrap.*']),
    install_requires=requirements,
    extras_require={
        # parquet engine needed by the dataset loader tests; >=16 is the
        # first line compatible with numpy 2, which the minimum-deps CI
        # job resolves
        # ipython: the inline-figure formatter tests (unwrap.plots)
        "test": ["pytest>=8,<10", "pyarrow>=16", "ipython>=8"],
        # publication-figure generators (zebra/locust/beetles): SVG->PDF
        # raster export, PDF image-object restore, and netcdf fit caches
        "figure": [
            "cairosvg>=2.7,<3",
            "pyarrow>=16",
            "seaborn>=0.13",
            "xarray>=2024.1.0",
            "h5netcdf>=1.3",
            "h5py>=3.10",
            "pymupdf>=1.26.6,<2",
            # bat figure (bat_homing/figures.py and the
            # bats loaders it imports)
            "contextily>=1.6",
            "geopandas>=1.0",
            "shapely>=2.0",
            "pyproj>=3.6",
            "python-calamine>=0.3",
            "tqdm>=4.66",
        ],
        # optional JAX backend of the leave-one-group-out quadrature
        # (unwrap.inference.loo_group_marginal(..., backend="jax")); for a
        # GPU install JAX's CUDA build instead, e.g. "jax[cuda12]"
        "jax": ["jax>=0.4.30"],
        "notebook": [
            "jupyterlab>=4,<5",
            "nbclient>=0.10,<1",
            "ipykernel>=6,<8",
            "seaborn>=0.13",
            "pyarrow>=14",
            "joblib>=1.3",
            "numba>=0.60",
            "nutpie>=0.16",  # locust model comparison (low-rank mass matrix)
            "tqdm>=4.66",
            "xarray>=2024.1.0",
            # pinned and cached fits are netcdf (DataTree) files
            "h5netcdf>=1.3",
            "h5py>=3.10",
            # bats (Goldshtein) dataset loaders + notebook: legacy .xls, geojson, map panels
            "contextily>=1.6",
            "geopandas>=1.0",
            "shapely>=2.0",
            "pyproj>=3.6",
            "python-calamine>=0.3",
        ],
    },
    classifiers=[
        'Programming Language :: Python :: 3',
        'Operating System :: OS Independent',
        'Intended Audience :: Science/Research',
        'Topic :: Scientific/Engineering :: Mathematics',
        'Topic :: Scientific/Engineering :: Bio-Informatics',
    ],
    python_requires='>=3.12',
)
