"""Fit, or load, the models of the zebra group-escape study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed, the sampler settings (:data:`models.MODEL_SAMPLING`), the
fit-cache names (``zebra_masked5m_<code>``, :data:`models.CACHE_CODES`) and
metadata, and the pinned snapshots in ``jgraving/unwrap-data``
(:data:`PIN_REVISION`, :data:`PIN_SHA256`).

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256, its fit metadata and the hash of the step table it was
fitted to; never refit). With ``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Run as a script, it refits the five models and saves the snapshots::

    python notebooks/zebra_group_escape/fit.py [--dry-run] [--only NAME ...]

``--dry-run`` builds the models and prints the cache keys and metadata
without sampling.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

if __package__ in (None, ""):
    # run as a file: make the study package importable
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from unwrap import fit_cache, pinned

from zebra_group_escape import data, models

SEED = 42
#: ``zebra_masked5m_k3`` with the default 3-nearest-neighbor predictors
#: (:data:`data.NEIGHBOR_K`), ``zebra_masked5m`` with all neighbors.
CACHE_PREFIX = "zebra_masked5m" + data.neighbor_suffix()

#: unwrap-data commit holding the snapshots the notebook's and the paper's
#: numbers come from: the 3-nearest-neighbor fits (branch fit-cache/zebra-k3),
#: sampled at unwrap 946c5da on jake-MS-7977 (seed 42, 4 x 2,000 draws, tune
#: 2,000, target_accept 0.95; 0 divergences, max R-hat 1.0081, min bulk ESS
#: 781), and the SHA-256 of each file.
PIN_REVISION = "5caca459ad28675c7b7e4946fb9f03bbeb61bec9"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_M0.meta.json":
        "0b716744e0ddea319fe5253582f701a253ff8129dd03dc45653fa67ab7c2d133",
    "fit_cache/zebra_masked5m_k3_M0.nc":
        "ac8bb40c7aca8bfe1890a83e3c817aa71fb5f1e13b03010f95723b34e33e2e21",
    "fit_cache/zebra_masked5m_k3_M1.meta.json":
        "d542d763882daa305ee29fc51f3c60b48d142d03e9535788b9b518ece5bad961",
    "fit_cache/zebra_masked5m_k3_M1.nc":
        "af56125c1c76fe404cd4b28d53aa79fcc2ed8d7444a42c3c3d6c0251e4e0dde1",
    "fit_cache/zebra_masked5m_k3_M2.meta.json":
        "0097e14b9d73862dff7af5d4f94a149a5249bdd0172dd43a5cc5c2604898e5da",
    "fit_cache/zebra_masked5m_k3_M2.nc":
        "78e2aa0ab1d1cb9c22bff7f4b4684203574f0f71e5fcc0836c3ceb9b6a496130",
    "fit_cache/zebra_masked5m_k3_M3.meta.json":
        "cb10c244a0d1c8ae39455390f5012fddb7bdb165e83115d3ca57588733d2bbfa",
    "fit_cache/zebra_masked5m_k3_M3.nc":
        "8cf93468f55ccfef26f962374ed1c31b65dbf20bf490c0ec712d0e9c572ffad8",
    "fit_cache/zebra_masked5m_k3_M4.meta.json":
        "8e27e9acf4f6f5bcd06dbc2be8d0fc8d38133846f14422f32059b7b9cd0dafc0",
    "fit_cache/zebra_masked5m_k3_M4.nc":
        "57a8138dc6c7c0d8dfab73b6d085a2bd2f8fdf491d09c2ba6533292c6020a355",
}
#: The former all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``, the
#: sensitivity analysis) and their files.
PIN_REVISION_ALL = "93d80967f2f9f2ec030bc8e480fb0c7b075e154d"
PIN_SHA256_ALL = {
    "fit_cache/zebra_masked5m_M0.meta.json":
        "c0e26e0f071b2fdc2f5199ceea15342a1727a6a1fddae6ab756354595253af61",
    "fit_cache/zebra_masked5m_M0.nc":
        "f45ccbdeb5616c875b1c984817a32e8a4f51070757192c81de30109e796f38d9",
    "fit_cache/zebra_masked5m_M1.meta.json":
        "e8d59a851478cdcc32e12f280ca9fa33110da8d95211d0336548f8c73ae04fd5",
    "fit_cache/zebra_masked5m_M1.nc":
        "ceb377124547fb8d1ab169d72c15dce2d0625bf970dfb211e225f13ae98cc4b0",
    "fit_cache/zebra_masked5m_M2.meta.json":
        "94b79bf977d40f4033ae130373e07f7ed80ac0703ca4dbe2e46c7567eecff092",
    "fit_cache/zebra_masked5m_M2.nc":
        "610f002332abb623282de141e6e020baf1905201a7f190e3e5b9731b5f073b9a",
    "fit_cache/zebra_masked5m_M3.meta.json":
        "f5ff73664f4d6fdb0baed9b6c4e07636657cc8c255de0127d6f0f762763b794f",
    "fit_cache/zebra_masked5m_M3.nc":
        "14cb9cc225b585729b96dbfb692cdf6f6b1cd86bee11b6277b5dfb771a4503e0",
    "fit_cache/zebra_masked5m_M4.meta.json":
        "b1acc78a883baa346c57d6bb12a2b4ec3f0a769c02fde5dadfaa8afe8826b6e9",
    "fit_cache/zebra_masked5m_M4.nc":
        "73cb7a976a951f30a347059b63f3016a78602b227b71bbc450f408cce60c6c08",
}
#: Summary (:func:`unwrap.fit_cache.data_summary`) of the step table
#: (:func:`data.build_zebra_step_table` with all neighbors at
#: :data:`PIN_REVISION_ALL`, 5,862 steps)
#: that all five pinned fits were sampled on. The snapshots also record its
#: exact fingerprint (``3a42a3998bca``), but the bearings and headings come
#: from ``arctan2``, whose last bits differ between CPUs and NumPy builds (an
#: older Xeon builds the same table as ``414f5657fe4e``). The pinned check
#: compares this summary instead: non-float columns exactly, float columns
#: to ``rtol=1e-9``.
ZEBRA_STEP_TABLE_SUMMARY_ALL = {
    "rows": 5862,
    "columns": {
        "Track": {
            "dtype": "text",
            "sha256": "28f482e9844ac6fbb97c6e8e63ce9384c919c4905417399fafd4f054dcb00659",
        },
        "Observation": {
            "dtype": "category",
            "sha256": "0ac90d1b51f3104b3bf1461860c07ab3ca4a28d346f42503c11061fb98614cb2",
        },
        "Step": {
            "dtype": "integer",
            "sha256": "d8f423b63bca77aec41c305e7c215def9bced98d60326cd2f6b51cb38c46761d",
        },
        "FrameStart": {
            "dtype": "integer",
            "sha256": "45a576dc882f673942c8b71946faa40cfdd3d38a45a723ea81f9a1dacc6c776a",
        },
        "FrameEnd": {
            "dtype": "integer",
            "sha256": "d92be301cc07056f7f3772a38802e232e1c4686d2f9866f795e3b6adbf4411cb",
        },
        "X": {
            "dtype": "float64",
            "nan": 0,
            "sum": 1561814565.5766556,
            "abs_sum": 1561814565.5766556,
            "sum_sq": 416123259446050.44,
            "weighted_sum": 782710513.1120479,
            "min": 264761.00559,
            "max": 267672.575418861,
        },
        "Y": {
            "dtype": "float64",
            "nan": 0,
            "sum": 215677441.3328012,
            "abs_sum": 215677441.3328012,
            "sum_sq": 7948316694428.062,
            "weighted_sum": 109711493.17520815,
            "min": 34553.64452464286,
            "max": 39222.135083042594,
        },
        "Approach": {
            "dtype": "integer",
            "sha256": "5125174d65d289903264f3d74396be5aa55b4107061a16bb20c72898a8ee5e9c",
        },
        "Heading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -3197.196336398235,
            "abs_sum": 11366.302976338913,
            "sum_sq": 27188.12998335431,
            "weighted_sum": -1281.2971021131677,
            "min": -3.141592653589793,
            "max": 3.1409894229799917,
        },
        "GroupHeading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -3602.3454509582157,
            "abs_sum": 10949.047736034867,
            "sum_sq": 25103.047992862466,
            "weighted_sum": -1708.0604061522374,
            "min": -3.141231137090219,
            "max": 3.1415494045515047,
        },
        "GroupAlignment": {
            "dtype": "float64",
            "nan": 0,
            "sum": 4730.042206992075,
            "abs_sum": 4730.042206992075,
            "sum_sq": 4085.8754684261594,
            "weighted_sum": 2269.109331167293,
            "min": 0.014257440388913245,
            "max": 0.9999178271770978,
        },
        "NNeighbors": {
            "dtype": "integer",
            "sha256": "10c3899adccc570ddd39e4cdfe43a2775fde259da2a7098ebfb6632189c48c62",
        },
        "Condition": {
            "dtype": "category",
            "sha256": "b912e07e13d0b03358e2edda1d7301988d68d659e8b8f5aaa7e07fc1aef11daa",
        },
        "RelHeading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -254.58534269387602,
            "abs_sum": 2676.6429697420513,
            "sum_sq": 2774.5538696554568,
            "weighted_sum": -187.82697055225017,
            "min": -3.1120530861924474,
            "max": 3.02083034511352,
        },
        "StepSeconds": {
            "dtype": "float64",
            "nan": 0,
            "sum": 102599.8,
            "abs_sum": 102599.8,
            "sum_sq": 19041707.51777778,
            "weighted_sum": 57567.551677470714,
            "min": 0.5,
            "max": 2008.2,
        },
        "AlignmentZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": 4.67667191864779e-13,
            "abs_sum": 4858.395081536257,
            "sum_sq": 5861.0,
            "weighted_sum": -668.5175128825815,
            "min": -3.9979455910107475,
            "max": 1.672868758688785,
        },
        "GroupDistance": {
            "dtype": "float64",
            "nan": 0,
            "sum": 90225.18853057243,
            "abs_sum": 90225.18853057243,
            "sum_sq": 2077438.303044815,
            "weighted_sum": 45219.76992747896,
            "min": 1.4815687453174915,
            "max": 78.66449799198158,
        },
        "NeighborSpeed": {
            "dtype": "float64",
            "nan": 0,
            "sum": 8313.11437872489,
            "abs_sum": 8313.11437872489,
            "sum_sq": 27551.007494634487,
            "weighted_sum": 3772.7429985985773,
            "min": 0.002015994305970881,
            "max": 7.087363315725813,
        },
        "LogGroupKappa": {
            "dtype": "float64",
            "nan": 0,
            "sum": 10036.872962183219,
            "abs_sum": 10636.895098666602,
            "sum_sq": 27366.83733190003,
            "weighted_sum": 4138.1651174338585,
            "min": -3.557227546044275,
            "max": 3.9170871091826993,
        },
        "Speed": {
            "dtype": "float64",
            "nan": 0,
            "sum": 10171.744567370253,
            "abs_sum": 10171.744567370253,
            "sum_sq": 36513.49602443084,
            "weighted_sum": 4783.823324736487,
            "min": 0.0024897918534010554,
            "max": 10.0,
        },
        "SpeedZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -9.672904838220475e-13,
            "abs_sum": 4797.579033356308,
            "sum_sq": 5861.000000000001,
            "weighted_sum": -223.2219342792649,
            "min": -1.4234051563503007,
            "max": 2.713530921242916,
        },
        "SpeedSq": {
            "dtype": "float64",
            "nan": 0,
            "sum": 1.823072942608306e-13,
            "abs_sum": 4542.5764054142155,
            "sum_sq": 5861.0,
            "weighted_sum": 59.61205521466859,
            "min": -0.8981057027570031,
            "max": 5.716043435288474,
        },
        "DistanceZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -1.4747169804085357e-12,
            "abs_sum": 4992.364407828569,
            "sum_sq": 5861.0,
            "weighted_sum": 61.94145964448974,
            "min": -2.6415270091974863,
            "max": 2.79303746466977,
        },
        "NeighborSpeedZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -5.052677568874453e-14,
            "abs_sum": 4953.364014197794,
            "sum_sq": 5861.000000000001,
            "weighted_sum": -285.6545286708329,
            "min": -1.197324381225801,
            "max": 2.402659247526819,
        },
    },
}
#: The same for the default 3-nearest-neighbor table (fingerprint
#: ``6a9a5b86cea2``), which the pinned fits were sampled on.
ZEBRA_STEP_TABLE_SUMMARY = {
    "rows": 5862,
    "columns": {
        "Track": {
            "dtype": "text",
            "sha256": "28f482e9844ac6fbb97c6e8e63ce9384c919c4905417399fafd4f054dcb00659"
        },
        "Observation": {
            "dtype": "category",
            "sha256": "0ac90d1b51f3104b3bf1461860c07ab3ca4a28d346f42503c11061fb98614cb2"
        },
        "Step": {
            "dtype": "integer",
            "sha256": "d8f423b63bca77aec41c305e7c215def9bced98d60326cd2f6b51cb38c46761d"
        },
        "FrameStart": {
            "dtype": "integer",
            "sha256": "45a576dc882f673942c8b71946faa40cfdd3d38a45a723ea81f9a1dacc6c776a"
        },
        "FrameEnd": {
            "dtype": "integer",
            "sha256": "d92be301cc07056f7f3772a38802e232e1c4686d2f9866f795e3b6adbf4411cb"
        },
        "X": {
            "dtype": "float64",
            "nan": 0,
            "sum": 1561814565.5766556,
            "abs_sum": 1561814565.5766556,
            "sum_sq": 416123259446050.44,
            "weighted_sum": 782710513.1120479,
            "min": 264761.00559,
            "max": 267672.575418861
        },
        "Y": {
            "dtype": "float64",
            "nan": 0,
            "sum": 215677441.3328012,
            "abs_sum": 215677441.3328012,
            "sum_sq": 7948316694428.062,
            "weighted_sum": 109711493.17520815,
            "min": 34553.64452464286,
            "max": 39222.135083042594
        },
        "Approach": {
            "dtype": "integer",
            "sha256": "5125174d65d289903264f3d74396be5aa55b4107061a16bb20c72898a8ee5e9c"
        },
        "Heading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -3197.196336398235,
            "abs_sum": 11366.302976338913,
            "sum_sq": 27188.12998335431,
            "weighted_sum": -1281.2971021131677,
            "min": -3.141592653589793,
            "max": 3.1409894229799917
        },
        "GroupHeading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -3259.6308931887756,
            "abs_sum": 11017.123868829985,
            "sum_sq": 25637.680343134798,
            "weighted_sum": -1409.0986334971756,
            "min": -3.1415109328592177,
            "max": 3.140898874216152
        },
        "GroupAlignment": {
            "dtype": "float64",
            "nan": 0,
            "sum": 5276.165002006439,
            "abs_sum": 5276.165002006439,
            "sum_sq": 4932.8324098399635,
            "weighted_sum": 2603.82539874498,
            "min": 0.031208569238640804,
            "max": 0.9999978466746665
        },
        "NNeighbors": {
            "dtype": "integer",
            "sha256": "10c3899adccc570ddd39e4cdfe43a2775fde259da2a7098ebfb6632189c48c62"
        },
        "Condition": {
            "dtype": "category",
            "sha256": "b912e07e13d0b03358e2edda1d7301988d68d659e8b8f5aaa7e07fc1aef11daa"
        },
        "RelHeading": {
            "dtype": "float64",
            "nan": 0,
            "sum": -258.00789387561827,
            "abs_sum": 2443.198538815208,
            "sum_sq": 2696.8565137640326,
            "weighted_sum": -203.76029225667864,
            "min": -3.1030847285233962,
            "max": 3.1382142232453765
        },
        "StepSeconds": {
            "dtype": "float64",
            "nan": 0,
            "sum": 102599.8,
            "abs_sum": 102599.8,
            "sum_sq": 19041707.51777778,
            "weighted_sum": 57567.551677470714,
            "min": 0.5,
            "max": 2008.2
        },
        "AlignmentZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -4.153025579684e-14,
            "abs_sum": 4974.724192298261,
            "sum_sq": 5861.000000000002,
            "weighted_sum": -294.8899344272236,
            "min": -4.014419437006187,
            "max": 0.9024649503078276
        },
        "GroupDistance": {
            "dtype": "float64",
            "nan": 0,
            "sum": 41934.57968143493,
            "abs_sum": 41934.57968143493,
            "sum_sq": 570537.8217723609,
            "weighted_sum": 19118.97399873745,
            "min": 0.8061294067800922,
            "max": 75.54665521245018
        },
        "NeighborSpeed": {
            "dtype": "float64",
            "nan": 0,
            "sum": 8967.779645962155,
            "abs_sum": 8967.779645962155,
            "sum_sq": 31869.62012833664,
            "weighted_sum": 4148.959587769457,
            "min": 0.0013683363926100505,
            "max": 8.456160378961552
        },
        "LogGroupKappa": {
            "dtype": "float64",
            "nan": 0,
            "sum": 15763.403039510105,
            "abs_sum": 16051.786552059693,
            "sum_sq": 53241.12183131454,
            "weighted_sum": 7481.782691403198,
            "min": -2.7734281219524677,
            "max": 3.9170871091826993
        },
        "Speed": {
            "dtype": "float64",
            "nan": 0,
            "sum": 10171.744567370253,
            "abs_sum": 10171.744567370253,
            "sum_sq": 36513.49602443084,
            "weighted_sum": 4783.823324736487,
            "min": 0.0024897918534010554,
            "max": 10.0
        },
        "SpeedZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -9.68372951271057e-13,
            "abs_sum": 4797.579033356307,
            "sum_sq": 5861.000000000001,
            "weighted_sum": -223.2219342792649,
            "min": -1.4234051563503007,
            "max": 2.713530921242916
        },
        "SpeedSq": {
            "dtype": "float64",
            "nan": 0,
            "sum": 1.655082321194712e-13,
            "abs_sum": 4542.5764054142155,
            "sum_sq": 5861.0,
            "weighted_sum": 59.61205521466858,
            "min": -0.8981057027570031,
            "max": 5.716043435288474
        },
        "DistanceZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": 1.900040305755253e-12,
            "abs_sum": 4818.560842076588,
            "sum_sq": 5861.000000000001,
            "weighted_sum": -314.8912160678531,
            "min": -1.9899818995679153,
            "max": 3.8566496056732325
        },
        "NeighborSpeedZ": {
            "dtype": "float64",
            "nan": 0,
            "sum": -8.875474072594751e-13,
            "abs_sum": 4911.153012590594,
            "sum_sq": 5860.999999999998,
            "weighted_sum": -253.15736415441282,
            "min": -1.2223470071219746,
            "max": 2.5346181015248788
        }
    }
}


if data.NEIGHBOR_K is None:
    # UNWRAP_ZEBRA_NEIGHBOR_K=all: the former all-neighbor fits and table.
    PIN_REVISION, PIN_SHA256 = PIN_REVISION_ALL, PIN_SHA256_ALL
    ZEBRA_STEP_TABLE_SUMMARY = ZEBRA_STEP_TABLE_SUMMARY_ALL

#: where the snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


def fit_name(name, cache_prefix=CACHE_PREFIX):
    """Fit-cache name of the model ``name`` (``zebra_masked5m_M2`` ...)."""
    return f"{cache_prefix}_{models.CACHE_CODES[name]}"


def fit_meta(name, df, seed=SEED, cache_prefix=CACHE_PREFIX):
    response, mu_rhs, kappa_rhs, _ = models.ALL_MODELS[name]
    return {"model": f"{cache_prefix} {name}",
            "formula": f"{response} ~ {mu_rhs} | kappa ~ {kappa_rhs}",
            "seed": int(seed), "n_obs": int(len(df)), **models.MODEL_SAMPLING}


def _pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = [Path(data_root) / "unwrap-data"] if data_root else []
    candidates.append(Path.home() / ".cache" / "unwrap-data" / "unwrap-data")
    for root in candidates:
        try:
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION)
        except (FileNotFoundError, ValueError):
            continue
    return PIN_CACHE


def load_pinned(name, *, meta, data=None, label=None, root=None):
    """The pinned snapshot ``name``; never refits.

    Its files are checked against :data:`PIN_SHA256`, its fit metadata
    against ``meta`` and ``data``, when given, against
    :data:`ZEBRA_STEP_TABLE_SUMMARY`. A mismatch raises ``ValueError``."""
    root = Path(root) if root is not None else _pinned_root()
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    if not files:
        raise FileNotFoundError(f"{name} is not a pinned fit (see fit.PIN_SHA256)")
    if data is not None:
        problems = fit_cache.compare_data_summary(fit_cache.data_summary(data),
                                                  ZEBRA_STEP_TABLE_SUMMARY)
        if problems:
            raise ValueError(
                f"{name}: the model's input data differ from the step table the "
                f"pinned fit was sampled on ({'; '.join(problems[:3])}). Restore "
                f"unwrap-data {PIN_REVISION[:8]}, or refit with UNWRAP_PY_FIT_CACHE=1.")
    pinned.fetch(root, files, PIN_REVISION, download=True)
    obj = fit_cache.load_snapshot(
        name, expect=meta, directory=root / "fit_cache",
        # the recorded fingerprint is exact to the bit and so machine-specific;
        # the summary above stands in for it
        data_sha256=None)
    print(f"Pinned fit: {label or name} <- unwrap-data {PIN_REVISION[:8]}")
    return obj


def load_or_fit(name, fit_fn, *, meta, data=None, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def fit_models(df, names=None, *, seed=SEED, cache_prefix=CACHE_PREFIX):
    """Fit (or load) the models and attach their pointwise log-likelihoods.

    Returns ``{name: (model, idata)}``. Each fit is ``<cache_prefix>_<code>``
    (:func:`load_or_fit`), validated against its formulas, seed, data size,
    sampling settings and a hash of ``df``. Prints the divergence count of
    every fit.
    """
    from unwrap.inference import graph_log_likelihood

    names = list(models.MODELS) if names is None else list(names)
    out = {}
    for name in names:
        model = models.build_model(name, df)

        def _fit(model=model):
            return model.fit(random_seed=seed, progressbar=False,
                             **models.MODEL_SAMPLING)

        idata = load_or_fit(fit_name(name, cache_prefix), _fit,
                            meta=fit_meta(name, df, seed, cache_prefix),
                            data=df, label=f"zebra {name}")
        if model.backend is None:
            model.build()  # loaded: make the built PyMC graph available without sampling
        idata = graph_log_likelihood(idata, model)
        n_div = int(idata.sample_stats.diverging.sum())
        print(f"{name}: {n_div} divergences")
        out[name] = (model, idata)
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the zebra group-escape models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+", choices=tuple(models.ALL_MODELS),
                        default=list(models.MODELS), metavar="NAME",
                        help="models to fit (default: the five of models.MODELS)")
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    df = data.build_zebra_step_table(
        data_root=None if args.data_root is None else Path(args.data_root))
    for name in args.only:
        model = models.build_model(name, df)
        model.build()
        print(f"{fit_name(name)} ({name}): {len(model.backend.model.free_RVs)} free "
              f"variables, {len(model.data)} rows; meta {fit_meta(name, df)}")
        print(f"  cache: {fit_cache.cache_dir() / (fit_name(name) + '.nc')}")
    if args.dry_run:
        return 0
    fit_models(df, args.only)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
