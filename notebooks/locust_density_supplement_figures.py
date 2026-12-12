"""Rebuild the locust density/order supplementary figures without sampling.

Draws the seven supplementary figures of the circstats paper that
``notebooks/locust_density_order.ipynb`` makes, by calling the same
``locust_density_plots`` functions with the notebook's arguments:

* ``order_density_pairwise_trajectories_only.pdf`` (synthetic, no data)
* ``trajectories_order_by_density_grid.pdf``, ``mean_vectors_order_by_density_grid.pdf``
  (re-discretized tracking data)
* ``order_density_polar_pdfs_grid.pdf``, ``order_density_alignment_ppc_bootstrap.pdf``,
  ``order_density_cell_ppc_dots.pdf``, ``order_density_individual_cell_ppc.pdf``
  (the final fit ``locust_density_hier``, the notebook's ``idata_hierarchical``)

Inputs come from a ``jgraving/unwrap-data`` checkout at :data:`DATA_REVISION`
(``--data-root``, the checkout itself, i.e. the directory that holds
``fit_cache/`` and ``density_order/``). Every file read is checked against
:data:`INPUT_HASHES`; a missing, extra or changed file stops the run. The
fit is loaded from its stored netCDF (``fit_cache.load_snapshot``); nothing
is sampled or refit. Posterior-predictive simulations and bootstraps use the
notebook's fixed seeds.

The re-discretized step table (about 20 s from the 870 MB of raw parts)
is cached under ``<repo>/.cache/locust_density_supplement_figures/``, keyed
by the input hashes and the preprocessing code; ``--no-step-cache`` skips it.

Several plot functions update the global ``matplotlib.rcParams`` and later
figures in the notebook inherit those settings. Before each figure this
script resets the style and replays the updates of every earlier notebook
figure cell (:data:`NOTEBOOK_RC_SEQUENCE`), so each figure is drawn in the
state the notebook draws it in, whichever subset ``--only`` selects.

Example::

    MPLBACKEND=Agg python notebooks/locust_density_supplement_figures.py \\
        --data-root /path/to/unwrap-data --font-dir /path/to/arial \\
        --output-dir build/locust-density-supplement
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

# Cap joblib's "all cores" (n_jobs=-1 in the posthoc helpers) to keep peak
# memory bounded; results do not depend on the worker count (per-task seeds).
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")
os.environ.setdefault("MPLBACKEND", "Agg")
# Return freed Arrow buffers to the OS while reading the raw parts.
os.environ.setdefault("ARROW_DEFAULT_MEMORY_POOL", "system")

import matplotlib as mpl  # noqa: E402
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
NB = Path(__file__).resolve().parent
SCRIPT_STEM = Path(__file__).stem
STEP_CACHE = ROOT / ".cache" / SCRIPT_STEM

DATA_REPO = "jgraving/unwrap-data"
DATA_REVISION = "93d80967f2f9f2ec030bc8e480fb0c7b075e154d"
FIT_NAME = "locust_density_hier"
#: The notebook's fit metadata for ``locust_density_hier`` (cell
#: ``fit_cache.load_or_fit("locust_density_hier", ...)``); checked on load.
FIT_META = {
    "model": "locust_density_hier",
    "seed": 123,
    "tune": 2000,
    "draws": 1000,
    "target_accept": 0.9,
    "chains": 4,
    "init": "jitter+adapt_diag",
    "omit_offsets": False,
}
NOTEBOOK_SEED = 123

#: SHA-256 of every input file, relative to the unwrap-data checkout.
INPUT_HASHES = {
    "fit_cache/locust_density_hier.nc": "fcea4676fe2f1005b86835bad304e708bc157e9d679da43b26ee039e7ede3d5a",
    "fit_cache/locust_density_hier.meta.json": "7063ad60d6829d9860f32555b59dafc54a1b6a98cb5e6e6414ffbc543a71a201",
    "density_order/XY_part_00000.parquet": "031e9df6520fb39a412a08be89f7733456b53a00565e36289711b00422f9ebd2",
    "density_order/XY_part_00001.parquet": "8a4a75420bb2244709e370139fcbed3793e5484ff638a46755654418671ffb5a",
    "density_order/XY_part_00002.parquet": "d655310a182cffd24b8504ad94756aebf4d8fca6cb2f97730b0aab09540e69f0",
    "density_order/XY_part_00003.parquet": "79a72764452fa0efe0b39eff78fd21d3a44074ba6f628e55fdb38f2d9b459c29",
    "density_order/XY_part_00004.parquet": "c70b98a7f99351047837721034a07619d11895dca4775627eaa731a45b0f55ae",
    "density_order/XY_part_00005.parquet": "8edbbe29c155028846c8582833c860b8332e5aef2b22f5d4901b56460093c58c",
    "density_order/XY_part_00006.parquet": "1f39cd4302594d355e4da4336502aeee84b940c6bd2d94996447cc8bc5dbdc61",
    "density_order/XY_part_00007.parquet": "f4b5c9f29b63507e687b4b21372693a2feab8caa99b00af53dc99e969b4e438d",
    "density_order/XY_part_00008.parquet": "03d248727d6eb0c4a6c8b6ec66962f5fe2ff5f806cc66eda905ab99239a1bbaf",
    "density_order/XY_part_00009.parquet": "f205e99658d485703fd978f1b128d1f57a7aa35772d7f312ff487b981175cd43",
    "density_order/XY_part_00014.parquet": "96a9108f245ff4b363dddfb2e5eef61eb83d47b743a30af5cc96a9b776b37044",
    "density_order/XY_part_00015.parquet": "78c8f7a76416833cb7736c1f69cc5b2dba159a4e15b1234f2b6164bd81fdeea5",
    "density_order/XY_part_00016.parquet": "0012d0a4ecad661bdd9e827ea5b433c29c496daa60159c11007613a70cb626ec",
    "density_order/XY_part_00017.parquet": "9448cfc5dd2e9e1f45397a12bce1022417de53daba51be00e0e2ff3f001df523",
    "density_order/XY_part_00018.parquet": "a5d7ded39277e28673b02a3aa767738fd9b8bc1ab614febeb66c6547c1c28655",
    "density_order/XY_part_00019.parquet": "5e57bd5beb30aeec0ff0441d90fb3c6f421b07254c22b1f88784e64786fd00e5",
    "density_order/XY_part_00020.parquet": "31037d5a86e456b180d46eec0c47206a396c56a1c245321ec695418898ac9634",
    "density_order/XY_part_00021.parquet": "e7f4474eaf3017ba8835d8abc70fafcb7e388e2866b4c2daaf920caa9d708cba",
    "density_order/XY_part_00022.parquet": "37cb0e9546eb824e39f172149dbb5ed0928d4821271ae6d81521ecc2f73d199a",
    "density_order/XY_part_00023.parquet": "921294ee97125107a4c8c822cf18988d66dfd5c530bba2d848e8360391a0aca6",
    "density_order/XY_part_00024.parquet": "a7eebbeaff32b4bd53b793bb995c96e3039a1001ae0000a5f7799323b509304d",
    "density_order/XY_part_00025.parquet": "288fbf45a532579e93c3a219a09fefc521f60298c17a0ef7db24b07665332b10",
    "density_order/XY_part_00026.parquet": "f8ad98c1b34325901cb4d43888c808d6a6e35115548aec512061b92bf47e9330",
    "density_order/XY_part_00027.parquet": "ec5ced937cb21ec3aebf3221de3f86881473358b31880a8a7e0cd991b5d06f8d",
    "density_order/XY_part_00028.parquet": "b804613784f88a92085317caf7c7a3eadba0b114b6521e7547d8def4c8df9e34",
    "density_order/XY_part_00029.parquet": "fa234ebc3c9aab8608c0ac1ae23b7aad61bc4459f1aea12710cc3d4b39d33422",
    "density_order/XY_part_00030.parquet": "72b639623634be7f370683d83263c1b154ac8d7c87fa6c5344b070421313c6bf",
    "density_order/XY_part_00031.parquet": "c7035a2b26bc9522c5d0adabbdcb76497f9951e4548776a4159e9d58dcdbdc7f",
    "density_order/XY_part_00032.parquet": "c30b4d6851065df560f9072532c6bd02e72008fd55a94c5ef25cff63fe099abb",
    "density_order/XY_part_00033.parquet": "73b141d19205113c1048a8f65d4376bcd834a982ca5c66aa9d80290d30208340",
    "density_order/XY_part_00034.parquet": "7193a599d509bf02d6b0ad5c70d74a0993c14931474807a50dfb85444817df4a",
    "density_order/XY_part_00035.parquet": "8b1772ce1f3d5bed43d3ebfb016e22a18fc68ff63fb7b0473f24b4e81d7e8a95",
    "density_order/XY_part_00036.parquet": "cfd27e0d7ce8b071187bc4f790ef87d0195bfe75bf8d074f40fe5c1838d10451",
    "density_order/XY_part_00037.parquet": "1784d01fbff66969d2da0f08c079573225bb0c43a96f6c6f4c91e2a96c3a5984",
    "density_order/XY_part_00038.parquet": "f32c0849a4b88b19bf0bd93e5830e87c9da9b31451161491558eb2702a52202c",
    "density_order/XY_part_00039.parquet": "dd10c5ac82e307e41d55731349ccb7eed7eaf439169031d2f344bcccb66ad7cd",
    "density_order/XY_part_00040.parquet": "50eca407aaaa545bcaab48b489d0ab33f4a938f1b9ab34be4d90e97c3b4ade9d",
    "density_order/XY_part_00041.parquet": "fa9703732a6be29c079f8f70ab59f046d11c4eef526c13be16a3e4ba29653496",
    "density_order/XY_part_00042.parquet": "c05ce4fa7e7c915eb9523344ce5266d80616268b2b39121bba307f4f18e4c3d0",
    "density_order/XY_part_00043.parquet": "55adfc3dde23552640f0fb92d6f8008e83d5d3435b14dfe10121db51dd33b524",
    "density_order/XY_part_00044.parquet": "ab6ab666d8575318201b310cfc6ac71527651caab78fa012ec341b2bfdfb74b2",
    "density_order/XY_part_00045.parquet": "58b815927f9a236eebecbc781cf4dd54b4f96b354d1c118536e94bdf5090e2a4",
    "density_order/XY_part_00046.parquet": "d00e0e24083adea732396ff6384028dbfcf6867750869e9b469acecf5ff40896",
    "density_order/XY_part_00047.parquet": "d57d1e1bb8a8cb6dbc39d7ce2d6ff8e6925ee8c3d3f492544028255ac9fef961",
    "density_order/XY_part_00048.parquet": "87533183236cd346ac146fc3293c34505caa1be1c3c20ded9162870b547fe702",
    "density_order/XY_part_00049.parquet": "1785cda634661d7481b37b1fc0a2d189838d2ceb842ecd2699c63473b7d9f3b7",
    "density_order/XY_part_00050.parquet": "f7fd556d80c42ff4724cf331b4f8b69e89775a7e00a442afd56f87775dd3b336",
    "density_order/XY_part_00051.parquet": "d7570dbb951e19376ae1ae1570be89a14c9709ff7bd4425a75a69cfa77b269de",
    "density_order/XY_part_00052.parquet": "8e03f043dc77cb287fc62f603023d77481e4605ed53fa1afcdad888fe7d0d8b0",
    "density_order/XY_part_00053.parquet": "fc79a365dd0cb2bd1974a665e06016269b583fbc3125f3d0db6e6dc13463f3e8",
    "density_order/XY_part_00054.parquet": "3c0248b6586648df2a31220f85d9246fcc59f0c4cfdc6bcd7a7c6291dd872535",
    "density_order/XY_part_00055.parquet": "56c334dbaa7f40fcff7b71acd240bd5526405ba10e773d0484adf4312c9098c8",
    "density_order/XY_part_00056.parquet": "3a4b88485499ce4a6a60d1ced6cc2943daa23142d230719af1bb5af24c9e98c3",
    "density_order/XY_part_00057.parquet": "fc4748cab9e38922c8ddcc9c4cf5d71746c0a2e1ed7e433d458196c0de10e404",
    "density_order/XY_part_00058.parquet": "65d6db7b9785675e34323ef97a0dc07dee74cc9c4763fe5582cc87fc38411b05",
    "density_order/XY_part_00059.parquet": "e2939ad40296a4812b309c822e4dd5e982b2b9fd0988ce6322f0394f042e1fa6",
    "density_order/XY_part_00060.parquet": "45d4e2b55c18704c755f2cbb65c6b23e3b9993043802d9b20d7476e80c161df5",
    "density_order/XY_part_00061.parquet": "850d7232f42616f2a1a1fa294a02653eb7f9212144139c6773b504393239506f",
    "density_order/XY_part_00062.parquet": "96d9fe4e79253a158a3e545963b2a864a786572e6a3a7ffed69f109559284bad",
    "density_order/XY_part_00063.parquet": "140e4a5c23df7f90ece645f00a050f605ed4381c127b3ad9deb479da20d20a77",
    "density_order/XY_part_00064.parquet": "89cf90228c2ee8521033c5f79594e083113c4bf0a6e6a8168703172e70b51e45",
    "density_order/XY_part_00065.parquet": "c77ba5ad23537549df1be2206f4bf2d47d3ee2bdd605f2be5f4750367e8179da",
    "density_order/XY_part_00066.parquet": "7013e3621aef10df157d3b2364ea18969a0df4463a53828c518c8112a18e607c",
    "density_order/XY_part_00067.parquet": "c3bbaa43cb2d7dbd5a895038b0cb3674c14ac4f75a32db499c5b0130912800a2",
    "density_order/XY_part_00068.parquet": "a59621a372c46bdeff44212bc3ffbb000ad92aea7a697dc849bba6d1f5a34076",
    "density_order/XY_part_00069.parquet": "526dc09207f73f8620bca77428e5f4121b201f6caf87381ed42a0b9b7ac742e2",
    "density_order/XY_part_00070.parquet": "ee90b9a00401f15642c530fcb2a5ed5eeed6850cff0103abf70e7ef70f81db28",
    "density_order/XY_part_00071.parquet": "e9c9f340bcdbdc56f8bab2185a4460827d1b3a85df076d5dd8c3bd5f15c9d587",
    "density_order/XY_part_00072.parquet": "d2418b802cbf0df0f22a5c76cad9e6aac7a6f4e20e3b01f7a6d32ce1a95ffcd6",
    "density_order/XY_part_00073.parquet": "2602a77f22e498112b701a05829219b35eaec583cadf677852c4d4d3cd86ec1c",
    "density_order/XY_part_00074.parquet": "b29dffdcf3a6cbb8b8989dd2a5908ca6032192da815a76ba0cd3decd1f8b3829",
    "density_order/XY_part_00075.parquet": "df04524eab2b7b263075ed0e5a24f4bc9120fde6f61f406be21eff365a30f6aa",
    "density_order/XY_part_00076.parquet": "e51dd6db1db35acc80990cfd752cb8e912ba673bea1b9b8aa60975525e70854f",
    "density_order/XY_part_00077.parquet": "46a14dba9b0eaa201ac9dd7f6a19ba0bc84028bd5a81f113ebc35c8f6a6b7c95",
    "density_order/XY_part_00078.parquet": "fa4404f5a1c4dc5247a2ad30a2166d8b80b9a74a8137f60d1b97ddc0e53018a4",
    "density_order/XY_part_00079.parquet": "8e09a743b1d9809980195f573dcb2e230d4eba4b0d268ff43ae2667f903c92b6",
    "density_order/XY_part_00080.parquet": "d051bd18fa9cb98b064684b95f906fdcb40b302a9e6880b04e7837f1c9891834",
    "density_order/XY_part_00081.parquet": "aaf335547216c2e65bc031d2d53d0ba08216be6527db665e06b533ab943da149",
    "density_order/XY_part_00082.parquet": "812085f582e2e3515461089fe76fe842ab107eafc58ed6e58978532aa82be0f5",
    "density_order/XY_part_00083.parquet": "2f094c91eb83ac159b85ad8d77e3d25b616259889463282176126431d3a697e0",
    "density_order/XY_part_00084.parquet": "ed751b4955c827f17a837b94df8937d72b17ac322591fef8f6e9112a0006c0da",
    "density_order/XY_part_00085.parquet": "d783a5c2abbb0aecf2eb6caa23f101879a26cb509b43dba894ea0fa03acd48f3",
    "density_order/XY_part_00086.parquet": "2b281abcf1cff2b39fbc5e7d33ccde8e80683ba2acefae477676a6531d53f49a",
    "density_order/XY_part_00087.parquet": "609dce23713c79c4015f759f44e4b4845aa8032d1fc162fb78c44ce7df91806a",
    "density_order/XY_part_00088.parquet": "2ee6819b17475bff17f28976cf9649e6849945de24800321a6f644a47d169124",
    "density_order/XY_part_00089.parquet": "d2b4fbda3bcbaba734c8dffa6c64e57459b74838c086f159f36381344ed5fc6d",
    "density_order/XY_part_00090.parquet": "6fb9bbae8a30fc6ba4e8463f3b453f5ddb9a0969fc42dc6ac79b53fca2feaa24",
    "density_order/XY_part_00091.parquet": "138840c18a0ec10857408a9d34105b1f57a6ef97bee9f1254240e20390c7b647",
    "density_order/XY_part_00092.parquet": "6e66ce0f25416e2a88a36de4cbde45e534e4f22c57d3c47749df2be5f31cd2a3",
    "density_order/XY_part_00093.parquet": "d2a49565bfb8d00c243d32f6e53d51fffe17900b1c7933a2c9d0dad853a9412e",
    "density_order/XY_part_00094.parquet": "542ca1e0d856f4a3015a86f3c2f10074583b0eb5e588982647d185cb7ad0a147",
    "density_order/XY_part_00095.parquet": "ab6a4c8a4a3e63601290972df063db457a24d9a74b08493813e3021dfd5ca833",
    "density_order/XY_part_00096.parquet": "865ea0b2806c1f3af885565d375bebf0a4772fae7d1f03e2812aa31f05db2f3d",
    "density_order/XY_part_00097.parquet": "8c13c0af5bdad19bd2e47916e07a121dda8d88ef6c21fe48d053f7c3f7b43fed",
    "density_order/XY_part_00098.parquet": "a9e57fff6c00983ec37c1206f5f59a42f8b159df77246d60cb7422d51e4ac44e",
    "density_order/XY_part_00099.parquet": "5749f1ebe30bb79d245b4ea5f00ba776f6762dacbc4802c12a160f7b55479da3",
    "density_order/XY_part_00100.parquet": "1449aa86a5df4f326bbd813ef1b26081f262f10abe270c5fcb8c70dce380d530",
    "density_order/XY_part_00101.parquet": "baed098df001762e1a5a34bd85cce4ece58c291dc23ccc5a521c3112449c9814",
    "density_order/XY_part_00102.parquet": "f4e600ab2a9e5be1db6cd62bf3700a2bdd67dabdae592a8b38e0c7452c5a54eb",
    "density_order/XY_part_00103.parquet": "3844b106c7ac175016fe3f1465f87a4808c9c7f5c0049cf2afb3e5fab4e39d62",
    "density_order/XY_part_00104.parquet": "bd1c03f6914dc87104583055958a404c3d1693aa1d1d308f3f6e2134083cc008",
    "density_order/XY_part_00105.parquet": "51efe3143b99116b17652dc3e9d09fe83e84cc6965dfafa346349f090214837a",
    "density_order/XY_part_00106.parquet": "61b1c980e9af16b3b3a69db696a01c825dfcd010665f59b57b4c8a9626bd73de",
    "density_order/XY_part_00107.parquet": "a2cf392f0caf70ac8679e21be31c717bbc3fc6cf49c6fd3dfdc1893efaa18831",
    "density_order/XY_part_00108.parquet": "be832aaa49ea352570c7ae2c99d2d40ae338a6cf38bd5b59ac0b53da9b9cc054",
    "density_order/XY_part_00109.parquet": "7c346807d6cd27562e64041d30e7df6b1af3f415f1b45112f25e20ee64ffa5ac",
    "density_order/XY_part_00110.parquet": "842f7fb5b5a3d4a8aa7ae6f0d661dd1333e3e79009af303875068b081f7fd457",
}
FIT_FILES = tuple(k for k in INPUT_HASHES if k.startswith("fit_cache/"))
STEP_FILES = tuple(k for k in INPUT_HASHES if k.startswith("density_order/"))

#: Notebook code files whose content determines the figures.
CODE_FILES = (
    "notebooks/locust_density_supplement_figures.py",
    "notebooks/locust_density_plots.py",
    "notebooks/locust_density_posthoc.py",
    "notebooks/locust_density_preprocess.py",
    "notebooks/fit_cache.py",
    "unwrap/preprocess.py",
    "unwrap/plots.py",
)

# ---------------------------------------------------------------------------
# rcParams replay. Each dict is copied from the ``mpl.rcParams.update`` call
# at the start of the named function in locust_density_plots.py.
# ---------------------------------------------------------------------------
RC_SYNTHETIC = {  # plot_order_density_trajectories / ..._pairwise_trajectories
    "font.size": 7, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "font.family": "Arial",
}
RC_ALIGNMENT = {  # plot_alignment / plot_elpd0
    "font.family": "Arial",
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8, "lines.linewidth": 1.0,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
}
RC_SMALL = {  # plot_polar_pdfs / plot_coefficients
    "font.size": 5, "axes.labelsize": 5, "axes.titlesize": 5,
    "legend.fontsize": 5, "xtick.labelsize": 5, "ytick.labelsize": 5,
    "font.family": "Arial", "svg.fonttype": "none",
    "axes.linewidth": 0.8, "lines.linewidth": 0.5,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
}
RC_SELECTION = {  # plot_selection_and_coefficients (FONT_SIZE 7, LINE_LW 1.0)
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8, "lines.linewidth": 1.0,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "savefig.dpi": 300, "figure.dpi": 100,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}
RC_PPC_BOOTSTRAP = {  # plot_alignment_ppc_bootstrap (no lines.linewidth)
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "savefig.dpi": 300, "figure.dpi": 100,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}
RC_46_49 = {  # _rc_params_46_49 (plot_cell_ppc_dots / plot_individual_ppc)
    "font.size": 8, "ytick.major.width": 1, "xtick.major.width": 1,
    "axes.linewidth": 1, "font.family": "Arial",
}

#: Not in the notebook: set mathtext (e.g. the "m$^{-2}$" density unit) in
#: Arial too. With matplotlib's default ``mathtext.fontset`` ("dejavusans")
#: those glyphs are embedded as DejaVu Sans, which the paper copies contain
#: and which the repository's Arial-only rule forbids.
RC_ARIAL_MATHTEXT = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.sf": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "mathtext.fallback": None,
}

#: The notebook's figure cells in order, as (cell label, rcParams update it
#: leaves behind). Cells that do not touch rcParams carry ``None``.
NOTEBOOK_RC_SEQUENCE = (
    ("trajectories_order_by_density_grid", None),       # cell 12
    ("mean_vectors_order_by_density_grid", None),       # cell 13
    ("order_density_trajectories", RC_SYNTHETIC),       # cell 14 (not drawn here)
    ("order_density_pairwise_trajectories_only", RC_SYNTHETIC),  # cell 15
    ("order_density_alignment_screening", None),        # cell 20 (not drawn)
    ("order_density_model_selection", None),            # cell 28 (not drawn)
    ("order_density_alignment", RC_ALIGNMENT),          # cell 36 (not drawn)
    ("order_density_elpd0", RC_ALIGNMENT),              # cell 37 (not drawn)
    ("order_density_polar_pdfs_grid", RC_SMALL),        # cell 38
    ("order_density_coefficients", RC_SMALL),           # cell 39 (not drawn)
    ("order_density_model_selection_and_coefficients", RC_SELECTION),  # cell 40 (not drawn)
    ("order_density_alignment_ppc_bootstrap", RC_PPC_BOOTSTRAP),  # cell 41
    ("order_density_cell_ppc_dots", RC_46_49),          # cell 42
    ("order_density_individual_cell_ppc", RC_46_49),    # cell 43
)

#: Figures drawn here: file stem -> (plot function name, inputs it takes).
FIGURES = {
    "order_density_pairwise_trajectories_only": ("plot_order_density_pairwise_trajectories", ()),
    "trajectories_order_by_density_grid": ("plot_trajectory_grid", ("merged_df",)),
    "mean_vectors_order_by_density_grid": ("plot_mean_vector_grid", ("merged_df",)),
    "order_density_polar_pdfs_grid": ("plot_polar_pdfs", ("idata", "df")),
    "order_density_alignment_ppc_bootstrap": ("plot_alignment_ppc_bootstrap", ("idata", "df")),
    "order_density_cell_ppc_dots": ("plot_cell_ppc_dots", ("idata", "df")),
    "order_density_individual_cell_ppc": ("plot_individual_ppc", ("idata", "df")),
}
#: The seeds the plot/posthoc functions use with the notebook's arguments.
SEEDS = {
    "order_density_pairwise_trajectories_only": {"cell_rng": "123 + 1000*row + 10*col"},
    "order_density_polar_pdfs_grid": {"polar_pdf_stats": 123},
    "order_density_alignment_ppc_bootstrap": {"data_cell_bootstrap": 123},
    "order_density_cell_ppc_dots": {"data_cell_bootstrap": 123, "model_cell_ppc": 2025},
    "order_density_individual_cell_ppc": {"individual_ppc.boot_seed": 123,
                                          "individual_ppc.ppc_seed": 2025},
    "notebook_global": {"np.random.seed": NOTEBOOK_SEED},
}
PDF_CREATOR = "unwrap notebooks/locust_density_supplement_figures.py"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_inputs(data_root, needed):
    """Check every needed input against :data:`INPUT_HASHES`; also refuse
    unpinned parquet parts, which ``load_density_order`` would read."""
    data_root = Path(data_root)
    problems = []
    for rel in needed:
        path = data_root / rel
        if not path.is_file():
            problems.append(f"missing: {path}")
            continue
        got = sha256(path)
        if got != INPUT_HASHES[rel]:
            problems.append(f"sha256 mismatch: {path}: {got} != {INPUT_HASHES[rel]}")
    if any(r in STEP_FILES for r in needed):
        present = {f"density_order/{p.name}" for p in (data_root / "density_order").glob("*.parquet")}
        extra = sorted(present - set(STEP_FILES))
        if extra:
            problems.append(f"unpinned parquet parts present: {extra}")
    if problems:
        raise SystemExit("input check failed (unwrap-data " + DATA_REVISION + "):\n  "
                         + "\n  ".join(problems))


def resolve_fonts(directory=None, family="Arial"):
    if directory is not None:
        for path in font_manager.findSystemFonts(fontpaths=[str(directory)]):
            font_manager.fontManager.addfont(path)
    fonts = {}
    for weight in ("normal", "bold"):
        try:
            path = font_manager.findfont(font_manager.FontProperties(family=family, weight=weight),
                                         fallback_to_default=False)
        except ValueError as exc:
            raise SystemExit(f"{family} unavailable; supply the font files with --font-dir") from exc
        if font_manager.FontProperties(fname=path).get_name() != family:
            raise SystemExit(f"{family} resolved to {path}, which is not {family}")
        fonts[weight] = {"file": Path(path).name, "sha256": sha256(path)}
    return fonts


def code_revision():
    def git(*args):
        try:
            return subprocess.run(["git", "-C", str(ROOT), *args], check=True,
                                  capture_output=True, text=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    dirty = git("status", "--porcelain", "--", *CODE_FILES)
    return {
        "repository": "jgraving/unwrap",
        "commit": git("rev-parse", "HEAD"),
        "code_files_modified_vs_commit": None if dirty is None else bool(dirty),
        "code_files_sha256": {rel: sha256(ROOT / rel) for rel in CODE_FILES},
    }


def step_cache_key():
    h = hashlib.sha256()
    for rel in STEP_FILES:
        h.update(f"{rel}={INPUT_HASHES[rel]}\n".encode())
    for rel in ("notebooks/locust_density_supplement_figures.py",
                "notebooks/locust_density_preprocess.py", "unwrap/preprocess.py"):
        h.update(f"{rel}={sha256(ROOT / rel)}\n".encode())
    for pkg in ("numpy", "pandas", "pyarrow", "scipy"):
        h.update(f"{pkg}={importlib.metadata.version(pkg)}\n".encode())
    return h.hexdigest()[:16]


def read_raw_tracks(data_root):
    """The columns of ``unwrap.datasets.load_density_order(data_root)`` that
    ``rediscretize_density_order`` reads (X, Y, fname, order, density), in
    the same row order (sorted parts, concatenated), with the repeated
    columns stored as categoricals. The full table peaks near 6 GB; this one
    near 4 GB. The re-discretized step table built from it is identical
    (``pandas.testing.assert_frame_equal(..., check_exact=True)``) to the one
    built from ``load_density_order`` (checked on unwrap-data 93d80967)."""
    import ctypes
    import pandas as pd
    from pandas.api.types import union_categoricals
    import pyarrow.parquet as pq

    cols = {"X": [], "Y": [], "fname": [], "order": [], "density": []}
    for rel in STEP_FILES:  # sorted, like load_density_order's glob
        part = pq.read_table(Path(data_root) / rel, columns=list(cols)).to_pandas()
        for c in ("X", "Y"):
            cols[c].append(part[c].to_numpy())
        for c in ("fname", "order", "density"):
            cols[c].append(pd.Categorical(part[c]))
        del part
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except OSError:
        pass
    data = {}
    for c in list(cols):
        parts = cols.pop(c)
        data[c] = np.concatenate(parts) if c in ("X", "Y") else union_categoricals(parts)
        del parts
    return pd.DataFrame(data, copy=False)


def load_steps(data_root, use_cache=True):
    """The notebook's ``merged_df`` (``rediscretize_density_order`` of the
    raw tracks, see :func:`read_raw_tracks`). Returns (merged_df, cache
    record)."""
    import pandas as pd
    from locust_density_preprocess import rediscretize_density_order

    cache_file = STEP_CACHE / f"merged_df_{step_cache_key()}.pkl"
    if use_cache and cache_file.is_file():
        merged_df = pd.read_pickle(cache_file)
        return merged_df, {"path": str(cache_file.relative_to(ROOT)), "hit": True}
    dfXY = read_raw_tracks(data_root)
    merged_df = rediscretize_density_order(dfXY, n_jobs=4)
    del dfXY
    record = {"path": None, "hit": False}
    if use_cache:
        STEP_CACHE.mkdir(parents=True, exist_ok=True)
        tmp = cache_file.with_suffix(".tmp")
        merged_df.to_pickle(tmp)
        tmp.replace(cache_file)
        record["path"] = str(cache_file.relative_to(ROOT))
    return merged_df, record


def load_fit(data_root):
    import fit_cache
    os.environ[fit_cache.ENV_DIR] = str(Path(data_root) / "fit_cache")
    return fit_cache.load_snapshot(FIT_NAME, expect=FIT_META)


def reset_rc(plots, stem):
    """Notebook style state just before the cell that draws ``stem``."""
    mpl.rcdefaults()
    mpl.rcParams["backend"] = "Agg"
    plots.set_style()
    mpl.rcParams.update(RC_ARIAL_MATHTEXT)
    for label, update in NOTEBOOK_RC_SEQUENCE:
        if label == stem:
            return
        if update:
            mpl.rcParams.update(update)
    raise KeyError(stem)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, default=None,
                        help="unwrap-data checkout at revision " + DATA_REVISION
                             + " (holds fit_cache/ and density_order/); required "
                               "unless only the synthetic figure is drawn")
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--only", default=None,
                        help="comma-separated figure stems or file names to draw (default: all)")
    parser.add_argument("--no-step-cache", action="store_true",
                        help="re-discretize the raw tracks instead of using the derived cache")
    args = parser.parse_args(argv)

    if args.only:
        wanted = [s.strip().removesuffix(".pdf") for s in args.only.split(",") if s.strip()]
        unknown = [s for s in wanted if s not in FIGURES]
        if unknown:
            parser.error(f"unknown figure(s) {unknown}; choose from {list(FIGURES)}")
    else:
        wanted = list(FIGURES)
    order = [label for label, _ in NOTEBOOK_RC_SEQUENCE if label in wanted]
    needs = {inp for stem in order for inp in FIGURES[stem][1]}
    needed_files = []
    if "merged_df" in needs or "df" in needs:
        needed_files += STEP_FILES
    if "idata" in needs:
        needed_files += FIT_FILES
    if needed_files:
        if args.data_root is None:
            parser.error("--data-root is required for " + ", ".join(
                s for s in order if FIGURES[s][1]))
        verify_inputs(args.data_root, needed_files)

    fonts = resolve_fonts(args.font_dir)

    sys.path.insert(0, str(NB))
    import locust_density_plots as plots
    import locust_density_posthoc as posthoc

    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)

    def save(fig, save_flag, save_path, transparent=False):
        """``locust_density_plots._save`` with deterministic PDF metadata,
        writing into ``--output-dir`` (same arguments as
        ``unwrap.plots.save_figure``: 300 dpi, tight bbox, 0.01 in pad)."""
        if not save_flag:
            return
        p = out / (Path(save_path).stem + ".pdf")
        fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.01,
                    transparent=transparent,
                    metadata={"CreationDate": None, "Creator": PDF_CREATOR})
        print(f"Saved figure to: {p}")

    plots._save = save

    inputs = {"merged_df": None, "df": None, "idata": None}
    timings, cache_record = {}, None
    t0 = time.perf_counter()
    if "merged_df" in needs or "df" in needs:
        inputs["merged_df"], cache_record = load_steps(args.data_root, not args.no_step_cache)
        if "df" in needs:
            inputs["df"] = posthoc.fit_table(inputs["merged_df"])
        timings["load_steps"] = time.perf_counter() - t0
    if "idata" in needs:
        t1 = time.perf_counter()
        inputs["idata"] = load_fit(args.data_root)
        timings["load_fit"] = time.perf_counter() - t1

    outputs = {}
    for stem in order:
        func_name, takes = FIGURES[stem]
        reset_rc(plots, stem)
        np.random.seed(NOTEBOOK_SEED)
        t1 = time.perf_counter()
        getattr(plots, func_name)(*(inputs[k] for k in takes),
                                  save_path=f"figures/locust/{stem}.pdf")
        plt.close("all")
        timings[stem] = time.perf_counter() - t1
        path = out / f"{stem}.pdf"
        if not path.is_file():
            raise SystemExit(f"{func_name} did not write {path}")
        outputs[path.name] = sha256(path)
        print(f"{stem}: {timings[stem]:.1f} s")

    provenance = {
        "script": "notebooks/locust_density_supplement_figures.py",
        "notebook": "notebooks/locust_density_order.ipynb",
        "data": {
            "repository": DATA_REPO,
            "revision": DATA_REVISION,
            "files_sha256": {rel: INPUT_HASHES[rel] for rel in needed_files},
            "fit": FIT_NAME if "idata" in needs else None,
            "fit_metadata": FIT_META if "idata" in needs else None,
        },
        "derived_cache": None if cache_record is None else {
            "kind": "re-discretized step table (merged_df)",
            "key": step_cache_key(),
            "rows": int(len(inputs["merged_df"])),
            "animals": int(inputs["merged_df"]["animal_id"].nunique()),
        },
        "figures": {stem: {"function": f"locust_density_plots.{FIGURES[stem][0]}",
                           "inputs": list(FIGURES[stem][1]),
                           "fit": FIT_NAME if "idata" in FIGURES[stem][1] else None,
                           "seeds": SEEDS.get(stem, {})} for stem in order},
        "seeds": SEEDS,
        "outputs_sha256": outputs,
        "code": code_revision(),
        "fonts": {"family": "Arial", "files": fonts},
        "environment": {
            "python": platform.python_version(),
            **{pkg: importlib.metadata.version(pkg) for pkg in
               ("numpy", "pandas", "scipy", "matplotlib", "arviz", "xarray", "pyarrow",
                "joblib")},
        },
        "rc_overrides_not_in_notebook": RC_ARIAL_MATHTEXT,
        "pdf_metadata": {"CreationDate": None, "Creator": PDF_CREATOR},
    }
    (out / f"{SCRIPT_STEM}.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    print("timings (s):", json.dumps({k: round(v, 1) for k, v in timings.items()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
