"""Render three circstats supplementary figures from pinned, stored fits.

Run ``python notebooks/paper_beetle_zebra_supplements.py --help`` from the
repository root. Nothing is refitted: every model is read from a stored
posterior whose SHA-256 is pinned below, and every other input file
(observations, fonts) is pinned the same way. The script stops before any
work if a pinned file is missing or differs.

Figures (file names as in the circstats paper repository, ``figures/``):

* ``beetle_ppc_OFF_ON.pdf``: ``beetles_plots.plot_ppc(idata_treat,
  model_treat, df)``, called as in ``notebooks/beetles.ipynb``. The Bambi
  model is rebuilt with the notebook's formula and priors (built, never
  fitted) and the posterior is the notebook's ``beetles_fit`` fit cache. The
  log-likelihood that ``plot_ppc`` cross-checks against is attached with
  ``unwrap.inference.graph_log_likelihood`` (Bambi's own
  ``compute_log_likelihood``), not by evaluating the PyMC graph directly.
* ``zebra_ppc.png`` and ``zebra_density_curves.png``: ``zebra_plots.plot_ppc``
  (called as in ``notebooks/zebra_escape.ipynb``) and
  ``zebra_plots.plot_density_curves_supplement`` (with the inputs
  ``zebra_publication_figure.load_group_context`` computes) from the
  "+ neighbor alignment" masked-5 m group fit (``zebra_masked5m_M2``). The
  study code saves PDFs; as for ``assets/zebra-group/*.png``, the PDF is
  rasterized at 150 dpi with poppler's ``pdftoppm``.

The figure functions write through their module's ``_save``; this script
replaces that hook (for the duration of the call) with one that writes to
``--output-dir`` with fixed PDF metadata, so two runs give identical bytes.
A provenance file ``paper_beetle_zebra_supplements.json`` records the input
hashes, seeds, code revision and output hashes.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib as mpl  # noqa: E402

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))

#: jgraving/unwrap-data revision every data and fit file below comes from.
DATA_REVISION = "93d80967f2f9f2ec030bc8e480fb0c7b075e154d"
STEM = Path(__file__).stem
FIGURES = ("beetle_ppc_OFF_ON.pdf", "zebra_ppc.png", "zebra_density_curves.png")
#: Seed of the beetle notebook (the fit's seed; ``plot_ppc``'s bootstraps
#: use their own fixed seeds 123, 1000 + j and 2000 + j).
BEETLE_SEED = 42
#: The zebra figures' draws and bootstraps use the posthoc functions'
#: default seeds (recorded in the provenance file).
ZEBRA_SEEDS = {"ppc_stats": 123, "ppc_direction_stats": 123,
               "ppc_individual_alignment": 123, "individual_density_curves": 11,
               "predictor_density_curves": 1}
#: "+ neighbor alignment", the model whose PPC and curves the paper shows.
ZEBRA_BEST = "+ neighbor alignment"
ZEBRA_MIN_SPEED = 0.03  # zebra_publication_figure.G_MIN_SPEED
PNG_DPI = 150

#: Files under --data-root (an unwrap-data checkout at DATA_REVISION).
BEETLE_INPUTS = {
    "beetle_security_light/SecurityLightBergsig.txt":
        "5a3acd579c166c4357204566fbf9eca1233d220af0faf48cffd87ccf2155f78f",
    "fit_cache/beetles_fit.nc":
        "f985f7e55f6a28ffb9d6ec544c624b03d8195b7447ec575a43a82351247bf5d1",
    "fit_cache/beetles_fit.meta.json":
        "51dbcdd857bd26f3e2dadfe90dac85633c2d4698e868cd07330d722f20bbd278",
}
#: Files under --zebra-fit-dir (same bytes as ``GROUP_FIT_HASHES`` in
#: zebra_publication_figure.py; only the best model is read).
ZEBRA_FIT_INPUTS = {
    "zebra_masked5m_M2.nc":
        "610f002332abb623282de141e6e020baf1905201a7f190e3e5b9731b5f073b9a",
    "zebra_masked5m_M2.meta.json":
        "94b79bf977d40f4033ae130373e07f7ed80ac0703ca4dbe2e46c7567eecff092",
}
#: Files under --font-dir.
FONT_INPUTS = {
    "arial.ttf": "35c0f3559d8db569e36c31095b8a60d441643d95f59139de40e23fada819b833",
    "arialbd.ttf": "4044aa6b5bebbc36980206b45b0aaaaa5681552a48bcadb41746d5d1d71fd7b4",
    "arialbi.ttf": "2f371cd9d96b3ac544519d85c16dc43ceacdfcea35090ee8ddf3ec5857c50328",
    "ariali.ttf": "70ade233175a6a6675e4501461af9326e6f78b1ffdf787ca0da5ab0fc8c9cfd6",
}
#: Files under --data-root read by zebra_preprocess.build_zebra_step_table:
#: the approach frames, the species list, and the postures and bearings of
#: every Grevy's zebra track of the four flights.
ZEBRA_DATA_INPUTS = {
    "zebra_bearings/postures/observation066-0.parquet":
        "27e6cf09741a64388842711186e809506f60f4376d1689e3cb893638e3a33bfb",
    "zebra_bearings/postures/observation066-1.parquet":
        "80f0ec24c45f2f5fec8468e98b9240d3c957e8df9b4eef1a46e440139a9d8504",
    "zebra_bearings/postures/observation066-10.parquet":
        "3dd80a53eea6e16af51efae1cc81617d8b44517f84a5db783a00be847c7600e0",
    "zebra_bearings/postures/observation066-11.parquet":
        "5129063c1aed7dec4f0bf8f65d932051175a5fde607e299c83ff5ceefe20b707",
    "zebra_bearings/postures/observation066-12.parquet":
        "a1b75bbbd76b136cf8c3b495d876fc9240756e89454eac8414c628b4228b350f",
    "zebra_bearings/postures/observation066-13.parquet":
        "804a46d1709cbb966374555cda6dbd9f54e4ca9642e52fabeea7a2d54c3b4274",
    "zebra_bearings/postures/observation066-14.parquet":
        "058f90e820262965f1eb2e9600bd94021748ba4f3effdf99fa95f608572ad8ae",
    "zebra_bearings/postures/observation066-15.parquet":
        "101f876838c17732ff340a4cea444fa803071ce3d5811d19f14bc6d9344cb321",
    "zebra_bearings/postures/observation066-16.parquet":
        "a7b526b175d9c7cf8f7d96208e48c711de22f0ade6b02c92eba74fd7990716bf",
    "zebra_bearings/postures/observation066-17.parquet":
        "2978d8c22e35d225c8b5197e554fac136b28b2964639fa5494efd52e559b67ab",
    "zebra_bearings/postures/observation066-2.parquet":
        "792ddf121235967d2e6f7d9196ed5a2199cb6411d7f4f8041fee9b24afac883a",
    "zebra_bearings/postures/observation066-3.parquet":
        "757c1dd792f9740a34711b6e509291059077e7b5a56ac15f655bfff8c3ec489a",
    "zebra_bearings/postures/observation066-4.parquet":
        "c2660bf4f938b9f789fa07d5690a57b48e81d78b4778358ef58d4d532eca1540",
    "zebra_bearings/postures/observation066-5.parquet":
        "a99787d1e87e40c29d9549b522915353fd21a99d162f9f1cfeb3527887418778",
    "zebra_bearings/postures/observation066-6.parquet":
        "5bfebfe859e66be41cb3fd520eea61d74b0d011c72a3bc226e63ce51aadfcd12",
    "zebra_bearings/postures/observation066-7.parquet":
        "4630d64ff071f87ef271405811ae82e65462296286bcf78a9fc3b928c955136e",
    "zebra_bearings/postures/observation066-8.parquet":
        "27359eac0773615b59b9988fd91fe3a35d03bff9fb564cd0225c72e996946dc0",
    "zebra_bearings/postures/observation066-9.parquet":
        "e672401d17b81182a46d37b97cfd769c79d159aafa5765a6e37d1d2c96cd6fce",
    "zebra_bearings/postures/observation074-0.parquet":
        "8dd84606241ee6979f0aba33f9feb2fbda668c525406a1c03d893ff72691f017",
    "zebra_bearings/postures/observation074-1.parquet":
        "f4a95bee3870eac97f51d5990dbfeafaf894684485f991e145038a093a59d662",
    "zebra_bearings/postures/observation074-10.parquet":
        "d4e37c3725cc6be91a0b11fc5d5797a6bd7f61fc7a053c665dead9af6c7fdc93",
    "zebra_bearings/postures/observation074-11.parquet":
        "d1745068a65e7c9bb7bfb0843c46754b8bc4e1c915b4d0c59c90897e82d8b7d7",
    "zebra_bearings/postures/observation074-2.parquet":
        "43a2a51cba6309dff92ee614866e33f2b25a60d8cba849b3ab99d8885e0e0ced",
    "zebra_bearings/postures/observation074-3.parquet":
        "2103bb4d9c96dd3359f288d18b368ea81fc932fa96c1d339cd0076aebea93597",
    "zebra_bearings/postures/observation074-4.parquet":
        "e4f75fc91dec0dd0106850844d51ce0f6338a72e7a4ffdd1e29c90b63bfc7c2d",
    "zebra_bearings/postures/observation074-5.parquet":
        "f39cedfa66293c7b320a0ec85ad8fc124a1fc7faeeba29ff25e9662d95446491",
    "zebra_bearings/postures/observation074-6.parquet":
        "695b58e143fca6e8f97636bbef622a3d850a0a132be86cabe0e4d4b5ae643af6",
    "zebra_bearings/postures/observation074-7.parquet":
        "f7108d3a46f589fc1a3048ca8e0673307c3e38d8b2d9f29e1a07b302f096065d",
    "zebra_bearings/postures/observation074-8.parquet":
        "291d36532b97f11eff2a7a35794c8f5a4a12ab434858a904d218615c043d5435",
    "zebra_bearings/postures/observation074-9.parquet":
        "da89687df1f563e2f76e3ebe446a18250af51cd2f9ee471fa24fdad5cf382f4e",
    "zebra_bearings/postures/observation083-0.parquet":
        "90f3adef6a3cece66c75b79b9fe66291dfdc111870718f5b9278b7de95a41038",
    "zebra_bearings/postures/observation083-1.parquet":
        "57c8eead957bc0428bb73f8cc928440ba5bdf42a2c3b55661ff5e9aee849416e",
    "zebra_bearings/postures/observation083-2.parquet":
        "b2032a158daef5cd87c5c05d9365b2500a1a28b5ecb09a181749ad5f8b3e3b18",
    "zebra_bearings/postures/observation083-3.parquet":
        "eaaaf8e91df665620c4c2ca76661520e620e056bacd7431a5e49cdd9b2dbe677",
    "zebra_bearings/postures/observation083-4.parquet":
        "b6db8db7de7ddc58f2ba3125a40d48e10a31a7b3c5d8b6e1defbdfe7951f1222",
    "zebra_bearings/postures/observation083-5.parquet":
        "1430348c36c7a577fc8cca3cdfd7c743dc43fb8804abeb9f3a871d4bb88d97fe",
    "zebra_bearings/postures/observation083-6.parquet":
        "be09f1955fb5661558325e2bc9728f451c6652f53e49041cd599c5a71c04642d",
    "zebra_bearings/postures/observation083-66.parquet":
        "21b9390131df6f8a496a0b720a66780edd4f85e11b31d071fc55602be1ffbcc7",
    "zebra_bearings/postures/observation083-7.parquet":
        "11aec856d3e4af83c17ebb8e69b109337048487090bbfc03a9ca3d3011dbfbf6",
    "zebra_bearings/postures/observation083-8.parquet":
        "a34cb122929d94d1f36cacc275fcde6ab425bd73257b69dfa78982804dafee56",
    "zebra_bearings/postures/observation083-9.parquet":
        "fe6bdc49dfd0af96111a27c942e720df66cba959093d9b59669aee73dd73781f",
    "zebra_bearings/postures/observation088-0.parquet":
        "2c57928ab2d74c8b044ffcf3098488cd2a05e3188878c18175b9e79b7b28881d",
    "zebra_bearings/postures/observation088-1.parquet":
        "c118f5f35d7a71800c4bfc0bc29d86561e9f45c27b7f40ffc9fce10fc004af49",
    "zebra_bearings/postures/observation088-10.parquet":
        "2a28a61d208e83a5d37081763510d9bffe660d437c6e29fa9d162dbaded46cd8",
    "zebra_bearings/postures/observation088-11.parquet":
        "d1a11113260e2302fcb35f549dfd2462d16c989d67478601f167bb28ff9b9ba3",
    "zebra_bearings/postures/observation088-12.parquet":
        "e49500ef46b085de061d2a59e3e79502866de6bf9b80f67bec6dcc473b9bafc5",
    "zebra_bearings/postures/observation088-13.parquet":
        "6c9d9560e76ddfab2dd2bb7a2b18b9dee37c7157323a260a1c79e1b62af11b04",
    "zebra_bearings/postures/observation088-14.parquet":
        "8a3b8a7f02f6284f9621c892e99292ede5a167da39b984ee6b6d0fc255e32a58",
    "zebra_bearings/postures/observation088-15.parquet":
        "2bd1946e4e535d0f1c4e534a8c7be3d6b38c1359d97e3a4ac5011bb9757113a0",
    "zebra_bearings/postures/observation088-16.parquet":
        "1f4827307b4ba14733ac5eba7af424d426e62a06f4b1a8c8ad7a87d56e30760b",
    "zebra_bearings/postures/observation088-17.parquet":
        "774c47eb96726d0b57190c362476e69b745a4642e987be9a28e9388a2ca8d484",
    "zebra_bearings/postures/observation088-2.parquet":
        "ef0a78d89288abcfccbf1073ea72f766556adcbb30f9d657d21e7a9b1f48f5a3",
    "zebra_bearings/postures/observation088-3.parquet":
        "da6abd0a0b6c69e473901509e185b48fb44bb38df5b2b4a89588902a19cb2591",
    "zebra_bearings/postures/observation088-4.parquet":
        "b4b1533242ab8c6ade1a6e649910799106e5ae693f6323e9d38cf593645f7c0e",
    "zebra_bearings/postures/observation088-5.parquet":
        "3655f9116b01d83262f7f29cdd83e112c0a104d5409a4ea44d9b08745e26487f",
    "zebra_bearings/postures/observation088-6.parquet":
        "6f7d6653b6bd5824c9eee19db77e98c2c0e706f1937ea9503b838f02da851aac",
    "zebra_bearings/postures/observation088-7.parquet":
        "e213126655a389e9910ad9c7c5878dedff961cafeeb82477f562d237f2a075fe",
    "zebra_bearings/postures/observation088-8.parquet":
        "098bb98ad180678c00b23f9643831c96a5e42985e8ec848663cccf79bfc693f9",
    "zebra_bearings/postures/observation088-9.parquet":
        "8b3d2588ab80e2139fd47ef78f419428f35e9bbe20cd348fd36ee85abc36739b",
    "zebra_bearings/raw/observation066-0.parquet":
        "469c89cd8b622b01fcf1fc0bf0e389bcc2470c11219112a5d70807e8564127ec",
    "zebra_bearings/raw/observation066-1.parquet":
        "cd676b2d0fc4a5d1725f257baef428602d54059c3e971106aa27c7beb68a1e10",
    "zebra_bearings/raw/observation066-10.parquet":
        "2498b8f174f39a0bc8575b251e5444493b762fcba264333084ca74cfe7fa61b0",
    "zebra_bearings/raw/observation066-11.parquet":
        "2736f064cc9c6417c8ae16f28bbe75d41076fe0e515f4fde3cdb58085cee083c",
    "zebra_bearings/raw/observation066-12.parquet":
        "c6a86eaf62f3ab063fb41b911f165898f41fe600a6415d197e25645880fc291a",
    "zebra_bearings/raw/observation066-13.parquet":
        "f54344a06bf105a870a30b6ca240816a28579f2a6b5ed79b8b5bd2c82d27213b",
    "zebra_bearings/raw/observation066-14.parquet":
        "240f2480fd67ba1ff7838ecab9aa52a30be6736079e334a7eab7b5af789602ac",
    "zebra_bearings/raw/observation066-15.parquet":
        "4f944c1c4fcc647b196db00cb7f61e97660eff8f86dab8220bf3a057d5eadd80",
    "zebra_bearings/raw/observation066-16.parquet":
        "2e1d837f1538569a7a6966dc87df18cd8b0d46607eda9248f236c8477b00f520",
    "zebra_bearings/raw/observation066-17.parquet":
        "a174926f10cee3cb954c06bc35cbb4db906d4bd5fa7daf1544c38d6186d3d51e",
    "zebra_bearings/raw/observation066-2.parquet":
        "36f9e13fbb735450ba251a43f86ffc44774b64e8441d8adb26d9b6f1ca558036",
    "zebra_bearings/raw/observation066-3.parquet":
        "8aa939b637b609a86d5986f6a69504db6276c0b65ca9a95c3694d5b9ddbecd98",
    "zebra_bearings/raw/observation066-4.parquet":
        "760abcb4b7085ab5bb166ce779bea1f07d79487dbc1a29080452c7efa7425e55",
    "zebra_bearings/raw/observation066-5.parquet":
        "75b59ce1753435d3314a0a96991d8a33a048a9f41647584d31face681dcf3701",
    "zebra_bearings/raw/observation066-6.parquet":
        "70c6ce0d0bfaef9e533bf944ce831ed2309ed17bb918776893be231b6e2398a5",
    "zebra_bearings/raw/observation066-7.parquet":
        "4210285c3f5c8e1f79f28dbf48cfc2411a7bc74218b5e24495d650f69719620e",
    "zebra_bearings/raw/observation066-8.parquet":
        "a1c4fc1509479d0d922739287bb88c929c6efe619d5d177f4bfbb8e2435cb569",
    "zebra_bearings/raw/observation066-9.parquet":
        "4f6ad57b4ddae699e1a4a85309ec0c958b4b9b15a95779fcf397ac7bfb18bb8c",
    "zebra_bearings/raw/observation074-0.parquet":
        "18be447529f7472d781139e90039be521e578758504ff5baa1fb0f8260116d7a",
    "zebra_bearings/raw/observation074-1.parquet":
        "130672310e5e6539f851f7e0d117e7ec8b3bdc75dd737ab60c85bae0496b1e5d",
    "zebra_bearings/raw/observation074-10.parquet":
        "02cf431cd42e2c2076d465384fcc6f57da6ce14ebb2605f41a8a7a9232ec7bd3",
    "zebra_bearings/raw/observation074-11.parquet":
        "a72bb63b886c56ed9d8e3a1b3505835f5e697596f97c531c5c6ef7b541af61dc",
    "zebra_bearings/raw/observation074-2.parquet":
        "504e6051a81c9dade9cdbb90807f2df699b8099bd9cbda3499ea19891f091f78",
    "zebra_bearings/raw/observation074-3.parquet":
        "fbae65aac246f47c89335c7f6f1c3a232c0eeb723c9c019902d3c9d457a59320",
    "zebra_bearings/raw/observation074-4.parquet":
        "01550675f10b783f390d5cc36d6f50a650d6f914438c01960431422c8150240f",
    "zebra_bearings/raw/observation074-5.parquet":
        "eaf84579487f604a1cf795686e7d84ae4d7a5c8797d0c10e3a44afdd7d65c678",
    "zebra_bearings/raw/observation074-6.parquet":
        "81e92045d81e30bb8b378252f5be1f177fcb40d9462396c803d39803bc419701",
    "zebra_bearings/raw/observation074-7.parquet":
        "49cc0829a74c96f0b329679763084b3f005dfe5055d3aa0b5b585589141eb587",
    "zebra_bearings/raw/observation074-8.parquet":
        "57967ed68335062caf854e9d83702a78a018944a12cf9da45341fb1a3fa27e4b",
    "zebra_bearings/raw/observation074-9.parquet":
        "6ab1f7d8b255b07a876c80435a820f71982eabcac2433cec1333d11df2f37509",
    "zebra_bearings/raw/observation083-0.parquet":
        "fce19830ca10b33e9fa742c6739f7422117856b10348bfeb31edd24dec0ca0e3",
    "zebra_bearings/raw/observation083-1.parquet":
        "07b8e2c4e590dd1fc219e9667f93b623d900a21165e7f490fe3f1c760fb88b69",
    "zebra_bearings/raw/observation083-2.parquet":
        "eb91214920b76f2143144d87ee6171f69663e29cfc6188a0291784b7ce68286e",
    "zebra_bearings/raw/observation083-3.parquet":
        "7f21a04773929f8a5d3bc720a6699f3b585401e9af318249e60c487070752a88",
    "zebra_bearings/raw/observation083-4.parquet":
        "688e26e30ecc6c6364db8aa1ed5e2c7ce227c909690e583c809006690272d701",
    "zebra_bearings/raw/observation083-5.parquet":
        "498074c61d986e2509cb62bd0940fa7568d616887ebffd87ed317023298babda",
    "zebra_bearings/raw/observation083-6.parquet":
        "c42e0c728e68df940aa45388949a055e98289d9a087f9c2fba7f0eb94a4a2dba",
    "zebra_bearings/raw/observation083-66.parquet":
        "b7eaea1ebd29a1777b87400f74837ecf3566dbbf77259ed594f857662ef0c5e0",
    "zebra_bearings/raw/observation083-7.parquet":
        "db73606505ea1e5dc558bd06014622d2ecb4ea2dfbb72131dc46887023324aef",
    "zebra_bearings/raw/observation083-8.parquet":
        "f9d1ef99e930b49b993151582820359065ccf3dd404d6e3efc7da12df4ae7b32",
    "zebra_bearings/raw/observation083-9.parquet":
        "b0f60957e2e9cec0032728155fc73d87339fd991de3615927c5a449cf55608c7",
    "zebra_bearings/raw/observation088-0.parquet":
        "852ccd30371ae568e5f25d9688b946c912ed35e62d0f1b3058c3b16d223e017e",
    "zebra_bearings/raw/observation088-1.parquet":
        "7dbcafada56e5a115f7faaed3fc7bac4df4571fb6f4ee0475b46168858f7b7cf",
    "zebra_bearings/raw/observation088-10.parquet":
        "a38fa10ae36f52087cc633e5d448fd925e4958a7c5610e8cfdcb93758d15952b",
    "zebra_bearings/raw/observation088-11.parquet":
        "5d4a20700eb3bff4a79ca54133cd2d2fd26532e16b64b074d6dfd06997a8d9a4",
    "zebra_bearings/raw/observation088-12.parquet":
        "8fdbff49f1abf9ee6219795d2ef30303a8cb718a40a7d1c317ca7558c8e49899",
    "zebra_bearings/raw/observation088-13.parquet":
        "f0e3cb808f6c7921cd95dcbfd4fd655896a06dfe56783e081c6e2ace3a3f53eb",
    "zebra_bearings/raw/observation088-14.parquet":
        "6405d60e6037c2c66460586df41be54a563e30c3a5ceb240f2894fa1ac74a55c",
    "zebra_bearings/raw/observation088-15.parquet":
        "25bbadfd189c77e8dc0b1b8ef8b468a115eb3f9e86171858651a8b6f52860ca4",
    "zebra_bearings/raw/observation088-16.parquet":
        "5e54e45feace1d3b090605136a8c1782b0a520a1b4cf44e140db78daf2059538",
    "zebra_bearings/raw/observation088-17.parquet":
        "8543418cd2ca19e11aa1080b0f123f2620623c02190741230dde35cc8fc798b2",
    "zebra_bearings/raw/observation088-2.parquet":
        "c4206d9b977aeb761d9c99dbf193cd6691ff46ec23f56ffb4b11a83060a19271",
    "zebra_bearings/raw/observation088-3.parquet":
        "f1c22717c6168f11d925d2bb7a012b79ad02bdb3bf70fa78ef5f8e6bf42ba631",
    "zebra_bearings/raw/observation088-4.parquet":
        "989d098018db81079c3f4680416ea63a77cd0e471ca6ef072db64793dfba7af8",
    "zebra_bearings/raw/observation088-5.parquet":
        "cf7c327ac064f8c331fa7002ada51ecdcebfaafb83a75fe5b1f43e0bb09cebe6",
    "zebra_bearings/raw/observation088-6.parquet":
        "58b07d05619eee249371d255aba6016057dd78afd66d85302c5587b92ba78f7b",
    "zebra_bearings/raw/observation088-7.parquet":
        "f22b91eb524142b6b2d54c8d84b2b713f4edb19ce46db282957429444198eefa",
    "zebra_bearings/raw/observation088-8.parquet":
        "6a0175fd6e7151830c888eeb38cbf9414df728be4368dcb6c09f36771136fbd2",
    "zebra_bearings/raw/observation088-9.parquet":
        "9458cac455479de27905d650b7da76e0383c6dcce11e518d30358e890006c006",
    "zebra_bearings/scare_frames.csv":
        "b6e21ba718753f3d51ad4e37200777d2f5688ba76f606a192b1122554383aa4a",
    "zebra_bearings/spp_ids.csv":
        "71fbd52282dba11827b54b5d89e283d5c74a9b5820c703658a7762abf80469df",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_inputs(root, pinned, label):
    """Hash every pinned file under ``root``; raise on a missing or changed file."""
    root = Path(root)
    bad = []
    for rel, expected in pinned.items():
        path = root / rel
        if not path.is_file():
            bad.append(f"missing {path}")
        elif sha256(path) != expected:
            bad.append(f"checksum mismatch {path}")
    if bad:
        raise SystemExit(f"{label}: pinned inputs failed ({len(bad)}):\n  " + "\n  ".join(bad))
    return {rel: pinned[rel] for rel in sorted(pinned)}


def zebra_files_read(root):
    """The per-track files ``build_zebra_step_table`` reads (from spp_ids.csv)."""
    import zebra_preprocess as preprocess

    files = ["zebra_bearings/scare_frames.csv", "zebra_bearings/spp_ids.csv"]
    for obs in preprocess.OBSERVATIONS:
        for track in preprocess.grevys_tracks(obs, Path(root)):
            n = track.rsplit("-", 1)[1]
            files += [f"zebra_bearings/postures/{obs}-{n}.parquet",
                      f"zebra_bearings/raw/{track}.parquet"]
    return sorted(files)


def register_fonts(font_dir):
    """Register the pinned Arial files and require that Arial resolves to them."""
    font_dir = Path(font_dir)
    pinned = check_inputs(font_dir, FONT_INPUTS, "fonts")
    for name in FONT_INPUTS:
        font_manager.fontManager.addfont(str(font_dir / name))
    resolved = {}
    for weight in ("normal", "bold"):
        path = Path(font_manager.findfont(
            font_manager.FontProperties(family="Arial", weight=weight),
            fallback_to_default=False))
        # matplotlib may pick an installed copy over the registered one; it
        # must be byte-identical to a pinned file.
        digest = sha256(path)
        if digest not in FONT_INPUTS.values():
            raise SystemExit(f"Arial ({weight}) resolved to {path}, which is not a pinned file")
        resolved[weight] = {"file": path.name, "sha256": digest}
    return {"font_family": "Arial", "files_sha256": pinned, "resolved": resolved}


def save_pdf(fig, path):
    """``unwrap.plots.save_figure``'s PDF call without the creation date
    (matplotlib's default Creator and Producer are kept), so the bytes
    depend only on the content and the matplotlib version."""
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01, transparent=False,
                metadata={"CreationDate": None})


class redirect_save:
    """Temporarily route a plots module's ``_save`` to ``path``."""

    def __init__(self, module, path):
        self.module, self.path, self.calls = module, Path(path), 0

    def __enter__(self):
        self.original = self.module._save

        def _save(fig, save, save_path):
            if save:
                save_pdf(fig, self.path)
                self.calls += 1
        self.module._save = _save
        return self

    def __exit__(self, *exc):
        self.module._save = self.original
        if exc[0] is None and self.calls != 1:
            raise RuntimeError(f"expected one save, got {self.calls}")


def pdffonts(path):
    """Font names ``pdffonts`` lists; raise if any is not an Arial face."""
    out = subprocess.run(["pdffonts", str(path)], check=True, capture_output=True,
                         text=True).stdout.splitlines()[2:]
    names = sorted({line.split()[0].split("+", 1)[-1] for line in out if line.strip()})
    other = [n for n in names if not n.startswith("Arial")]
    if other:
        raise SystemExit(f"{path.name}: non-Arial fonts {other}")
    return names


def rasterize(pdf, png):
    """150 dpi PNG of a one-page PDF (poppler), as assets/zebra-group/*.png."""
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-png", "-r", str(PNG_DPI), "-singlefile",
                        str(pdf), str(Path(tmp) / "page")], check=True)
        shutil.move(str(Path(tmp) / "page.png"), str(png))


# ---------------------------------------------------------------------------
# Beetles
# ---------------------------------------------------------------------------
def beetle_model(df):
    """The notebook's ``model_treat`` (cell "Define the model formula"), built
    but not fitted."""
    import bambi as bmb
    import numpy as np

    from unwrap.link.bambi import LINKS
    from unwrap.link.numpy import inverse_softplus

    formula_treat = bmb.Formula(
        "HeadingRadians ~ Light + (1 + Light|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    priors_treat = {
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        "1|Individual": bmb.Prior(
            "VonMises", mu=0, kappa=bmb.Prior("LogNormal", mu=np.log(30), sigma=0.5)),
        "Light|Individual": bmb.Prior(
            "VonMises", mu=0, kappa=bmb.Prior("LogNormal", mu=np.log(30), sigma=0.5)),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(5.0), sigma=1.0),
            "Light": bmb.Prior("Normal", mu=0, sigma=1.0),
            "1|Individual": bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True),
            "Light|Individual": bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True),
        },
    }
    model = bmb.Model(
        formula_treat, df, family="vonmises", priors=priors_treat,
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False, center_predictors=False, dropna=True,
    )
    model.build()  # the PyMC graph, without sampling
    return model


def render_beetle(data_root, out_dir):
    import arviz as az

    import beetles_plots as plots
    import beetles_preprocess as preprocess
    from unwrap.inference import graph_log_likelihood

    df = preprocess.load_beetle_model_table(data_root=data_root)
    model_treat = beetle_model(df)
    idata_treat = az.from_netcdf(Path(data_root) / "fit_cache" / "beetles_fit.nc")
    divergences = int(idata_treat.sample_stats.diverging.sum())
    # The pointwise log-likelihood plot_ppc cross-checks the response
    # parameters against (Bambi's compute_log_likelihood, by chunks of draws).
    idata_treat = graph_log_likelihood(idata_treat, model_treat)
    plots.set_style()
    path = Path(out_dir) / "beetle_ppc_OFF_ON.pdf"
    with redirect_save(plots, path):
        fig = plots.plot_ppc(idata_treat, model_treat, df,
                             save_path="figures/beetles/beetle_posterior_predictive_check.pdf")
    plt.close(fig)
    return {"path": path, "divergences": divergences,
            "posterior": {"chains": int(idata_treat.posterior.sizes["chain"]),
                          "draws": int(idata_treat.posterior.sizes["draw"])},
            "fit_meta": json.loads((Path(data_root) / "fit_cache" / "beetles_fit.meta.json")
                                   .read_text())["extra"]}


# ---------------------------------------------------------------------------
# Zebras
# ---------------------------------------------------------------------------
def render_zebra(data_root, fit_dir, out_dir, only):
    import arviz as az

    import zebra_plots as plots
    import zebra_posthoc as posthoc
    import zebra_preprocess as preprocess

    code = posthoc.CACHE_CODES[ZEBRA_BEST]
    if code != "M2":
        raise SystemExit(f"{ZEBRA_BEST!r} maps to {code}, not the pinned M2 fit")
    df = preprocess.build_zebra_step_table(data_root=Path(data_root))
    best = az.from_netcdf(Path(fit_dir) / f"zebra_masked5m_{code}.nc")
    gate = posthoc.fit_gate(best, model=ZEBRA_BEST)
    if gate["divergences"] or gate["flagged"]:
        raise SystemExit(f"{ZEBRA_BEST}: {gate['divergences']} divergences, "
                         f"{gate['flagged']} estimates fail the notebook gate")
    plots.set_style()
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        if "zebra_ppc.png" in only:
            # zebra_escape.ipynb, posterior predictive check cell.
            ppc_pop, ppc_ind = posthoc.ppc_stats(best, df)
            ppc_dir_pop, ppc_dir_ind = posthoc.ppc_direction_stats(best, df)
            ppc_dir_group, _ = posthoc.ppc_direction_stats(best, df, by="group_direction")
            ppc_align = posthoc.ppc_individual_alignment(best, df)
            pdf = Path(tmp) / "zebra_group_ppc.pdf"
            with redirect_save(plots, pdf):
                fig = plots.plot_ppc(ppc_pop, ppc_ind, ppc_align,
                                     posthoc.group_summary_stats(best, df),
                                     ppc_dir_pop, ppc_dir_ind, ppc_dir_group,
                                     save_path="figures/zebra/zebra_group_ppc.pdf")
            plt.close(fig)
            results["zebra_ppc.png"] = {"pdf_fonts": pdffonts(pdf)}
            rasterize(pdf, Path(out_dir) / "zebra_ppc.png")
        if "zebra_density_curves.png" in only:
            # The inputs zebra_publication_figure.load_group_context computes.
            effects = posthoc.approach_effects(best, df)
            individuals = posthoc.individual_density_curves(best, df)
            speed_curves = posthoc.speed_density_curves(best, df, min_speed=ZEBRA_MIN_SPEED)
            distance_curves = posthoc.predictor_density_curves(best, df, predictor="distance")
            pdf = Path(tmp) / "zebra_density_curves.pdf"
            with redirect_save(plots, pdf):
                fig = plots.plot_density_curves_supplement(
                    effects, individuals, speed_curves, distance_curves,
                    save_path="figures/zebra/zebra_density_curves.pdf")
            plt.close(fig)
            results["zebra_density_curves.png"] = {"pdf_fonts": pdffonts(pdf)}
            rasterize(pdf, Path(out_dir) / "zebra_density_curves.png")
    return {"figures": results, "model": ZEBRA_BEST, "fit": f"zebra_masked5m_{code}",
            "n_steps": int(len(df)),
            "gate": {k: (float(v) if isinstance(v, float) else int(v))
                     for k, v in gate.items() if k in ("divergences", "flagged",
                                                       "max_r_hat", "min_ess_bulk")}}


SOURCES = ("notebooks/" + Path(__file__).name, "notebooks/beetles_plots.py",
           "notebooks/beetles_posthoc.py", "notebooks/beetles_preprocess.py",
           "notebooks/beetles_study.json", "notebooks/zebra_plots.py",
           "notebooks/zebra_posthoc.py", "notebooks/zebra_preprocess.py",
           "unwrap/inference.py", "unwrap/circular.py", "unwrap/plots.py")


def code_revision():
    """HEAD and whether this figure's own sources differ from it (other
    files are ignored, so unrelated work in the checkout does not change the
    record)."""
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
        dirty = subprocess.check_output(["git", "status", "--porcelain", "--", *SOURCES],
                                        cwd=REPO, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "sources_differ_from_commit": None}
    return {"commit": rev, "sources_differ_from_commit": bool(dirty)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True,
                        help=f"unwrap-data checkout at {DATA_REVISION}")
    parser.add_argument("--zebra-fit-dir", type=Path,
                        help="directory with zebra_masked5m_M2.nc (default: <data-root>/fit_cache)")
    parser.add_argument("--font-dir", type=Path, required=True,
                        help="directory with arial.ttf, arialbd.ttf, ariali.ttf, arialbi.ttf")
    parser.add_argument("--only", nargs="+", choices=FIGURES, default=list(FIGURES),
                        help="render only these figures")
    args = parser.parse_args(argv)
    only = [f for f in FIGURES if f in args.only]
    fit_dir = args.zebra_fit_dir or args.data_root / "fit_cache"

    # Every pinned input is checked before any work.
    fonts = register_fonts(args.font_dir)
    inputs = {"fonts": fonts["files_sha256"]}
    if "beetle_ppc_OFF_ON.pdf" in only:
        inputs["data_root"] = check_inputs(args.data_root, BEETLE_INPUTS, "beetle inputs")
    zebra = [f for f in only if f.startswith("zebra")]
    if zebra:
        inputs.setdefault("data_root", {}).update(
            check_inputs(args.data_root, ZEBRA_DATA_INPUTS, "zebra data inputs"))
        # The pinned species list decides which track files are read: all pinned.
        unpinned = sorted(set(zebra_files_read(args.data_root)) - set(ZEBRA_DATA_INPUTS))
        if unpinned:
            raise SystemExit(f"zebra step table reads unpinned files: {unpinned}")
        inputs["zebra_fit_dir"] = check_inputs(fit_dir, ZEBRA_FIT_INPUTS, "zebra fits")
    inputs["data_root"] = dict(sorted(inputs.get("data_root", {}).items()))

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    record = {"script": f"notebooks/{STEM}.py", "data_repository": "jgraving/unwrap-data",
              "data_revision": DATA_REVISION, "code_revision": code_revision(),
              "figures": only, "inputs_sha256": inputs, "fonts": fonts,
              "rasterization": {"tool": "pdftoppm", "dpi": PNG_DPI},
              "seeds": {}, "details": {}}
    timings = {}
    if "beetle_ppc_OFF_ON.pdf" in only:
        t = time.perf_counter()
        info = render_beetle(args.data_root, out_dir)
        timings["beetle_ppc_OFF_ON.pdf"] = time.perf_counter() - t
        record["seeds"]["beetles"] = {"notebook_seed": BEETLE_SEED,
                                      "group_bootstrap": 123,
                                      "individual_bootstraps": "1000 + j (off), 2000 + j (on)"}
        record["details"]["beetle_ppc_OFF_ON.pdf"] = {
            "divergences": info["divergences"], "posterior": info["posterior"],
            "fit_meta": info["fit_meta"], "pdf_fonts": pdffonts(info["path"])}
    if zebra:
        t = time.perf_counter()
        info = render_zebra(args.data_root, fit_dir, out_dir, zebra)
        timings["zebra"] = time.perf_counter() - t
        record["seeds"]["zebra"] = ZEBRA_SEEDS
        for name, fig_info in info.pop("figures").items():
            record["details"][name] = {**info, **fig_info}
    record["outputs_sha256"] = {f: sha256(out_dir / f) for f in only}
    record["source_sha256"] = {rel: sha256(REPO / rel) for rel in SOURCES}
    record["python"] = platform.python_version()
    record["packages"] = {name: importlib.metadata.version(name) for name in (
        "numpy", "scipy", "pandas", "matplotlib", "arviz", "xarray", "bambi", "pymc",
        "pytensor", "seaborn")}
    record["pdftoppm"] = subprocess.run(["pdftoppm", "-v"], capture_output=True,
                                        text=True).stderr.splitlines()[0]
    (out_dir / f"{STEM}.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    for name, seconds in timings.items():
        print(f"{name}: {seconds:.1f} s")
    for f in only:
        print(f"wrote {out_dir / f}")


if __name__ == "__main__":
    main()
