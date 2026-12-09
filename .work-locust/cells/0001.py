# Setup: on Google Colab (via the button at the top of the page) this
# cell installs the notebook stack automatically. In a local terminal
# it is a no-op instead - follow the Setup section for uv.
import sys

try:
    import google.colab  # noqa: F401
except ImportError:
    google_colab = False
else:
    google_colab = True

if google_colab:
    # unwrap is not installed in Colab (the notebook opens straight
    # from GitHub, so there is no repo checkout to install from), and
    # the notebook's sibling scripts are missing too: bootstrap the
    # package from the bare git URL (a form pip handles - only an
    # @ref[extras] suffix would break it), then let the package's own
    # helper install the [notebook] extras and fetch these scripts.
    import subprocess

    subprocess.check_call([
        sys.executable, "-m", "pip", "install", "-q",
        "git+https://github.com/jgraving/unwrap.git@main",
    ])
    from unwrap.colab import install_colab

    install_colab(scripts=[
        "locust_density_plots.py",
        "locust_density_posthoc.py",
        "locust_density_preprocess.py",
    ])
