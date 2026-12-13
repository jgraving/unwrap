"""Check the downloadable examples using the bundled simulated headings."""
from math import expm1, log, pi, radians
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "docs" / "assets" / "heading-examples"
PYTHON = EXAMPLES / "heading_examples.py"
R = EXAMPLES / "heading_examples.R"
example = runpy.run_path(str(PYTHON))


def run_example(*command):
    return subprocess.run(
        command, cwd=ROOT, check=True, stdout=subprocess.PIPE, text=True, timeout=60
    ).stdout


class HeadingExamples(unittest.TestCase):
    def test_window(self):
        predict = example["prediction"]
        np.testing.assert_allclose(predict(0, 10), [1.2450190742, 0.2145710480])
        np.testing.assert_allclose(predict(pi, 3, -pi), predict(0, 3))
        self.assertAlmostEqual(predict(0, 3, half=pi)[1], 1)
        self.assertAlmostEqual(predict(0, 3, half=0)[1], 0)
        self.assertAlmostEqual(predict(0, 0)[1], 1 / 36)

    def test_joint_change(self):
        predict = example["prediction"]
        eta = log(expm1(3))
        slope = log(expm1(0.5)) - eta
        rows = [(0, radians(30), eta, slope, 0, 0.2), (0, 0, eta, 0, 0, 0)]
        control = np.array(predict(0, 3))
        treated = 0.8 * np.array(predict(radians(30), 0.5)) + 0.2 * np.array(predict(0, 0))
        mean = (treated + control) / 2
        np.testing.assert_allclose(
            example["paired_predictions"](rows), [*control, *mean, mean[1] - control[1]]
        )

    def test_exported_birds(self):
        output = run_example(sys.executable, PYTHON)
        self.assertIn("Equal-weight mean 0.65747 0.114371 0.192999 0.033722", output)

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript unavailable")
    def test_python_and_r_agree(self):
        # Compare every table, including the paired and mixture contrasts.
        python = run_example(sys.executable, PYTHON).split()
        r = run_example("Rscript", "--vanilla", R).split()
        self.assertEqual(len(python), len(r))
        for left, right in zip(python, r):
            if left != right:
                self.assertAlmostEqual(float(left), float(right), delta=1e-6)


if __name__ == "__main__":
    unittest.main()
