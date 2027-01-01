"""The calculations of the interactive lessons (docs/javascripts/lab/lessons.js),
compared with SciPy and with the numbers in the text of the pages."""
from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy import integrate, special, stats

LAB = Path(__file__).resolve().parents[1] / "docs" / "javascripts" / "lab"
# The ten beetle headings of docs/bayes-basics.md, in degrees.
BEETLES = [-6, -1, 21, 24, 40, 55, 55, 64, 70, 126]

pytestmark = pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")

# The two scripts, run without a page.
_SETUP = """
const fs = require("fs"), vm = require("vm");
globalThis.window = globalThis;
globalThis.document = { readyState: "loading", addEventListener() {}, querySelectorAll: () => [], querySelector: () => null, documentElement: {} };
globalThis.matchMedia = () => ({ matches: false, addEventListener() {} });
for (const f of process.argv.slice(1)) vm.runInThisContext(fs.readFileSync(f, "utf8"), f);
const U = window.uwLab, m = U.math;
"""


def _node(code):
    run = subprocess.run(
        ["node", "-e", _SETUP + f"console.log(JSON.stringify((() => {{ {code} }})()));",
         str(LAB / "circle-lab.js"), str(LAB / "lessons.js")],
        capture_output=True, text=True, timeout=60, check=False)
    assert run.returncode == 0, run.stderr
    return json.loads(run.stdout)


def _posterior_of(headings, points):
    """Posterior density of the mean direction by brute-force integration."""
    y = np.deg2rad(headings)
    kappa = np.exp(np.linspace(np.log(1e-3), np.log(400), 4000))
    eta = np.log(np.expm1(np.minimum(kappa, 700)))
    prior = stats.norm.logpdf(eta, np.log(np.expm1(2)), 1) - np.log(-np.expm1(-kappa))

    def density(mu):
        ll = kappa * np.cos(y[:, None] - mu).sum(0) - len(y) * (np.log(special.i0e(kappa)) + kappa)
        return integrate.trapezoid(np.exp(prior + ll) * kappa, np.log(kappa)) * np.exp(np.cos(mu))

    grid = np.linspace(-np.pi, np.pi, 721)
    total = integrate.trapezoid([density(mu) for mu in grid], grid)
    return [density(mu) / total for mu in points]


def test_posterior_matches_numerical_integration():
    points = np.deg2rad([-180, 0, 20, 45, 90])
    got = _node(f"return Array.from(m.muDensity(m.posterior({BEETLES}.map(U.rad)), {points.tolist()}));")
    np.testing.assert_allclose(got, _posterior_of(BEETLES, points), rtol=2e-3, atol=1e-7)


def test_posterior_gives_the_numbers_of_the_page():
    out = _node(f"""
        const p = m.posterior({BEETLES}.map(U.rad)), g = m.GRID(720), d = m.muDensity(p), k = m.kappaSummary(p);
        return {{ mu: m.hdiArcs(d)[0].map(U.deg), mean: U.deg(m.gridMean(d, m.ANG).mean), k: [k.lo, k.hi],
                  next: m.hdiArcs(m.predictive(p, g))[0].map(U.deg),
                  total: m.predictive(p, g).reduce((a, b) => a + b, 0) * 2 * Math.PI / 720 }};""")
    text = (LAB.parents[1] / "bayes-basics.md").read_text("utf-8")
    assert "about 41°, with a 90% HDI\nfrom 19° to 63°" in text and "−37° to 119°" in text
    np.testing.assert_allclose(out["mu"], [19, 63], atol=1)
    np.testing.assert_allclose(out["mean"], 41, atol=1)
    np.testing.assert_allclose(out["k"], [1.3, 3.5], atol=0.05)
    np.testing.assert_allclose(out["next"], [-37, 119], atol=1)
    # predictive() leaves out concentrations with a posterior weight below 1e-5.
    np.testing.assert_allclose(out["total"], 1, atol=1e-3)


def test_highest_density_region_across_the_seam():
    (lo, hi), = _node("return m.hdiArcs(m.ANG.map((a) => U.vmDensity(a, Math.PI, 4)));")
    half = stats.vonmises.ppf(0.95, 4)
    np.testing.assert_allclose([lo % (2 * np.pi), hi % (2 * np.pi)], [np.pi - half, np.pi + half], atol=0.01)


def test_f_distribution_and_watson_williams():
    got = _node("return [[28, 0.3], [6, 4.2], [7, 2.5], [398, 11]].map(([d, F]) => m.fTail(F, d));")
    np.testing.assert_allclose(got, [stats.f.sf(f, 1, d) for d, f in [(28, 0.3), (6, 4.2), (7, 2.5), (398, 11)]], rtol=1e-6)
    a, b = [-20, 5, 12, 30, -8, 16], [25, 40, 61, 18, 33, 70]
    got = _node(f"return m.watsonWilliams({a}.map(U.rad), {b}.map(U.rad));")

    def length(v):
        return abs(np.exp(1j * np.deg2rad(v)).sum())

    n, r1, r2, r = 12, length(a), length(b), length(a + b)
    kappa = _node(f"return m.A1inv({(r1 + r2) / n});")
    np.testing.assert_allclose(special.i1e(kappa) / special.i0e(kappa), (r1 + r2) / n, rtol=1e-4)
    f = (1 + 3 / (8 * kappa)) * (n - 2) * (r1 + r2 - r) / (n - r1 - r2)
    np.testing.assert_allclose([got["F"], got["p"]], [f, stats.f.sf(f, 1, n - 2)], rtol=1e-5)


def test_rotation_has_the_right_sign():
    got = _node("""const a = [-20, 0, 10, 20].map(U.rad), b = a.map((v) => v + U.rad(170));
        const r = m.rotationPosterior(a, b); return [U.deg(r.mean), r.hi > r.lo];""")
    np.testing.assert_allclose(got[0], 170, atol=1)
    assert got[1]


def test_steps_have_one_length_and_follow_the_first_crossing():
    got = _node("""const t = Array.from({ length: 400 }, (_, i) => [i * 0.05 + Math.sin(i / 9), Math.cos(i / 7)]);
        const k = m.rediscretize(t, 1.3);
        return { d: k.slice(1).map((p, i) => Math.hypot(p[0] - k[i][0], p[1] - k[i][1])),
                 line: m.rediscretize([[0, 0], [0, 10]], 3), h: m.stepHeadings([[0, 0], [0, 1], [1, 1]]) };""")
    np.testing.assert_allclose(got["d"], 1.3, rtol=1e-9)
    np.testing.assert_allclose(got["line"], [[0, 0], [0, 3], [0, 6], [0, 9]], atol=1e-9)
    np.testing.assert_allclose(got["h"], [0, np.pi / 2], atol=1e-9)  # compass: up, then right


def test_best_fit_of_the_regression_is_a_maximum():
    got = _node("""const r = U.mulberry(1), t = [0.4, 0.8, 1.5, 0.7];
        const d = Array.from({ length: 90 }, () => { const x = 4 * r() - 2; return { x, y: U.vmSample(t[0] + t[1] * x, m.softplus(t[2] + t[3] * x), r) }; });
        const f = (q) => m.regressionLogLik(q, d), b = m.maximise(f, t), s = [];
        b.forEach((_, i) => [-0.02, 0.02].forEach((e) => { const q = b.slice(); q[i] += e; s.push(f(q) - f(b)); }));
        return s;""")
    assert max(got) < 0
