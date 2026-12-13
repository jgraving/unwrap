"""Simulated bearings, predicted density and sector probability. Run with Python 3 and SciPy.

From the repository root the scripts use the existing CSVs. A standalone
download reads the same files at the revision that introduced the R export.
"""
import csv
from io import StringIO
from math import atan2, cos, degrees, exp, isclose, isfinite, log, log1p, pi, radians, sin, sqrt
from pathlib import Path
from statistics import fmean
from urllib.request import urlopen

from scipy.integrate import quad
from scipy.special import i0e, i1e

REV = "ee333f577fa5cb3350d242963b694b5ad10d3bb6"
BASE = f"https://raw.githubusercontent.com/jgraving/unwrap/{REV}/Matlab/circular_datasets/"
HALF = radians(5)


def read_data(name):
    path = Path("Matlab/circular_datasets") / (name + ".csv")
    if path.is_file():
        text = path.read_text(encoding="utf-8")
    else:
        with urlopen(BASE + path.name, timeout=30) as response:
            text = response.read().decode("utf-8")
    return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(StringIO(text))]


def sample_summary(angles):
    """Circular mean in radians and sample mean resultant length."""
    c = fmean(cos(y) for y in angles)
    s = fmean(sin(y) for y in angles)
    return atan2(s, c), (c*c + s*s)**0.5


def prediction(mu, kappa, target=0.0, half=HALF, uniform=0.0):
    """Per-radian density at target and probability in target ± half, all angles in radians."""
    if not all(map(isfinite, (mu, kappa, target, half, uniform))):
        raise ValueError("Use finite angles, concentration and weight")
    if not (0 <= half <= pi and kappa >= 0 and 0 <= uniform <= 1):
        raise ValueError("Check half-width, concentration and uniform weight")
    norm = 2*pi*i0e(kappa)

    def density(offset):
        vm = exp(kappa * (cos(target + offset - mu) - 1)) / norm
        return (1 - uniform)*vm + uniform/(2*pi)

    # Integrate in local coordinates so a window can cross the angular seam.
    mass = quad(density, -half, half, epsabs=1e-12)[0]
    return density(0), mass


def at_draw(x, mu0, turn, eta0, slope, target=0.0, half=HALF, uniform=0.0):
    """One condition at one joint draw. Include the bird's offsets in all four terms."""
    eta = eta0 + slope*x
    kappa = max(eta, 0) + log1p(exp(-abs(eta)))  # softplus
    return prediction(mu0 + turn*x, kappa, target, half, uniform)


def paired_predictions(rows, target=0.0, half=HALF):
    """One equally weighted prediction per condition at a single joint draw.

    Each row contains (mu0, turn, eta0, slope) for one animal, including
    its offsets. Optionally append (uniform_control, uniform_treatment)
    to each row. Call separately for each draw to retain paired contrasts.
    """
    rows = list(rows)
    if not rows or any(len(row) not in (4, 6) for row in rows):
        raise ValueError("Supply four predictors and optionally two weights per animal")

    def predict(row, x):
        weight = row[4 + x] if len(row) == 6 else 0.0
        return at_draw(x, *row[:4], target=target, half=half, uniform=weight)

    pairs = [[predict(row, x) for row in rows] for x in (0, 1)]
    control, treatment = [tuple(map(fmean, zip(*group))) for group in pairs]
    return (*control, *treatment, treatment[1] - control[1])


def bird_predictions(birds):
    """Rows are paired across conditions. mu_delta is the treated heading in degrees."""
    results = []
    for row in birds:
        # DescriptCplot used kappa rounded to two decimals when generating observations.
        k = round(row["kappa"], 2)
        control = prediction(radians(row["mu"]), k)
        treated = prediction(radians(row["mu_delta"]), k)
        results.append((*control, *treated))
    return results


def main():
    print("Sample summaries: mean bearing in degrees and resultant length")
    for name in ("divergence", "delta", "conc", "hd"):
        data = read_data(name)
        keys = sorted({(row.get("ID", 0), row.get("x", 0)) for row in data})
        for bird, x in keys:
            angles = [row["y"] for row in data if row.get("ID", 0) == bird and row.get("x", 0) == x]
            assert len(angles) == 20
            mu, length = sample_summary(angles)
            print(f"{name} bird={bird:g} x={x:g} {degrees(mu):7.2f} {length:.4f}")

    print("Reference kappa, expected length, circular SD (degrees), density at the mean, mass within 5 degrees")
    for k in (0, 0.1, 0.3, 0.5, 1, 3, 5, 10, 30, 50, 100):
        rho = i1e(k) / i0e(k)
        sd = degrees(sqrt(-2 * log(rho))) if k else float("inf")
        print(k, round(rho, 5), round(sd, 2), *[round(v, 6) for v in prediction(0, k)])

    print("Heading (degrees), kappa, density at zero, mass within 5 degrees of zero")
    for angle, k in [(-15, 10), (0, 3), (30, 3), (0, 0.5), (30, 0.5)]:
        print(angle, k, *[round(v, 6) for v in prediction(radians(angle), k)])

    birds = read_data("hd_true")
    results = bird_predictions(birds)
    print("Bird, control density, control mass, treatment density, treatment mass")
    for row, values in zip(birds, results):
        print(int(row["ID"]), *[round(v, 6) for v in values])
    means = list(map(fmean, zip(*results)))
    print("Equal-weight mean", *[round(v, 6) for v in means])
    print("Paired change in probability", round(means[3] - means[1], 6))

    # Change both predictors. The inverse softplus converts positive kappa to eta.
    eta0 = log1p(-exp(-3)) + 3
    slope = log1p(-exp(-0.5)) + 0.5 - eta0
    joint = at_draw(1, 0, radians(30), eta0, slope)
    example = paired_predictions([(0, radians(30), eta0, slope)])
    print("Combined change in probability", round(example[4], 6))
    mixture = paired_predictions([(0, radians(30), eta0, slope, 0, 0.2)])
    print("Change with 20% uniform in treatment", round(mixture[4], 6))
    assert isclose(mixture[3], 0.8 * joint[1] + 0.2 / 36)
    assert isclose(example[4], -0.07362326243161815, abs_tol=1e-10)
    assert isclose(joint[1], prediction(radians(30), 0.5)[1])
    assert isclose(prediction(pi, 3, -pi)[1], prediction(0, 3)[1])
    assert isclose(prediction(0, 0)[1], 1/36)
    assert isclose(prediction(1, 10, uniform=1)[1], 1/36)
    assert isclose(prediction(0, 10, half=pi)[1], 1)
    assert isclose(prediction(0, 10, half=0)[1], 0)
    assert prediction(0, 10)[0] > 1
    assert len(birds) == 5
    assert isclose(means[1], 0.114371, abs_tol=5e-7)
    assert isclose(means[3], 0.033722, abs_tol=5e-7)


if __name__ == "__main__":
    main()
