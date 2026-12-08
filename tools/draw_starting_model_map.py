"""Render the linked, full-width model map shared by the paper and docs."""
from html import escape
from math import cos, exp, factorial, pi, radians, sin
from pathlib import Path


# The published SVG lives one directory below the documentation root.
DOCS = "../"
# The paper copy links to the published site; both copies use the
# "multilevel GLM" names.
PAPER_DOCS = "https://circularstats.org/"
LABELS = {
    "docs": {"models": "multilevel circular GLMs", "mixture": "multilevel mixture GLM",
             "model_card": "Multilevel GLM", "mixture_card": "Multilevel mixture GLM"},
    "paper": {"models": "multilevel GLMs", "mixture": "multilevel mixture GLM",
              "model_card": "Multilevel GLM", "mixture_card": "Multilevel mixture GLM"},
}
THEMES = {
    "light": dict(INK="#1f2827", MUTED="#455655", LINK="#13665e", RULE="#c6d3d0", RUST="#9e6646",
                  EDGE="#738782", MID="#638c85", BACKGROUND="white", CARD="white",
                  EMPHASIS=("#f3f9f6", "#83a5a0")),
    # Transparent background so the map sits on GitHub's and Material's dark pages.
    "dark": dict(INK="#e3ebe9", MUTED="#a9bab7", LINK="#5fcfbf", RULE="#3e504d", RUST="#d79b78",
                 EDGE="#7f9591", MID="#8fb8b1", BACKGROUND="none", CARD="#ffffff08",
                 EMPHASIS=("#40bcae1f", "#4f8f86")),
}
globals().update(THEMES["light"])
ASSETS = Path(__file__).resolve().parents[1] / "docs/assets"
OUTPUT = ASSETS / "unwrap-model-map.svg"
WIDTH, HEIGHT = 726, 409


def text(x, y, label, *, size=13, color=None, bold=False, anchor="start"):
    color = color or INK
    weight = ' font-weight="bold"' if bold else ""
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}"{weight}>'
            f'{escape(label)}</text>')


def link(key, x, y, label, path, *, size=12.5, anchor="start"):
    url = escape(DOCS + path, quote=True)
    return (f'<a id="{key}" href="{url}" xlink:href="{url}" target="_top">'
            f'{text(x, y, label, size=size, color=LINK, bold=True, anchor=anchor)}</a>')


def card(x, y, width, height, *, emphasis=False):
    """Draw a card with softly squared corners and a thin outline."""
    right, bottom = x + width, y + height
    radius = 10 if height >= 45 else 8
    fill, stroke = EMPHASIS if emphasis else (CARD, RULE)
    d = (
        f"M{x + radius} {y}H{right - radius}"
        f"Q{right} {y} {right} {y + radius}V{bottom - radius}"
        f"Q{right} {bottom} {right - radius} {bottom}H{x + radius}"
        f"Q{x} {bottom} {x} {bottom - radius}V{y + radius}"
        f"Q{x} {y} {x + radius} {y}Z"
    )
    return f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="1"/>'


def profile(components, offset, color, dash=""):
    points = []
    for index in range(121):
        angle = index * pi / 60
        radius = offset + sum(amplitude * exp(concentration * (cos(angle - radians(mean)) - 1))
                              for mean, concentration, amplitude in components)
        points.append(f"{radius * sin(angle):.2f},{-radius * cos(angle):.2f}")
    style = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<path d="M{" L".join(points)}Z" fill="none" stroke="{color}" '
            f'stroke-width="1.35" stroke-linejoin="round"{style}/>')


def polar(x, y, curves, scale):
    return (f'<g transform="translate({x} {y}) scale({scale})" aria-hidden="true">'
            f'<circle r="23" fill="none" stroke="{RULE}"/>'
            f'<path d="M0 -26v3m0 46v3m-26 -26h3m46 0h3" stroke="{RULE}" fill="none"/>'
            f'{"".join(curves)}</g>')


def schematic(x, y, model, scale):
    """Sketch conditional or mixture densities on a common circle."""
    profiles = {
        "glm": (
            profile([(-47, 4.5, 14)], 7, LINK),
            profile([(42, 3, 11)], 7, RUST, "2.4 1.5"),
        ),
        "mixture": (
            f'<circle r="7" fill="none" stroke="{RUST}" stroke-width="1.2" stroke-dasharray="2 1.5"/>',
            profile([(-11, 7, 12)], 9, LINK),
        ),
        "bimodal": (
            profile([(-64, 6, 14), (64, 5, 12)], 7, LINK),
        ),
    }
    return polar(x, y, profiles[model], scale)


def connector(path, *, arrow=True):
    marker = ' marker-end="url(#arrow)"' if arrow else ""
    return (f'<path d="{path}" stroke="{EDGE}" stroke-width="1" stroke-linecap="round" '
            f'stroke-linejoin="round" fill="none"{marker}/>')


def predictor_parameters(fraction):
    """Return the mean, concentration, and peak for an illustrative von Mises."""
    mean = 112 - 88 * fraction
    concentration = 6.3 - 4.4 * fraction
    # The power series for I0 converges at every concentration in this sketch.
    i0 = sum((concentration ** 2 / 4) ** n / factorial(n) ** 2 for n in range(18))
    return mean, concentration, exp(concentration) / (2 * pi * i0)


def density_schematic(x):
    """Pair density at 0° across the predictor with three polar densities."""
    left, right, bottom, top = x - 81, x + 10, 234, 195
    parameters = [predictor_parameters(t / 60) for t in range(61)]
    densities = [peak * exp(kappa * (cos(radians(mean)) - 1))
                 for mean, kappa, peak in parameters]
    scale = max(densities)
    points = [(left + 4 + (right - left - 8) * i / 60, 230 - 29 * density / scale)
              for i, density in enumerate(densities)]
    colors = (RUST, MID, LINK)
    samples = (0, 30, 60)
    curves = []
    dots = []
    for sample, color in zip(samples, colors, strict=True):
        mean, kappa, peak = parameters[sample]
        cx, cy = points[sample]
        curves.append(profile([(mean, kappa, 17 * peak)], 7, color))
        dots.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="2.3" fill="{color}"/>')
    line = " L".join(f"{a:.2f},{b:.2f}" for a, b in points)
    return [
        f'<path d="M{left} {top}V{bottom}H{right}" stroke="{RULE}" stroke-width="1.2" fill="none"/>',
        f'<path d="M{line}" stroke="{EDGE}" stroke-width="1.6" stroke-linecap="round" fill="none"/>',
        *dots,
        polar(x + 55, 215, curves, .84),
    ]


def notebook_links(x, y, notebook):
    return [
        link(f"{notebook}-python", x, y, "Python", f"notebooks/{notebook}/", size=11.8),
        text(x + 43, y, "·", size=11.8, color=MUTED),
        link(f"{notebook}-r", x + 52, y, "R", f"notebooks_r/{notebook}/", size=11.8),
    ]


def render(paper=False, theme="light"):
    globals().update(THEMES[theme])
    labels = LABELS["paper" if paper else "docs"]
    topics = (
        (130, "glm", "Treatment groups",
         ("Does direction or consistency", "differ between conditions?"),
         ()),
        (363, "continuous", "Continuous predictors",
         ("How does direction or consistency", "change along a gradient?"),
         ()),
        (596, "mixture", "Mixtures",
         ("Directed and undirected travel,", "or two preferred directions?"),
         (("Bat homing", "goldshtein_bats"), ("Locust decision-making", "locust_direction_mixture_model"))),
    )
    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="178mm" height="{178 * HEIGHT / WIDTH:.2f}mm" viewBox="0 0 {WIDTH} {HEIGHT}" '
        # A matching color-scheme keeps browsers from painting an opaque white
        # backdrop behind the transparent dark map when it is embedded with <object>.
        f'style="color-scheme: {theme}" aria-labelledby="figure-title figure-desc">',
        '<title id="figure-title">Getting started with unwrap</title>',
        '<desc id="figure-desc">The package guide branches to foundations, setup instructions, '
        'and a coding-agent prompt. Treatment groups and continuous predictors lead to '
        f'{labels["models"]}. '
        'An illustrative continuous predictor rotates the von Mises mean toward 0° while reducing '
        'concentration. Three marked points on the line for density at 0° match the three polar curves. Mixtures lead to the '
        f'{labels["mixture"]}. The bottom row links to worked examples: beetles for treatment groups, '
        'zebras for treatment groups combined with a continuous predictor, locusts for a '
        'continuous predictor, and bats and locusts for mixtures.</desc>',
        '<defs><marker id="arrow" viewBox="0 0 7 7" refX="6.5" refY="3.5" markerWidth="6" '
        'markerHeight="6" orient="auto" markerUnits="userSpaceOnUse">'
        f'<path d="M1 1 6.5 3.5 1 6" stroke="{EDGE}" stroke-width="1" fill="none"/>'
        '</marker></defs>',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{BACKGROUND}"/>',
        '<g font-family="Arial">',
        connector("M363 34V41M130 41H596", arrow=False),
        connector("M130 41V48"),
        connector("M363 41V48"),
        connector("M596 41V48"),
        connector("M130 104V115H596V104M363 104V115", arrow=False),
        connector("M363 115V126"),
        connector("M363 150V157M130 157H596", arrow=False),
        connector("M130 157V166"),
        connector("M363 157V166"),
        connector("M596 157V166"),
        card(267, 9, 192, 25, emphasis=True),
        link("docs", 363, 26, "Start with the package guide", "", size=13.2, anchor="middle"),
        card(22, 49, 216, 55),
        card(255, 49, 216, 55),
        card(488, 49, 216, 55),
        text(130, 65, "Learn the foundations", size=12.5, bold=True, anchor="middle"),
        link("entry-biology", 130, 81, "Biological questions", "#start-with-a-biological-question", size=11.65, anchor="middle"),
        link("entry-angles", 41, 96, "Angles", "angle-basics/", size=11.65),
        text(85, 96, "·", size=11.65, color=MUTED),
        link("entry-glms", 95, 96, "GLMs", "regression-basics/", size=11.65),
        text(131, 96, "·", size=11.65, color=MUTED),
        link("entry-bayes", 141, 96, "Bayesian basics", "bayes-basics/", size=11.65),
        text(363, 65, "Set up to run a notebook", size=12.5, bold=True, anchor="middle"),
        link("setup-python", 303, 81, "Python setup", "getting-started/", size=11.65),
        text(380, 81, "·", size=11.65, color=MUTED),
        link("setup-r", 390, 81, "R setup", "getting-started-r/", size=11.65),
        link("intro-tutorial", 363, 96, "Try a simulated regression", "examples/#the-tutorial", size=11.65, anchor="middle"),
        text(596, 65, "Use a coding agent", size=12.5, bold=True, anchor="middle"),
        link("entry-skill", 541, 81, "Agent Skill", "coding-agents/#install-the-skill", size=11.65),
        text(606, 81, "·", size=11.65, color=MUTED),
        link("entry-agent", 616, 81, "Prompt", "coding-agents/#copyable-prompt", size=11.65),
        text(596, 96, "Bring your question and data", size=11.65, color=MUTED, anchor="middle"),
        card(248, 127, 230, 23, emphasis=True),
        text(363, 143, "Match your data and question", size=12.8, bold=True, anchor="middle"),
        connector("M130 268V281H363V268", arrow=False),
        connector("M246.5 281V295"),
        connector("M596 268V295"),
        connector("M93.5 331H399.5", arrow=False),
        connector("M246.5 322V331"),
        connector("M93.5 331V340"),
        connector("M246.5 331V340"),
        connector("M399.5 331V340"),
        connector("M596 322V340"),
    ]
    for x, family, data, question, examples in topics:
        parts.append(card(x - 108, 167, 216, 101))
        if family == "mixture":
            parts.extend([schematic(x - 31, 215, family, .79), schematic(x + 31, 215, "bimodal", .79)])
        elif family == "continuous":
            parts.extend(density_schematic(x))
        else:
            parts.append(schematic(x, 215, family, .84))
        parts.extend([
            text(x, 185, data, size=13.2, bold=True, anchor="middle"),
            text(x, 246, question[0], size=11.8, color=MUTED, anchor="middle"),
            text(x, 261, question[1], size=11.8, color=MUTED, anchor="middle"),
        ])
        if examples:
            parts.append(card(x - 108, 341, 216, 58))
            for line, (title, notebook) in enumerate(examples):
                y = 365 + line * 18
                parts.append(text(x - 98, y, title, size=11.65, bold=True))
                parts.extend(notebook_links(x + 42, y, notebook))
    glm_examples = (
        (93.5, "Beetle light pollution", "Treatment groups", "beetles"),
        (246.5, "Zebra escape", "Treatment + continuous", "zebra_escape"),
        (399.5, "Locust alignment", "Continuous predictors", "locust_density_order"),
    )
    for x, title, design, notebook in glm_examples:
        parts.extend([
            card(x - 71.5, 341, 143, 58),
            text(x, 357, title, size=11.65, bold=True, anchor="middle"),
            text(x, 371, design, size=10.6, color=MUTED, anchor="middle"),
            *notebook_links(x - 30, 388, notebook),
        ])
    parts.extend([
        card(155.5, 296, 182, 26, emphasis=True),
        link("model-glmm", 246.5, 314, labels["model_card"], "math/glmms/", size=13.5, anchor="middle"),
        card(488, 296, 216, 26, emphasis=True),
        link("model-mixture", 596, 314, labels["mixture_card"], "math/mixtures/#add-animal-differences-to-a-mixture", size=13.5, anchor="middle"),
        '</g>',
        '</svg>',
    ])
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, metavar="SVG",
                        help="write the manuscript copy (absolute links, multilevel GLM labels) here "
                             "instead of the docs asset")
    args = parser.parse_args()
    if args.paper:
        DOCS = PAPER_DOCS
        args.paper.write_text(render(paper=True), encoding="utf-8")
    else:
        OUTPUT.write_text(render(), encoding="utf-8")
        (ASSETS / "unwrap-model-map-dark.svg").write_text(render(theme="dark"), encoding="utf-8")
