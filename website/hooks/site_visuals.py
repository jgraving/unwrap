"""HTML visuals for the overview, the model chooser, the examples page, the
section overview pages and the MCMC explorer.

- The getting-started map on the overview and on "Choose a circular model"
  is embedded as an SVG drawn by ``website/diagrams/draw_starting_model_map.py`` (the
  same drawing as the README and the paper). The site replaces that embed
  with an HTML version of the same content and links.
- The examples page gets a grid of cards, one per example, above its text.
  A study's card shows its main finding and a picture of it (findings.yml);
  the other cards show a figure from the Python notebook's saved outputs.
- The section overview pages (docs/sections/) get a tile per page.
- The MCMC explorer page (an iframe) gets the site's stylesheet.
- Links to the site's own stylesheets and scripts carry a content hash, and
  the tab title puts the site name first.
- The first paint already has the site's font and, on a first visit, the
  system's light or dark scheme, so the stock theme never shows first.

Icons are the Material Design icons shipped with the theme. The small
drawings are generated here and take their colors from the page, so they
follow the light and dark schemes.
"""

from __future__ import annotations

import base64
import hashlib
import json
import logging
import math
import re
from html import escape
from pathlib import Path

import material
import yaml
from mkdocs.utils import get_relative_url

log = logging.getLogger("mkdocs.hooks.site_visuals")

ICON_DIR = Path(material.__file__).parent / "templates" / ".icons" / "material"

MAP_EMBED = re.compile(
    r"<style>\.unwrap-map-dark.*?</style>\s*(?:<object class=\"unwrap-model-map[^>]*></object>\s*){2}"
    r"(?:<p><a href=\"[^\"]*unwrap-model-map\.svg\">[^<]*</a></p>)?",
    re.S,
)

# href or src of a file under stylesheets/ or javascripts/, relative to the page.
MOTION_HEAD = (
    "<script>try{var m=localStorage.getItem('uw-motion');"
    "if(m?m==='reduce':matchMedia('(prefers-reduced-motion: reduce)').matches)"
    "document.documentElement.setAttribute('data-uw-motion','reduce')}catch(e){}</script>"
    "<noscript><style>@media (prefers-reduced-motion: reduce){*,*::before,*::after"
    "{animation:none!important;transition:none!important}}</style></noscript>"
)

# Header mark and name before the first paint (see headerBrand in circle-lab.js):
# away on the overview, where the hero carries the logo, and held back on a page
# reached from the overview while they were away, until the header intro plays.
BRAND_HEAD_HOME = (
    "<script>document.documentElement.setAttribute('data-uw-brand','away');"
    "try{sessionStorage.setItem('uw-brand','away')}catch(e){}</script>"
)
BRAND_HEAD_PAGE = (
    "<script>try{if(sessionStorage.getItem('uw-brand')==='away')"
    "document.documentElement.setAttribute('data-uw-brand','intro')}catch(e){}</script>"
)

# Google Sans Flex starts downloading with the page instead of after the
# stylesheet is parsed, so the first paint already uses it.
FONT = "assets/fonts/google-sans-flex-v5-web.woff2"

# The first visit (nothing stored yet) under a dark system setting: Material
# paints its light scheme until its bundle loads at the end of the page.
# Pick the scheme from the system setting before the first paint; a stored
# choice is left to Material's own script, which runs just after this one.
SCHEME_BODY = (
    "<script>try{if(!__md_get(\"__palette\")&&"
    "matchMedia(\"(prefers-color-scheme: dark)\").matches)"
    "document.body.setAttribute(\"data-md-color-scheme\",\"slate\")}catch(e){}</script>"
)
BODY_OPEN = re.compile(r"<body[^>]*>")

STAMPED = re.compile(r'((?:href|src)="(?:\.\./)*)((?:stylesheets|javascripts)/[^"?#]+\.(?:css|js))(")')


def icon(name: str) -> str:
    svg = (ICON_DIR / f"{name}.svg").read_text(encoding="utf-8")
    # The size attributes hold if the stylesheet is missing or out of date.
    return svg.replace("<svg ", '<svg class="uw-icon" aria-hidden="true" width="18" height="18" ', 1)


# ---- small drawings -------------------------------------------------------

R0 = 15.0  # ring radius in a 64 by 64 drawing


def _density(theta, parts, uniform):
    """Mixture of von Mises shapes (peak height 1 each) plus a uniform floor."""
    total = uniform
    for weight, mu, kappa in parts:
        total += weight * math.exp(kappa * (math.cos(theta - math.radians(mu)) - 1.0))
    return total


def _curve(parts, uniform=0.0, height=13.0, cls="a") -> str:
    points = []
    for i in range(72):
        theta = 2 * math.pi * i / 72
        r = R0 + height * _density(theta, parts, uniform)
        # Zero at the top, clockwise.
        points.append(f"{32 + r * math.sin(theta):.1f},{32 - r * math.cos(theta):.1f}")
    return f'<polygon class="uw-art__line uw-art__line--{cls}" points="{" ".join(points)}"/>'


def _dot(x, y, cls="obs", r=1.6) -> str:
    return f'<circle class="uw-art__dot uw-art__dot--{cls}" cx="{x:.1f}" cy="{y:.1f}" r="{r}"/>'


def _line(points, cls="a") -> str:
    path = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    return f'<polyline class="uw-art__line uw-art__line--{cls}" points="{path}"/>'


def _art(*parts: str, ring: bool = True) -> str:
    ring_svg = f'<circle class="uw-art__ring" cx="32" cy="32" r="{R0}"/>' if ring else ""
    return f'<svg class="uw-art" viewBox="0 0 64 64" width="96" height="96" aria-hidden="true">{ring_svg}{"".join(parts)}</svg>'


def _arrow(x, y, deg, length=11.0, cls="obs") -> str:
    a = math.radians(deg)
    dx, dy = math.sin(a), -math.cos(a)
    x2, y2 = x + length * dx, y + length * dy
    left = (x2 - 3.2 * dx + 2.2 * dy, y2 - 3.2 * dy - 2.2 * dx)
    right = (x2 - 3.2 * dx - 2.2 * dy, y2 - 3.2 * dy + 2.2 * dx)
    return _line([(x, y), (x2, y2)], cls) + _line([left, (x2, y2), right], cls)


def _art_tutorial() -> str:
    # A direction that turns with a predictor and crosses the seam.
    dots = []
    for i in range(9):
        x = 9 + i * 5.75
        y = (44 - i * 7.5 + (3 if i % 2 else -3)) % 48 + 8
        dots.append(_dot(x, y))
    upper = [(9 + t * 46 / 20, 44 - t * 60 / 20 + 8) for t in range(0, 13)]
    lower = [(9 + t * 46 / 20, 44 - t * 60 / 20 + 56) for t in range(12, 21)]
    axes = _line([(6, 6), (6, 58), (60, 58)], "axis")
    return _art(axes, _line(upper), _line(lower), *dots, ring=False)


def _art_zebra() -> str:
    group = [(14, 44, 38), (27, 50, 52), (22, 30, 30), (40, 40, 44), (36, 24, 58), (50, 52, 36)]
    return _art(*[_arrow(x, y, d, cls="ref") for x, y, d in group], _arrow(30, 40, 47, 13, "b"), ring=False)


def _art_walk() -> str:
    # Steps whose directions depend on the step before.
    x, y, heading, pts = 8.0, 52.0, 60.0, []
    turns = [0, -12, -16, -10, 6, 18, 22, 14, -4, -18, -20, -8]
    for turn in turns:
        pts.append((x, y))
        heading += turn
        x += 5.2 * math.sin(math.radians(heading))
        y -= 5.2 * math.cos(math.radians(heading))
    pts.append((x, y))
    return _art(_line(pts), *[_dot(px, py, r=1.4) for px, py in pts], ring=False)


def _art_periodic() -> str:
    mid = [(6 + i * 2.6, 34 - 13 * math.sin(2 * math.pi * i / 20 - 1.2)) for i in range(21)]
    hi = [(x, y - 4 - 3 * math.cos(2 * math.pi * i / 20)) for i, (x, y) in enumerate(mid)]
    lo = [(x, y + 4 + 3 * math.cos(2 * math.pi * i / 20)) for i, (x, y) in enumerate(mid)]
    band = " ".join(f"{x:.1f},{y:.1f}" for x, y in hi + lo[::-1])
    return _art(
        _line([(6, 8), (6, 56), (60, 56)], "axis"),
        f'<polygon class="uw-art__band" points="{band}"/>',
        _line(mid),
        ring=False,
    )


def _art_policy() -> str:
    paths = []
    for k, spread in enumerate([-34, -16, 0, 14, 30]):
        pts = [(10, 52)]
        for t in range(1, 9):
            f = t / 8
            bend = spread * math.sin(math.pi * f) * 0.28
            pts.append((10 + 42 * f + bend * 0.5, 52 - 38 * f + bend))
        paths.append(_line(pts, "a" if k == 2 else "a2"))
    return _art(*paths, _dot(10, 52, "obs", 2.2), _dot(52, 14, "b", 3), ring=False)


ART = {
    "treatment": _art(_curve([(1, -35, 3.0)], cls="ref"), _curve([(1, 40, 6.0)], cls="b")),
    "continuous": _art(
        _curve([(1, -60, 2.0)], height=9, cls="a1"),
        _curve([(1, 0, 3.5)], height=11, cls="a2"),
        _curve([(1, 60, 6.0)], cls="a"),
    ),
    "uniform": _art(_curve([(0.75, 20, 5.0)], uniform=0.25, cls="a")),
    "two": _art(_curve([(1, -55, 6.0), (1, 55, 6.0)], cls="a")),
    "sharper": _art(
        _curve([(1, 10, 0.8)], height=7, cls="a1"),
        _curve([(1, 10, 2.5)], height=10, cls="a2"),
        _curve([(1, 10, 8.0)], cls="a"),
    ),
    "tutorial": _art_tutorial(),
    "zebra": _art_zebra(),
    "walk": _art_walk(),
    "periodic": _art_periodic(),
    "policy": _art_policy(),
}


# ---- getting-started map --------------------------------------------------


def _buttons(base: str, *items: tuple[str, str, str]) -> str:
    out = "".join(f'<a class="uw-btn" href="{base}{href}">{icon(ic)}<span>{text}</span></a>' for text, href, ic in items)
    return f'<span class="uw-btn-row">{out}</span>'


def _lang(base: str, stem: str, r: bool = True) -> str:
    items = [("Python", f"notebooks/{stem}/", "language-python")]
    if r:
        items.append(("R", f"notebooks_r/{stem}/", "language-r"))
    return _buttons(base, *items)


def _step(ic: str, title: str, buttons: str) -> str:
    return f'<div class="uw-map__card"><p class="uw-map__title">{icon(ic)}{title}</p>{buttons}</div>'


def _question(key: str, title: str, text: str, art: str) -> str:
    return (
        f'<div class="uw-map__card uw-map__question" data-q="{key}">'
        f'<p class="uw-map__title">{title}</p><div class="uw-map__arts">{art}</div>'
        f'<p class="uw-map__text">{text}</p></div>'
    )


def _example(base: str, keys: str, name: str, kind: str, stem: str) -> str:
    finding = _findings().get(stem)
    thumb = result = ""
    if finding:
        thumb = f'<span class="uw-map__thumb">{finding_picture(base, stem)}</span>'
        result = f'<span class="uw-map__finding">{escape(finding["short"].strip())}</span>'
    return (
        f'<li class="uw-map__example" data-q="{keys}">{thumb}<span class="uw-map__about"><strong>{name}</strong>'
        f'<span class="uw-map__kind">{kind}</span>{result}</span>{_lang(base, stem)}</li>'
    )


def finding_picture(base: str, stem: str, alt: str = "") -> str:
    """A study's picture for the light and the dark scheme (``crop_findings.py``
    writes both). The other one is not displayed, so it is not read out either."""
    return "".join(
        f'<img class="uw-only-{scheme}" src="{base}assets/findings/{stem}{suffix}.png" alt="{alt}" loading="lazy">'
        for scheme, suffix in (("light", ""), ("dark", "-dark"))
    )


def _findings() -> dict:
    """Each study's finding and its picture (``findings.yml``)."""
    return yaml.safe_load(Path(__file__).with_name("findings.yml").read_text(encoding="utf-8"))


def model_map(base: str) -> str:
    b = base
    return f"""
<div class="uw-map" role="group" aria-label="Getting started map">
  <p class="uw-map__stage">{icon("compass-outline")}Start with the package guide</p>
  <div class="uw-map__row uw-map__row--3">
    {_step("school-outline", "Learn the foundations", _buttons(b, ("Biological questions", "choose-a-model/#start-from-your-data-and-question", "paw"), ("Angles", "angle-basics/", "angle-acute"), ("GLMs", "regression-basics/", "chart-line"), ("Bayesian basics", "bayes-basics/", "chart-bell-curve")))}
    {_step("laptop", "Set up to run a notebook", _buttons(b, ("Python setup", "getting-started/", "language-python"), ("R setup", "getting-started-r/", "language-r"), ("Try a simulated regression", "examples/#the-tutorial", "play-circle-outline")))}
    {_step("robot-outline", "Use an agent", _buttons(b, ("Copy the prompt", "coding-agents/#copyable-prompt", "message-text-outline")))}
  </div>
  <p class="uw-map__stage">{icon("help-circle-outline")}Match your data and question</p>
  <div class="uw-map__lanes">
    <div class="uw-map__lane uw-map__lane--wide" data-lane="glm">
      <div class="uw-map__row uw-map__row--2">
        {_question("treatment", "Treatment groups", "Does direction or consistency differ between conditions?", ART["treatment"])}
        {_question("continuous", "Continuous predictors", "How does direction or consistency change along a gradient?", ART["continuous"])}
      </div>
      <a class="uw-map__model" href="{b}math/glmms/">{icon("function-variant")}Multilevel GLM</a>
      <ul class="uw-map__examples">
        {_example(b, "treatment", "Beetle light pollution", "Treatment groups", "beetle_light_pollution")}
        {_example(b, "continuous", "Locust marching", "Continuous predictors", "locust_marching")}
        {_example(b, "treatment continuous", "Zebra group escape", "Treatment and continuous", "zebra_group_escape")}
      </ul>
    </div>
    <div class="uw-map__lane" data-lane="mixture">
      {_question("mixture", "Mixtures", "Directed and undirected travel, or two preferred directions?", ART["uniform"] + ART["two"])}
      <a class="uw-map__model" href="{b}math/mixtures/#add-animal-differences-to-a-mixture">{icon("function-variant")}Multilevel mixture GLM</a>
      <ul class="uw-map__examples">
        {_example(b, "mixture treatment", "Bat homing", "Treatment groups, directed and uniform", "bat_homing")}
        {_example(b, "mixture", "Locust decision-making", "Two preferred directions", "locust_decision")}
      </ul>
    </div>
    <div class="uw-map__lane" data-lane="periodic">
      {_question("periodic", "Periodic predictors", "Does the outcome rise and fall over the day or the year?", ART["periodic"])}
      <a class="uw-map__model" href="{b}choose-a-model/#periodic-predictors">{icon("sine-wave")}Sine and cosine terms</a>
      <ul class="uw-map__examples">
        {_example(b, "periodic", "Black bear activity", "Detections over 24 hours", "periodic_not_circular")}
      </ul>
    </div>
  </div>
</div>
"""


# ---- example cards --------------------------------------------------------

# (drawing, title, question, model, model icon, notebook stem, anchor, has R,
#  figure). The figure is (cell index, counting markdown cells, image index
# within that cell) in the Python notebook's saved outputs, with a description
# for alt text. If the notebook no longer has an image there, the card falls
# back to the drawing and the docs build warns. The studies in findings.yml
# have no figure here: their card shows the picture and the finding from there.
EXAMPLES = [
    ("tutorial", "Regression tutorial", "Recover a direction and a concentration that both change with a cue.", "Von Mises GLM", "chart-line", "circular_regression", "the-tutorial", True,
     (17, 0, "Fitted mean direction and concentration against cue strength, with the generating curves.")),
    ("treatment", "Beetle light pollution", "Does a floodlight pull night-active dung beetles off course?", "Multilevel GLM", "function-variant", "beetle_light_pollution", "artificial-light-reorients-nocturnal-dung-beetles", True, None),
    ("sharper", "Locust marching", "Does a marching locust follow how coherently its virtual neighbors move, or how many there are?", "Multilevel GLM", "function-variant", "locust_marching", "how-density-and-order-drive-locust-marching", True, None),
    ("zebra", "Zebra group escape", "Do zebras move the way their group faces, and does an approaching person change that?", "Multilevel GLM", "function-variant", "zebra_group_escape", "grevys-zebra-moving-with-the-group-during-an-escape-response", True, None),
    ("uniform", "Bat homing", "Do blocked or disrupted senses change how directly bats head for home?", "Von Mises and uniform mixture", "call-split", "bat_homing", "decomposing-homing-in-sensory-deprived-bats", True, None),
    ("two", "Locust decision-making", "Does a marching locust keep going with the optic flow or turn to join one of two swarms?", "Two-direction mixture", "call-split", "locust_decision", "testing-mechanistic-hypotheses-for-locust-marching", True, None),
    ("walk", "Correlated steps", "How much does each step's direction depend on the step before?", "Autocorrelated headings", "chart-timeline-variant", "correlated_steps", "", True,
     (21, 0, "Autocorrelation of headings and of model residuals against separation, for five datasets.")),
    ("periodic", "Periodic predictors", "Daily rhythms in black bear detections, where time repeats but the outcome is not an angle.", "Binomial GLMM", "sine-wave", "periodic_not_circular", "periodic-predictors-activity-rhythms", True, None),
    ("policy", "Normative and mechanistic interpretations", "Why headings follow a von Mises distribution, and which circuits could produce one.", "Policy and circuit simulations", "target", "normative_mechanistic", "normative-and-mechanistic-interpretations", True,
     (10, 0, "Policy densities and sampled trajectories toward a target at four concentrations.")),
]

# What each example's model contains, shown as tags on its card and used by
# the filter above the cards. Keep these in step with the notebooks.
TAG_NAMES = {
    "groups": "Treatment groups",
    "continuous": "Continuous predictors",
    "random": "Random effects",
    "mixture": "Mixture",
}
TAGS = {
    "circular_regression": "continuous",
    "beetle_light_pollution": "groups random",
    "locust_marching": "continuous random",
    "zebra_group_escape": "groups continuous random",
    "bat_homing": "groups random mixture",
    "locust_decision": "random mixture",
    "correlated_steps": "",
    "periodic_not_circular": "continuous",
    "normative_mechanistic": "",
}

_FIGURES: dict[str, tuple[str, bytes]] = {}

# Inline figure types in the notebooks' outputs and their file extensions:
# SVG for most figures, PNG or JPEG for those too dense for vectors.
_FIGURE_TYPES = {"image/svg+xml": "svg", "image/png": "png", "image/jpeg": "jpg"}


def _output_figure(output):
    """``(extension, bytes)`` of an output's figure, or ``None``."""
    for mime, ext in _FIGURE_TYPES.items():
        if mime in output.get("data", {}):
            data = output["data"][mime]
            data = "".join(data) if isinstance(data, list) else data
            return ext, data.encode("utf-8") if ext == "svg" else base64.b64decode(data)
    return None


def _notebook_figures(config) -> dict[str, tuple[str, bytes]]:
    """The chosen output figure of each example's Python notebook, as
    ``(extension, bytes)``."""
    if _FIGURES:
        return _FIGURES
    root = Path(config["docs_dir"]).parent / "notebooks"
    for *_, stem, _anchor, _has_r, figure in EXAMPLES:
        if figure is None:
            continue
        cell, index, _alt = figure
        paths = [root / f"{stem}.ipynb", root / stem / f"{stem}.ipynb"]
        path = next((p for p in paths if p.is_file()), None)
        if path is None:
            continue
        try:
            cells = json.loads(path.read_text(encoding="utf-8"))["cells"]
            images = [f for f in map(_output_figure, cells[cell].get("outputs", [])) if f]
            _FIGURES[stem] = images[index]
        except (IndexError, KeyError, ValueError):
            # A warning, so the strict docs build fails when a notebook rerun moves
            # the figure and the card would silently fall back to the drawing.
            log.warning("site_visuals: no saved figure at cell %s of %s; using the drawing.", cell, path.name)
    return _FIGURES


def example_cards(config) -> str:
    figures = _notebook_figures(config)
    findings = _findings()
    cards = []
    for art, title, question, model, model_icon, stem, anchor, has_r, figure in EXAMPLES:
        more = f'<a class="uw-card__more" href="#{anchor}">About this example</a>' if anchor else ""
        picture, result = "", ""
        if stem in findings:
            picture = finding_picture("../", stem, escape(findings[stem]["alt"].strip()))
            result = f'<p class="uw-card__finding">{escape(findings[stem]["short"].strip())}</p>'
        elif stem in figures:
            picture = f'<img class="uw-invert" src="../assets/example-cards/{stem}.{figures[stem][0]}" alt="{figure[2]}" loading="lazy">'
        if picture:
            visual = (
                f'<a class="uw-card__art uw-card__art--figure" href="../notebooks/{stem}/" tabindex="-1">'
                f"{picture}</a>"
            )
        else:
            visual = f'<a class="uw-card__art" href="../notebooks/{stem}/" tabindex="-1" aria-hidden="true">{ART[art]}</a>'
        cards.append(
            f'<article class="uw-card" data-tags="{TAGS[stem]}">{visual}'
            f'<div class="uw-card__body"><h3 class="uw-card__title">{title}</h3>'
            f'<p class="uw-card__text">{question}</p>{result}'
            f'<p class="uw-card__tag">{icon(model_icon)}{model}</p>'
            f'<ul class="uw-card__tags">{"".join(f"<li>{TAG_NAMES[t]}</li>" for t in TAGS[stem].split())}</ul>'
            f'<div class="uw-card__foot">{_lang("../", stem, has_r)}{more}</div></div></article>'
        )
    buttons = "".join(
        f'<button type="button" class="uw-filter__tag" data-tag="{key}" aria-pressed="false">{name}</button>'
        for key, name in TAG_NAMES.items()
    )
    filters = f'<div class="uw-filter" role="group" aria-label="Show examples with"><span class="uw-filter__label">Show examples with</span>{buttons}</div>'
    return f'{filters}<div class="uw-cards" role="group" aria-label="Examples">{"".join(cards)}</div>'


# ---- section overview pages -----------------------------------------------

# Per section: (title, link from the site root, description, visual). The
# visual is an icon name, or "fig:<name>" for docs/assets/<name>.svg with its
# -dark twin, "pair:<name>" for docs/assets/<name>.png with its -dark twin,
# or "png:<path>" for a figure drawn on white.
SECTIONS = {
    "get-started": [
        ("Analysis workflow", "workflow/", "The four stages of an analysis, from the experiment to the conclusions.", "sitemap-outline"),
        ("Choose a circular model", "choose-a-model/", "Match your data and question to a model and a worked example.", "compass-outline"),
        ("Python setup", "getting-started/", "Install the package and fit a first model with PyMC or Bambi.", "language-python"),
        ("R setup", "getting-started-r/", "Install the R package and fit a first model with brms.", "language-r"),
        ("Coming from classical tests", "classical-tests/", "Find the model term that replaces each classical circular test.", "swap-horizontal"),
        ("Report your analysis", "reporting/", "What to state about the model, the fit and the results.", "text-box-outline"),
        ("Use an agent", "coding-agents/", "One prompt that sets up an agent to analyse your own data.", "robot-outline"),
    ],
    "foundations": [
        ("Circular data basics", "angle-basics/", "Why angles need their own mean and their own measure of spread.", "fig:angle-basics"),
        ("Rediscretizing trajectories", "rediscretization/", "Turn a tracked path into steps of equal length before modeling headings.", "fig:rediscretization-why"),
        ("Bayesian basics", "bayes-basics/", "How a prior and the observed headings combine into a posterior.", "fig:bayes-update"),
        ("Visual guide to circular regression", "regression-basics/", "Separate effects on mean direction and on concentration.", "fig:regression-cue-effects"),
        ("Probability of heading toward a goal", "heading-windows/", "Combine mean direction and concentration into the chance of heading toward a goal.", "fig:goal-aim-scatter"),
        ("Choosing priors", "priors/", "Priors for directions, concentrations and mixture weights.", "fig:prior-angles"),
        ("MCMC explorer", "mcmc/", "Watch MCMC chains sample the posterior of circular models.", "pair:mcmc/card"),
        ("Visual glossary", "glossary/", "Every term used in the docs and the paper, each with a picture and a link.", "fig:glossary/mean-resultant-length"),
    ],
    "math": [
        ("Von Mises distribution", "math/von-mises/", "The density, its mean direction and its concentration.", "fig:von-mises-density"),
        ("Circular GLMs", "math/glms/", "Linear predictors for mean direction and for concentration.", "fig:glm-linear-predictors"),
        ("Multilevel circular GLMs", "math/glmms/", "Individual differences in direction and concentration.", "fig:glmm-alignment"),
        ("Marginal von Mises models", "math/integrated-directions/", "Effects on the agreement between animals, with their mean directions integrated out.", "fig:glmm-prediction-levels"),
        ("Mixture extensions", "math/mixtures/", "Directed and undirected headings, or two preferred directions.", "fig:mixture-vmu"),
        ("Circular diagnostics", "math/diagnostics/", "R-hat and effective sample size for angular parameters.", "fig:diagnostics-rhat"),
        ("Links and wrapping", "links/", "Link functions for the two parameters, and wrapping for reports.", "fig:link-circular"),
    ],
    "reference": [
        ("Python API", "api/", "Functions in the Python package.", "language-python"),
        ("R API", "api-r/", "Functions in the R package.", "language-r"),
        ("MATLAB", "api-matlab/", "The MATLAB examples.", "code-braces"),
        ("Renamed functions", "renamed/", "The new names of functions that moved or were renamed.", "rename-outline"),
        ("Development", "development/", "Set up the repository, run the tests and build the docs.", "wrench-outline"),
    ],
}


def section_index(key: str, base: str) -> str:
    tiles = []
    for title, href, text, visual in SECTIONS[key]:
        kind, _, name = visual.partition(":")
        if kind in ("fig", "pair"):
            ext = "svg" if kind == "fig" else "png"
            art = (
                f'<span class="uw-tile__art"><img class="uw-only-light" src="{base}assets/{name}.{ext}" alt="" loading="lazy">'
                f'<img class="uw-only-dark" src="{base}assets/{name}-dark.{ext}" alt="" loading="lazy"></span>'
            )
        elif kind == "png":
            art = f'<span class="uw-tile__art uw-tile__art--white"><img src="{base}assets/{name}" alt="" loading="lazy"></span>'
        else:
            art = f'<span class="uw-tile__art uw-tile__art--icon">{icon(visual)}</span>'
        tiles.append(
            f'<a class="uw-tile" href="{base}{href}">{art}'
            f'<span class="uw-tile__body"><span class="uw-tile__title">{title}</span>'
            f'<span class="uw-tile__text">{text}</span></span></a>'
        )
    return f'<div class="uw-tiles">{"".join(tiles)}</div>'


SECTION_MOUNT = re.compile(r'<div class="uw-section-index" data-section="([a-z-]+)"></div>')


# ---- hooks ----------------------------------------------------------------


def on_page_content(html, page, config, files):
    src = page.file.src_uri
    if src in ("index.md", "choose-a-model.md"):
        base = "" if src == "index.md" else "../"
        html, count = MAP_EMBED.subn(lambda _: model_map(base), html)
        if count != 1:
            log.warning("site_visuals: the map embed was not found in %s.", src)
    elif src.startswith("sections/"):
        html, count = SECTION_MOUNT.subn(lambda m: section_index(m.group(1), "../../"), html)
        if count != 1:
            log.warning("site_visuals: no section index mount in %s.", src)
    elif src == "examples.md":
        html, count = re.subn(r'(?=<h2 id="the-tutorial")', lambda _: example_cards(config), html, count=1)
        if count != 1:
            log.warning("site_visuals: the tutorial heading was not found in examples.md.")
        for *_, anchor, _has_r, _figure in EXAMPLES:
            if anchor and f'id="{anchor}"' not in html:
                log.warning("site_visuals: examples.md has no heading #%s.", anchor)
    return html


def on_post_page(output, page, config):
    """Put the site name first in the tab title, and stamp the site's own
    stylesheets and scripts with a hash of their contents, so a browser never
    pairs a new page with a cached old file."""
    docs = Path(config["docs_dir"])

    def stamp(match):
        path = docs / match.group(2)
        if not path.is_file():
            return match.group(0)
        digest = hashlib.sha1(path.read_bytes()).hexdigest()[:8]
        return f"{match.group(1)}{match.group(2)}?v={digest}{match.group(3)}"

    # Browser tab title: the site name first, then the page.
    name = config["site_name"]
    output = re.sub(
        rf"<title>(.*?) - {re.escape(name)}</title>",
        lambda m: f"<title>{name} · {m.group(1)}</title>",
        output,
        count=1,
        flags=re.S,
    )
    # Set reduced motion before the first paint: the header button's stored
    # choice, or the system setting when there is none (see motion.js).
    brand = BRAND_HEAD_HOME if page.file.src_uri == "index.md" else BRAND_HEAD_PAGE
    font = get_relative_url(FONT, page.url)
    preload = f'<link rel="preload" href="{font}" as="font" type="font/woff2" crossorigin>'
    output = output.replace("<head>", "<head>" + MOTION_HEAD + brand + preload, 1)
    output = BODY_OPEN.sub(lambda m: m.group(0) + SCHEME_BODY, output, count=1)
    return STAMPED.sub(stamp, output)


def on_post_build(config, **kwargs):
    """Write the example-card figures, and give the MCMC explorer (a page of
    its own, shown in an iframe) the site's style."""
    cards = Path(config["site_dir"]) / "assets" / "example-cards"
    cards.mkdir(parents=True, exist_ok=True)
    for stem, (ext, data) in _notebook_figures(config).items():
        (cards / f"{stem}.{ext}").write_bytes(data)
    page = Path(config["site_dir"]) / "assets" / "mcmc" / "explorer.html"
    text = page.read_text(encoding="utf-8")
    link = '<link rel="stylesheet" href="explorer.css">'
    if link not in text:
        log.warning("site_visuals: explorer.html no longer links explorer.css.")
        return
    page.write_text(
        text.replace(link, link + '\n  <link rel="stylesheet" href="../../stylesheets/mcmc-explorer.css">', 1),
        encoding="utf-8",
    )
