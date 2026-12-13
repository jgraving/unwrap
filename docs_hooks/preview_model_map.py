"""Preview build only: draw the getting-started map as HTML.

The overview embeds the map as an SVG drawn by
``tools/draw_starting_model_map.py`` (the same drawing as the README and the
paper). The preview site replaces that embed with an HTML version of the same
content and links, which reflows on small screens and follows the page's
colors and type. The published site is not affected.
"""

from __future__ import annotations

import logging
import math
import re

log = logging.getLogger("mkdocs.hooks.preview_model_map")

EMBED = re.compile(
    r"<style>\.unwrap-map-dark.*?</style>\s*(?:<object class=\"unwrap-model-map[^>]*></object>\s*){2}",
    re.S,
)

R0 = 15.0  # ring radius in a 64 by 64 glyph


def _density(theta: float, parts: list[tuple[float, float, float]], uniform: float) -> float:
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
    return f'<polygon class="uw-map__curve uw-map__curve--{cls}" points="{" ".join(points)}"/>'


def _glyph(*curves: str) -> str:
    return (
        '<svg class="uw-map__glyph" viewBox="0 0 64 64" aria-hidden="true">'
        f'<circle class="uw-map__ring" cx="32" cy="32" r="{R0}"/>' + "".join(curves) + "</svg>"
    )


GLYPHS = {
    "treatment": _glyph(
        _curve([(1, -35, 3.0)], cls="ref"),
        _curve([(1, 40, 6.0)], cls="b"),
    ),
    "continuous": _glyph(
        _curve([(1, -60, 2.0)], height=9, cls="a1"),
        _curve([(1, 0, 3.5)], height=11, cls="a2"),
        _curve([(1, 60, 6.0)], cls="a"),
    ),
    "uniform": _glyph(_curve([(0.75, 20, 5.0)], uniform=0.25, cls="a")),
    "two": _glyph(_curve([(1, -55, 6.0), (1, 55, 6.0)], cls="a")),
}


def _links(*items: tuple[str, str]) -> str:
    return '<span class="uw-map__links">' + "".join(f'<a href="{href}">{text}</a>' for text, href in items) + "</span>"


def _step(title: str, links: str) -> str:
    return f'<div class="uw-map__card"><p class="uw-map__title">{title}</p>{links}</div>'


def _question(key: str, title: str, text: str, glyphs: str) -> str:
    return (
        f'<div class="uw-map__card uw-map__question" data-q="{key}">'
        f'<p class="uw-map__title">{title}</p><div class="uw-map__glyphs">{glyphs}</div>'
        f'<p class="uw-map__text">{text}</p></div>'
    )


def _example(keys: str, name: str, kind: str, stem: str) -> str:
    return (
        f'<li class="uw-map__example" data-q="{keys}"><span><strong>{name}</strong>'
        f'<span class="uw-map__kind">{kind}</span></span>'
        + _links(("Python", f"notebooks/{stem}/"), ("R", f"notebooks_r/{stem}/"))
        + "</li>"
    )


MAP = f"""
<div class="uw-map" role="group" aria-label="Getting started map">
  <p class="uw-map__stage">Start with the package guide</p>
  <div class="uw-map__row uw-map__row--3">
    {_step("Learn the foundations", _links(("Biological questions", "#start-with-a-biological-question"), ("Angles", "angle-basics/"), ("GLMs", "regression-basics/"), ("Bayesian basics", "bayes-basics/")))}
    {_step("Set up to run a notebook", _links(("Python setup", "getting-started/"), ("R setup", "getting-started-r/"), ("Try a simulated regression", "examples/#the-tutorial")))}
    {_step("Use a coding agent", _links(("Agent Skill", "coding-agents/#install-the-skill"), ("Prompt", "coding-agents/#copyable-prompt")))}
  </div>
  <p class="uw-map__stage">Match your data and question</p>
  <div class="uw-map__lanes">
    <div class="uw-map__lane uw-map__lane--wide">
      <div class="uw-map__row uw-map__row--2">
        {_question("treatment", "Treatment groups", "Does direction or consistency differ between conditions?", GLYPHS["treatment"])}
        {_question("continuous", "Continuous predictors", "How does direction or consistency change along a gradient?", GLYPHS["continuous"])}
      </div>
      <a class="uw-map__model" href="math/glmms/">Multilevel GLM</a>
      <ul class="uw-map__examples">
        {_example("treatment", "Beetle light pollution", "Treatment groups", "beetle_light_pollution")}
        {_example("treatment continuous", "Zebra group escape", "Treatment and continuous", "zebra_group_escape")}
        {_example("continuous", "Locust alignment", "Continuous predictors", "locust_alignment")}
      </ul>
    </div>
    <div class="uw-map__lane">
      {_question("mixture", "Mixtures", "Directed and undirected travel, or two preferred directions?", GLYPHS["uniform"] + GLYPHS["two"])}
      <a class="uw-map__model" href="math/mixtures/#add-animal-differences-to-a-mixture">Multilevel mixture GLM</a>
      <ul class="uw-map__examples">
        {_example("mixture", "Bat homing", "Directed and uniform", "bat_homing")}
        {_example("mixture", "Locust decisions", "Two preferred directions", "locust_decision")}
      </ul>
    </div>
  </div>
</div>
"""


def on_page_content(html, page, config, files):
    if page.file.src_uri != "index.md":
        return html
    html, count = EMBED.subn(lambda _: MAP, html)
    if count != 1:
        log.warning("preview_model_map: the map embed was not found on the overview.")
    return html
