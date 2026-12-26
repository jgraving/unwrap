"""Icons and small line drawings shared by the hooks that draw cards.

Icons are the Material Design icons shipped with the theme. A drawing is an
inline SVG, 64 by 64 units, that takes its colors from the page (the ``uw-art``
rules in ``docs/stylesheets/expressive.css``), so it follows the light and dark
schemes. This file is not a hook: ``site_visuals.py`` and ``checks.py`` import it.
"""

from __future__ import annotations

import math
from pathlib import Path

import material

ICON_DIR = Path(material.__file__).parent / "templates" / ".icons" / "material"


def icon(name: str) -> str:
    svg = (ICON_DIR / f"{name}.svg").read_text(encoding="utf-8")
    # The size attributes hold if the stylesheet is missing or out of date.
    return svg.replace("<svg ", '<svg class="uw-icon" aria-hidden="true" width="18" height="18" ', 1)


R0 = 15.0  # ring radius in a 64 by 64 drawing


def density(theta, parts, uniform):
    """Mixture of von Mises shapes (peak height 1 each) plus a uniform floor."""
    total = uniform
    for weight, mu, kappa in parts:
        total += weight * math.exp(kappa * (math.cos(theta - math.radians(mu)) - 1.0))
    return total


def curve(parts, uniform=0.0, height=13.0, cls="a") -> str:
    """A density drawn outward from the ring; ``parts`` are (weight, degrees, kappa)."""
    points = []
    for i in range(72):
        theta = 2 * math.pi * i / 72
        r = R0 + height * density(theta, parts, uniform)
        # Zero at the top, clockwise.
        points.append(f"{32 + r * math.sin(theta):.1f},{32 - r * math.cos(theta):.1f}")
    return f'<polygon class="uw-art__line uw-art__line--{cls}" points="{" ".join(points)}"/>'


def dot(x, y, cls="obs", r=1.6) -> str:
    return f'<circle class="uw-art__dot uw-art__dot--{cls}" cx="{x:.1f}" cy="{y:.1f}" r="{r}"/>'


def line(points, cls="a") -> str:
    path = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
    return f'<polyline class="uw-art__line uw-art__line--{cls}" points="{path}"/>'


def drawing(*parts: str, ring: bool = True) -> str:
    ring_svg = f'<circle class="uw-art__ring" cx="32" cy="32" r="{R0}"/>' if ring else ""
    return f'<svg class="uw-art" viewBox="0 0 64 64" width="96" height="96" aria-hidden="true">{ring_svg}{"".join(parts)}</svg>'


def arrow(x, y, deg, length=11.0, cls="obs") -> str:
    a = math.radians(deg)
    dx, dy = math.sin(a), -math.cos(a)
    x2, y2 = x + length * dx, y + length * dy
    left = (x2 - 3.2 * dx + 2.2 * dy, y2 - 3.2 * dy - 2.2 * dx)
    right = (x2 - 3.2 * dx - 2.2 * dy, y2 - 3.2 * dy + 2.2 * dx)
    return line([(x, y), (x2, y2)], cls) + line([left, (x2, y2), right], cls)
