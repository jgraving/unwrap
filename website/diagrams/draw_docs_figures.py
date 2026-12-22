"""Redraw every documentation figure in the light and the dark theme.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_docs_figures.py            # every script, both themes
    python website/diagrams/draw_docs_figures.py bayes_basics math_guide

Each ``tools/draw_*.py`` figure script below is run once per theme, with
``UNWRAP_DOCS_THEME`` set to ``light`` and then ``dark``. The light run
writes ``docs/assets/<name>.svg`` and ``.png``; the dark run writes
``<name>-dark.svg`` and ``.png`` on the site's dark background. The
getting-started map has its own generator (``draw_starting_model_map.py``).
``phone_layouts.py`` then checks how the figures stack on a phone.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = (
    "angle_basics",
    "bayes_basics",
    "diagnostics",
    "glossary",
    "goal_probability",
    "math_guide",
    "prior_choices",
    "rediscretization",
    "regression_basics",
)
THEMES = ("light", "dark")


def main(names):
    unknown = sorted(set(names) - set(SCRIPTS))
    if unknown:
        raise SystemExit(f"Unknown figure scripts: {', '.join(unknown)}")
    for name in names or SCRIPTS:
        for theme in THEMES:
            print(f"draw_{name}.py ({theme})", flush=True)
            subprocess.run(
                [sys.executable, str(HERE / f"draw_{name}.py")],
                check=True,
                cwd=ROOT,
                env={**os.environ, "UNWRAP_DOCS_THEME": theme},
            )
    subprocess.run([sys.executable, str(HERE / "phone_layouts.py")], check=True, cwd=ROOT)


if __name__ == "__main__":
    main(sys.argv[1:])
