"""Make the font file of the website from the full Google Sans Flex file.

The full file (``google-sans-flex-v5-web.woff2``) has five variable axes. The
website uses a smaller one, with a fixed optical size (the ``opsz`` axis) and the
characters that the pages use, so that the text of a page shows sooner. The
drawing scripts in ``website/diagrams/`` still read the full file.

Run by hand after a change to the full file or to ``RANGES``, and commit the output::

    uv run --no-project --with fonttools --with brotli python website/make_font.py
"""

import io
from pathlib import Path

from fontTools import subset
from fontTools.ttLib import TTFont
from fontTools.varLib import instancer

FONTS = Path(__file__).resolve().parents[1] / "docs/assets/fonts"
SOURCE = FONTS / "google-sans-flex-v5-web.woff2"
OUTPUT = FONTS / "google-sans-flex-v5-site.woff2"

# The optical size, in CSS px: near the size of the body text.
OPTICAL_SIZE = 18

# Latin with accents, Greek, punctuation, super- and subscripts, currency,
# letterlike symbols, arrows, mathematical operators and geometric shapes.
RANGES = [(0x20, 0x17F), (0x2B0, 0x2FF), (0x370, 0x3FF), (0x2000, 0x22FF), (0x25A0, 0x25FF)]


def main():
    font = TTFont(SOURCE)
    options = subset.Options()
    options.layout_features = ["*"]
    subsetter = subset.Subsetter(options)
    subsetter.populate(unicodes=[c for first, last in RANGES for c in range(first, last + 1)])
    subsetter.subset(font)
    # The instancer needs the subsetted tables as saved, not as edited in memory.
    font.flavor = None
    buffer = io.BytesIO()
    font.save(buffer)
    buffer.seek(0)
    font = instancer.instantiateVariableFont(TTFont(buffer), {"opsz": OPTICAL_SIZE})
    font.flavor = "woff2"
    font.save(OUTPUT)
    print(f"{OUTPUT.name}: {OUTPUT.stat().st_size / 1000:.0f} KB, {len(font.getBestCmap())} characters")


if __name__ == "__main__":
    main()
