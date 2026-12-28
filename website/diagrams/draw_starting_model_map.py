"""Render the linked model map: a wide layout for the paper and a tall one for the web."""
from html import escape
from math import cos, exp, factorial, pi, radians, sin
from pathlib import Path


# The published SVG lives one directory below the documentation root.
DOCS = "../"
# The paper copy links to the published site; both copies use the
# "multilevel GLM" names.
PAPER_DOCS = "https://circularstats.org/unwrap/"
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
ASSETS = Path(__file__).resolve().parents[2] / "docs/assets"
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


# Paper labels (manuscript elife-template.tex) that the paper overlay links the
# design titles and example names to, so readers can jump within the PDF.
PAPER_REFS = {
    "Treatment groups": "discrete",
    "Continuous predictors": "continuous",
    "Mixtures": "sec:mixture-vm",
    "Periodic predictors": "appsec:periodic-not-circular",
    "Beetle light pollution": "BeetleLight",
    "Zebra group escape": "ZebraZebra",
    "Locust marching": "sec:order-density",
    "Bat homing": "sec:results-bat-mixture",
    "Locust decision-making": "sec:results-locust-mixture",
    "Black bear activity": "appsec:periodic-not-circular",
}


def paper_ref(label, element, paper):
    """In the paper map, mark a label that links to a section of the paper."""
    if paper and label in PAPER_REFS:
        return f'<g data-paper-ref="{PAPER_REFS[label]}">{element}</g>'
    return element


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


def periodic_schematic(x):
    """Sketch a smooth daily rhythm with its interval band."""
    left, right, top, bottom = x - 40, x + 40, 195, 237
    count = 40
    mid, upper, lower = [], [], []
    for i in range(count + 1):
        px = left + 5 + (right - left - 10) * i / count
        py = 216 - 12 * sin(2 * pi * i / count - 1.2)
        spread = 3.5 + 2.5 * cos(2 * pi * i / count)
        mid.append((px, py))
        upper.append((px, py - spread))
        lower.append((px, py + spread))
    band = " ".join(f"{a:.2f},{b:.2f}" for a, b in upper + lower[::-1])
    line = " L".join(f"{a:.2f},{b:.2f}" for a, b in mid)
    return [
        f'<path d="M{left} {top}V{bottom}H{right}" stroke="{RULE}" stroke-width="1.2" fill="none"/>',
        f'<polygon points="{band}" fill="{LINK}" fill-opacity="0.16" stroke="none"/>',
        f'<path d="M{line}" stroke="{LINK}" stroke-width="1.6" stroke-linecap="round" fill="none"/>',
    ]


# Paper layout: four question columns between the outer edges of the entry cards.
PAPER_HEIGHT = 440
COLUMN_WIDTH, COLUMN_GAP, COLUMN_LEFT = 163, 10.33, 22
COLUMNS = [round(COLUMN_LEFT + COLUMN_WIDTH / 2 + i * (COLUMN_WIDTH + COLUMN_GAP), 2) for i in range(4)]


def render(paper=False, theme="light"):
    """Draw the wide map for the paper, with the same lanes as the web map."""
    globals().update(THEMES[theme])
    labels = LABELS["paper" if paper else "docs"]
    width, height = WIDTH, PAPER_HEIGHT
    treatment, continuous, mixture, periodic = COLUMNS
    glm = round((treatment + continuous) / 2, 2)
    topics = (
        (treatment, "glm", "Treatment groups",
         ("Does direction or", "consistency differ", "between conditions?")),
        (continuous, "continuous", "Continuous predictors",
         ("How does direction or", "consistency change", "along a gradient?")),
        (mixture, "mixture", "Mixtures",
         ("Directed and undirected", "travel, or two preferred", "directions?")),
        (periodic, "periodic", "Periodic predictors",
         ("Does the outcome rise", "and fall over the day", "or the year?")),
    )
    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="178mm" height="{178 * height / width:.2f}mm" viewBox="0 0 {width} {height}" '
        # A matching color-scheme keeps browsers from painting an opaque white
        # backdrop behind the transparent dark map when it is embedded with <object>.
        f'style="color-scheme: {theme}" aria-labelledby="figure-title figure-desc">',
        '<title id="figure-title">Getting started with unwrap</title>',
        '<desc id="figure-desc">The package guide branches to foundations, setup instructions, '
        'and an agent. Treatment groups and continuous predictors lead to '
        f'{labels["models"]}. '
        'An illustrative continuous predictor rotates the von Mises mean toward 0° while reducing '
        'concentration. Three marked points on the line for density at 0° match the three polar curves. Mixtures lead to the '
        f'{labels["mixture"]}. Periodic predictors lead to sine and cosine terms. The bottom row links to worked '
        'examples: beetles for treatment groups, locusts for a continuous predictor, zebras for treatment '
        'groups combined with a continuous predictor, bats and locusts for mixtures, and black bears '
        'for a periodic predictor.</desc>',
        '<defs><marker id="arrow" viewBox="0 0 7 7" refX="6.5" refY="3.5" markerWidth="6" '
        'markerHeight="6" orient="auto" markerUnits="userSpaceOnUse">'
        f'<path d="M1 1 6.5 3.5 1 6" stroke="{EDGE}" stroke-width="1" fill="none"/>'
        '</marker></defs>',
        f'<rect width="{width}" height="{height}" fill="{BACKGROUND}"/>',
        '<g font-family="Arial">',
        connector("M363 34V41M130 41H596", arrow=False),
        connector("M130 41V48"),
        connector("M363 41V48"),
        connector("M596 41V48"),
        connector("M130 104V115H596V104M363 104V115", arrow=False),
        connector("M363 115V126"),
        connector(f"M363 150V157M{treatment} 157H{periodic}", arrow=False),
        *[connector(f"M{x} 157V166") for x in COLUMNS],
        card(267, 9, 192, 25, emphasis=True),
        link("docs", 363, 26, "Start with the package guide", "", size=13.2, anchor="middle"),
        card(22, 49, 216, 55),
        card(255, 49, 216, 55),
        card(488, 49, 216, 55),
        text(130, 65, "Learn the foundations", size=12.5, bold=True, anchor="middle"),
        link("entry-biology", 130, 81, "Biological questions", "choose-a-model/#start-from-your-data-and-question", size=11.65, anchor="middle"),
        link("entry-angles", 41, 96, "Angles", "circular-data-basics/", size=11.65),
        text(85, 96, "·", size=11.65, color=MUTED),
        link("entry-glms", 95, 96, "GLMs", "regression-basics/", size=11.65),
        text(131, 96, "·", size=11.65, color=MUTED),
        link("entry-bayes", 141, 96, "Bayesian basics", "bayes-basics/", size=11.65),
        text(363, 65, "Set up to run a notebook", size=12.5, bold=True, anchor="middle"),
        link("setup-python", 303, 81, "Python setup", "getting-started/", size=11.65),
        text(380, 81, "·", size=11.65, color=MUTED),
        link("setup-r", 390, 81, "R setup", "getting-started-r/", size=11.65),
        link("intro-tutorial", 363, 96, "Try a simulated regression", "examples/#the-tutorial", size=11.65, anchor="middle"),
        text(596, 65, "Use an agent", size=12.5, bold=True, anchor="middle"),
        link("entry-skill", 541, 81, "Agent Skill", "coding-agents/#copyable-prompt", size=11.65),
        text(606, 81, "·", size=11.65, color=MUTED),
        link("entry-agent", 616, 81, "Prompt", "coding-agents/#copyable-prompt", size=11.65),
        text(596, 96, "Bring your question and data", size=11.65, color=MUTED, anchor="middle"),
        card(248, 127, 230, 23, emphasis=True),
        text(363, 143, "Match your data and question", size=12.8, bold=True, anchor="middle"),
        # Question cards to model cards to examples.
        connector(f"M{treatment} 290V298H{continuous}V290", arrow=False),
        connector(f"M{glm} 298V307"),
        connector(f"M{mixture} 290V307"),
        connector(f"M{periodic} 290V307"),
        connector(f"M{glm} 333V352"),
        connector(f"M{mixture} 333V352"),
        connector(f"M{periodic} 333V352"),
    ]
    for x, family, data, question in topics:
        parts.append(card(x - COLUMN_WIDTH / 2, 167, COLUMN_WIDTH, 123))
        if family == "mixture":
            parts.extend([schematic(x - 29, 215, family, .76), schematic(x + 29, 215, "bimodal", .76)])
        elif family == "continuous":
            parts.append(f'<g transform="translate({x} 215) scale(0.92) translate({-x} -215)">')
            parts.extend(density_schematic(x - 2))
            parts.append('</g>')
        elif family == "periodic":
            parts.extend(periodic_schematic(x))
        else:
            parts.append(schematic(x, 215, family, .84))
        parts.append(paper_ref(data, text(x, 185, data, size=13.2, bold=True, anchor="middle"), paper))
        for line, words in enumerate(question):
            parts.append(text(x, 252 + line * 14.5, words, size=11.6, color=MUTED, anchor="middle"))

    # Model cards.
    parts.extend([
        card(glm - 91, 308, 182, 25, emphasis=True),
        link("model-glmm", glm, 325, labels["model_card"], "math/multilevel-circular-glms/", size=13.2, anchor="middle"),
        card(mixture - COLUMN_WIDTH / 2, 308, COLUMN_WIDTH, 25, emphasis=True),
        link("model-mixture", mixture, 325, labels["mixture_card"], "math/mixtures/#add-animal-differences-to-a-mixture", size=12.6, anchor="middle"),
        card(periodic - COLUMN_WIDTH / 2, 308, COLUMN_WIDTH, 25, emphasis=True),
        link("model-periodic", periodic, 325, "Sine and cosine terms", "notebooks/bear_activity/#does-the-rate-rise-and-fall-once-a-day", size=12.6, anchor="middle"),
    ])

    # Worked examples. Multilevel GLM examples sit in one wide card, one row each.
    left = treatment - COLUMN_WIDTH / 2
    right = continuous + COLUMN_WIDTH / 2
    parts.append(card(left, 353, right - left, 77))
    glm_examples = (
        ("Beetle light pollution", "Treatment groups", "beetle_light_pollution"),
        ("Locust marching", "Continuous predictors", "locust_marching"),
        ("Zebra group escape", "Treatment + continuous", "zebra_group_escape"),
    )
    for row, (title, design, notebook) in enumerate(glm_examples):
        y = 373 + row * 20
        parts.append(paper_ref(title, text(left + 12, y, title, size=11.65, bold=True), paper))
        parts.append(text(left + 142, y, design, size=10.6, color=MUTED))
        parts.extend(notebook_links(right - 70, y, notebook))
    side_examples = (
        (mixture, (("Bat homing", "bat_homing"), ("Locust decision-making", "locust_decision"))),
        (periodic, (("Black bear activity", "bear_activity"),)),
    )
    for x, examples in side_examples:
        parts.append(card(x - COLUMN_WIDTH / 2, 353, COLUMN_WIDTH, 77))
        top = 372 if len(examples) == 2 else 385
        for row, (title, notebook) in enumerate(examples):
            y = top + row * 36
            parts.append(paper_ref(title, text(x, y, title, size=11.65, bold=True, anchor="middle"), paper))
            parts.extend(notebook_links(x - 26, y + 16, notebook))
    parts.extend(['</g>', '</svg>'])
    return "\n".join(parts) + "\n"


def paper_link_overlay(svg):
    """LaTeX picture that puts each link target of the paper SVG over its printed label.

    PDF inclusion drops annotations, so the paper includes the PDF of the map
    inside a picture and adds an invisible hyperlink box over every link.
    """
    import re
    scale = 1000 / WIDTH
    rows = []
    pattern = re.compile(r'<a id="[^"]+" href="([^"]+)"[^>]*><text x="([\d.]+)" y="([\d.]+)" '
                         r'text-anchor="(\w+)" font-size="([\d.]+)"[^>]*>([^<]+)</text></a>')
    for url, x, y, anchor, size, label in pattern.findall(svg):
        x, y, size = float(x), float(y), float(size)
        label = label.replace("&amp;", "&").replace("&#x27;", "'")
        w = text_width(label, size, bold=True)
        left = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
        bottom = y + 0.3 * size
        box_h = 1.3 * size
        url = url.replace("&amp;", "&").replace("#", "\\#").replace("%", "\\%")
        rows.append(f"\\pickerlink{{{(left - 1.5) * scale:.3f}}}{{{(PAPER_HEIGHT - bottom) * scale:.3f}}}"
                    f"{{{(w + 3) * scale:.3f}}}{{{box_h * scale:.3f}}}{{{url}}}%")
    refs = re.compile(r'<g data-paper-ref="([^"]+)"><text x="([\d.]+)" y="([\d.]+)" '
                      r'text-anchor="(\w+)" font-size="([\d.]+)"[^>]*>([^<]+)</text></g>')
    sections = []
    for target, x, y, anchor, size, label in refs.findall(svg):
        x, y, size = float(x), float(y), float(size)
        label = label.replace("&amp;", "&").replace("&#x27;", "'")
        w = text_width(label, size, bold=True)
        left = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
        bottom = y + 0.3 * size
        sections.append(f"\\sectionlink{{{(left - 1.5) * scale:.3f}}}{{{(PAPER_HEIGHT - bottom) * scale:.3f}}}"
                        f"{{{(w + 3) * scale:.3f}}}{{{1.3 * size * scale:.3f}}}{{{target}}}%")
    head = [
        "% Generated by website/diagrams/draw_starting_model_map.py --paper (unwrap repository).",
        "% Include at the current line width. PDF inclusion drops annotations, so",
        f"% the picture puts the {len(rows)} web links and {len(sections)} links to sections",
        "% of the paper over their printed labels.",
        "\\begingroup",
        "\\setlength{\\unitlength}{0.001\\linewidth}%",
        "\\newcommand{\\pickerlink}[5]{\\put(#1,#2){\\href{#5}{\\phantom{\\rule{#3\\unitlength}{#4\\unitlength}}}}}%",
        "\\newcommand{\\sectionlink}[5]{\\put(#1,#2){\\hyperref[#5]{\\phantom{\\rule{#3\\unitlength}{#4\\unitlength}}}}}%",
        f"\\begin{{picture}}(1000,{1000 * PAPER_HEIGHT / WIDTH:.3f})%",
        "\\put(0,0){\\includegraphics[width=\\linewidth]{figures/unwrap-model-map.pdf}}%",
    ]
    return "\n".join(head + rows + sections + ["\\end{picture}%", "\\endgroup"]) + "\n"


# Arial advance widths (per 1000 em) for ASCII 32-126, used to lay out rows
# of links in the web map without measuring text at render time.
_ARIAL = [278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584]
_ARIAL_BOLD = [278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 333, 333, 584, 584, 584, 611, 975, 722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722, 611, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 333, 278, 333, 584, 556, 333, 556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611, 611, 611, 389, 556, 333, 611, 556, 778, 556, 556, 500, 389, 280, 389, 584]


def text_width(label, size, bold=False):
    table = _ARIAL_BOLD if bold else _ARIAL
    return sum(table[ord(c) - 32] if 32 <= ord(c) < 127 else 278 for c in label) * size / 1000


def link_row(x, y, items, *, size, anchor="start", gap=None):
    """Lay out links (key, label, path) and muted notes (None, label, None) on one line,
    separated by middle dots."""
    gap = size * .55 if gap is None else gap
    dot = text_width("·", size)
    widths = [text_width(label, size, bold=key is not None) for key, label, _ in items]
    total = sum(widths) + (len(items) - 1) * (2 * gap + dot)
    left = {"start": x, "middle": x - total / 2, "end": x - total}[anchor]
    parts = []
    for index, ((key, label, path), width) in enumerate(zip(items, widths, strict=True)):
        if index:
            parts.append(text(round(left + gap, 1), y, "·", size=size, color=MUTED))
            left += 2 * gap + dot
        if key is None:
            parts.append(text(round(left, 1), y, label, size=size, color=MUTED))
        else:
            parts.append(link(key, round(left, 1), y, label, path, size=size))
        left += width
    return parts


WEB_WIDTH, WEB_HEIGHT = 600, 968


def render_web(theme="light"):
    """Render the taller, larger-type map used on the website and in the README.

    The paper keeps the wide layout from ``render``; this version stacks the
    entry points and splits the models into two columns so the text stays
    legible at the width of a docs page or a README.
    """
    globals().update(THEMES[theme])
    labels = LABELS["docs"]
    W, H = WEB_WIDTH, WEB_HEIGHT
    cx, left, right = W / 2, 28, W - 28
    col = (right - left - 24) / 2
    lx, rx = left + col / 2, right - col / 2          # column centres
    title, body, note = 16.5, 15, 14.2

    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
        f'style="color-scheme: {theme}" aria-labelledby="figure-title figure-desc">',
        '<title id="figure-title">Getting started with unwrap</title>',
        '<desc id="figure-desc">The package guide branches to foundations, setup instructions, '
        'and an agent. These lead to matching your data and question. Treatment groups and '
        f'continuous predictors lead to {labels["models"]}, with worked examples for beetles, locusts '
        'and zebras. An illustrative continuous predictor rotates the von Mises mean toward 0° while '
        'reducing concentration; three marked points on the line for density at 0° match the three polar '
        f'curves. Mixtures, of directed and undirected travel or of two preferred directions, lead to the '
        f'{labels["mixture"]}, with worked examples for bats and locusts.</desc>',
        '<defs><marker id="arrow" viewBox="0 0 7 7" refX="6.5" refY="3.5" markerWidth="7" '
        'markerHeight="7" orient="auto" markerUnits="userSpaceOnUse">'
        f'<path d="M1 1 6.5 3.5 1 6" stroke="{EDGE}" stroke-width="1.2" fill="none"/>'
        '</marker></defs>',
        f'<rect width="{W}" height="{H}" fill="{BACKGROUND}"/>',
        '<g font-family="Arial">',
    ]

    def wire(path, arrow=True):
        return connector(path, arrow=arrow).replace('stroke-width="1"', 'stroke-width="1.3"', 1)

    def pill(x, y, width, label, key=None, path=None, size=17):
        out = [card(x - width / 2, y, width, 36, emphasis=True)]
        if key:
            out.append(link(key, x, y + 24, label, path, size=size, anchor="middle"))
        else:
            out.append(text(x, y + 24, label, size=size, bold=True, anchor="middle"))
        return out

    # Start, then three entry cards fed by a rail on the left and gathered by a rail on the right.
    guide = "Start with the package guide"
    parts += pill(cx, 12, text_width(guide, 17, True) + 44, guide, "docs", "")
    entries = (
        ("Learn the foundations", [
            ("entry-biology", "Biological questions", "choose-a-model/#start-from-your-data-and-question"),
            ("entry-angles", "Angles", "circular-data-basics/"),
            ("entry-glms", "GLMs", "regression-basics/"),
            ("entry-bayes", "Bayesian basics", "bayes-basics/")]),
        ("Set up to run a notebook", [
            ("setup-python", "Python setup", "getting-started/"),
            ("setup-r", "R setup", "getting-started-r/"),
            ("intro-tutorial", "Try a simulated regression", "examples/#the-tutorial")]),
        ("Use an agent", [
            ("entry-skill", "Agent Skill", "coding-agents/#copyable-prompt"),
            ("entry-agent", "Prompt", "coding-agents/#copyable-prompt"),
            (None, "bring your question and data", None)]),
    )
    tops = [68 + 74 * i for i in range(len(entries))]
    mids = [top + 31 for top in tops]
    parts.append(wire(f"M{cx} 48V56H14V{mids[-1]}", arrow=False))
    parts += [wire(f"M14 {mid}H{left}") for mid in mids]
    parts.append(wire(f"M{right} {mids[0]}H{W - 14}V{mids[-1]}" +
                      "".join(f"M{right} {mid}H{W - 14}" for mid in mids[1:]) +
                      f"M{W - 14} {mids[-1]}V290H{cx}", arrow=False))
    parts.append(wire(f"M{cx} 290V302"))
    for top, (heading, items) in zip(tops, entries, strict=True):
        parts.append(card(left, top, right - left, 62))
        parts.append(text(left + 18, top + 25, heading, size=title, bold=True))
        parts += link_row(left + 18, top + 48, items, size=body)

    # Match the question, then split into the GLM column and the mixture column.
    parts += pill(cx, 302, 300, "Match your data and question")
    t0, th = 362, 160
    t1 = t0 + th + 12
    t_end = t1 + th
    parts.append(wire(f"M{cx} 338V348M14 348H{rx}M14 348V{t1 + th / 2}", arrow=False))
    parts.append(wire(f"M{rx} 348V{t0}"))
    parts += [wire(f"M14 {t + th / 2}H{left}") for t in (t0, t1)]
    parts.append(wire(f"M{left + col} {t0 + th / 2}H{cx}M{left + col} {t1 + th / 2}H{cx}"
                      f"M{cx} {t0 + th / 2}V{t_end + 12}H{lx}", arrow=False))
    parts.append(wire(f"M{lx} {t_end + 12}V{t_end + 26}"))
    parts.append(wire(f"M{rx} {t_end}V{t_end + 26}"))

    glm_topics = (
        (t0, "Treatment groups", ("Does direction or consistency", "differ between conditions?")),
        (t1, "Continuous predictors", ("How does direction or consistency", "change along a gradient?")),
    )
    for top, heading, question in glm_topics:
        parts.append(card(left, top, col, th))
        parts.append(text(lx, top + 26, heading, size=title, bold=True, anchor="middle"))
        if heading.startswith("Treatment"):
            parts.append(schematic(lx, top + 77, "glm", 1.3))
        else:
            parts.append(f'<g transform="translate({lx} {top + 77}) scale(1.22) translate({-lx} -215)">'
                         + "".join(density_schematic(lx)) + '</g>')
        parts.append(text(lx, top + 129, question[0], size=note, color=MUTED, anchor="middle"))
        parts.append(text(lx, top + 147, question[1], size=note, color=MUTED, anchor="middle"))

    parts.append(card(right - col, t0, col, t_end - t0))
    parts.append(text(rx, t0 + 26, "Mixtures", size=title, bold=True, anchor="middle"))
    # Line the two sketches and captions up with the two cards beside them.
    parts.append(schematic(rx, t0 + 82, "mixture", 1.45))
    parts.append(text(rx, t0 + 147, "Directed and undirected travel,", size=note, color=MUTED, anchor="middle"))
    parts.append(schematic(rx, t1 + 82, "bimodal", 1.45))
    parts.append(text(rx, t1 + 147, "or two preferred directions?", size=note, color=MUTED, anchor="middle"))

    # Models and their worked examples.
    m0 = t_end + 26
    parts += pill(lx, m0, col, labels["model_card"], "model-glmm", "math/multilevel-circular-glms/")
    parts += pill(rx, m0, col, labels["mixture_card"], "model-mixture",
                  "math/mixtures/#add-animal-differences-to-a-mixture")
    e0 = m0 + 56
    parts.append(wire(f"M{lx} {m0 + 36}V{e0}"))
    parts.append(wire(f"M{rx} {m0 + 36}V{e0}"))
    examples = (
        (left, (("Beetle light pollution", "Treatment groups", "beetle_light_pollution"),
                ("Locust marching", "Continuous predictors", "locust_marching"),
                ("Zebra group escape", "Treatment + continuous", "zebra_group_escape"))),
        (right - col, (("Bat homing", "Directed + uniform", "bat_homing"),
                       ("Locust decision", "Two preferred directions",
                        "locust_decision"))),
    )
    for x, rows in examples:
        row_h = 56
        parts.append(card(x, e0, col, 8 + row_h * len(rows)))
        for index, (heading, design, notebook) in enumerate(rows):
            y = e0 + 4 + row_h * index
            if index:
                parts.append(f'<path d="M{x + 16} {y}H{x + col - 16}" stroke="{RULE}" stroke-width="1"/>')
            parts.append(text(x + 16, y + 24, heading, size=body, bold=True))
            parts.append(text(x + 16, y + 44, design, size=13.2, color=MUTED))
            parts += link_row(x + col - 16, y + 44, [
                (f"{notebook}-python", "Python", f"notebooks/{notebook}/"),
                (f"{notebook}-r", "R", f"notebooks_r/{notebook}/")], size=14.5, anchor="end", gap=6)
    parts += ['</g>', '</svg>']
    return "\n".join(parts) + "\n"

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, metavar="SVG",
                        help="write the manuscript copy (absolute links, multilevel GLM labels) here "
                             "instead of the docs asset")
    parser.add_argument("--paper-tex", type=Path, metavar="TEX",
                        help="with --paper, also write the LaTeX link overlay that the paper inputs")
    args = parser.parse_args()
    if args.paper:
        DOCS = PAPER_DOCS
        svg = render(paper=True)
        args.paper.write_text(svg, encoding="utf-8")
        if args.paper_tex:
            args.paper_tex.write_text(paper_link_overlay(svg), encoding="utf-8")
    else:
        OUTPUT.write_text(render_web(), encoding="utf-8")
        (ASSETS / "unwrap-model-map-dark.svg").write_text(render_web(theme="dark"), encoding="utf-8")
