"""Capture the MCMC explorer's "Constrained space" panel for its overview tile.

Writes docs/assets/mcmc/card.png and card-dark.png from the built site, with
the panel text in Arial. Needs Playwright, a Chrome or Chromium binary, Arial
installed, and the built site served locally:

    mkdocs build --site-dir /tmp/site/unwrap
    python -m http.server 8765 --directory /tmp/site &
    python website/diagrams/capture_mcmc_card.py http://localhost:8765/unwrap/

The chains are random, so each capture differs in detail.
"""

import asyncio
import sys
from pathlib import Path

from playwright.async_api import async_playwright

OUT = Path(__file__).resolve().parents[2] / "docs" / "assets" / "mcmc"
SET_MEAN = """
const input = document.getElementById('circ-mu');
input.value = 20;
input.dispatchEvent(new Event('input', {bubbles: true}));
input.dispatchEvent(new Event('change', {bubbles: true}));
"""


async def main(base: str, executable: str | None) -> None:
    async with async_playwright() as p:
        browser = await p.chromium.launch(executable_path=executable, args=["--no-sandbox"])
        for scheme, suffix in (("light", ""), ("dark", "-dark")):
            context = await browser.new_context(
                viewport={"width": 1100, "height": 1400}, color_scheme=scheme, device_scale_factor=2
            )
            page = await context.new_page()
            await page.goto(base + "assets/mcmc/explorer.html")
            await page.wait_for_timeout(1200)
            await page.add_style_tag(content=":root { --font: Arial !important; }")
            if not await page.evaluate("document.fonts.check('11px Arial')"):
                raise SystemExit("Arial is not installed.")
            await page.evaluate(SET_MEAN)
            await page.wait_for_timeout(800)
            await page.click("[data-action=run]")  # sample for a moment
            await page.wait_for_timeout(2600)
            await page.click("[data-action=run]")  # pause
            await page.wait_for_timeout(500)
            await page.locator("#circ-linked").screenshot(path=str(OUT / f"card{suffix}.png"))
        await browser.close()


if __name__ == "__main__":
    asyncio.run(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
