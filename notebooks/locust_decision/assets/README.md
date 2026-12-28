# Locust decision figure artwork

`panel_a.json` holds the geometry of panel a of the reference
locust circular-statistics figure - the composite from the manuscript that
`../figures.py` reproduces - read from that figure's PDF: the
twelve virtual-swarm image placements (CTM plus clip window each), the
thirty-four vector paths in the panel's region, and the fourteen text spans.
`virtual_swarm.png` is the sprite those placements stamp,
cropped from the same page. The script replays them onto a 900 x 600 pt stage.

The path list spans y = 0-321 pt: panel a's bottom swarm has two rows, and a
first extraction pass that stopped at y = 300 pt left the second row's two grey
flight arrows out.

The reference PDF itself is not committed; only this panel's artwork and
geometry are. No fitted plot data from its other panels is taken from the PDF -
panels b, c and d are computed from the `unwrap-data` fits, and the layout
constants in the script record the numbers measured off the page so they can be
checked.

The review snapshots in `assets/locust_decision/` at the top level of the repository are the output of
`python notebooks/locust_decision/figures.py composite` (PDF, PNG, SVG, an HTML review page and
a provenance JSON), committed for the same reason as
`assets/beetle_light_pollution/`: so a reviewer can look at the rendered figure
without running the fit.
