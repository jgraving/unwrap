Files served at the root of circularstats.org. The docs workflow builds the
MkDocs site into `site/unwrap/` and copies these next to it: `index.html`
sends visitors to `/unwrap/`, and `404.html` forwards links from when the docs
lived at the root (such as `/getting-started/`) to the same page under
`/unwrap/`. The workflow also copies `llms.txt` and `llms-full.txt` to the
root so older agent links keep working.
