# Project website

`docs/` is the GitHub Pages site for snobal-box: a single static page
(`index.html`) with figures in `img/` (WebP, from the AGU 2026 talk figures).
There is no build step; `.nojekyll` tells Pages to serve the files as they are.

To publish: Settings > Pages > Build and deployment > Source "Deploy from a
branch", branch `main`, folder `/docs`. The site appears at
https://macskiles.github.io/snobal-in-a-box/ and updates on every push to main.

To preview locally: `python -m http.server -d docs` and open http://localhost:8000.
