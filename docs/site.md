# The front page

<https://dar-ksun.github.io/seqcontrol/>

A static page that does two things: it shows what this repository measured, and it runs
`seqcontrol audit` on a visitor's own scores **in their browser**. There is no server, so
there is nothing to pay for and nowhere for a score table to be uploaded to.

```
site/
  index.html      the page
  style.css       no third-party CSS, no web fonts
  app.js          renders the measurements; a small markdown renderer for audit cards
  audit.js        loads Pyodide, installs the wheel, calls seqcontrol.audit
  data.json       GENERATED — every number the page shows
scripts/
  build_site.py   writes data.json, and assembles the deployable directory
.github/workflows/pages.yml
```

## No number is typed into the page

`scripts/build_site.py` reads `results/*.json` and writes `site/data.json`; the page
fetches that at load and renders from it. Nothing in `index.html`, `app.js` or `audit.js`
contains a measurement, and `tests/test_site.py` enforces both halves of that:

- `test_data_json_is_what_the_results_say` regenerates `data.json` and demands the
  committed file match byte for byte, so it cannot drift from `results/`.
- `test_the_page_hard_codes_no_measurement` scans the page's own source for any decimal
  that looks like a measurement and fails if it finds one. Only the AUROC axis bounds
  (0.5, 1.0) and its tick spacing (0.1) are allowed.
- `test_every_estimate_carries_an_interval` checks that each estimate the page shows has
  a 95% interval and that the point estimate lies inside it.

So the usual rule holds for the page as it does for the README: every number on it is
traceable to a command in this repository.

```bash
python scripts/build_site.py            # rewrite site/data.json from results/
python scripts/build_site.py --check    # fail if it is out of date (CI runs this)
```

## How the browser runs the audit

[Pyodide](https://pyodide.org) is CPython compiled to WebAssembly. The page loads it from
a CDN on the first run (about 15 MB: the interpreter, the standard library and numpy),
then installs the `seqcontrol` wheel built by the workflow and served beside the page:

```js
await micropip.install(wheelUrl, deps=False)
```

`deps=False` on purpose. The wheel declares `typer` for the command line, which the page
never touches; the audit itself needs only numpy and the standard library, both already
present. `audit.js` then calls `seqcontrol.audit` and `seqcontrol.card.render_card` and
computes nothing of its own, exactly as `space/app.py` does.

This works because the audit path is pure Python and numpy — `seqcontrol/audit.py`,
`metrics.py`, `genes.py` and `card.py` import nothing else. `card.py` imports
`trustcard` (and so matplotlib) lazily, only when perturbation controls are attached,
which the page does not do.

**The browser gives the same answer as the command line.** Checked by hand on
`examples/mt_protein_coding_strict_evo2_1b_base.csv` at 200 resamples: same scores
sha256, same AUROC, same leakage indices to every digit printed, same four verdicts —
bootstrap intervals included, under Pyodide's Python 3.14 and numpy 2.4.6 against
CPython 3.13 and numpy 2.5.3 locally. The whole first run, download included, took
about 12 seconds.

## Deploying

The same files are served from two places.

**GitHub Pages**, automatically: `.github/workflows/pages.yml` runs on every push to
`main`. It checks `data.json` is current, builds the wheel, assembles `_site/`, and
publishes it. Pages is configured with GitHub Actions as its source; there is no
`gh-pages` branch.

**A static HuggingFace Space**, by hand — <https://huggingface.co/spaces/Dark-Sun/seqcontrol-audit>:

```bash
pip wheel . --no-deps -w dist
python scripts/build_site.py --out _space \
  --wheel dist/seqcontrol-*-py3-none-any.whl --hf-card
hf upload Dark-Sun/seqcontrol-audit _space . --repo-type space
```

`--hf-card` adds `site/huggingface-card.md` as the Space's `README.md`. It is a *static*
Space because those are free; a Gradio Space needs PRO ([`space.md`](space.md)). Since
the audit runs in the browser either way, the static Space loses nothing.

To look at it locally:

```bash
pip wheel . --no-deps -w dist
python scripts/build_site.py --out _site --wheel dist/seqcontrol-*-py3-none-any.whl
python -m http.server 8931 --directory _site
```

Open <http://127.0.0.1:8931/>. It must be served over HTTP rather than opened as a
`file://` path, because the page fetches `data.json` and the wheel.

## Limits

- **Capped at 50,000 rows** (`MAX_ROWS` in `audit.js`). WebAssembly is slower than
  native, and a tab that appears frozen is worse than a refusal. The command line has no
  cap; the page says so and points at it.
- **Pyodide is pinned** to a version in `audit.js`. It bundles its own Python and numpy,
  so a bump changes which versions the audit runs under; re-check a card against the
  command line after changing it.
- **The first run needs the CDN.** Nothing else on the page does: the measurements, the
  figures and the example tables are all served from the site itself.
