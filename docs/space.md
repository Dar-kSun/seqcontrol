# The HuggingFace Space

`space/` holds a Gradio front end for `seqcontrol audit`: upload a CSV of variants with
a gene, a label and a score, get the audit card back. No model is loaded and nothing is
downloaded, so it runs on a free CPU Space.

```
space/
  app.py            the whole app; it moves data in and out of seqcontrol.audit
  README.md         the Space card (its YAML front matter configures the Space)
  requirements.txt  gradio, and seqcontrol from this repository's main branch
  examples/         two score tables copied from examples/, for the Examples row
```

`app.py` computes nothing. It calls `audit.read_scores` and `audit.audit`, then
`card.render_card`, so a number shown in the Space is the number the CLI prints. Keep it
that way: if the Space ever has to explain a figure, the explanation belongs in
`seqcontrol/card.py` where the CLI gets it too.

## Deploying it

Needs a HuggingFace account and a write token, so it cannot be done from a session that
has no credentials. Once, to log in (opens a browser; or paste a token from
<https://huggingface.co/settings/tokens>):

```bash
pip install -U "huggingface_hub[cli]"
hf auth login
```

Then create the Space and upload the folder. Replace `<user>` with your HuggingFace
username:

```bash
hf repos create <user>/seqcontrol-audit --type space --sdk gradio --public
hf upload <user>/seqcontrol-audit ./space . --type space \
    --commit-message "A Gradio front end for seqcontrol audit"
```

The Space then builds itself, which takes a few minutes: it installs gradio and
`seqcontrol` from `git+https://github.com/Dar-kSun/seqcontrol.git@main`. **That means
the code it serves is whatever is on `main`**, not your working copy, so merge before
deploying or the Space will not have the feature you are testing. Later updates are the
same `hf upload` again.

To run it locally first:

```bash
pip install gradio -e .
python space/app.py
```

## Two things to keep in mind

- **Pin `sdk_version` in `space/README.md` to a gradio version that exists.** It is
  currently `6.33.0`, matching `requirements.txt`. Gradio 6 moved `theme` from the
  `Blocks` constructor to `launch()`, so an older pin will not run this file unchanged.
- **Uploads are capped at 100,000 rows** (`MAX_ROWS` in `app.py`), which is comfortably
  above the 61,116-row ClinVar bench. The cap used to be 20,000, because the
  leave-one-gene-out diagnostic cost O(genes² × variants) and the bench did not finish
  in any reasonable time. That is fixed: the statistics reduce over gene codes in one
  pass, and the whole bench now audits in about 50 s at 200 resamples and 8.9 min at
  2,000. What remains is a limit on this Space's resources, not on the audit.

## What is actually deployed: a *static* Space

**<https://huggingface.co/spaces/Dark-Sun/seqcontrol-audit>**

The Gradio Space in this directory is **not** deployed, and cannot be on a free account:
`hf repos create --type space --sdk gradio` returns **402 Payment Required**, because
hosting Gradio and Docker Spaces on free `cpu-basic` requires a PRO subscription. Checked
again on 2026-12-03; the account is not PRO. Only *static* Spaces are free.

Static Spaces being free is enough, because the browser page does the same job without a
server: it runs the same `seqcontrol.audit` under Pyodide in the visitor's tab. So the
Space is the page from [`site/`](../site), uploaded as a static Space, and the same files
are served from [GitHub Pages](https://dar-ksun.github.io/seqcontrol/). See
[`docs/site.md`](site.md).

```bash
pip wheel . --no-deps -w dist
python scripts/build_site.py --out _space \
  --wheel dist/seqcontrol-*-py3-none-any.whl --hf-card
hf upload Dark-Sun/seqcontrol-audit _space . --repo-type space
```

`--hf-card` writes [`site/huggingface-card.md`](../site/huggingface-card.md) into the
output as `README.md`, which is where the Space's frontmatter and description live. Edit
that file, not the copy on the Hub. `tests/test_site.py` checks both Space cards against
the metadata rules the Hub enforces, because the Hub only reports them on upload — it
refused the first deploy of this Space over `short_description`, which it caps at 60
characters.

The Gradio app is kept because it works unchanged on a PRO account, and because it is the
simpler deployment if one is ever wanted.
