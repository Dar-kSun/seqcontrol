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
- **Uploads are capped at 20,000 rows** (`MAX_ROWS` in `app.py`). The audit's
  leave-one-gene-out diagnostic costs O(genes² × variants): 543 genes and 4,000 variants
  take about 90 s, and the 61,116-row ClinVar bench does not finish in any reasonable
  time. Until that is made cheaper, the Space refuses large files with an explanation
  and points at the local CLI, and the bench cannot be audited in full by either.
