---
title: seqcontrol audit
emoji: 🧬
colorFrom: indigo
colorTo: gray
sdk: static
pinned: false
license: mit
short_description: Does a predictor read the variant, or know the gene?
---

# seqcontrol audit

**Does a variant-effect predictor read the variant, or recognise the gene?**

A predictor can post a strong AUROC on a labelled set while scoring mostly by *which gene*
a variant sits in, because pathogenic and benign variants are spread unevenly across genes.
This Space measures that: it reports how much of a predictor's above-chance discrimination
a score that sees **only the gene** also reaches, and whether the predictor separates
pathogenic from benign *within* the same gene.

Upload a CSV with a `gene` column, a `label` column (pathogenic/benign, 1/0) and a `score`
column, or start from one of the bundled example tables.

## Nothing is uploaded

This is a **static** Space: it is a page and some files, with no server behind it. The audit
is the real `seqcontrol audit`, running in your browser under
[Pyodide](https://pyodide.org) — CPython and numpy compiled to WebAssembly. Your score table
is read inside the tab and goes nowhere. There is no backend to send it to and no analytics
on the page.

The first run fetches Python and numpy from a CDN, about 15 MB, then installs the
`seqcontrol` wheel served beside the page. After that nothing further is downloaded.

## What it will not tell you

- **The verdict is about your set as much as your predictor.** Gene-identity leakage depends
  on how labels are spread across genes. A set with too few label-discordant within-gene
  pairs cannot separate the two explanations, and the audit returns `INSUFFICIENT_DATA`
  rather than guessing. That refusal is a result, not a failed run.
- **Nothing here checks your labels or where your scores came from.** They are recorded as
  typed. If your predictor was trained on the labels you are auditing, its AUROC is inflated
  and this tool cannot detect that.
- **Intervals, not rankings.** The leakage index is a ratio with a small, noisy denominator,
  so its interval is wide for a structural reason. Do not rank predictors on a point
  estimate from one card.
- **It measures predictors; it does not compete with them.** Nothing here classifies a
  variant, and nothing here is for clinical use.

## Links

- Code, method and full limitations: <https://github.com/Dar-kSun/seqcontrol>
- What gene-identity leakage means:
  <https://github.com/Dar-kSun/seqcontrol/blob/main/docs/gene-identity-leakage.md>
- The same page on GitHub Pages: <https://dar-ksun.github.io/seqcontrol/>

This Space is generated from the repository by `python scripts/build_site.py --out _space
--hf-card`; it is not edited here.
