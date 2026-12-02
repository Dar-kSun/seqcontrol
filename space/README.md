---
title: seqcontrol audit
emoji: 🧬
colorFrom: indigo
colorTo: gray
sdk: gradio
sdk_version: 6.33.0
app_file: app.py
pinned: false
license: mit
short_description: Does a variant-effect predictor read the variant, or recognise the gene?
---

# seqcontrol audit

Upload a CSV of variants with a gene, a label and a score. This Space reports how much
of the predictor's above-chance discrimination a score that sees **only the gene** also
reaches, and whether the predictor separates pathogenic from benign variants *within*
the same gene.

Why that matters: pathogenic and benign variants are unevenly spread across genes, so a
predictor can post a strong AUROC on a labelled set while scoring mostly by which gene a
variant sits in. The repository calls this **gene-identity leakage** and defines it
once, operationally:

> L = (AUROC_gene-prior − 0.5) / (AUROC_overall − 0.5)

bracketed by a leave-one-out gene prior (biased low) and an in-sample one (biased high).
Where a set has too few label-discordant within-gene pairs to tell the two explanations
apart, the audit reports no within-gene AUROC at all and returns `INSUFFICIENT_DATA`.
That refusal is deliberate.

No model is loaded, nothing is downloaded, and the audit runs on CPU in seconds. Your
scores are not stored or sent anywhere.

This measures predictors. It does not classify variants, makes no clinical claim, and a
card describes one predictor on one dataset — never a predictor in general.

Code, method, limitations and the fixed ClinVar variant set for comparing predictors
against each other: **https://github.com/Dar-kSun/seqcontrol**

The bundled examples are Evo 2 `evo2_1b_base` (1B parameters, the smallest Evo 2
checkpoint) scored on human mtDNA variants on a single laptop GPU. The larger Evo 2
models were not tested.
