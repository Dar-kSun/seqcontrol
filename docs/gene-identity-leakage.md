# Gene-identity leakage

The failure mode this repo names, defined once, here. Everything else — code, cards,
README — uses this name and this definition. If you want to change the definition,
change it in this file and in `seqcontrol/metrics.py`, and nowhere else.

## The short version

**Gene-identity leakage** is the part of a variant-effect predictor's discrimination
that a score knowing only *which gene the variant is in* would also get.

A labelled variant set is not a uniform sample of the genome. Some genes are
represented mainly by pathogenic variants (MT-TL1: 13 pathogenic, 0 benign in this
repo's strict tRNA set), others mainly by benign ones (MT-TT: 1 pathogenic, 5 benign).
A predictor that had learned nothing about variants but had learned which genes those
are would still rank the set well above chance. Report a whole-set AUROC and you report
that effect as if it were variant-level skill.

This is not fraud, and it is not specific to language models. It is a property of the
*pairing* of a predictor and a dataset, which is why a card from this repo is always
about one predictor **on one dataset**.

## The two measurements

Both are computed by `seqcontrol audit` and appear in every card.

### 1. The gene prior AUROC

Score each variant by the pathogenic fraction of its gene, ignoring the variant itself,
then take the AUROC of that gene-only score against the labels. Two versions, because
there is no unbiased one:

| | How each variant is scored | Bias |
|---|---|---|
| **Leave-one-variant-out** | the pathogenic fraction of its gene computed from the gene's *other* variants (and, for a variant alone in its gene, from all other variants in the set) | **low** — dropping a variant pushes its gene's rate away from its own label |
| **In-sample** | the pathogenic fraction of its gene including itself | **high** — the variant's own label is inside its score |

So the gene-only score's true AUROC is *bracketed*, not estimated:

```
AUROC_prior(leave-one-out)  ≤  truth  ≤  AUROC_prior(in-sample)
```

Report both bounds, always. A single number here would be a choice of bias. The code is
`seqcontrol.genes.gene_priors`.

### 2. The within-gene AUROC

Take every **label-discordant pair that shares a gene** — one pathogenic and one benign
variant in the same gene — and ask in what fraction of those pairs the predictor gives
the pathogenic one the higher score (ties count a half). This is a stratified
Mann–Whitney statistic; `seqcontrol.metrics.within_group_auroc` computes it.

Holding the gene fixed removes gene identity from the comparison by construction. It is
the direct measurement: 0.5 means that within a gene the predictor cannot tell the two
apart, whatever its whole-set AUROC says.

The price is power. Only pairs that are discordant *and* co-genic count, and most
labelled sets have few. Below a stated minimum this audit reports **no number at all**
(see "Refusal" below).

## The leakage index

One derived quantity, for comparing across sets. It is the share of a predictor's
above-chance discrimination that the gene-only score already reaches:

```
L = (AUROC_prior − 0.5) / (AUROC_overall − 0.5)
```

`L = 0` — the gene prior is at chance and the whole-set AUROC is about variants.
`L = 1` — a score that never sees the variant does as well as the predictor.
`L > 1` — the gene prior does *better* than the predictor; the whole-set number is not
a floor on variant-level skill, it is above one.

Rules, enforced in code:

- It is undefined when `AUROC_overall ≤ 0.5`. `metrics.leakage_index` raises rather
  than returning a number, and bootstrap resamples where the denominator falls to
  chance are **excluded and counted**, never clipped to a plausible value.
- Because the prior is bracketed, so is `L`. Two indices are reported, one per bound,
  each with a gene-cluster bootstrap interval.
- It is not clipped to [0, 1]. An interval that runs past 1, or below 0, is the
  measurement; squeezing it into a tidy range would hide the thing being measured.

## Reading the two together

The gene prior says how much of the whole-set number *could* be gene identity. The
within-gene AUROC says what is left when gene identity is taken out. Neither alone
settles it:

| Gene prior (leave-one-out) | Within-gene AUROC | What it means |
|---|---|---|
| low | interval above 0.5 | the predictor reads the variant; the headline stands |
| high | interval above 0.5 | it reads both; the headline overstates variant-level skill |
| any | interval includes 0.5 | **indeterminate** — not "no effect" |
| any | too few pairs | **insufficient data** — the set cannot separate the two |

The pre-declared bands on the leave-one-out prior, fixed in
`docs/plan-v0.2-threshold-and-gene.md` before the numbers were seen and unchanged since:

- `≥ 0.75` — **LEAKAGE_DOMINANT**: native AUROC is largely gene identity.
- `> 0.60` — **LEAKAGE_SUBSTANTIAL**: gene identity is a substantial part of the native AUROC.
- otherwise — **LEAKAGE_MINOR**: gene identity is a minor part; the headline stands as a
  statement about variants.

## Refusal below a minimum

`seqcontrol audit` reports a within-gene AUROC only when the set has at least
**100 label-discordant within-gene pairs** (`seqcontrol.audit.MIN_WITHIN_GENE_PAIRS`,
overridable with `--min-pairs`, and recorded in every card). Below that it reports the
pair count, the pairs per gene, and the verdict

> fewer than 100 within-gene pairs: this dataset cannot separate gene identity from
> variant effect

and no AUROC. A number computed from 45 pairs across 9 genes would carry an interval
wide enough to be compatible with anything; printing it invites exactly the reading it
cannot support. The repo applies this to its own headline set, which has 45 pairs.

`INSUFFICIENT_DATA` and `INDETERMINATE` are verdicts in their own right. Neither is a
failed run, and neither may be reported as resolved.

## What it is not

- **Not a verdict on a model.** It is a property of a predictor–dataset pair. The same
  predictor on a set with balanced per-gene labels can show no leakage at all.
- **Not label noise.** Leakage survives perfect labels. It comes from how the labelled
  variants are distributed over genes.
- **Not the context effect.** Leakage is about the *dataset's* gene structure; the
  context controls (`seqcontrol controls`) are about whether the *model's* score depends
  on sequence outside the gene. They can point the same way, and they are measured
  separately.
- **Not a reason to drop the whole-set AUROC.** Report both. The whole-set number is
  what a user of the predictor experiences on that set; the within-gene number is what
  the predictor knows about a variant.

## This repo's own numbers

From `results/gene_confound.json` and `results/within_gene_arm*.json`, Evo 2
`evo2_1b_base` (fp8-delayed recipe, 1,025 bp windows), −ΔL as the pathogenicity score.
Reproduce them with `seqcontrol audit` on the bundled examples (see `examples/README.md`).

| Variant set | n | Whole-set AUROC | Gene prior (LOO → in-sample) | Within-gene pairs | Within-gene AUROC |
|---|---|---|---|---|---|
| mtDNA tRNA, strict labels | 67 | 0.824 [0.724, 0.918] | 0.627 [0.306, 0.802] → 0.901 [0.770, 0.969] | 45 | **not reported** (below 100) |
| mtDNA protein-coding, strict | 241 | 0.914 [0.853, 0.965] | 0.542 [0.279, 0.629] → 0.697 [0.598, 0.759] | 893 | 0.934 [0.847, 0.978] |
| mtDNA tRNA, expanded labels | 355 | 0.743 [0.650, 0.825] | 0.693 [0.436, 0.790] → 0.834 [0.728, 0.889] | 544 | 0.789 [0.698, 0.865] |

Intervals are 95% from 2,000 bootstrap resamples **of whole genes** (not of variants):
variants in a gene share a label distribution, so resampling variants would
underestimate the uncertainty in exactly the quantity being measured. A resample with
no usable data (one class only, or no within-gene pair) is redrawn, and the mean number
of draws per resample is reported.

The headline tRNA set is the one where the question matters most and the one the data
cannot answer. That is the finding, not a gap waiting to be filled with a number.
