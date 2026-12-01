# SPEC — the control suite: from one model to a protocol

> **SUPERSEDED — do not implement from this file.** It has been replaced by `SPEC_MODEL_ACCEPTANCE.md` in this folder, which is written from the user and the evidence of demand rather than from the feature outward. The technical content below remains accurate and the replacement reuses it, but the priorities and the lead feature changed. Read the replacement.



Status: not implemented. This document is the brief.

## 0. Context for the implementing agent

Read `CLAUDE.md`, `docs/findings.md`, `docs/plan-v0.2-threshold-and-gene.md` and `docs/plan-v0.3-within-gene.md` first.

The framing in `CLAUDE.md` is load-bearing and does not change: **this is a measuring instrument for models, not a model.** It does not try to beat anything. Nothing in it is for clinical use. Generalising it to more models makes that framing more important, not less, because a card about someone else's model is a claim about their work.

Honest beats impressive. Never claim a result the code has not produced. Small commits, never backdated.

## 1. The two problems this solves

**It cannot be run.** Every result here is for `evo2_1b_base` on a single laptop GPU. Anyone wanting to use the method needs an Evo 2 install and a GPU, which is why nobody outside has. The barrier is the reason the best idea in the repo has no reach.

**It is one model deep.** The controls are general — they ask whether a score comes from the thing it claims to be reading — but the implementation is bound to one checkpoint and one variant set.

## 2. The key realisation: the strongest result needs no model at all

The gene-identity confound check is the most valuable thing in this repo. On 67 mitochondrial tRNA variants, a score that never looks at the variant, using only how often variants in its gene are pathogenic, reaches 0.627 (leave-one-out) to 0.901 (in-sample). The within-gene arm then showed the model does read the variant where the data can tell: 0.934 [0.847, 0.978] on 893 protein-coding within-gene pairs.

**Both of those computations need only three columns: variant identity, gene, label, plus whatever score the user already has.** No model, no GPU, no inference. The hardest-to-adopt feature in the repo is the only one that is actually hard to run; the best one is pure arithmetic over a table.

Split the suite accordingly.

## 3. What to build

### 3.1 Tier 1 — `seqcontrol audit`, scores-in, no model

Input: a CSV with columns for variant, gene, label, and a score from **any** model. Nothing else.

Computes:
- the model's AUROC on the set
- the **gene-prior AUROC**: the score obtained by a predictor that sees only the gene's base rate of pathogenicity, reported both leave-one-out (biased low) and in-sample (biased high), as the repo already does
- the **within-gene AUROC**, restricted to label-discordant pairs sharing a gene, with the count of such pairs
- a verdict

This runs on anyone's scores from any model in seconds on any machine. It is the adoption path.

### 3.2 Tier 2 — `seqcontrol controls`, model required

The three perturbation controls (tRNA swap, window rotation, flank shuffle) behind a **model adapter interface**: a callable that takes a sequence and returns a log-likelihood. Ship the Evo 2 adapter that exists; document the interface so other models can be plugged in. Do not implement adapters for models that have not been run.

### 3.3 The card

Both tiers emit a standard card. One page, fixed layout, carrying:
- what was run, on which model, on which variant set, with counts
- each measured quantity with its interval
- the verdict, in the repo's existing vocabulary, including **INDETERMINATE** where a pre-declared rule was not met
- the limits that apply to that specific run

The card is the shareable artefact and should be legible standing alone, without the README.

### 3.4 Naming the failure mode

The repo measures something the field has no name for. A named failure mode outlives the tool that detects it, gets used in other people's papers, and carries a citation back.

Pick one name, define it once, precisely, in `docs/`, and use it consistently everywhere: the thing where a model scores well because it recognises which gene it is reading rather than what the variant does. Candidates include *base-rate borrowing* and *gene-identity leakage*. The definition must be operational, in terms of the gene-prior AUROC and the within-gene AUROC, so that two people computing it agree.

### 3.5 Published cards

Once Tier 1 is solid, publish cards for models actually run. Each card is its own artefact. **Only publish cards for runs that happened in this repo.** No inferred cards, no cards from other people's reported numbers.

A comparison table ranking models by context-dependence rather than accuracy is a legitimate output, but only with intervals attached and only over models actually run here.

## 4. Honesty constraints

1. **Measuring instrument, not a model.** Every card repeats this.
2. **Not for clinical use.** On every card.
3. **A card is about a model on a dataset**, never about a model in general. The variant set, its size and its label provenance go on the card.
4. **Intervals always.** The CDI is a ratio with a small, noisy denominator; its interval is wide for a structural reason and must never be dropped. A single-number ranking without intervals is prohibited.
5. **INDETERMINATE stays indeterminate.** The threshold result is indeterminate by the repo's own pre-declared rule (0.697 against a 0.70 bar). No downstream feature may present it as resolved, and the card vocabulary must make indeterminate a first-class verdict rather than a failure state.
6. **Small-n refusal.** Below a stated minimum of label-discordant within-gene pairs, `audit` reports that the data cannot separate the two explanations rather than returning a number. This is the repo's own finding applied to its users.
7. **No claim about any model not run here.**

## 5. Acceptance criteria

- `seqcontrol audit` runs with no GPU, no model and no Evo 2 install, on a CSV, in seconds. This is the single most important criterion in this document.
- A bundled example CSV reproduces the published gene-prior and within-gene numbers exactly.
- The adapter interface is documented and the Evo 2 adapter conforms to it.
- Cards render identically for Tier 1 and Tier 2, with the absent sections marked "not run" rather than omitted.
- The small-n refusal path is tested.
- Existing numbers and verdicts are unchanged.

## 6. What not to do

- Do not let Tier 1 depend on anything heavy. A numpy-and-pandas install is the ceiling.
- Do not rank models on a single number.
- Do not publish a card for a model that has not been run here.
- Do not soften the indeterminate verdict anywhere.
- Do not let the suite drift into predicting variant effects. It measures; it does not score.
