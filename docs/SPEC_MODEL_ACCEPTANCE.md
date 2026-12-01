# SPEC — the acceptance test: an audit a clinical lab can file

Status: implemented, 2026-12-01. Tier 1 is `seqcontrol audit` (`seqcontrol/audit.py`), the card is `seqcontrol/card.py`, the re-audit is `seqcontrol reaudit`, the named failure mode is `docs/gene-identity-leakage.md`, the adapter interface is `docs/adapters.md`, the bundled examples are in `examples/`, and the acceptance criteria of §6 are tested in `tests/test_audit.py`. This document replaces `SPEC_CONTROL_SUITE.md` as the lead brief; the model-agnostic suite described there becomes the engine.

## 0. Context for the implementing agent

Read `CLAUDE.md`, `docs/findings.md`, `docs/plan-v0.2-threshold-and-gene.md` and `docs/plan-v0.3-within-gene.md` first.

The framing in `CLAUDE.md` is load-bearing and does not change: **this is a measuring instrument for models, not a model.** It does not try to beat anything, and nothing in it is for clinical decision-making. Producing a document that a clinical laboratory files makes that boundary more important, not less: the tool characterises a predictor, it never classifies a variant.

Honest beats impressive. Never claim a result the code has not produced.

## 1. Evidence that this is wanted

The obligation here is the strongest kind: somebody is already required to produce this documentation and currently has no standard way to do it.

- In clinical practice under the ACMG/AMP framework, in-silico predictions carry supporting-level evidence codes (PP3/BP4), while strong functional codes (PS3/BS3) require validated experimental assays, and conflating the tiers "risks miscalibrating clinical confidence." (https://arxiv.org/pdf/2608.30912)
- A long-standing evaluation of in-silico algorithms for ACMG/AMP use notes that "different testing laboratories use distinct combinations of in silico algorithms for variant interpretation and are often used **without additional calibration**." (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5704597/)
- Differences in how laboratories apply these criteria are "a major contributor to variant interpretation discordance among clinical laboratories." (https://www.biorxiv.org/content/10.1101/709428.full.pdf)
- A November 2026 review of AI-assisted variant interpretation frames the open requirements as "calibration and incorporation into ACMG/AMP-based interpretation, and the validation, evidence traceability, interoperability and expert review required for clinical use." (https://link.springer.com/article/10.1186/s13578-026-01649-1)

Read together: predictors are mandated as supporting evidence, are used uncalibrated, vary between laboratories, and calibration plus evidence traceability are the named open requirements. **A standard characterisation report is the missing document.**

## 2. The user, their day, the friction

**The user.** A bioinformatician or variant scientist at a clinical laboratory or diagnostics company.

**Their day.** Variants in, classifications out, under a framework where every piece of evidence must be justified and the work is audited.

**The friction.** *A vendor or my director wants us to use this model's scores as supporting evidence. How do I establish whether to trust it in the genes we actually report on, and what do I file to show that I checked?* Today: read the benchmark paper, shrug, proceed.

**The adjacent user, with money and a shorter sales cycle.** Someone running technical diligence on a company whose pitch is model accuracy, asking how much of that accuracy is the model.

## 3. The artifact

1. **Declared position:** run this before you put a predictor into a pipeline, and again when the checkpoint changes.
2. **A verdict, not a number.** Including **INDETERMINATE** as a first-class verdict, not a failure state.
3. **One self-contained file**, structured to be filed as validation documentation.

## 4. What to build

### 4.1 Tier 1: `seqcontrol audit` — scores in, no model, no GPU

**This is the adoption path and the most important item in this document.**

The repo's strongest result needs no model at all. The gene-prior check and the within-gene arm require only variant, gene, label, and a score the user already has. No inference, no GPU, no Evo 2 install, no heavy dependency: numpy and pandas is the ceiling.

Computes and reports:
- the predictor's AUROC on the submitted set
- the **gene-prior AUROC**, from a predictor seeing only each gene's base rate of pathogenicity, leave-one-out (biased low) and in-sample (biased high)
- the **within-gene AUROC**, over label-discordant pairs sharing a gene, with the pair count
- calibration of the submitted scores against observed rates, since the literature above names uncalibrated use as the live problem
- a verdict per section

Runs on anyone's scores from any predictor in seconds on any machine.

### 4.2 Scoping to the genes a laboratory actually reports

A laboratory does not care about the genome; it cares about its panel. Accept a gene list and report per panel as well as overall, because "this predictor is trustworthy in these genes and not those" is the sentence they need and cannot currently write.

### 4.3 Tier 2: `seqcontrol controls` — model required

The three perturbation controls behind a **model adapter interface**: a callable taking a sequence and returning a log-likelihood. Ship the Evo 2 adapter that exists and document the interface. Users supply their own model endpoint or key; this repo hosts no weights and ships no adapters for models nobody has run here.

### 4.4 The card

One page, fixed layout, both tiers: what was run, on which predictor, on which variant set, with counts; every quantity with its interval; the verdict; the limits for that run; and a version and timestamp, because a filed document needs provenance.

### 4.5 Name the failure mode

The repo measures something with no accepted name. A named failure mode outlives its tool, is reused in other people's writing, and carries a citation back.

Choose one name, define it once and operationally in `docs/` in terms of the gene-prior and within-gene AUROCs, so two people computing it agree, and use it everywhere.

### 4.6 Re-audit on version change

Vendors update checkpoints. A command that re-runs a stored audit configuration and reports the delta turns a one-off into something with a reason to exist next quarter.

## 5. Honesty constraints

1. **Measuring instrument, not a model.** On every card.
2. **Not for clinical decision-making.** On every card. The tool characterises a predictor; it never classifies a variant and never outputs anything resembling a classification.
3. **A card is about a predictor on a dataset**, never about a predictor in general. Variant set, size and label provenance go on the card.
4. **Intervals always.** The CDI is a ratio with a small, noisy denominator and its interval is wide for a structural reason. Single-number rankings without intervals are prohibited.
5. **INDETERMINATE stays indeterminate.** The threshold result is indeterminate by the repo's own pre-declared rule, 0.697 against a 0.70 bar. Nothing downstream may present it as resolved.
6. **Small-n refusal.** Below a stated minimum of label-discordant within-gene pairs, report that the data cannot separate the explanations rather than returning a number. This is the repo's own finding applied to its users.
7. **No claim about any model not run here.**
8. **Do not imply regulatory sufficiency.** The report is evidence a laboratory may use in its own validation; it is not a certification and must not read like one.

## 6. Acceptance criteria

- `seqcontrol audit` runs with no GPU, no model and no Evo 2 install, on a CSV, in seconds. **This is the single most important criterion in this document.**
- A bundled example CSV reproduces the published gene-prior and within-gene numbers exactly.
- Panel-scoped reporting works from a supplied gene list.
- The adapter interface is documented and the Evo 2 adapter conforms.
- Cards render identically for both tiers, with absent sections marked "not run" rather than omitted.
- Cards carry version and timestamp.
- Small-n refusal is tested.
- Existing numbers and verdicts unchanged.

## 7. What not to do

- Do not let Tier 1 acquire a heavy dependency.
- Do not rank models on a single number.
- Do not publish a card for a model not run here.
- Do not soften the indeterminate verdict anywhere.
- Do not let the suite drift into predicting variant effects, or into anything that could be read as a classification.
- Do not describe any output as validating a predictor for clinical use.
