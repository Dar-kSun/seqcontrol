"""Tier 1 of the acceptance test: scores in, no model, no GPU.

Everything here works from a table of variants with a gene, a label and whatever score
the user's predictor produced. Nothing is downloaded, no model is loaded and the only
third-party import is numpy, so this runs anywhere in seconds. See
docs/gene-identity-leakage.md for the definitions and docs/SPEC_MODEL_ACCEPTANCE.md for
why this is the part that matters.

The audit characterises a predictor on a dataset. It never classifies a variant.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import platform
from collections import Counter
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from seqcontrol import __version__, metrics
from seqcontrol.genes import both_classes, gene_priors, has_pairs

N_BOOT = 2000
SEED = 0

# Below this many label-discordant within-gene pairs the audit refuses to report a
# within-gene AUROC. 100 is the bar the repo set for itself in
# docs/plan-v0.2-threshold-and-gene.md, and its own strict tRNA set (45 pairs) fails it.
MIN_WITHIN_GENE_PAIRS = 100

# How many equal-count bins the calibration section uses when the data allow it.
N_CALIBRATION_BINS = 10

PATHOGENIC_WORDS = {"1", "pathogenic", "likely_pathogenic", "likely pathogenic", "p", "lp", "true"}
BENIGN_WORDS = {"0", "benign", "likely_benign", "likely benign", "b", "lb", "false"}

DIRECTIONS = ("higher-is-pathogenic", "lower-is-pathogenic")


# --------------------------------------------------------------------------- verdicts


@dataclass(frozen=True)
class Verdict:
    """A section's conclusion. INDETERMINATE and INSUFFICIENT_DATA are verdicts, not failures."""

    code: str
    text: str

    def as_dict(self) -> dict:
        return {"code": self.code, "text": self.text}

    def __str__(self) -> str:
        return f"{self.code}: {self.text}"


def gene_prior_verdict(auroc_leave_one_out: float) -> Verdict:
    """The pre-declared bands from docs/plan-v0.2-threshold-and-gene.md, wording unchanged."""
    if auroc_leave_one_out >= 0.75:
        return Verdict("LEAKAGE_DOMINANT", "native AUROC is largely gene identity")
    if auroc_leave_one_out > 0.60:
        return Verdict(
            "LEAKAGE_SUBSTANTIAL", "gene identity is a substantial part of the native AUROC"
        )
    return Verdict(
        "LEAKAGE_MINOR",
        "gene identity is a minor part; the headline stands as a statement about variants",
    )


def within_gene_verdict(n_pairs: int, auroc: dict | None, min_pairs: int) -> Verdict:
    if auroc is None:
        return Verdict(
            "INSUFFICIENT_DATA",
            f"fewer than {min_pairs} within-gene pairs: this dataset cannot separate "
            "gene identity from variant effect",
        )
    lo, hi = auroc["ci95"]
    if lo > 0.5:
        return Verdict(
            "WITHIN_GENE_SIGNAL",
            "the predictor separates pathogenic from benign variants within the same gene",
        )
    if hi <= 0.5:
        return Verdict(
            "INVERTED", "within genes the predictor ranks benign above pathogenic variants"
        )
    return Verdict(
        "INDETERMINATE",
        "the interval includes chance: no evidence of within-gene discrimination at this size",
    )


def overall_verdict(gene_prior: Verdict | None, within: Verdict | None) -> Verdict:
    """One verdict for the run, composed from the two sections that carry pre-declared rules."""
    if gene_prior is None or within is None:
        return Verdict(
            "INSUFFICIENT_DATA", "the submitted set does not support the gene-identity analyses"
        )
    if within.code == "INSUFFICIENT_DATA":
        return Verdict(
            "INSUFFICIENT_DATA",
            "this variant set cannot separate what the predictor reads in the variant from "
            "the base rate of its gene; audit it on a set with more label-discordant "
            "within-gene pairs before relying on the scores",
        )
    if within.code == "INVERTED":
        return Verdict("INVERTED", "within genes the predictor's ranking runs the wrong way")
    if within.code == "INDETERMINATE":
        return Verdict(
            "INDETERMINATE",
            "within-gene discrimination is not distinguishable from chance on this set, so "
            "how much of the whole-set AUROC is the variant rather than its gene is unresolved",
        )
    if gene_prior.code == "LEAKAGE_MINOR":
        return Verdict(
            "READS_THE_VARIANT",
            "the predictor discriminates within genes and a gene-only score does not come "
            "close to its whole-set AUROC",
        )
    return Verdict(
        "READS_BOTH",
        "the predictor discriminates within genes, but a score that sees only the gene reaches "
        "a substantial part of its whole-set AUROC: the whole-set number overstates what it "
        "knows about a variant",
    )


# ------------------------------------------------------------------------ the score table


@dataclass(frozen=True)
class ScoreTable:
    """Variants with a gene, a 0/1 label and a pathogenicity score (higher = pathogenic)."""

    variant: np.ndarray
    gene: np.ndarray
    label: np.ndarray
    score: np.ndarray
    source: str = "<memory>"
    sha256: str = ""
    direction: str = DIRECTIONS[0]
    skipped: dict[str, int] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.label)

    def subset(self, mask) -> ScoreTable:
        m = np.asarray(mask, dtype=bool)
        return ScoreTable(
            self.variant[m], self.gene[m], self.label[m], self.score[m],
            self.source, self.sha256, self.direction, self.skipped,
        )  # fmt: skip

    def counts(self) -> dict:
        y, g = self.label, self.gene
        _, n_pos, n_neg = metrics.group_class_counts(y, g)
        both = int(((n_pos > 0) & (n_neg > 0)).sum())
        return {
            "n_variants": int(len(y)),
            "n_pathogenic": int(y.sum()),
            "n_benign": int(len(y) - y.sum()),
            "n_genes": int(len(np.unique(g))),
            "n_genes_with_both_classes": int(both),
            "base_rate_pathogenic": float(y.mean()) if len(y) else 0.0,
        }


def _label_value(raw: str) -> int | None:
    v = raw.strip().lower()
    if v in PATHOGENIC_WORDS:
        return 1
    if v in BENIGN_WORDS:
        return 0
    return None


def read_scores(
    path: str | Path,
    score_column: str = "score",
    label_column: str = "label",
    gene_column: str = "gene",
    direction: str = DIRECTIONS[0],
) -> ScoreTable:
    """Read a CSV of variants into a ScoreTable, reporting what it had to skip.

    Required columns: gene, label and score (rename with the arguments). A variant
    identifier comes from a variant/id column if there is one, else from chrom/pos/ref/alt,
    else from the row number. Unlabelled rows, rows with no gene and rows with a
    non-numeric score are dropped and counted: an audit says what it left out.
    """
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}, not {direction!r}")
    path = Path(path)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        missing = [c for c in (gene_column, label_column, score_column) if c not in header]
        if missing:
            raise ValueError(
                f"{path.name} is missing the column(s) {', '.join(missing)}; it has "
                f"{', '.join(header) or 'no header'}. Name the right ones with "
                "--gene-column / --label-column / --score-column."
            )
        id_col = next((c for c in ("variant", "id", "variant_id") if c in header), None)
        coords = [c for c in ("chrom", "pos", "ref", "alt") if c in header]
        ids, genes, labels, scores = [], [], [], []
        skipped: Counter = Counter()
        for n, row in enumerate(reader, start=1):
            gene = (row.get(gene_column) or "").strip()
            label = _label_value(row.get(label_column) or "")
            try:
                score = float((row.get(score_column) or "").strip())
            except ValueError:
                score = float("nan")
            if not gene:
                skipped["no gene"] += 1
            elif label is None:
                skipped["no usable label"] += 1
            elif not np.isfinite(score):
                skipped["no finite score"] += 1
            else:
                if id_col:
                    ids.append((row[id_col] or f"row{n}").strip())
                elif len(coords) == 4:
                    ids.append("-".join((row[c] or "").strip() for c in coords))
                else:
                    ids.append(f"row{n}")
                genes.append(gene)
                labels.append(label)
                scores.append(score)
    if not labels:
        raise ValueError(f"{path.name} has no usable rows (skipped: {dict(skipped) or 'none'})")
    s = np.array(scores, dtype=float)
    return ScoreTable(
        variant=np.array(ids, dtype=object),
        gene=np.array(genes, dtype=object),
        label=np.array(labels, dtype=int),
        score=s if direction == DIRECTIONS[0] else -s,
        source=path.name,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        direction=direction,
        skipped=dict(skipped),
    )


def read_gene_list(path: str | Path) -> list[str]:
    """One gene symbol per line; blank lines and # comments ignored, order kept."""
    out, seen = [], set()
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        name = line.split("#", 1)[0].strip()
        if name and name not in seen:
            seen.add(name)
            out.append(name)
    return out


# --------------------------------------------------------------------------- sections


def _estimate(
    stat: Callable[[np.ndarray, np.ndarray], float], genes, accept, n_boot: int, seed: int
) -> dict:
    """A gene-cluster bootstrap estimate as a plain dict, with the mean draws recorded.

    Intervals come from resampling whole genes, not variants, because variants in one gene
    are not independent observations (docs/plan-v0.2-threshold-and-gene.md).
    """
    est, draws = metrics.cluster_bootstrap(stat, genes, accept, n_boot, seed)
    return {**est.as_dict(), "mean_draws_per_resample": draws}


def _ratio_estimate(
    numerator: Callable[[np.ndarray, np.ndarray], float],
    denominator: Callable[[np.ndarray, np.ndarray], float],
    genes,
    accept,
    n_boot: int,
    seed: int,
) -> dict:
    """Interval for (numerator - 0.5) / (denominator - 0.5) over gene-cluster resamples.

    Resamples where the denominator is at or below chance leave the ratio undefined; they
    are excluded and counted rather than clipped.
    """
    values, undefined = [], 0
    for r in metrics.cluster_resamples(genes, accept, n_boot, seed):
        den = denominator(r.idx, r.groups)
        if den <= 0.5:
            undefined += 1
            continue
        values.append(metrics.leakage_index(den, numerator(r.idx, r.groups)))
    all_idx = np.arange(len(genes))
    point_den = denominator(all_idx, genes)
    if point_den <= 0.5 or not values:
        return {
            "value": None,
            "ci95": [None, None],
            "n_boot": len(values),
            "resamples_undefined": undefined,
            "note": "undefined: the predictor is at or below chance on this set",
        }
    lo, hi = np.percentile(values, [2.5, 97.5])
    return {
        "value": metrics.leakage_index(point_den, numerator(all_idx, genes)),
        "ci95": [float(lo), float(hi)],
        "n_boot": len(values),
        "resamples_undefined": undefined,
    }


def discrimination_section(t: ScoreTable, n_boot: int = N_BOOT, seed: int = SEED) -> dict | None:
    """The submitted predictor's AUROC and AUPRC, with gene-cluster intervals."""
    y, s, g = t.label, t.score, t.gene
    if not 0 < y.sum() < len(y):
        return None
    accept = both_classes(y)
    return {
        **t.counts(),
        "auroc": _estimate(lambda i, _g: metrics.auroc(y[i], s[i]), g, accept, n_boot, seed),
        "auprc": _estimate(lambda i, _g: metrics.auprc(y[i], s[i]), g, accept, n_boot, seed),
        "auprc_no_skill": float(y.mean()),
        "interval": f"95%, {n_boot} bootstrap resamples of whole genes",
    }


def gene_prior_section(t: ScoreTable, n_boot: int = N_BOOT, seed: int = SEED) -> dict | None:
    """Gene-identity leakage: what a score that sees only the gene already achieves.

    Both priors ignore the variant itself. Leave-one-variant-out is biased low (removing a
    variant pushes its gene's rate away from its own label); in-sample is biased high (the
    gene's rate includes the variant). The truth is bracketed, not estimated.
    """
    y, s, g = t.label, t.score, t.gene
    if not 0 < y.sum() < len(y) or len(np.unique(g)) < 2:
        return None
    accept = both_classes(y)

    def prior_auroc(which: str):
        def stat(idx, grp):
            lovo, insample = gene_priors(y[idx], grp)
            return metrics.auroc(y[idx], lovo if which == "lovo" else insample)

        return stat

    def model_auroc(idx, _grp):
        return metrics.auroc(y[idx], s[idx])

    out = {
        "gene_prior_auroc_leave_one_variant_out": _estimate(
            prior_auroc("lovo"), g, accept, n_boot, seed
        ),
        "gene_prior_auroc_in_sample_upper_bound": _estimate(
            prior_auroc("insample"), g, accept, n_boot, seed
        ),
        "leakage_index_leave_one_variant_out": _ratio_estimate(
            prior_auroc("lovo"), model_auroc, g, accept, n_boot, seed
        ),
        "leakage_index_in_sample_upper_bound": _ratio_estimate(
            prior_auroc("insample"), model_auroc, g, accept, n_boot, seed
        ),
        "definition": "docs/gene-identity-leakage.md",
        "rule": "pre-declared bands on the leave-one-out prior AUROC: >= 0.75 dominant, "
        "> 0.60 substantial, otherwise minor (docs/plan-v0.2-threshold-and-gene.md)",
    }
    out["verdict"] = gene_prior_verdict(
        out["gene_prior_auroc_leave_one_variant_out"]["value"]
    ).as_dict()
    return out


def within_gene_section(
    t: ScoreTable,
    n_boot: int = N_BOOT,
    seed: int = SEED,
    min_pairs: int = MIN_WITHIN_GENE_PAIRS,
) -> dict:
    """AUROC over label-discordant pairs that share a gene, or a refusal if there are few.

    Holding the gene fixed takes gene identity out of the comparison. Below `min_pairs`
    discordant pairs no AUROC is reported at all: the honest answer is that the data cannot
    separate the two explanations, which is what this repo found about its own tRNA set.
    """
    y, s, g = t.label, t.score, t.gene
    names, n_pos, n_neg = metrics.group_class_counts(y, g)
    pairs_by_gene = {str(k): int(v) for k, v in zip(names, n_pos * n_neg, strict=True)}
    n_pairs = sum(pairs_by_gene.values())
    out = {
        "within_gene_pairs": n_pairs,
        "pairs_by_gene": {k: v for k, v in pairs_by_gene.items() if v},
        "total_pathogenic_benign_pairs": int(y.sum() * (len(y) - y.sum())),
        "minimum_pairs_required": min_pairs,
        "within_gene_auroc": None,
    }
    if n_pairs >= min_pairs:
        out["within_gene_auroc"] = _estimate(
            lambda i, grp: metrics.within_group_auroc(y[i], s[i], grp),
            g, has_pairs(y), n_boot, seed,
        )  # fmt: skip
        # Every leave-one-gene-out value comes from the per-gene wins and pairs in one
        # pass. Recomputing the statistic once per gene cost O(genes^2 x variants), which
        # on the ClinVar bench (6,836 genes) did not finish.
        dropped_names, dropped_aurocs = metrics.within_group_auroc_dropping_each(y, s, g)
        overall = out["within_gene_auroc"]["value"]
        out["within_gene_auroc_change_when_gene_dropped"] = {
            str(k): float(a - overall)
            for k, a in zip(dropped_names, dropped_aurocs, strict=True)
            if np.isfinite(a)
        }
    out["verdict"] = within_gene_verdict(n_pairs, out["within_gene_auroc"], min_pairs).as_dict()
    return out


def calibration_section(t: ScoreTable, n_bins: int = N_CALIBRATION_BINS) -> dict | None:
    """Observed pathogenic rate against the submitted scores, in equal-count bins.

    The literature names uncalibrated use as the live problem, so this is reported even
    though most predictors emit no probability. When the scores are not probabilities only
    the ordering of the bins can be read; expected against observed is reported only when
    every score lies in [0, 1].
    """
    y, s = t.label, t.score
    if len(y) < 4 or not 0 < y.sum() < len(y):
        return None
    n_bins = max(2, min(n_bins, len(y) // 2))
    probability_scale = bool(np.all((s >= 0) & (s <= 1)))
    order = np.argsort(s, kind="mergesort")
    bins = []
    for i, idx in enumerate(np.array_split(order, n_bins)):
        k, n = int(y[idx].sum()), len(idx)
        lo, hi = metrics.wilson_interval(k, n)
        bins.append({
            "bin": i + 1,
            "n": n,
            "score_min": float(s[idx].min()),
            "score_max": float(s[idx].max()),
            "mean_score": float(s[idx].mean()),
            "n_pathogenic": k,
            "observed_rate": k / n,
            "observed_rate_ci95": [lo, hi],
        })  # fmt: skip
    rates = np.array([b["observed_rate"] for b in bins])
    out = {
        "n_bins": n_bins,
        "binning": "equal-count bins of the submitted score, lowest first; tied scores may "
        "fall either side of a bin edge",
        "base_rate_pathogenic": float(y.mean()),
        "bins": bins,
        "rate_lowest_bin": float(rates[0]),
        "rate_highest_bin": float(rates[-1]),
        "adjacent_bins_out_of_order": int(np.sum(np.diff(rates) < 0)),
        "spearman_bin_vs_observed_rate": metrics.spearman(np.arange(n_bins), rates),
        "probability_scale": probability_scale,
    }
    if probability_scale:
        expected = np.array([b["mean_score"] for b in bins])
        weights = np.array([b["n"] for b in bins], dtype=float) / len(y)
        out["expected_calibration_error"] = float(np.sum(weights * np.abs(expected - rates)))
        out["largest_bin_gap"] = float(np.max(np.abs(expected - rates)))
        out["verdict"] = Verdict(
            "DESCRIPTIVE",
            "scores lie in [0, 1] and are read as probabilities; expected and observed rates "
            "are reported per bin under no pre-declared rule",
        ).as_dict()
    else:
        out["verdict"] = Verdict(
            "NOT_APPLICABLE",
            "the submitted scores are not on a probability scale, so only the ordering of the "
            "bins is assessed; a laboratory must fit and validate its own score-to-probability "
            "mapping on its own cohort",
        ).as_dict()
    out["note"] = (
        f"Observed rates are rates within this variant set ({y.mean():.1%} pathogenic overall), "
        "which is a property of how the set was assembled and not a clinical prevalence"
    )
    return out


# ----------------------------------------------------------------------------- the audit


def audit_sections(
    t: ScoreTable,
    n_boot: int = N_BOOT,
    seed: int = SEED,
    min_pairs: int = MIN_WITHIN_GENE_PAIRS,
    n_bins: int = N_CALIBRATION_BINS,
) -> dict:
    """The four Tier 1 sections for one set of variants, plus one verdict over them."""
    disc = discrimination_section(t, n_boot, seed)
    prior = gene_prior_section(t, n_boot, seed) if disc else None
    within = within_gene_section(t, n_boot, seed, min_pairs) if disc else None
    sections = {
        "counts": t.counts(),
        "discrimination": disc,
        "gene_identity_leakage": prior,
        "within_gene": within,
        "calibration": calibration_section(t, n_bins),
    }
    if disc is None:
        sections["verdict"] = Verdict(
            "INSUFFICIENT_DATA",
            "the submitted set does not contain both pathogenic and benign variants",
        ).as_dict()
        return sections
    prior_v = Verdict(**prior["verdict"]) if prior else None
    within_v = Verdict(**within["verdict"]) if within else None
    sections["verdict"] = overall_verdict(prior_v, within_v).as_dict()
    return sections


def audit(
    t: ScoreTable,
    predictor: str = "unnamed predictor",
    variant_set: str = "unnamed variant set",
    label_source: str = "not stated",
    panels: dict[str, Iterable[str]] | None = None,
    n_boot: int = N_BOOT,
    seed: int = SEED,
    min_pairs: int = MIN_WITHIN_GENE_PAIRS,
    n_bins: int = N_CALIBRATION_BINS,
) -> dict:
    """A full Tier 1 audit: overall, then once per panel of genes.

    `predictor`, `variant_set` and `label_source` are recorded verbatim. They are the
    user's claims about their own inputs, not something this code can check, and the card
    says so: a card is about one predictor on one dataset, never about a predictor.
    """
    result = {
        "seqcontrol_version": __version__,
        "tier": 1,
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "predictor": predictor,
        "variant_set": variant_set,
        "label_source": label_source,
        "scores": {
            "file": t.source,
            "sha256": t.sha256,
            "score_direction": t.direction,
            "rows_used": len(t),
            "rows_skipped": t.skipped,
        },
        "settings": {
            "n_boot": n_boot,
            "seed": seed,
            "minimum_within_gene_pairs": min_pairs,
            "calibration_bins": n_bins,
        },
        "overall": audit_sections(t, n_boot, seed, min_pairs, n_bins),
        "panels": {},
        "controls": None,
        "versions": {"python": platform.python_version(), "numpy": np.__version__},
    }
    for name, wanted in (panels or {}).items():
        wanted = list(dict.fromkeys(str(w) for w in wanted))
        mask = np.isin(t.gene.astype(str), wanted)
        present = sorted(set(t.gene.astype(str)[mask]))
        panel = {
            "genes_requested": len(wanted),
            "genes_found_in_scores": present,
            "genes_not_in_scores": [g for g in wanted if g not in set(present)],
        }
        if mask.any():
            panel.update(audit_sections(t.subset(mask), n_boot, seed, min_pairs, n_bins))
        else:
            panel.update({
                "counts": {"n_variants": 0, "n_pathogenic": 0, "n_benign": 0, "n_genes": 0},
                "discrimination": None,
                "gene_identity_leakage": None,
                "within_gene": None,
                "calibration": None,
                "verdict": Verdict(
                    "INSUFFICIENT_DATA", "no scored variant falls in this panel's genes"
                ).as_dict(),
            })  # fmt: skip
        result["panels"][name] = panel
    return result


# ------------------------------------------------------------------- re-audit on change


def _paired_delta(
    before: Callable[[np.ndarray, np.ndarray], float],
    after: Callable[[np.ndarray, np.ndarray], float],
    genes,
    accept,
    n_boot: int,
    seed: int,
) -> dict:
    """after - before, with an interval from gene-cluster resamples used for both.

    Pairing matters: the two predictors are compared on the same resampled variants, so
    the interval is about the difference, not the sum of two independent intervals.
    """
    values = []
    for r in metrics.cluster_resamples(genes, accept, n_boot, seed):
        values.append(after(r.idx, r.groups) - before(r.idx, r.groups))
    all_idx = np.arange(len(genes))
    lo, hi = np.percentile(values, [2.5, 97.5])
    return {
        "value": after(all_idx, genes) - before(all_idx, genes),
        "ci95": [float(lo), float(hi)],
        "n_boot": n_boot,
    }


def compare(
    before: ScoreTable,
    after: ScoreTable,
    n_boot: int = N_BOOT,
    seed: int = SEED,
    min_pairs: int = MIN_WITHIN_GENE_PAIRS,
) -> dict:
    """What changed between two sets of scores for the same variants.

    When both tables cover exactly the same variants, every delta gets a paired interval
    over gene-cluster resamples. When they do not, the overlap is used and the deltas are
    reported as point differences with no interval, because the two runs are then not
    measured on the same thing.
    """
    i_before = {v: i for i, v in enumerate(before.variant)}
    i_after = {v: i for i, v in enumerate(after.variant)}
    shared = [v for v in before.variant if v in i_after]
    identical = len(shared) == len(before) == len(after)
    out = {
        "paired": identical,
        "n_variants_before": len(before),
        "n_variants_after": len(after),
        "n_variants_shared": len(shared),
        "only_before": [str(v) for v in before.variant if v not in i_after][:20],
        "only_after": [str(v) for v in after.variant if v not in i_before][:20],
        "note": "the gene prior does not depend on the scores, so it moves only if the "
        "variant set changed",
    }
    if not shared:
        out["error"] = "the two score tables share no variant: there is nothing to compare"
        return out
    ib = np.array([i_before[v] for v in shared])
    ia = np.array([i_after[v] for v in shared])
    y, g = before.label[ib], before.gene[ib]
    if not np.array_equal(y, after.label[ia]) or not np.array_equal(g, after.gene[ia]):
        out["error"] = "the shared variants carry different labels or genes in the two files"
        return out
    s_before, s_after = before.score[ib], after.score[ia]
    if not 0 < y.sum() < len(y):
        out["error"] = "the shared variants do not contain both labels"
        return out

    def auroc_of(s):
        return lambda idx, _grp: metrics.auroc(y[idx], s[idx])

    def within_of(s):
        return lambda idx, grp: metrics.within_group_auroc(y[idx], s[idx], grp)

    if identical:
        out["auroc_delta"] = _paired_delta(
            auroc_of(s_before), auroc_of(s_after), g, both_classes(y), n_boot, seed
        )
    else:
        out["auroc_delta"] = {
            "value": metrics.auroc(y, s_after) - metrics.auroc(y, s_before),
            "ci95": [None, None],
            "note": "no interval: the two runs do not cover the same variants",
        }
    n_pairs = metrics.within_group_pairs(y, g)
    out["within_gene_pairs"] = n_pairs
    if n_pairs < min_pairs:
        out["within_gene_auroc_delta"] = {
            "value": None,
            "ci95": [None, None],
            "note": f"fewer than {min_pairs} within-gene pairs on the shared variants: "
            "no within-gene number is reported, so none is compared",
        }
    elif identical:
        out["within_gene_auroc_delta"] = _paired_delta(
            within_of(s_before), within_of(s_after), g, has_pairs(y), n_boot, seed
        )
    else:
        out["within_gene_auroc_delta"] = {
            "value": metrics.within_group_auroc(y, s_after, g)
            - metrics.within_group_auroc(y, s_before, g),
            "ci95": [None, None],
            "note": "no interval: the two runs do not cover the same variants",
        }
    return out
