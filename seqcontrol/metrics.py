"""Metrics, defined once and reused everywhere.

Convention: `labels` are 1 for pathogenic and 0 for benign; `scores` are higher for
"more likely pathogenic". For Evo 2 that means the negated variant score, -(ΔL),
because a damaging variant makes the sequence less probable.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from dataclasses import dataclass

import numpy as np


def _check(labels, scores) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(labels, dtype=int)
    s = np.asarray(scores, dtype=float)
    if y.shape != s.shape or y.ndim != 1:
        raise ValueError("labels and scores must be 1-D arrays of the same length")
    if not set(np.unique(y)) <= {0, 1}:
        raise ValueError("labels must be 0 or 1")
    if not np.all(np.isfinite(s)):
        raise ValueError("scores must be finite")
    return y, s


def _ranks(x: np.ndarray) -> np.ndarray:
    """1-based ranks; tied values share their average rank.

    A run of tied values spanning sorted positions i..j all take rank (i + j)/2 + 1. The
    runs are found by comparing neighbours rather than walked in Python: this is called
    once per bootstrap resample, so a loop over the variants here set the cost of every
    interval in an audit.
    """
    n = len(x)
    if n == 0:
        return np.empty(0)
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    new_run = np.ones(n, dtype=bool)
    new_run[1:] = xs[1:] != xs[:-1]
    start = np.flatnonzero(new_run)
    end = np.r_[start[1:], n] - 1  # last sorted position of each run of ties
    ranks = np.empty(n)
    ranks[order] = ((start + end) / 2 + 1)[np.cumsum(new_run) - 1]
    return ranks


def auroc(labels, scores) -> float:
    """Area under the ROC curve: P(random pathogenic scores above random benign), ties = 1/2."""
    y, s = _check(labels, scores)
    n_pos, n_neg = int(y.sum()), int((1 - y).sum())
    if n_pos == 0 or n_neg == 0:
        raise ValueError("AUROC needs both classes")
    r = _ranks(s)
    return float((r[y == 1].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def auprc(labels, scores) -> float:
    """Average precision: sum over distinct thresholds of precision x recall gained.

    The no-skill baseline is the fraction of pathogenic variants, not 0.5.
    """
    y, s = _check(labels, scores)
    n_pos = int(y.sum())
    if n_pos == 0:
        raise ValueError("AUPRC needs at least one pathogenic variant")
    order = np.argsort(-s, kind="mergesort")
    s, y = s[order], y[order]
    last_of_tie = np.r_[np.diff(s) != 0, True]  # evaluate only once all tied scores are in
    tp = np.cumsum(y)[last_of_tie]
    k = np.arange(1, len(y) + 1)[last_of_tie]
    recall_gain = np.diff(np.r_[0, tp]) / n_pos
    return float(np.sum(recall_gain * tp / k))


def spearman(a, b) -> float:
    """Spearman rank correlation, with average ranks for ties."""
    ra, rb = _ranks(np.asarray(a, float)), _ranks(np.asarray(b, float))
    return float(np.corrcoef(ra, rb)[0, 1])


def cdi(auroc_native: float, auroc_control: float) -> float:
    """Context-dependence index: the share of above-chance AUROC lost under a control.

    CDI = (AUROC_native - AUROC_control) / (AUROC_native - 0.5)
    Near 1: essentially all signal was context. Near 0: the model reads the sequence.
    Undefined when the native AUROC is at chance.
    """
    if auroc_native <= 0.5:
        raise ValueError("CDI is undefined when native AUROC is at or below chance")
    return (auroc_native - auroc_control) / (auroc_native - 0.5)


def leakage_index(auroc_overall: float, auroc_prior: float) -> float:
    """Gene-identity leakage: the share of above-chance discrimination a gene-only score gets.

    L = (AUROC_prior - 0.5) / (AUROC_overall - 0.5), where AUROC_prior is the AUROC of a
    predictor that sees only each variant's gene (its base rate of pathogenicity) and
    AUROC_overall is the audited predictor's AUROC on the same variants.
    L near 0: the gene alone explains none of the discrimination. L near 1: it explains all
    of it. L can exceed 1, which means the gene alone ranks better than the predictor.
    Undefined when the predictor is at or below chance. Defined once in
    docs/gene-identity-leakage.md; do not redefine it elsewhere.
    """
    if auroc_overall <= 0.5:
        raise ValueError("leakage index is undefined when the predictor is at or below chance")
    return (auroc_prior - 0.5) / (auroc_overall - 0.5)


def wilson_interval(successes: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """95% Wilson score interval for a proportion; (0.0, 1.0) when n is 0.

    Used for observed pathogenic rates in calibration bins, where a bin can hold few
    variants and the normal approximation would run outside [0, 1].
    """
    if n == 0:
        return 0.0, 1.0
    p = successes / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    # At p = 0 and p = 1 the bound is exactly 0 or 1; say so rather than leaving the
    # rounding error, so an interval always contains the rate it is an interval for.
    lo = 0.0 if successes == 0 else float(max(0.0, centre - half))
    hi = 1.0 if successes == n else float(min(1.0, centre + half))
    return lo, hi


def youden_threshold(labels, scores) -> float:
    """The score cut-off maximising sensitivity + specificity - 1 (call pathogenic if >=)."""
    y, s = _check(labels, scores)
    best_j, best_t = -np.inf, None
    for t in np.unique(s):
        sens, spec = sensitivity_specificity(y, s, t)
        if sens + spec - 1 > best_j:
            best_j, best_t = sens + spec - 1, t
    return float(best_t)


def sensitivity_specificity(labels, scores, threshold: float) -> tuple[float, float]:
    """Fraction of pathogenic scored >= threshold, and of benign scored below it."""
    y, s = _check(labels, scores)
    called = s >= threshold
    return float(called[y == 1].mean()), float((~called[y == 0]).mean())


@dataclass(frozen=True)
class Estimate:
    value: float
    lo: float
    hi: float
    n_boot: int

    def __str__(self) -> str:
        return f"{self.value:.3f} [{self.lo:.3f}, {self.hi:.3f}]"

    def as_dict(self) -> dict:
        return {"value": self.value, "ci95": [self.lo, self.hi], "n_boot": self.n_boot}


def bootstrap(
    metric: Callable[[np.ndarray, np.ndarray], float],
    labels,
    scores,
    n_boot: int = 2000,
    seed: int = 0,
) -> Estimate:
    """Point estimate plus a 95% percentile interval from resampling variants.

    Resamples are stratified by label, so every resample keeps the original number
    of pathogenic and benign variants (and the metric is always defined).
    """
    y, s = _check(labels, scores)
    values = [metric(y[idx], s[idx]) for idx in stratified_resamples(y, n_boot, seed)]
    lo, hi = np.percentile(values, [2.5, 97.5])
    return Estimate(metric(y, s), float(lo), float(hi), n_boot)


def stratified_resamples(labels, n_boot: int = 2000, seed: int = 0) -> Iterator[np.ndarray]:
    """Index arrays resampling variants with replacement, keeping each class's count.

    For paired comparisons (native vs control on the same variants), compute both
    statistics on the same index array.
    """
    y = np.asarray(labels, dtype=int)
    rng = np.random.default_rng(seed)
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    for _ in range(n_boot):
        yield np.r_[rng.choice(pos, len(pos)), rng.choice(neg, len(neg))]


def paired_bootstrap(
    statistic: Callable[[np.ndarray], float], labels, n_boot: int = 2000, seed: int = 0
) -> Estimate:
    """Estimate for `statistic(idx)`, a function of a variant index array.

    Called once with all variants for the point value, then on each stratified
    resample for the 95% percentile interval.
    """
    y = np.asarray(labels, dtype=int)
    values = [statistic(idx) for idx in stratified_resamples(y, n_boot, seed)]
    lo, hi = np.percentile(values, [2.5, 97.5])
    return Estimate(statistic(np.arange(len(y))), float(lo), float(hi), n_boot)


def group_codes(groups) -> tuple[np.ndarray, np.ndarray]:
    """(sorted group names, an integer code per element).

    Every group statistic here is built on these codes rather than on `groups == name`
    in a loop. The loop costs one pass over all the variants per group, which on tens of
    thousands of variants in thousands of genes is the difference between a second and
    an hour; `np.bincount` over the codes does the same work in one pass.
    """
    names, codes = np.unique(np.asarray(groups), return_inverse=True)
    return names, np.ravel(codes).astype(np.intp, copy=False)


def group_class_counts(labels, groups) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(names, pathogenic count, benign count) per group, in one pass."""
    y = np.asarray(labels, dtype=int)
    names, codes = group_codes(groups)
    total = np.bincount(codes, minlength=len(names))
    n_pos = np.bincount(codes, weights=y, minlength=len(names))
    return names, n_pos, total - n_pos


def within_group_stats(labels, scores, groups) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(names, Mann-Whitney wins, pathogenic-benign pairs) per group.

    `wins` counts pathogenic-above-benign comparisons inside one group, ties as 1/2, via
    the rank identity `U = R_pos - n_pos(n_pos + 1)/2` on ranks taken within the group.
    A group holding one class contributes 0 wins and 0 pairs.

    `within_group_auroc` is `wins.sum() / pairs.sum()`. Because that is a ratio of sums
    rather than an average of per-group AUROCs, dropping a whole group just removes its
    entry from both sums: the leave-one-group-out diagnostic needs no recomputation.
    """
    y, s = _check(labels, scores)
    names, codes = group_codes(groups)
    n = len(y)
    n_pos = np.bincount(codes, weights=y, minlength=len(names))
    pairs = n_pos * (np.bincount(codes, minlength=len(names)) - n_pos)
    if n == 0:
        return names, np.zeros(len(names)), pairs

    order = np.lexsort((s, codes))  # by group, then by score within the group
    codes_s, s_s, y_s = codes[order], s[order], y[order]

    # Rank within the group: 1-based position, with tied scores sharing their average.
    group_start = np.searchsorted(codes_s, np.arange(len(names)), side="left")
    raw = np.arange(n) - group_start[codes_s] + 1
    new_run = np.ones(n, dtype=bool)
    new_run[1:] = (codes_s[1:] != codes_s[:-1]) | (s_s[1:] != s_s[:-1])
    run_start = np.flatnonzero(new_run)
    run_end = np.r_[run_start[1:], n] - 1  # last element of each run of tied scores
    ranks = ((raw[run_start] + raw[run_end]) / 2)[np.cumsum(new_run) - 1]

    rank_sum_pos = np.bincount(codes_s, weights=ranks * y_s, minlength=len(names))
    wins = rank_sum_pos - n_pos * (n_pos + 1) / 2
    return names, np.where(pairs > 0, wins, 0.0), pairs


def within_group_auroc(labels, scores, groups) -> float:
    """AUROC over pathogenic-benign pairs from the same group only (ties count 1/2).

    A stratified Mann-Whitney statistic: comparisons between groups never enter, so
    a score that only tells groups apart gets 0.5. Undefined (ValueError) when no
    group holds both classes.
    """
    _, wins, pairs = within_group_stats(labels, scores, groups)
    total = pairs.sum()
    if total == 0:
        raise ValueError("no group contains both classes")
    return float(wins.sum() / total)


def within_group_auroc_dropping_each(labels, scores, groups) -> tuple[np.ndarray, np.ndarray]:
    """(names, within-group AUROC with that group left out), for every group.

    Exact, not an approximation: see `within_group_stats`. Groups whose removal leaves no
    within-group pair at all get NaN, which is the case the caller has to skip.
    """
    names, wins, pairs = within_group_stats(labels, scores, groups)
    kept_pairs = pairs.sum() - pairs
    with np.errstate(invalid="ignore", divide="ignore"):
        aurocs = np.where(kept_pairs > 0, (wins.sum() - wins) / kept_pairs, np.nan)
    return names, aurocs


def within_group_pairs(labels, groups) -> int:
    _, n_pos, n_neg = group_class_counts(labels, groups)
    return int((n_pos * n_neg).sum())


@dataclass(frozen=True)
class ClusterResample:
    idx: np.ndarray  # variant indices; a cluster drawn twice contributes its variants twice
    draws: int  # attempts needed before this resample was accepted
    groups: np.ndarray  # cluster label per index; duplicated draws get distinct labels


def cluster_resamples(
    groups, accept: Callable[[np.ndarray, np.ndarray], bool], n_boot: int = 2000, seed: int = 0
) -> Iterator[ClusterResample]:
    """Resample whole clusters (genes) with replacement.

    Draws the same number of clusters as the data has. A resample is redrawn until
    `accept(idx, groups)` is true (e.g. both classes present); `draws` records how
    many attempts that took. A cluster drawn twice gets two distinct labels, so
    within-cluster statistics treat the copies as separate clusters.
    """
    names, codes = group_codes(groups)
    # Members per cluster by one sort, not one pass over the variants per cluster.
    order = np.argsort(codes, kind="stable")
    members = np.split(order, np.searchsorted(codes[order], np.arange(len(names)))[1:])
    sizes = np.array([len(m) for m in members])
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        draws = 0
        while True:
            draws += 1
            picked = rng.choice(names, len(names))  # draw names, to keep the RNG stream
            chosen = np.searchsorted(names, picked)
            idx = np.concatenate([members[c] for c in chosen])
            labels = np.repeat(np.arange(len(chosen)), sizes[chosen])
            if accept(idx, labels):
                break
        yield ClusterResample(idx, draws, labels)


def cluster_bootstrap(
    statistic: Callable[[np.ndarray, np.ndarray], float],
    groups,
    accept: Callable[[np.ndarray, np.ndarray], bool],
    n_boot: int = 2000,
    seed: int = 0,
) -> tuple[Estimate, float]:
    """Estimate for `statistic(idx, resample_groups)` with a gene-level 95% interval.

    Returns the estimate and the mean number of draws per accepted resample.
    """
    g = np.asarray(groups)
    values, draws = [], []
    for r in cluster_resamples(g, accept, n_boot, seed):
        values.append(statistic(r.idx, r.groups))
        draws.append(r.draws)
    lo, hi = np.percentile(values, [2.5, 97.5])
    point = statistic(np.arange(len(g)), g)
    return Estimate(point, float(lo), float(hi), n_boot), float(np.mean(draws))
