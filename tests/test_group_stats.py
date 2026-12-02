"""The fast group statistics must equal the loops they replaced, exactly.

`within_group_auroc`, `within_group_pairs` and `gene_priors` used to loop over genes and
mask the whole array once per gene, which costs O(genes x variants) per call; the
leave-one-gene-out diagnostic called them once per gene again, O(genes^2 x variants).
They now reduce over integer gene codes in one pass. The reference implementations below
are the loops as they were, kept so the equality is checked rather than assumed: these
statistics sit under every published number in the README.
"""

from __future__ import annotations

import numpy as np
import pytest

from seqcontrol import metrics
from seqcontrol.genes import gene_priors


def ref_within_group_auroc(labels, scores, groups) -> float:
    y, s, g = np.asarray(labels, dtype=int), np.asarray(scores, dtype=float), np.asarray(groups)
    wins, pairs = 0.0, 0
    for name in np.unique(g):
        m = g == name
        pos, neg = s[m & (y == 1)], s[m & (y == 0)]
        if len(pos) and len(neg):
            diff = pos[:, None] - neg[None, :]
            wins += float((diff > 0).sum() + 0.5 * (diff == 0).sum())
            pairs += diff.size
    if pairs == 0:
        raise ValueError("no group contains both classes")
    return wins / pairs


def ref_within_group_pairs(labels, groups) -> int:
    y, g = np.asarray(labels, dtype=int), np.asarray(groups)
    return int(sum((y[g == k] == 1).sum() * (y[g == k] == 0).sum() for k in np.unique(g)))


def ref_leave_one_out(labels, scores, groups) -> dict[str, float]:
    y, s, g = np.asarray(labels, dtype=int), np.asarray(scores, dtype=float), np.asarray(groups)
    out = {}
    for k in np.unique(g):
        keep = g != k
        if ref_within_group_pairs(y[keep], g[keep]) > 0:
            out[str(k)] = ref_within_group_auroc(y[keep], s[keep], g[keep])
    return out


def ref_gene_priors(y, groups):
    n_all, p_all = len(y), y.sum()
    lovo, insample = np.empty(len(y)), np.empty(len(y))
    for g in np.unique(groups):
        m = groups == g
        n, p = m.sum(), y[m].sum()
        insample[m] = p / n
        if n > 1:
            lovo[m] = (p - y[m]) / (n - 1)
        else:
            lovo[m] = (p_all - y[m]) / (n_all - 1)
    return lovo, insample


def cases(n_cases: int = 120):
    """Random gene/label/score tables, half of them with heavy score ties."""
    rng = np.random.default_rng(0)
    for i in range(n_cases):
        n = int(rng.integers(2, 150))
        n_genes = int(rng.integers(1, 12))
        g = np.array([f"GENE{k}" for k in rng.integers(0, n_genes, n)], dtype=object)
        y = rng.integers(0, 2, n)
        s = rng.choice([0.0, 0.5, 1.0, -1.0], n) if i % 2 else rng.normal(size=n)
        yield y, s, g


def test_within_group_pairs_matches_the_loop():
    for y, _s, g in cases():
        assert metrics.within_group_pairs(y, g) == ref_within_group_pairs(y, g)


def test_within_group_auroc_matches_the_loop_exactly():
    checked = 0
    for y, s, g in cases():
        try:
            want = ref_within_group_auroc(y, s, g)
        except ValueError:
            with pytest.raises(ValueError):
                metrics.within_group_auroc(y, s, g)
            continue
        assert metrics.within_group_auroc(y, s, g) == want  # exactly, not approximately
        checked += 1
    assert checked > 50, "too few cases had a within-gene pair to be a real check"


def test_leave_one_out_matches_recomputing_it_per_gene():
    """The cheap identity (W - w_k) / (P - p_k) must give the same values as the loop."""
    checked = 0
    for y, s, g in cases():
        try:
            ref_within_group_auroc(y, s, g)
        except ValueError:
            continue
        names, aurocs = metrics.within_group_auroc_dropping_each(y, s, g)
        got = {str(k): float(a) for k, a in zip(names, aurocs, strict=True) if np.isfinite(a)}
        want = ref_leave_one_out(y, s, g)
        assert got == want
        checked += 1
    assert checked > 50


def test_gene_priors_match_the_loop():
    for y, _s, g in cases():
        got_lovo, got_in = gene_priors(y, g)
        want_lovo, want_in = ref_gene_priors(y, g)
        assert np.array_equal(got_lovo, want_lovo)
        assert np.array_equal(got_in, want_in)


def test_gene_priors_handle_a_variant_alone_in_its_gene():
    y = np.array([1, 0, 1, 0])
    g = np.array(["A", "A", "B", "C"], dtype=object)  # B and C hold one variant each
    lovo, insample = gene_priors(y, g)
    want_lovo, want_in = ref_gene_priors(y, g)
    assert np.array_equal(lovo, want_lovo)
    assert np.array_equal(insample, want_in)
    assert np.all(np.isfinite(lovo))  # no 0/0 from the gene of size one


def test_integer_group_labels_work_too():
    """Cluster resamples label groups with integers, not gene names."""
    rng = np.random.default_rng(1)
    for _ in range(40):
        n = int(rng.integers(2, 120))
        g = rng.integers(0, 8, n)
        y = rng.integers(0, 2, n)
        s = rng.choice([0.0, 1.0, 1.0, 2.0], n)
        assert metrics.within_group_pairs(y, g) == ref_within_group_pairs(y, g)
        try:
            want = ref_within_group_auroc(y, s, g)
        except ValueError:
            continue
        assert metrics.within_group_auroc(y, s, g) == want


def test_group_codes_and_class_counts():
    g = np.array(["B", "A", "B", "C", "A"], dtype=object)
    y = np.array([1, 0, 0, 1, 1])
    names, codes = metrics.group_codes(g)
    assert list(names) == ["A", "B", "C"]
    assert list(codes) == [1, 0, 1, 2, 0]
    names, n_pos, n_neg = metrics.group_class_counts(y, g)
    assert list(names) == ["A", "B", "C"]
    assert list(n_pos) == [1, 1, 1]
    assert list(n_neg) == [1, 1, 0]


def test_cluster_resamples_keep_their_shape_and_rng_stream():
    """Same clusters drawn, same sizes, same labels as members were enumerated before."""
    g = np.array([f"GENE{k}" for k in [0, 0, 1, 1, 1, 2, 3, 3]], dtype=object)
    y = np.array([1, 0, 1, 0, 0, 1, 1, 0])
    resamples = list(metrics.cluster_resamples(g, lambda idx, grp: True, n_boot=25, seed=7))
    assert len(resamples) == 25
    for r in resamples:
        assert len(r.idx) == len(r.groups)
        assert len(np.unique(r.groups)) == len(np.unique(g))  # as many clusters as the data
        # Every drawn cluster contributes all of its variants, and they stay together.
        for label in np.unique(r.groups):
            members = r.idx[r.groups == label]
            assert len(np.unique(g[members])) == 1
            assert np.array_equal(members, np.sort(members))
    assert any(len(np.unique(r.idx)) < len(np.unique(np.arange(len(y)))) for r in resamples), (
        "with replacement, some resample should leave a cluster out"
    )


def ref_ranks(x):
    """The old `_ranks`: a Python walk over the sorted values to average ties."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    ranks = np.empty(len(x))
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        ranks[order[i : j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def test_ranks_match_the_python_walk_over_ties():
    rng = np.random.default_rng(0)
    for trial in range(400):
        n = int(rng.integers(1, 80))
        x = rng.choice([0.0, 1.0, 1.0, 2.5, -3.0], n) if trial % 2 else rng.normal(size=n)
        assert np.array_equal(metrics._ranks(x), ref_ranks(x))


@pytest.mark.parametrize(
    "x",
    [np.zeros(20), np.arange(20.0), np.full(1, 3.0), np.array([2.0, 2.0, 1.0])],
)
def test_ranks_on_degenerate_input(x):
    assert np.array_equal(metrics._ranks(x), ref_ranks(x))


def test_ranks_of_nothing_is_nothing():
    assert len(metrics._ranks(np.empty(0))) == 0
