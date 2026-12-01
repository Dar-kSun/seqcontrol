"""Tier 1 acceptance tests: the audit must reproduce this repo's published numbers.

The bundled example CSVs in examples/ are slices of the committed per-variant scores, so
`seqcontrol audit` on them has to land on the same gene-prior and within-gene numbers that
results/gene_confound.json and results/within_gene_arm*.json already report. If these
tests fail, either the audit changed a definition or a published number was wrong; both
are findings, and neither is fixed by relaxing the tolerance.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from seqcontrol import audit, card, config, metrics

EXAMPLES = config.ROOT / "examples"
RESULTS = config.ROOT / "results"

# Same algorithm, same seed, same bootstrap: the only drift allowed is floating-point
# noise between numpy versions.
TOL = 1e-9


def published(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text())


def est(d: dict) -> list[float]:
    return [d["value"], *d["ci95"]]


def same(got: dict, want: dict) -> bool:
    """Does a computed estimate match a published one, point estimate and interval?"""
    return est(got) == pytest.approx(est(want), abs=TOL)


# --------------------------------------------------------------------------- fixtures


@pytest.fixture(scope="module")
def trna_strict() -> audit.ScoreTable:
    return audit.read_scores(EXAMPLES / "mt_trna_strict_evo2_1b_base.csv")


@pytest.fixture(scope="module")
def protein_coding() -> audit.ScoreTable:
    return audit.read_scores(EXAMPLES / "mt_protein_coding_strict_evo2_1b_base.csv")


@pytest.fixture(scope="module")
def trna_expanded() -> audit.ScoreTable:
    return audit.read_scores(EXAMPLES / "mt_trna_expanded_evo2_1b_base.csv")


@pytest.fixture(scope="module")
def trna_strict_audit(trna_strict) -> dict:
    return audit.audit(
        trna_strict,
        predictor="Evo 2 evo2_1b_base (-dL)",
        variant_set="67 mtDNA tRNA variants, strict labels",
        panels={"cardio": audit.read_gene_list(EXAMPLES / "panel_mt_cardiomyopathy.txt")},
    )


# ------------------------------------------------------- reading the submitted scores


def test_reads_the_bundled_examples(trna_strict, protein_coding, trna_expanded):
    sets = [(trna_strict, 67, 44), (protein_coding, 241, 48), (trna_expanded, 355, 44)]
    for t, n, n_path in sets:
        assert len(t) == n
        assert t.counts()["n_pathogenic"] == n_path
        assert t.skipped == {}
        assert t.direction == "higher-is-pathogenic"
        assert len(t.sha256) == 64


def test_missing_columns_name_themselves_and_the_flags(tmp_path):
    p = tmp_path / "wrong.csv"
    p.write_text("variant,symbol,clinvar,llr\nx,MT-TL1,Pathogenic,1.0\n", encoding="utf-8")
    with pytest.raises(ValueError) as e:
        audit.read_scores(p)
    msg = str(e.value)
    assert "gene" in msg and "label" in msg and "score" in msg
    assert "--gene-column" in msg
    # Naming the real columns works, and the words are understood.
    t = audit.read_scores(p, gene_column="symbol", label_column="clinvar", score_column="llr")
    assert t.label.tolist() == [1]


def test_unusable_rows_are_dropped_and_counted(tmp_path):
    p = tmp_path / "messy.csv"
    p.write_text(
        "variant,gene,label,score\n"
        "a,MT-TL1,pathogenic,1.0\n"
        "b,,benign,2.0\n"  # no gene
        "c,MT-TK,uncertain_significance,3.0\n"  # no usable label
        "d,MT-TK,benign,\n"  # no finite score
        "e,MT-TK,0,4.0\n",
        encoding="utf-8",
    )
    t = audit.read_scores(p)
    assert len(t) == 2
    assert t.variant.tolist() == ["a", "e"]
    assert t.skipped == {"no gene": 1, "no usable label": 1, "no finite score": 1}


def test_direction_negates_the_scores(tmp_path):
    p = tmp_path / "low.csv"
    p.write_text("variant,gene,label,score\na,G,1,-3.0\nb,G,0,1.0\n", encoding="utf-8")
    hi = audit.read_scores(p)
    lo = audit.read_scores(p, direction="lower-is-pathogenic")
    assert metrics.auroc(hi.label, hi.score) == 0.0
    assert metrics.auroc(lo.label, lo.score) == 1.0
    with pytest.raises(ValueError):
        audit.read_scores(p, direction="sideways")


def test_no_usable_rows_is_an_error(tmp_path):
    p = tmp_path / "empty.csv"
    p.write_text("variant,gene,label,score\na,G,vus,1.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no usable rows"):
        audit.read_scores(p)


def test_gene_list_keeps_order_and_drops_comments(tmp_path):
    p = tmp_path / "panel.txt"
    p.write_text("# a panel\nMT-TL1\n\nMT-TK  # the other one\nMT-TL1\n", encoding="utf-8")
    assert audit.read_gene_list(p) == ["MT-TL1", "MT-TK"]


# ------------------------------------------------- the published numbers, reproduced


def test_trna_strict_reproduces_published_gene_prior(trna_strict_audit):
    want = published("gene_confound")
    got = trna_strict_audit["overall"]
    leak = got["gene_identity_leakage"]
    assert same(got["discrimination"]["auroc"], want["native_auroc_gene_cluster_ci"])
    for key in ("gene_prior_auroc_leave_one_variant_out", "gene_prior_auroc_in_sample_upper_bound"):
        assert same(leak[key], want["B1"][key])
    assert got["counts"]["n_variants"] == want["variants"]["n"]
    assert got["counts"]["n_pathogenic"] == want["variants"]["pathogenic"]
    assert got["counts"]["n_genes"] == want["variants"]["genes"]


def test_protein_coding_reproduces_published_within_gene(protein_coding):
    want = published("within_gene_arm1")
    got = audit.audit_sections(protein_coding)
    assert got["counts"]["n_variants"] == want["n_variants"]
    assert got["counts"]["n_pathogenic"] == want["n_pathogenic"]
    assert got["counts"]["n_genes"] == want["n_genes"]
    assert same(got["discrimination"]["auroc"], want["auroc_whole_set"])
    leak = got["gene_identity_leakage"]
    for key in ("gene_prior_auroc_leave_one_variant_out", "gene_prior_auroc_in_sample_upper_bound"):
        assert same(leak[key], want[key])
    within = got["within_gene"]
    assert within["within_gene_pairs"] == want["within_gene_pairs"] == 893
    assert within["pairs_by_gene"] == want["pairs_by_gene"]
    assert same(within["within_gene_auroc"], want["within_gene_auroc"])
    assert within["verdict"]["code"] == "WITHIN_GENE_SIGNAL"


def test_trna_expanded_reproduces_published_within_gene(trna_expanded):
    want = published("within_gene_arm2")
    got = audit.audit_sections(trna_expanded)
    assert got["counts"]["n_variants"] == want["n_variants"]
    assert same(got["discrimination"]["auroc"], want["auroc_whole_set"])
    leak = got["gene_identity_leakage"]
    for key in ("gene_prior_auroc_leave_one_variant_out", "gene_prior_auroc_in_sample_upper_bound"):
        assert same(leak[key], want[key])
    within = got["within_gene"]
    assert within["within_gene_pairs"] == want["within_gene_pairs"] == 544
    assert within["pairs_by_gene"] == want["pairs_by_gene"]
    assert same(within["within_gene_auroc"], want["within_gene_auroc"])


def test_published_verdict_wording_is_unchanged(trna_strict_audit):
    want = published("gene_confound")
    got = trna_strict_audit["overall"]
    assert got["gene_identity_leakage"]["verdict"]["text"] == want["B1"]["verdict"]
    assert got["within_gene"]["verdict"]["text"] == want["B2"]["verdict"]


# ------------------------------------------------------------------ small-n refusal


def test_small_n_refuses_to_report_a_within_gene_auroc(trna_strict_audit):
    want = published("gene_confound")
    within = trna_strict_audit["overall"]["within_gene"]
    assert within["within_gene_pairs"] == want["B2"]["within_gene_pairs"] == 45
    assert within["pairs_by_gene"] == want["B2"]["pairs_by_gene"]
    assert within["minimum_pairs_required"] == audit.MIN_WITHIN_GENE_PAIRS == 100
    # No number at all, and no leave-one-gene-out table either.
    assert within["within_gene_auroc"] is None
    assert "within_gene_auroc_change_when_gene_dropped" not in within
    assert within["verdict"]["code"] == "INSUFFICIENT_DATA"
    assert "cannot separate gene identity from variant effect" in within["verdict"]["text"]
    assert trna_strict_audit["overall"]["verdict"]["code"] == "INSUFFICIENT_DATA"


def test_the_refusal_is_a_reporting_gate_not_a_broken_computation(trna_strict):
    """Lowering the minimum returns the published number: the data were always there."""
    want = published("gene_confound")["B2"]
    got = audit.within_gene_section(trna_strict, min_pairs=40)
    assert same(got["within_gene_auroc"], want["within_gene_auroc"])
    assert got["verdict"]["code"] == "WITHIN_GENE_SIGNAL"


def test_refusal_text_names_the_minimum_actually_used(trna_strict):
    got = audit.within_gene_section(trna_strict, min_pairs=4000)
    assert got["within_gene_auroc"] is None
    assert "fewer than 4000 within-gene pairs" in got["verdict"]["text"]


# ------------------------------------------------------------------- leakage index


def test_leakage_index_matches_its_definition(trna_strict_audit):
    leak = trna_strict_audit["overall"]["gene_identity_leakage"]
    auroc = trna_strict_audit["overall"]["discrimination"]["auroc"]["value"]
    for prior_key, index_key in [
        ("gene_prior_auroc_leave_one_variant_out", "leakage_index_leave_one_variant_out"),
        ("gene_prior_auroc_in_sample_upper_bound", "leakage_index_in_sample_upper_bound"),
    ]:
        want = (leak[prior_key]["value"] - 0.5) / (auroc - 0.5)
        assert leak[index_key]["value"] == pytest.approx(want, abs=TOL)
        lo, hi = leak[index_key]["ci95"]
        assert lo < leak[index_key]["value"] < hi
    assert leak["definition"] == "docs/gene-identity-leakage.md"


def test_leakage_index_is_undefined_at_or_below_chance():
    with pytest.raises(ValueError, match="undefined"):
        metrics.leakage_index(0.5, 0.6)
    # Not clipped: a prior that beats the predictor gives an index above 1.
    assert metrics.leakage_index(0.6, 0.7) == pytest.approx(2.0)


def test_leakage_index_refuses_rather_than_clipping_a_chance_predictor():
    rng = np.random.default_rng(0)
    genes = np.array([f"G{i // 4}" for i in range(40)], dtype=object)
    y = np.array([i % 2 for i in range(40)])
    t = audit.ScoreTable(
        variant=np.array([f"v{i}" for i in range(40)], dtype=object),
        gene=genes,
        label=y,
        score=-y + rng.normal(0, 1e-9, 40),  # deliberately inverted: AUROC below 0.5
    )
    leak = audit.gene_prior_section(t, n_boot=50)
    assert leak["leakage_index_leave_one_variant_out"]["value"] is None
    assert "at or below chance" in leak["leakage_index_leave_one_variant_out"]["note"]


# ------------------------------------------------------------------ panel scoping


def test_panel_scoping_reports_a_subset_and_names_what_is_missing(trna_strict_audit):
    panel = trna_strict_audit["panels"]["cardio"]
    assert panel["genes_requested"] == 5
    assert panel["genes_found_in_scores"] == ["MT-TI", "MT-TK", "MT-TL1"]
    # The two protein-coding genes on the panel are not in a tRNA score table.
    assert panel["genes_not_in_scores"] == ["MT-ATP6", "MT-ND1"]
    assert panel["counts"]["n_variants"] == 20
    assert panel["counts"]["n_variants"] < trna_strict_audit["overall"]["counts"]["n_variants"]
    assert panel["within_gene"]["verdict"]["code"] == "INSUFFICIENT_DATA"


def test_a_panel_with_no_scored_variants_says_so(trna_strict):
    result = audit.audit(trna_strict, panels={"nuclear": ["BRCA1", "TP53"]}, n_boot=50)
    panel = result["panels"]["nuclear"]
    assert panel["counts"]["n_variants"] == 0
    assert panel["discrimination"] is None
    assert panel["verdict"]["code"] == "INSUFFICIENT_DATA"
    assert "no scored variant" in panel["verdict"]["text"]


# -------------------------------------------------------------- provenance of a run


def test_audit_records_version_timestamp_and_input_checksum(trna_strict_audit, trna_strict):
    from seqcontrol import __version__

    assert trna_strict_audit["seqcontrol_version"] == __version__
    assert trna_strict_audit["generated_at"].endswith("+00:00")
    assert trna_strict_audit["tier"] == 1
    assert trna_strict_audit["controls"] is None
    assert trna_strict_audit["scores"]["sha256"] == trna_strict.sha256
    assert trna_strict_audit["scores"]["rows_used"] == 67
    assert trna_strict_audit["settings"] == {
        "n_boot": 2000,
        "seed": 0,
        "minimum_within_gene_pairs": 100,
        "calibration_bins": 10,
    }


def test_a_single_class_set_gets_no_sections_and_an_insufficient_verdict():
    t = audit.ScoreTable(
        variant=np.array(["a", "b", "c"], dtype=object),
        gene=np.array(["G", "G", "H"], dtype=object),
        label=np.array([1, 1, 1]),
        score=np.array([1.0, 2.0, 3.0]),
    )
    got = audit.audit_sections(t)
    assert got["discrimination"] is None
    assert got["gene_identity_leakage"] is None
    assert got["verdict"]["code"] == "INSUFFICIENT_DATA"


# ------------------------------------------------------------------ calibration


def test_calibration_reports_observed_rates_with_intervals(protein_coding):
    cal = audit.calibration_section(protein_coding)
    assert len(cal["bins"]) == 10
    assert sum(b["n"] for b in cal["bins"]) == len(protein_coding)
    for b in cal["bins"]:
        lo, hi = b["observed_rate_ci95"]
        assert lo <= b["observed_rate"] <= hi
    assert cal["base_rate_pathogenic"] == pytest.approx(48 / 241)
    # -dL is not a probability, so no ECE is claimed.
    assert cal["probability_scale"] is False
    assert cal.get("ece") is None
    assert cal["verdict"]["code"] in {"DESCRIPTIVE", "NOT_APPLICABLE"}


# ---------------------------------------------------------------- re-audit (deltas)


def test_comparing_a_run_with_itself_gives_zero_with_a_paired_interval(protein_coding):
    got = audit.compare(protein_coding, protein_coding, n_boot=200)
    assert got["paired"] is True
    assert got["n_variants_shared"] == 241
    assert got["auroc_delta"]["value"] == 0.0
    assert got["auroc_delta"]["ci95"] == [0.0, 0.0]
    assert got["within_gene_auroc_delta"]["value"] == 0.0


def test_a_changed_predictor_moves_the_delta(protein_coding):
    worse = audit.ScoreTable(
        protein_coding.variant, protein_coding.gene, protein_coding.label,
        -protein_coding.score, protein_coding.source, protein_coding.sha256,
    )  # fmt: skip
    got = audit.compare(protein_coding, worse, n_boot=200)
    assert got["paired"] is True
    assert got["auroc_delta"]["value"] < -0.5
    assert got["auroc_delta"]["ci95"][1] < 0


def test_a_different_variant_set_gets_no_interval(protein_coding):
    half = protein_coding.subset(np.arange(len(protein_coding)) % 2 == 0)
    got = audit.compare(protein_coding, half, n_boot=200)
    assert got["paired"] is False
    assert got["n_variants_shared"] == len(half)
    assert got["auroc_delta"]["ci95"] == [None, None]
    assert "no interval" in got["auroc_delta"]["note"]


def test_comparing_sets_with_nothing_in_common_is_refused(protein_coding, trna_strict):
    got = audit.compare(protein_coding, trna_strict, n_boot=50)
    assert "share no variant" in got["error"]


def test_relabelled_variants_are_refused(protein_coding):
    flipped = audit.ScoreTable(
        protein_coding.variant, protein_coding.gene, 1 - protein_coding.label,
        protein_coding.score,
    )  # fmt: skip
    got = audit.compare(protein_coding, flipped, n_boot=50)
    assert "different labels or genes" in got["error"]


def test_within_gene_delta_is_refused_below_the_minimum(trna_strict):
    got = audit.compare(trna_strict, trna_strict, n_boot=50)
    assert got["within_gene_pairs"] == 45
    assert got["within_gene_auroc_delta"]["value"] is None
    assert "fewer than 100 within-gene pairs" in got["within_gene_auroc_delta"]["note"]


# ----------------------------------------------------------------------- the card


def test_card_has_every_section_for_a_tier_1_run(trna_strict_audit):
    text = card.render_card(trna_strict_audit)
    for heading in [
        "## 1. Discrimination",
        "## 2. Gene-identity leakage",
        "## 3. Within genes",
        "## 4. Calibration",
        "## 5. Panels",
        "## 6. Context controls",
        "## 7. Limits of this run",
        "## 8. Reproduce",
    ]:
        assert heading in text
    assert "Tier | 1" in text
    # Absent sections are marked, not omitted.
    assert card.NOT_RUN in text
    assert "seqcontrol controls" in text


def test_card_carries_version_and_timestamp(trna_strict_audit):
    text = card.render_card(trna_strict_audit)
    assert trna_strict_audit["seqcontrol_version"] in text
    assert trna_strict_audit["generated_at"] in text


def test_card_states_what_it_is_not(trna_strict_audit):
    text = card.render_card(trna_strict_audit).lower()
    assert "measuring instrument" in text
    assert "not for clinical decision-making" in text
    assert "one predictor on one dataset" in text
    assert "do not rank predictors on a point estimate" in text


def test_card_does_not_soften_an_indeterminate_result(trna_strict_audit):
    text = card.render_card(trna_strict_audit)
    assert (
        "INDETERMINATE and INSUFFICIENT_DATA are verdicts in their own right. Neither is a "
        "failed run, and neither may be reported as resolved." in text
    )
    assert "**Verdict: INSUFFICIENT_DATA**" in text
    # The refused within-gene AUROC is never printed as a number.
    assert "Not reported" in text or "not reported" in text


def test_card_reports_every_quantity_with_an_interval(trna_strict_audit):
    text = card.render_card(trna_strict_audit)
    auroc = trna_strict_audit["overall"]["discrimination"]["auroc"]
    assert f"{auroc['value']:.3f} [{auroc['ci95'][0]:.3f}, {auroc['ci95'][1]:.3f}]" in text


def test_card_repeats_the_sections_for_each_panel(trna_strict_audit):
    text = card.render_card(trna_strict_audit)
    assert "### Panel: cardio" in text
    assert "#### Gene-identity leakage" in text
    assert "MT-ATP6" in text  # the requested gene that is not in the scores


def test_tier_2_card_adds_the_controls_and_keeps_the_rest(trna_strict_audit):
    controls = card.controls_payload(RESULTS, predictor=trna_strict_audit["predictor"])
    tier1 = card.render_card(trna_strict_audit)
    tier2 = card.render_card(trna_strict_audit, controls)
    for heading in ["## 1. Discrimination", "## 5. Panels", "## 7. Limits of this run"]:
        assert heading in tier1 and heading in tier2
    assert "Tier | 2" in tier2
    assert card.NOT_RUN not in tier2.split("## 6.")[1].split("## 7.")[0]
    assert "tRNA swap" in tier2
    assert "CDI" in tier2


def test_tier_2_card_carries_the_threshold_verdict_verbatim(trna_strict_audit):
    want = published("threshold_artefact")["A3"]["verdict"]
    controls = card.controls_payload(RESULTS, predictor=trna_strict_audit["predictor"])
    assert want in card.render_card(trna_strict_audit, controls)


def test_tier_2_card_warns_when_the_predictor_is_not_the_controlled_model(trna_strict_audit):
    controls = card.controls_payload(RESULTS, predictor="AlphaMissense")
    assert controls["mismatch"]
    assert "AlphaMissense" in card.render_card(trna_strict_audit, controls)


def test_card_reports_the_delta_when_the_run_is_a_re_audit(trna_strict_audit, protein_coding):
    result = dict(trna_strict_audit)
    result["reaudit_of"] = {
        "config": "trna.audit.json",
        "previous_predictor": "Evo 2 evo2_1b_base (-dL), v0.2",
        "previous_scores": {"file": "old.csv", "sha256": "a" * 64},
        "previous_generated_at": "2026-11-02T10:00:00+00:00",
    }
    result["delta"] = audit.compare(protein_coding, protein_coding, n_boot=200)
    text = card.render_card(result)
    assert "## Change since the previous audit" in text
    assert "Evo 2 evo2_1b_base (-dL), v0.2" in text
    assert "2026-11-02" in text
    assert "Paired intervals" in text
    assert "+0.000 [+0.000, +0.000]" in text
    assert "A delta whose interval includes zero is not a change." in text
    # The rest of the card is unchanged by the extra block.
    assert "## 1. Discrimination" in text and "## 8. Reproduce" in text


def test_a_first_audit_card_has_no_delta_block(trna_strict_audit):
    assert "## Change since the previous audit" not in card.render_card(trna_strict_audit)
