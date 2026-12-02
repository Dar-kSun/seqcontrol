"""The acceptance card: one self-contained file, fixed layout, both tiers.

Rendered from an audit result (`seqcontrol.audit.audit`) and, when a model was run, the
perturbation-control summaries in results/. Every section always appears; a section that
was not run says "not run" rather than being dropped, so two cards can be compared line
by line and a reader can see what was left out.

A card is about one predictor on one dataset. It characterises a predictor; it never
classifies a variant, and it is not a certification.
"""

from __future__ import annotations

import json
from pathlib import Path

NOT_RUN = "_Not run._"

STANDING_STATEMENTS = [
    "**This is a measuring instrument for a predictor, not a predictor.** It characterises "
    "scores somebody else produced; it never classifies a variant and emits nothing that "
    "resembles a classification.",
    "**Not for clinical decision-making.** A laboratory may file this as part of its own "
    "validation record. It is not a certification, it does not establish fitness for "
    "clinical use, and nothing in it supports a claim of regulatory sufficiency.",
    "**This card is about one predictor on one dataset**, named below, and says nothing "
    "about that predictor in general or about any predictor not run here.",
]


def _ci(d: dict | None, fmt: str = ".3f") -> str:
    """'value [lo, hi]', or a plain statement when the quantity is undefined."""
    if d is None:
        return "not run"
    if d.get("value") is None:
        return "undefined (" + d.get("note", "see the JSON") + ")"
    lo, hi = d["ci95"]
    return f"{d['value']:{fmt}} [{lo:{fmt}}, {hi:{fmt}}]"


def _verdict(d: dict | None) -> str:
    return "not run" if d is None else f"**{d['code']}** — {d['text']}"


def _reaudit_block(result: dict) -> list[str]:
    """What moved since the stored audit. Empty for a first audit."""
    prev, delta = result.get("reaudit_of"), result.get("delta")
    if not prev:
        return []
    out = [
        "## Change since the previous audit",
        "",
        f"Re-run of the configuration stored on {prev['previous_generated_at'][:10]} for "
        f"**{prev['previous_predictor']}** (scores `{prev['previous_scores']['file']}`, "
        f"sha256 `{prev['previous_scores']['sha256'][:16]}...`). Everything but the scores "
        "comes from that config, so the comparison is like for like.",
        "",
    ]
    if prev.get("warning"):
        out += [f"> **Warning.** {prev['warning']}.", ""]
    if not delta or "error" in (delta or {}):
        out += [(delta or {}).get("error", "No comparison was possible.") + ".", ""]
        return out
    kind = (
        "Paired intervals: both runs cover exactly the same variants, so each interval is "
        "about the difference."
        if delta["paired"]
        else "**Point differences, no intervals**: the two runs do not cover the same "
        "variants, so the deltas are not measured on the same thing."
    )
    wg = delta.get("within_gene_auroc_delta") or {}
    wg_text = (
        _ci(wg, "+.3f")
        if wg.get("value") is not None
        else "not reported — " + wg.get("note", "no within-gene number was compared")
    )
    out += [
        f"{delta['n_variants_shared']} shared variants of {delta['n_variants_before']} "
        f"before and {delta['n_variants_after']} after. {kind}",
        "",
        "| Quantity | Change (after - before) |",
        "|---|---|",
        f"| AUROC | {_ci(delta['auroc_delta'], '+.3f')} |",
        f"| Within-gene AUROC | {wg_text} |",
        "",
        f"- {delta['note'].capitalize()}.",
        "- A delta whose interval includes zero is not a change. Neither predictor is "
        "ranked above the other on a point estimate.",
        "",
    ]
    return out


def _sections(scope: dict, h: str = "## ", numbered: bool = True) -> list[str]:
    """The four per-variant-set sections, shared by the overall run and each panel.

    `h` is the markdown heading level, so a panel repeats the same four sections one level
    deeper. Every section is always emitted, "not run" included.
    """

    def head(n: int, title: str) -> str:
        return f"{h}{n}. {title}" if numbered else f"{h}{title}"

    disc, prior = scope.get("discrimination"), scope.get("gene_identity_leakage")
    within, cal = scope.get("within_gene"), scope.get("calibration")
    counts = scope.get("counts", {})
    out: list[str] = []

    out += [head(1, "Discrimination on the submitted set"), ""]
    if disc is None:
        out += [NOT_RUN, "", "AUROC needs both pathogenic and benign variants.", ""]
    else:
        out += [
            "| Quantity | Value |",
            "|---|---|",
            f"| Variants | {counts['n_variants']} "
            f"({counts['n_pathogenic']} pathogenic, {counts['n_benign']} benign) |",
            f"| Genes | {counts['n_genes']} "
            f"({counts.get('n_genes_with_both_classes', 0)} with both labels) |",
            f"| AUROC | {_ci(disc['auroc'])} |",
            f"| AUPRC | {_ci(disc['auprc'])} (no-skill {disc['auprc_no_skill']:.3f}) |",
            "",
            f"Intervals: {disc['interval']}.",
            "",
        ]

    out += [head(2, "Gene-identity leakage"), ""]
    if prior is None:
        out += [NOT_RUN, "", "Needs both labels and at least two genes.", ""]
    else:
        out += [
            "A predictor that sees only which gene a variant is in, scored by that gene's "
            "rate of pathogenicity. Leave-one-variant-out is biased low, in-sample biased "
            "high; the truth is bracketed, not estimated. Definition: "
            "`docs/gene-identity-leakage.md`.",
            "",
            "| Gene-only score | AUROC | Leakage index |",
            "|---|---|---|",
            f"| Leave-one-variant-out (biased low) | "
            f"{_ci(prior['gene_prior_auroc_leave_one_variant_out'])} | "
            f"{_ci(prior['leakage_index_leave_one_variant_out'], '.2f')} |",
            f"| In-sample (biased high) | "
            f"{_ci(prior['gene_prior_auroc_in_sample_upper_bound'])} | "
            f"{_ci(prior['leakage_index_in_sample_upper_bound'], '.2f')} |",
            "",
            f"Rule: {prior['rule']}.",
            "",
            f"Verdict: {_verdict(prior['verdict'])}",
            "",
        ]

    out += [head(3, "Within genes"), ""]
    if within is None:
        out += [NOT_RUN, ""]
    else:
        out += [
            "AUROC over pathogenic-benign pairs that share a gene. Holding the gene fixed "
            "takes gene identity out of the comparison.",
            "",
            f"- Label-discordant within-gene pairs: **{within['within_gene_pairs']}** of "
            f"{within['total_pathogenic_benign_pairs']} pathogenic-benign pairs "
            f"(minimum required: {within['minimum_pairs_required']}).",
        ]
        if within["within_gene_auroc"] is None:
            out += [
                "- Within-gene AUROC: **not reported.** Below the minimum this audit returns "
                "no number, because at this size the data cannot separate the predictor "
                "reading the variant from the base rate of its gene.",
            ]
        else:
            logo = within.get("within_gene_auroc_change_when_gene_dropped") or {}
            out += [f"- Within-gene AUROC: **{_ci(within['within_gene_auroc'])}**."]
            if logo:
                out += [
                    f"- Dropping any one gene moves it by {min(logo.values()):+.3f} to "
                    f"{max(logo.values()):+.3f}."
                ]
        out += ["", f"Verdict: {_verdict(within['verdict'])}", ""]

    out += [head(4, "Calibration of the submitted scores"), ""]
    if cal is None:
        out += [NOT_RUN, "", "Needs at least four variants of both labels.", ""]
    else:
        out += [
            f"Observed pathogenic rate in {cal['n_bins']} equal-count bins of the submitted "
            "score, lowest bin first. Intervals are Wilson 95%.",
            "",
            "| Bin | n | Score range | Observed pathogenic rate |",
            "|---|---|---|---|",
        ]
        for b in cal["bins"]:
            lo, hi = b["observed_rate_ci95"]
            out.append(
                f"| {b['bin']} | {b['n']} | {b['score_min']:.4g} to {b['score_max']:.4g} | "
                f"{b['observed_rate']:.2f} [{lo:.2f}, {hi:.2f}] |"
            )
        out += [
            "",
            f"- Base rate of this set: {cal['base_rate_pathogenic']:.1%} pathogenic. "
            f"Lowest bin {cal['rate_lowest_bin']:.2f}, highest {cal['rate_highest_bin']:.2f}; "
            f"{cal['adjacent_bins_out_of_order']} adjacent bin(s) out of order.",
        ]
        if cal.get("probability_scale"):
            out += [
                f"- Scores are in [0, 1]: expected calibration error "
                f"{cal['expected_calibration_error']:.3f}, largest bin gap "
                f"{cal['largest_bin_gap']:.3f}.",
            ]
        out += [f"- {cal['note']}.", "", f"Verdict: {_verdict(cal['verdict'])}", ""]
    return out


def _controls_section(controls: dict | None) -> list[str]:
    out = ["## 6. Context controls (Tier 2: model required)", ""]
    if controls is None:
        return out + [
            NOT_RUN,
            "",
            "The perturbation controls need the model itself, not its scores: each one "
            "re-scores the variants with the sequence around the gene changed. Tier 1 "
            "cannot say whether this predictor's scores depend on context. Run "
            "`seqcontrol controls` with a model adapter (`docs/adapters.md`).",
            "",
        ]
    out += [
        f"Run on **{controls['model']}** over {controls['n_variants']} variants "
        f"({controls['n_pathogenic']} pathogenic, {controls['n_benign']} benign) in "
        f"{controls['region']}; source `{controls['source']}`. Native AUROC "
        f"{_ci(controls['native_auroc'])}.",
        "",
        "CDI = (AUROC_native - AUROC_control) / (AUROC_native - 0.5): the share of "
        "above-chance discrimination the control takes away. 0 = none, 1 = all.",
        "",
        "| Control | What changes | AUROC | CDI | Spearman vs native |",
        "|---|---|---|---|---|",
    ]
    for r in controls["rows"]:
        out.append(
            f"| {r['name']} | {r['description']} | {_ci(r['auroc'])} | "
            f"{_ci(r['cdi'], '.2f')} | {r['spearman']:.2f} |"
        )
    out += [""]
    if controls.get("threshold_verdict"):
        out += [
            "At a fixed cut-off the controls look worse than AUROC does. Shrinking every "
            "native score toward zero, which leaves AUROC unchanged, reproduces "
            f"{controls['threshold_share']:.3f} of the sensitivity drop under the tRNA swap; "
            f"the pre-declared verdict is **{controls['threshold_verdict']}** "
            "(`scripts/04_threshold_artefact.py`).",
            "",
        ]
    if controls.get("mismatch"):
        out += [f"> {controls['mismatch']}", ""]
    return out


def _limits(result: dict, controls: dict | None) -> list[str]:
    scope = result["overall"]
    counts, within = scope["counts"], scope.get("within_gene")
    cal = scope.get("calibration")
    lines = [
        f"- **One predictor, one dataset.** {result['predictor']} on "
        f"{result['variant_set']}. Label provenance as stated by whoever ran this: "
        f"{result['label_source']}. This audit cannot check that provenance.",
        f"- **Sample size.** {counts['n_variants']} variants, "
        f"{counts['n_pathogenic']} pathogenic and {counts['n_benign']} benign, in "
        f"{counts['n_genes']} genes. A null result at this size is not evidence of no effect.",
    ]
    only_one = counts["n_genes"] - counts.get("n_genes_with_both_classes", 0)
    if only_one:
        lines.append(
            f"- **Label clustering.** {only_one} of {counts['n_genes']} genes carry only one "
            "label, so they contribute nothing to the within-gene comparison and inflate "
            "what a gene-only score can do."
        )
    if within is not None and within["within_gene_auroc"] is None:
        lines.append(
            f"- **The central question is unresolved on this set.** With "
            f"{within['within_gene_pairs']} within-gene pairs the audit reports no "
            "within-gene AUROC at all, so the whole-set AUROC above cannot be read as a "
            "statement about variants rather than genes."
        )
    if cal is not None and not cal.get("probability_scale"):
        lines.append(
            "- **No calibration in the usual sense.** The submitted scores are not "
            "probabilities, so only the ordering of the bins is assessed. Any mapping from "
            "these scores to a probability of pathogenicity has to be fitted and validated "
            "on the laboratory's own cohort."
        )
    if controls is None:
        lines.append(
            "- **No context controls.** Tier 1 reads scores only. Whether these scores "
            "survive a change to the sequence around the gene is untested here."
        )
    else:
        lines.append(
            "- **The controls are themselves imperfect.** Each one changes more than "
            "context in the loose sense (strand and neighbour identity under the swap, an "
            "artificial junction under rotation, longer motifs under the shuffle), and they "
            "describe the control run named above, not the audited scores unless the two "
            "come from the same run."
        )
    if result["scores"]["rows_skipped"]:
        skipped = ", ".join(f"{v} {k}" for k, v in result["scores"]["rows_skipped"].items())
        lines.append(f"- **Rows dropped from the input:** {skipped}.")
    lines.append(
        "- **Intervals, not rankings.** Every quantity above carries a 95% interval. The "
        "leakage index and the CDI are ratios with small, noisy denominators, so their "
        "intervals are wide for a structural reason. Do not rank predictors on a point "
        "estimate from this card."
    )
    return lines


def render_card(result: dict, controls: dict | None = None) -> str:
    """The card as markdown. `controls` is None for a Tier 1 (scores-only) run."""
    scope = result["overall"]
    tier = 2 if controls else 1
    lines = [
        f"# seqcontrol acceptance card: {result['predictor']}",
        "",
        f"**Verdict: {scope['verdict']['code']}** — {scope['verdict']['text']}.",
        "",
    ]
    lines += [f"{s}" for s in STANDING_STATEMENTS]
    lines += [
        "",
        "## Provenance",
        "",
        "| | |",
        "|---|---|",
        f"| seqcontrol | {result['seqcontrol_version']} |",
        f"| Generated | {result['generated_at']} |",
        f"| Tier | {tier} — {'scores and model' if tier == 2 else 'scores only, no model'} |",
        f"| Predictor | {result['predictor']} |",
        f"| Variant set | {result['variant_set']} |",
        f"| Label provenance | {result['label_source']} |",
        f"| Scores file | `{result['scores']['file']}` |",
        f"| Scores sha256 | `{result['scores']['sha256'][:16]}...` |",
        f"| Score direction | {result['scores']['score_direction']} |",
        f"| Rows used | {result['scores']['rows_used']}"
        + (
            f" ({sum(result['scores']['rows_skipped'].values())} skipped)"
            if result["scores"]["rows_skipped"]
            else ""
        )
        + " |",
        f"| Intervals | 95%, {result['settings']['n_boot']} gene-cluster resamples, "
        f"seed {result['settings']['seed']} |",
        f"| Python / numpy | {result['versions']['python']} / {result['versions']['numpy']} |",
        "",
        "## Verdicts",
        "",
        "| Section | Verdict |",
        "|---|---|",
        f"| Overall | {_verdict(scope['verdict'])} |",
    ]
    for label, key in [
        ("Gene-identity leakage", "gene_identity_leakage"),
        ("Within genes", "within_gene"),
        ("Calibration", "calibration"),
    ]:
        section = scope.get(key)
        lines.append(f"| {label} | {_verdict(section['verdict'] if section else None)} |")
    lines += [
        "",
        "INDETERMINATE and INSUFFICIENT_DATA are verdicts in their own right. Neither is a "
        "failed run, and neither may be reported as resolved.",
        "",
    ]
    lines += _reaudit_block(result)
    lines += _sections(scope)

    lines += ["## 5. Panels", ""]
    if not result["panels"]:
        lines += [
            NOT_RUN,
            "",
            "A laboratory reports on a panel, not a genome. Pass `--panel NAME=genes.txt` "
            "to get these sections again for each panel.",
            "",
        ]
    for name, panel in result["panels"].items():
        found, missing = panel["genes_found_in_scores"], panel["genes_not_in_scores"]
        lines += [
            f"### Panel: {name}",
            "",
            f"{len(found)} of {panel['genes_requested']} requested genes are in the scores"
            + (
                f"; {len(missing)} are not ({', '.join(missing[:12])}"
                + (", ..." if len(missing) > 12 else "")
                + ")"
                if missing
                else ""
            )
            + ".",  # fmt: skip
            "",
            f"Verdict: {_verdict(panel['verdict'])}",
            "",
        ]
        if panel["counts"]["n_variants"] == 0:
            lines += [NOT_RUN, ""]
            continue
        lines += _sections(panel, "#### ", numbered=False)

    lines += _controls_section(controls)
    lines += ["## 7. Limits of this run", ""]
    lines += _limits(result, controls)
    lines += [
        "",
        "## 8. Reproduce",
        "",
        "```bash",
        result.get("command", "seqcontrol audit <scores.csv>"),
        "```",
        "",
        f"Audit JSON alongside this card carries every number in full. seqcontrol "
        f"{result['seqcontrol_version']}, card generated {result['generated_at']}.",
        "",
    ]
    return "\n".join(lines)


def controls_payload(results: Path, predictor: str = "") -> dict:
    """Tier 2 control summaries from this repo's committed results/ JSON files.

    Only reads what the control scripts wrote. Raises if the baseline and the tRNA swap
    are not both there, because a controls section with nothing in it is a Tier 1 card.
    """
    from seqcontrol.trustcard import control_rows

    results = Path(results)

    def load(name: str) -> dict | None:
        p = results / f"{name}.json"
        return json.loads(p.read_text()) if p.exists() else None

    base, swap = load("baseline_fp8-delayed"), load("permutation_trna-swap")
    if base is None or swap is None:
        raise FileNotFoundError(
            f"{results}/ has no baseline_fp8-delayed.json and permutation_trna-swap.json: "
            "there are no control results to attach"
        )
    reg = base["regions"]["Mt_tRNA"]
    rows = [
        {
            "name": r.name,
            "description": r.description,
            "auroc": r.auroc,
            "cdi": r.cdi,
            "spearman": r.spearman,
        }
        for r in control_rows(results)
    ]
    art = load("threshold_artefact")
    payload = {
        "model": base["model"],
        "region": "mtDNA tRNA genes (MITOMAP pathogenic, ClinVar 2+ star benign)",
        "n_variants": reg["n_pathogenic"] + reg["n_benign"],
        "n_pathogenic": reg["n_pathogenic"],
        "n_benign": reg["n_benign"],
        "native_auroc": reg["auroc"],
        "rows": rows,
        "source": str(results.name) + "/",
    }
    if art:
        payload["threshold_verdict"] = art["A3"]["verdict"]
        payload["threshold_share"] = art["A3"]["nulls"]["median_ratio"][
            "share_of_sensitivity_drop_explained"
        ]["value"]
    if predictor and base["model"].split()[0] not in predictor:
        payload["mismatch"] = (
            f'The predictor audited above is named "{predictor}", which does not name the '
            f"control run's model ({base['model']}). Read the two halves of this card as "
            "separate runs: the controls characterise that model on that variant set, and "
            "say nothing about the scores audited above."
        )
    return payload
