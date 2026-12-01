"""Build the bundled example CSVs for `seqcontrol audit` from the committed scores.

Usage (no GPU, no network):
    python scripts/make_example_csvs.py

Each example is a slice of a committed results/baseline_*.csv with the score column
turned into a pathogenicity score (-dL, so higher means more likely pathogenic). The
three slices are the three variant sets whose gene-prior and within-gene numbers are
published in docs/findings.md, so `seqcontrol audit` on them must reproduce those
numbers exactly; tests/test_audit.py checks that it does.
"""

from __future__ import annotations

import csv

from seqcontrol import config

EXAMPLES = config.ROOT / "examples"
RES = config.ROOT / "results"

SETS = [
    (
        "mt_trna_strict_evo2_1b_base.csv",
        "baseline_fp8-delayed.csv",
        "Mt_tRNA",
        "67 mtDNA tRNA variants: 44 pathogenic (MITOMAP confirmed) and 23 benign "
        "(ClinVar 2+ stars). Only 45 within-gene pairs, so the audit refuses the "
        "within-gene AUROC.",
    ),
    (
        "mt_protein_coding_strict_evo2_1b_base.csv",
        "baseline_fp8-delayed.csv",
        "protein_coding",
        "241 mtDNA protein-coding variants: 48 pathogenic (MITOMAP confirmed) and 193 "
        "benign (ClinVar 2+ stars). 893 within-gene pairs.",
    ),
    (
        "mt_trna_expanded_evo2_1b_base.csv",
        "baseline_fp8-delayed_expanded.csv",
        "Mt_tRNA",
        "355 mtDNA tRNA variants with benign widened to ClinVar 1+ star (noisier, "
        "single-submitter calls included). 544 within-gene pairs.",
    ),
]

COLUMNS = ["variant", "chrom", "pos", "ref", "alt", "gene", "label", "score"]


def main() -> None:
    EXAMPLES.mkdir(exist_ok=True)
    lines = []
    for name, source, region, description in SETS:
        with open(RES / source, newline="") as fh:
            rows = [r for r in csv.DictReader(fh) if r["region"] == region]
        if not rows:
            raise SystemExit(f"no {region} rows in results/{source}")
        with open(EXAMPLES / name, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(COLUMNS)
            for r in rows:
                variant = f"{r['chrom']}:{r['pos']}{r['ref']}>{r['alt']}"
                # score = -dL: the model makes a damaging variant less probable, so the
                # pathogenicity score is the negated variant score.
                w.writerow([variant, r["chrom"], r["pos"], r["ref"], r["alt"],
                            r["gene"], r["label"], -float(r["delta"])])  # fmt: skip
        n_path = sum(r["label"] == "1" for r in rows)
        print(f"wrote examples/{name}: {len(rows)} variants ({n_path} pathogenic)")
        lines.append((name, source, region, description, len(rows), n_path))

    readme = [
        "# Example score tables",
        "",
        "Input for `seqcontrol audit` (Tier 1: no model, no GPU). Each file is a slice of",
        "this repo's own committed per-variant scores, rebuilt by",
        "`python scripts/make_example_csvs.py`.",
        "",
        "The predictor is Evo 2 `evo2_1b_base` (1B parameters, the smallest Evo 2",
        "checkpoint), shipped FP8 recipe, 1,025 bp windows, scored on one laptop GPU. The",
        "`score` column is -dL, so a higher score means the model finds the variant more",
        "damaging. The audit reproduces the published numbers in `docs/findings.md`",
        "exactly; `tests/test_audit.py` asserts that.",
        "",
        "| File | Variants | Pathogenic | From |",
        "|---|---|---|---|",
    ]
    for name, source, region, _desc, n, n_path in lines:
        readme.append(f"| `{name}` | {n} | {n_path} | `results/{source}`, {region} |")
    readme += [""]
    for name, _source, _region, desc, _n, _p in lines:
        readme += [f"**`{name}`** — {desc}", ""]
    readme += [
        "Run one:",
        "",
        "```bash",
        "seqcontrol audit examples/mt_protein_coding_strict_evo2_1b_base.csv \\",
        '    --predictor "Evo 2 evo2_1b_base (-dL, 1025 bp windows)" \\',
        '    --variant-set "mtDNA protein-coding, MITOMAP + ClinVar 2+ stars"',
        "```",
        "",
        "Labels come from MITOMAP (pathogenic) and ClinVar (benign); versions and",
        "checksums are in `data/MANIFEST.md`.",
        "",
    ]
    (EXAMPLES / "README.md").write_text("\n".join(readme), encoding="utf-8", newline="\n")
    print("wrote examples/README.md")


if __name__ == "__main__":
    main()
