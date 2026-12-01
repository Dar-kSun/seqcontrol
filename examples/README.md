# Example score tables

Input for `seqcontrol audit` (Tier 1: no model, no GPU). Each file is a slice of
this repo's own committed per-variant scores, rebuilt by
`python scripts/make_example_csvs.py`.

The predictor is Evo 2 `evo2_1b_base` (1B parameters, the smallest Evo 2
checkpoint), shipped FP8 recipe, 1,025 bp windows, scored on one laptop GPU. The
`score` column is -dL, so a higher score means the model finds the variant more
damaging. The audit reproduces the published numbers in `docs/findings.md`
exactly; `tests/test_audit.py` asserts that.

| File | Variants | Pathogenic | From |
|---|---|---|---|
| `mt_trna_strict_evo2_1b_base.csv` | 67 | 44 | `results/baseline_fp8-delayed.csv`, Mt_tRNA |
| `mt_protein_coding_strict_evo2_1b_base.csv` | 241 | 48 | `results/baseline_fp8-delayed.csv`, protein_coding |
| `mt_trna_expanded_evo2_1b_base.csv` | 355 | 44 | `results/baseline_fp8-delayed_expanded.csv`, Mt_tRNA |

**`mt_trna_strict_evo2_1b_base.csv`** — 67 mtDNA tRNA variants: 44 pathogenic (MITOMAP confirmed) and 23 benign (ClinVar 2+ stars). Only 45 within-gene pairs, so the audit refuses the within-gene AUROC.

**`mt_protein_coding_strict_evo2_1b_base.csv`** — 241 mtDNA protein-coding variants: 48 pathogenic (MITOMAP confirmed) and 193 benign (ClinVar 2+ stars). 893 within-gene pairs.

**`mt_trna_expanded_evo2_1b_base.csv`** — 355 mtDNA tRNA variants with benign widened to ClinVar 1+ star (noisier, single-submitter calls included). 544 within-gene pairs.

Run one:

```bash
seqcontrol audit examples/mt_protein_coding_strict_evo2_1b_base.csv \
    --predictor "Evo 2 evo2_1b_base (-dL, 1025 bp windows)" \
    --variant-set "mtDNA protein-coding, MITOMAP + ClinVar 2+ stars"
```

Labels come from MITOMAP (pathogenic) and ClinVar (benign); versions and
checksums are in `data/MANIFEST.md`.
