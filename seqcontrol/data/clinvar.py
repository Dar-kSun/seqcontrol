"""ClinVar germline classifications: the label vocabulary, and benign mtDNA variants.

Label rule: a single-base variant is benign if its ClinVar germline classification is
Benign, Likely_benign or Benign/Likely_benign, and pathogenic if it is Pathogenic,
Likely_pathogenic or Pathogenic/Likely_pathogenic, with a review status of at least two
stars: criteria provided by multiple submitters with no conflicts, reviewed by expert
panel, or practice guideline.

The widened set used as a sensitivity analysis (docs/plan-v0.3-within-gene.md) also
accepts one star: criteria provided by a single submitter. Conflicting classifications,
and classifications carrying a qualifier (`Pathogenic|other`, `Likely_pathogenic,
_low_penetrance`), are never accepted: the sets below match exactly.

The same vocabulary labels the nuclear missense bench in `seqcontrol/data/bench.py`.
"""

from __future__ import annotations

from pathlib import Path

from seqcontrol import config
from seqcontrol.data.cache import fetch
from seqcontrol.data.vcf import read_vcf
from seqcontrol.variants import Variant

BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}
PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
MIN_TWO_STARS = {
    "criteria_provided,_multiple_submitters,_no_conflicts",
    "reviewed_by_expert_panel",
    "practice_guideline",
}
MIN_ONE_STAR = MIN_TWO_STARS | {"criteria_provided,_single_submitter"}


def accepted_review_statuses(min_stars: int = 2) -> set[str]:
    """The CLNREVSTAT values worth at least `min_stars` stars."""
    if min_stars not in (1, 2):
        raise ValueError("min_stars must be 1 or 2")
    return MIN_TWO_STARS if min_stars == 2 else MIN_ONE_STAR


def label_of(clnsig: str | None) -> int | None:
    """1 for pathogenic, 0 for benign, None for anything else (VUS, conflicting, ...)."""
    if clnsig in PATHOGENIC:
        return 1
    if clnsig in BENIGN:
        return 0
    return None


def benign_mt_variants(path: Path, min_stars: int = 2) -> list[Variant]:
    accepted = accepted_review_statuses(min_stars)
    out = []
    for rec in read_vcf(path, chrom="MT"):
        if rec.info.get("CLNSIG") not in BENIGN:
            continue
        if rec.info.get("CLNREVSTAT") not in accepted:
            continue
        if len(rec.ref) == 1 and len(rec.alt) == 1 and rec.alt in "ACGT":
            out.append(Variant("MT", rec.pos, rec.ref, rec.alt, label=0))
    return out


def fetch_clinvar_vcf(raw: Path = config.DATA_RAW) -> Path:
    return fetch(config.CLINVAR_VCF_URLS, raw / f"clinvar_{config.CLINVAR_RELEASE}.vcf.gz")
