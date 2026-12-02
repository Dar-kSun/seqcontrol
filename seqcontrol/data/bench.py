"""The ClinVar nuclear missense bench: one fixed variant set that many predictors can score.

Why this set exists. `seqcontrol audit` asks how much of a predictor's discrimination a
score that only knows the gene would also reach (docs/gene-identity-leakage.md). Asking
it of several predictors at once only means something if they are all scored on the
*same* variants: an AUROC on one paper's chosen set is not comparable with an AUROC on
another's. This module builds that common set, from the ClinVar release already pinned
in data/MANIFEST.md.

Missense substitutions on the nuclear chromosomes are the choice because that is where
third-party variant-effect predictors overlap: most of them score only missense changes,
and most publish nothing for chrM. The repo's own mtDNA sets stay the place where a
model is run from sequence; this set is for auditing scores that already exist.

Selection rules, all applied to the ClinVar GRCh38 VCF:

1. Chromosomes 1-22, X and Y. chrM is excluded (it is the other set) and so are the
   unplaced and alternate contigs (`NT_...`, `NW_...`).
2. `MC` names `missense_variant`, and the change is one A/C/G/T base for another.
3. A germline classification in `clinvar.PATHOGENIC` or `clinvar.BENIGN`, with a review
   status of at least `min_stars` stars. Uncertain, conflicting and qualified
   classifications are dropped.
4. `GENEINFO` names exactly one gene. Variants in overlapping genes are dropped,
   because a gene-identity analysis needs each variant to belong to one gene.
5. One row per (chrom, pos, ref, alt). Coordinate duplicates are dropped, and if two
   disagree on the label both go.

The reference base is taken on ClinVar's authority. The mtDNA loader checks every `ref`
against the chromosome sequence (`mtdna.combine`); that check is not possible here
without the 3 GB nuclear reference, so it is not done. See
docs/bench-clinvar-missense.md.
"""

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from seqcontrol import config
from seqcontrol.data import clinvar
from seqcontrol.data.vcf import read_vcf
from seqcontrol.variants import Variant

#: Chromosomes 1-22, X, Y, in the order the bench file is sorted in.
NUCLEAR_CHROMS = tuple(str(i) for i in range(1, 23)) + ("X", "Y")

MISSENSE = "missense_variant"

#: Columns of the bench CSV. The first seven are what `seqcontrol audit` reads; a
#: predictor adds a `score` column of its own and changes nothing else.
COLUMNS = ("variant", "chrom", "pos", "ref", "alt", "gene", "label", "clnsig", "allele_id")

BENCH_DIR = config.ROOT / "data" / "bench"


def bench_path(min_stars: int = 2, build: str = config.GENOME_BUILD) -> Path:
    return BENCH_DIR / f"clinvar_missense_{min_stars}star_{build}.csv"


@dataclass(frozen=True)
class BenchVariant:
    """A labelled missense variant with the one gene it belongs to."""

    variant: Variant
    gene: str
    clnsig: str = ""
    allele_id: str = ""

    @property
    def id(self) -> str:
        v = self.variant
        return f"{v.chrom}:{v.pos}{v.ref}>{v.alt}"

    @property
    def label(self) -> int:
        if self.variant.label is None:
            raise ValueError(f"{self.id} has no label; every bench variant must have one")
        return self.variant.label

    def row(self) -> dict[str, str | int]:
        v = self.variant
        return {
            "variant": self.id, "chrom": v.chrom, "pos": v.pos, "ref": v.ref, "alt": v.alt,
            "gene": self.gene, "label": self.label, "clnsig": self.clnsig,
            "allele_id": self.allele_id,
        }  # fmt: skip


def _sort_key(b: BenchVariant) -> tuple[int, int, str]:
    return (NUCLEAR_CHROMS.index(b.variant.chrom), b.variant.pos, b.variant.alt)


def nuclear_missense(path: Path, min_stars: int = 2) -> tuple[list[BenchVariant], dict[str, int]]:
    """Read the ClinVar VCF into the bench set, with a count of everything dropped.

    The second return value is the report that `scripts/fetch_data.py` writes into
    data/MANIFEST.md: a loader that drops most of its input should say so.
    """
    accepted = clinvar.accepted_review_statuses(min_stars)
    report: Counter = Counter()
    by_coord: dict[tuple[str, int, str, str], BenchVariant] = {}
    conflicting: set[tuple[str, int, str, str]] = set()

    for rec in read_vcf(path):
        if rec.chrom == "MT":
            report["mitochondrial, excluded"] += 1
            continue
        if rec.chrom not in NUCLEAR_CHROMS:
            report["unplaced or alternate contig"] += 1
            continue
        if MISSENSE not in rec.info.get("MC", ""):
            continue
        single_base = (
            len(rec.ref) == 1 and len(rec.alt) == 1 and rec.ref in "ACGT" and rec.alt in "ACGT"
        )
        if not single_base:
            report["not a single-base substitution"] += 1
            continue
        report["missense substitutions read"] += 1
        if rec.info.get("CLNREVSTAT") not in accepted:
            report[f"under {min_stars} review stars"] += 1
            continue
        clnsig = rec.info.get("CLNSIG", "")
        label = clinvar.label_of(clnsig)
        if label is None:
            report["not classified pathogenic or benign"] += 1
            continue
        gene_info = rec.info.get("GENEINFO", "")
        if not gene_info or "|" in gene_info:
            report["no single gene"] += 1
            continue

        key = (rec.chrom, rec.pos, rec.ref, rec.alt)
        found = by_coord.get(key)
        if found is not None:
            report["coordinate duplicate"] += 1
            if found.label != label:
                conflicting.add(key)
            continue
        by_coord[key] = BenchVariant(
            Variant(rec.chrom, rec.pos, rec.ref, rec.alt, label=label),
            gene=gene_info.split(":")[0],
            clnsig=clnsig,
            allele_id=rec.info.get("ALLELEID", ""),
        )

    for key in conflicting:
        by_coord.pop(key, None)
    report["labelled both ways, dropped"] = len(conflicting)

    out = sorted(by_coord.values(), key=_sort_key)
    report["pathogenic"] = sum(b.label == 1 for b in out)
    report["benign"] = sum(b.label == 0 for b in out)
    report["genes"] = len({b.gene for b in out})
    return out, dict(report)


def gene_counts(rows: list[BenchVariant]) -> dict[str, Counter]:
    """gene -> a Counter of its labels."""
    counts: dict[str, Counter] = defaultdict(Counter)
    for b in rows:
        counts[b.gene][b.label] += 1
    return dict(counts)


def within_gene_pairs(rows: list[BenchVariant]) -> int:
    """Label-discordant pairs inside a gene: the unit the within-gene AUROC is built on."""
    return sum(c[1] * c[0] for c in gene_counts(rows).values())


def in_balanced_genes(rows: list[BenchVariant], min_per_class: int = 5) -> list[BenchVariant]:
    """The rows in genes holding at least `min_per_class` pathogenic and that many benign.

    Genes with only one class contribute no within-gene pairs, so they can only move the
    gene prior. Restricting to balanced genes gives a subset where the within-gene
    question is well powered; the whole set is what a predictor is usually judged on. The
    two are reported side by side, not one instead of the other: see
    docs/bench-clinvar-missense.md.
    """
    if min_per_class < 1:
        raise ValueError("min_per_class must be at least 1")
    counts = gene_counts(rows)
    keep = {g for g, c in counts.items() if c[1] >= min_per_class and c[0] >= min_per_class}
    return [b for b in rows if b.gene in keep]


def write_csv(rows: list[BenchVariant], path: Path) -> Path:
    """Write the bench CSV, with LF line endings so its checksum is the same everywhere."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(COLUMNS), lineterminator="\n")
        w.writeheader()
        for b in rows:
            w.writerow(b.row())
    return path


def read_bench_csv(path: Path) -> list[BenchVariant]:
    """Read a bench CSV back, for checking a committed file against the loader."""
    out = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            out.append(
                BenchVariant(
                    Variant(
                        row["chrom"],
                        int(row["pos"]),
                        row["ref"],
                        row["alt"],
                        label=int(row["label"]),
                    ),
                    gene=row["gene"],
                    clnsig=row.get("clnsig", ""),
                    allele_id=row.get("allele_id", ""),
                )  # fmt: skip
            )
    return out


def load(raw: Path = config.DATA_RAW, min_stars: int = 2) -> tuple[list[BenchVariant], dict]:
    """Fetch the ClinVar VCF (once) and build the bench set from it."""
    return nuclear_missense(clinvar.fetch_clinvar_vcf(raw), min_stars)
