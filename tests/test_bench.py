"""Bench loader tests on a small excerpt of the real ClinVar nuclear VCF (no network).

The fixture carries one row for each rule in seqcontrol/data/bench.py, so these tests
fail if a rule changes silently.
"""

from pathlib import Path

import pytest

from seqcontrol import audit
from seqcontrol.data import bench

FIXTURES = Path(__file__).parent / "fixtures"
SAMPLE = FIXTURES / "clinvar_nuclear_sample.vcf"


@pytest.fixture
def rows():
    return bench.nuclear_missense(SAMPLE)[0]


@pytest.fixture
def report():
    return bench.nuclear_missense(SAMPLE)[1]


def keys(rows):
    return {(b.id, b.gene, b.label) for b in rows}


def test_keeps_two_star_pathogenic_and_benign_missense(rows):
    assert keys(rows) == {
        ("1:100000C>T", "GENEA", 0),  # Benign, multiple submitters
        ("1:100100G>A", "GENEA", 1),  # Pathogenic, multiple submitters
        ("1:100200T>C", "GENEA", 1),  # Likely_pathogenic, expert panel
        ("1:100700C>T", "GENEA", 0),  # Likely_benign, multiple submitters
        ("2:200000C>T", "GENEB", 1),  # Pathogenic/Likely_pathogenic
        ("2:200100G>A", "GENEB", 0),  # Benign/Likely_benign, practice guideline
        ("3:300100G>A", "GENEC", 0),  # kept once, though ClinVar lists it twice
    }


def test_rows_are_sorted_by_chromosome_then_position(rows):
    assert [b.id for b in rows] == sorted(
        [b.id for b in rows], key=lambda i: (int(i.split(":")[0]), int(i.split(":")[1][:-3]))
    )


def test_report_names_every_reason_a_row_was_dropped(report):
    assert report["under 2 review stars"] == 2  # single submitter, and conflicting
    assert report["not classified pathogenic or benign"] == 1  # Pathogenic|other
    assert report["no single gene"] == 1  # GENEINFO lists GENEA and GENEB
    assert report["not a single-base substitution"] == 1  # AG>TC
    assert report["mitochondrial, excluded"] == 1
    assert report["unplaced or alternate contig"] == 1  # NT_187633.1
    assert report["coordinate duplicate"] == 2
    assert report["labelled both ways, dropped"] == 1  # 3:300000C>T is both
    assert (report["pathogenic"], report["benign"], report["genes"]) == (3, 4, 3)


def test_a_coordinate_labelled_both_ways_is_dropped_entirely(rows):
    assert not [b for b in rows if b.id == "3:300000C>T"]


def test_synonymous_variants_are_not_in_the_set(rows):
    assert not [b for b in rows if b.id == "1:100400A>G"]


def test_one_star_widens_the_set_by_single_submitter_rows():
    strict = keys(bench.nuclear_missense(SAMPLE, min_stars=2)[0])
    widened = keys(bench.nuclear_missense(SAMPLE, min_stars=1)[0])
    assert strict < widened
    assert widened - strict == {("1:69134A>G", "GENEA", 0)}
    with pytest.raises(ValueError):
        bench.nuclear_missense(SAMPLE, min_stars=0)


def test_within_gene_pairs_counts_discordant_pairs_per_gene(rows):
    # GENEA has 2 of each class (4 pairs), GENEB 1 of each (1), GENEC only benign (0).
    assert bench.within_gene_pairs(rows) == 5


def test_balanced_genes_keeps_only_genes_with_both_classes_in_number(rows):
    assert {b.gene for b in bench.in_balanced_genes(rows, min_per_class=2)} == {"GENEA"}
    assert {b.gene for b in bench.in_balanced_genes(rows, min_per_class=1)} == {"GENEA", "GENEB"}
    assert bench.in_balanced_genes(rows, min_per_class=99) == []
    with pytest.raises(ValueError):
        bench.in_balanced_genes(rows, min_per_class=0)


def test_csv_round_trip_keeps_every_field(rows, tmp_path):
    path = bench.write_csv(rows, tmp_path / "bench.csv")
    assert bench.read_bench_csv(path) == rows


def test_csv_is_written_with_lf_endings_so_its_checksum_is_portable(rows, tmp_path):
    path = bench.write_csv(rows, tmp_path / "bench.csv")
    raw = path.read_bytes()
    assert b"\r\n" not in raw
    assert raw.startswith(",".join(bench.COLUMNS).encode() + b"\n")


def test_the_bench_csv_is_what_seqcontrol_audit_reads(rows, tmp_path):
    """A predictor adds one score column to the bench file and audits it unchanged."""
    path = bench.write_csv(rows, tmp_path / "bench.csv")
    lines = path.read_text(encoding="utf-8").splitlines()
    scored = tmp_path / "scored.csv"
    scored.write_text(
        "\n".join(
            [lines[0] + ",score"] + [line + f",{i / 10:.3f}" for i, line in enumerate(lines[1:])]
        )
        + "\n",
        encoding="utf-8",
    )
    table = audit.read_scores(scored)
    assert len(table) == len(rows)
    counts = table.counts()
    assert counts["n_pathogenic"] == 3
    assert counts["n_benign"] == 4
    assert counts["n_genes"] == 3
    assert counts["n_genes_with_both_classes"] == 2
    assert table.skipped == {}


def test_committed_bench_file_matches_the_loader_rules():
    """The committed set is the loader's output, not a file edited by hand."""
    path = bench.bench_path()
    if not path.exists():
        pytest.skip(f"{path.name} is not committed in this checkout")
    rows = bench.read_bench_csv(path)
    assert len(rows) == len({b.id for b in rows})  # no duplicate coordinates
    assert all(b.variant.chrom in bench.NUCLEAR_CHROMS for b in rows)
    assert all(b.label in (0, 1) for b in rows)
    assert all(b.gene and ":" not in b.gene and "|" not in b.gene for b in rows)
    assert rows == sorted(rows, key=bench._sort_key)


def test_space_examples_are_byte_identical_copies():
    """space/ is uploaded alone, so it carries its own copy of two example tables."""
    root = Path(__file__).resolve().parent.parent
    copies = sorted((root / "space" / "examples").glob("*.csv"))
    assert copies, "space/examples holds no CSVs"
    for copy in copies:
        original = root / "examples" / copy.name
        assert original.exists(), f"{copy.name} has no original in examples/"
        assert copy.read_bytes() == original.read_bytes(), (
            f"space/examples/{copy.name} has drifted from examples/{copy.name}; "
            "copy it across again"
        )
