"""The front page may not carry a number that the committed results do not.

site/data.json is the only place the page gets a measurement from, and
scripts/build_site.py is the only thing that writes it. These tests check that the
committed file still matches the results it claims to come from, and that the page
really does read it rather than carrying numbers of its own.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
sys.path.insert(0, str(ROOT / "scripts"))

import build_site  # noqa: E402

DATA = json.loads((SITE / "data.json").read_text(encoding="utf-8"))


def test_data_json_is_what_the_results_say():
    """Regenerating from results/*.json must reproduce the committed file exactly."""
    assert build_site.site_data() == DATA, (
        "site/data.json is out of date with results/. Run: python scripts/build_site.py"
    )


def test_every_estimate_carries_an_interval():
    """CLAUDE.md: never report a bare point estimate."""
    missing = []

    def walk(node, path):
        if isinstance(node, dict):
            if "value" in node and "ci95" in node:
                if node["ci95"] is None:
                    missing.append(path)
                else:
                    lo, hi = node["ci95"]
                    assert lo <= node["value"] <= hi, f"{path}: value outside its interval"
                return
            for k, v in node.items():
                walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for i, v in enumerate(node):
                walk(v, f"{path}[{i}]")

    walk(DATA, "data")
    # One exception, and it is in the results, not invented here: the flank sweep records
    # its native AUROC as a bare number, so the page shows it without an interval.
    assert missing == ["data.controls[1].auroc_native"], missing


def test_the_sets_are_the_ones_the_repository_published():
    by_id = {s["id"]: s for s in DATA["sets"]}
    assert set(by_id) == {"trna", "protein", "trna_wide"}

    # The headline set is the one whose within-gene AUROC the audit refuses to report.
    trna = by_id["trna"]
    assert trna["headline"] is True
    assert trna["within_gene_auroc"] is None
    assert trna["within_gene_pairs"] < 100, "the refusal only makes sense below the minimum"

    # The two sets with enough pairs do report one.
    for ident in ("protein", "trna_wide"):
        s = by_id[ident]
        assert s["within_gene_pairs"] >= 100
        assert s["within_gene_auroc"] is not None

    for s in DATA["sets"]:
        assert s["pathogenic"] + s["benign"] == s["n"]
        assert s["genes"] >= 1


def test_examples_named_by_the_page_exist():
    for name in DATA["examples"]:
        assert (ROOT / "examples" / name).is_file(), f"{name} is not in examples/"
    for s in DATA["sets"]:
        assert s["example"] in DATA["examples"]


def test_figures_the_page_shows_exist():
    for src, _name in build_site.FIGURES:
        assert src.is_file(), f"{src} is missing"


def test_the_wheel_name_matches_the_package_version():
    from seqcontrol import __version__

    assert DATA["seqcontrol_version"] == __version__
    assert DATA["wheel"] == f"seqcontrol-{__version__}-py3-none-any.whl"


def test_the_page_hard_codes_no_measurement():
    """No decimal that looks like an AUROC may be written into the page's own source.

    The page reads every measurement from data.json. A number typed into the HTML or
    JavaScript could drift away from the results without anything noticing, which is
    exactly what this repository must not do.
    """
    allowed = {
        "0.5",  # the floor of the AUROC axis, and the chance line in the CDI formula
        "1.0",  # its ceiling
        "0.1",  # the spacing of its ticks
    }
    offenders = []
    for name in ("index.html", "app.js", "audit.js"):
        text = (SITE / name).read_text(encoding="utf-8")
        for m in re.finditer(r"(?<![\w.])0\.\d+", text):
            if m.group(0) not in allowed:
                line = text[: m.start()].count("\n") + 1
                offenders.append(f"{name}:{line}: {m.group(0)}")
    report = "measurements written into the page instead of read from data.json:\n"
    assert not offenders, report + "\n".join(offenders)


@pytest.mark.parametrize("name", build_site.PAGE_FILES)
def test_assemble_copies_every_page_file(tmp_path, name):
    build_site.assemble(tmp_path)
    assert (tmp_path / name).is_file()


def _frontmatter(text: str) -> dict[str, str]:
    assert text.startswith("---\n"), "a Space card must open with YAML frontmatter"
    block = text.split("---\n", 2)[1]
    out = {}
    for line in block.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


@pytest.mark.parametrize(
    ("path", "sdk"),
    [(SITE / build_site.HF_CARD, "static"), (ROOT / "space" / "README.md", "gradio")],
)
def test_space_cards_pass_the_hub_metadata_rules(path, sdk):
    """HuggingFace rejects an upload whose card metadata is invalid.

    It refused the first deploy of the static Space over short_description, which costs a
    round trip to the Hub to discover. The limits it enforces are checked here instead.
    """
    meta = _frontmatter(path.read_text(encoding="utf-8"))
    assert meta.get("sdk") == sdk
    assert meta.get("title"), "a Space needs a title"
    assert len(meta.get("short_description", "")) <= 60, (
        "the Hub caps short_description at 60 characters"
    )
    assert meta.get("license") == "mit"


def test_the_static_space_card_is_what_assemble_writes(tmp_path):
    build_site.assemble(tmp_path, hf_card=True)
    assert (tmp_path / "README.md").read_bytes() == (SITE / build_site.HF_CARD).read_bytes()
    # index.html must still be there: a static Space serves it as the page.
    assert (tmp_path / "index.html").is_file()


def test_assemble_lays_out_what_the_page_fetches(tmp_path):
    build_site.assemble(tmp_path)
    for example in DATA["examples"]:
        assert (tmp_path / "examples" / example).is_file()
    for _src, figure in build_site.FIGURES:
        assert (tmp_path / "figures" / figure).is_file()
    # Example tables must be byte-identical to the repository's own, like the Space's.
    for example in DATA["examples"]:
        assert (tmp_path / "examples" / example).read_bytes() == (
            ROOT / "examples" / example
        ).read_bytes()
