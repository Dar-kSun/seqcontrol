"""Assemble the static site in `site/` from the committed results.

Two jobs, kept separate on purpose:

1. `site_data()` reads `results/*.json` and emits every number the page shows.
   The page hard-codes no measurement; it reads `site/data.json`. That keeps the
   repo's rule that each published number is traceable to a command here, and
   `tests/test_site.py` fails if the committed `data.json` drifts from the
   results it claims to come from.
2. `assemble()` copies the page, its figures, the example score tables and the
   wheel into an output directory for GitHub Pages.

    python scripts/build_site.py --check      # is data.json current?
    python scripts/build_site.py              # rewrite site/data.json
    python scripts/build_site.py --out _site  # full directory to deploy
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
SITE = ROOT / "site"
DATA = SITE / "data.json"

PAGE_FILES = ("index.html", "style.css", "app.js", "audit.js", "data.json")

# The HuggingFace Space card: frontmatter plus a description, copied in as README.md.
# A *static* Space is free; a Gradio one is not (see docs/space.md).
HF_CARD = "huggingface-card.md"

# Figures the page shows, as (source, name in the output).
FIGURES = (
    (RESULTS / "flank_sweep.png", "flank_sweep.png"),
    (RESULTS / "trust_card_tRNA.png", "trust_card_tRNA.png"),
)
EXAMPLE_CSVS = (
    "mt_trna_strict_evo2_1b_base.csv",
    "mt_protein_coding_strict_evo2_1b_base.csv",
    "mt_trna_expanded_evo2_1b_base.csv",
)


def _load(name: str) -> dict:
    path = RESULTS / name
    if not path.is_file():
        raise SystemExit(f"{path} is missing: run the analysis scripts before building the site")
    return json.loads(path.read_text(encoding="utf-8"))


def _est(d: dict, *keys: str) -> dict:
    """Pull a {value, ci95} estimate out of nested results, or fail loudly."""
    node: Any = d
    for k in keys:
        if not isinstance(node, dict) or k not in node:
            raise SystemExit(f"results are missing {'.'.join(keys)}: cannot build the site")
        node = node[k]
    if not (isinstance(node, dict) and "value" in node and "ci95" in node):
        raise SystemExit(f"{'.'.join(keys)} is not an estimate with an interval: {node!r}")
    return {"value": node["value"], "ci95": list(node["ci95"])}


def _version() -> str:
    """The package version, read from the package itself."""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from seqcontrol import __version__

    return __version__


def _arm(d: dict, ident: str, name: str, example: str) -> dict:
    """One within-gene arm (results/within_gene_arm*.json) as the page wants it."""
    return {
        "id": ident,
        "name": name,
        "example": example,
        "n": d["n_variants"],
        "pathogenic": d["n_pathogenic"],
        "benign": d["n_variants"] - d["n_pathogenic"],
        "genes": d["n_genes"],
        "auroc": _est(d, "auroc_whole_set"),
        "gene_prior_loo": _est(d, "gene_prior_auroc_leave_one_variant_out"),
        "gene_prior_in_sample": _est(d, "gene_prior_auroc_in_sample_upper_bound"),
        "within_gene_pairs": d["within_gene_pairs"],
        "within_gene_auroc": _est(d, "within_gene_auroc"),
        "headline": False,
        "description": d["description"],
        # Arm 2 carries no verdict string; the page shows one only where the results state one.
        "note": d.get("verdict"),
    }


def site_data() -> dict:
    """Every number the page displays, read out of the committed results."""
    confound = _load("gene_confound.json")
    arm1 = _load("within_gene_arm1.json")
    arm2 = _load("within_gene_arm2.json")
    swap = _load("permutation_trna-swap.json")
    flank = _load("flank_sweep.json")

    trna = {
        "id": "trna",
        "name": "mtDNA tRNA, strict labels",
        "example": EXAMPLE_CSVS[0],
        "n": confound["variants"]["n"],
        "pathogenic": confound["variants"]["pathogenic"],
        "benign": confound["variants"]["n"] - confound["variants"]["pathogenic"],
        "genes": confound["variants"]["genes"],
        "auroc": _est(confound, "native_auroc_gene_cluster_ci"),
        "gene_prior_loo": _est(confound, "B1", "gene_prior_auroc_leave_one_variant_out"),
        "gene_prior_in_sample": _est(confound, "B1", "gene_prior_auroc_in_sample_upper_bound"),
        "within_gene_pairs": confound["B2"]["within_gene_pairs"],
        "within_gene_auroc": None,
        "headline": True,
        "description": "tRNA variants, strict labels",
        "note": confound["B2"]["verdict"],
    }

    sets = [
        trna,
        _arm(arm1, "protein", "mtDNA protein-coding, strict labels", EXAMPLE_CSVS[1]),
        _arm(arm2, "trna_wide", "mtDNA tRNA, wider benign labels", EXAMPLE_CSVS[2]),
    ]

    controls = [
        {
            "name": "tRNA swap (cyclic permutation)",
            "what": "each tRNA moved into another tRNA's slot, carrying its own sequence",
            "auroc_native": _est(swap, "auroc_native"),
            "auroc_control": _est(swap, "auroc_control"),
            "cdi": _est(swap, "cdi"),
        },
        {
            "name": "flank shuffle, radius 0 bp",
            "what": "everything outside the tRNA dinucleotide-shuffled, 10 seeds",
            "auroc_native": {"value": flank["auroc_native"], "ci95": None},
            "auroc_control": _est(flank, "per_radius", "0", "auroc"),
            "cdi": _est(flank, "per_radius", "0", "cdi"),
        },
    ]

    sweep = {
        "radii": list(flank["radii_bp"]),
        "n_seeds": flank["n_seeds"],
        "auroc": [_est(flank, "per_radius", str(r), "auroc") for r in flank["radii_bp"]],
        "spearman": [_est(flank, "per_radius", str(r), "spearman") for r in flank["radii_bp"]],
    }

    version = _version()
    return {
        "note": "Generated by scripts/build_site.py from results/*.json. Do not edit by hand.",
        "seqcontrol_version": version,
        "wheel": f"seqcontrol-{version}-py3-none-any.whl",
        "model": confound["model"],
        "window_bp": flank["window_bp"],
        "n_boot": confound["native_auroc_gene_cluster_ci"]["n_boot"],
        "sets": sets,
        "controls": controls,
        "flank_sweep": sweep,
        "examples": list(EXAMPLE_CSVS),
    }


def write_data() -> bool:
    """Write site/data.json. True if it changed."""
    SITE.mkdir(parents=True, exist_ok=True)
    text = json.dumps(site_data(), indent=2) + "\n"
    old = DATA.read_text(encoding="utf-8") if DATA.is_file() else None
    if old == text:
        return False
    DATA.write_text(text, encoding="utf-8", newline="\n")
    return True


def assemble(out: Path, wheel: Path | None = None, hf_card: bool = False) -> None:
    """Copy the page and everything it loads into `out`."""
    out.mkdir(parents=True, exist_ok=True)
    for name in PAGE_FILES:
        shutil.copy2(SITE / name, out / name)

    if hf_card:
        shutil.copy2(SITE / HF_CARD, out / "README.md")

    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    for src, name in FIGURES:
        if src.is_file():
            shutil.copy2(src, figures / name)

    examples = out / "examples"
    examples.mkdir(exist_ok=True)
    for name in EXAMPLE_CSVS:
        src = ROOT / "examples" / name
        if src.is_file():
            shutil.copy2(src, examples / name)

    if wheel is not None:
        if not wheel.is_file():
            raise SystemExit(f"{wheel} is not a file")
        wheels = out / "wheels"
        wheels.mkdir(exist_ok=True)
        shutil.copy2(wheel, wheels / wheel.name)
        expected = site_data()["wheel"]
        if wheel.name != expected:
            print(f"warning: wheel is {wheel.name}, data.json expects {expected}", file=sys.stderr)


def main() -> int:
    p = argparse.ArgumentParser(description="Build the static site from the committed results.")
    p.add_argument("--check", action="store_true", help="fail if site/data.json is out of date")
    p.add_argument("--out", type=Path, help="also assemble the full site into this directory")
    p.add_argument("--wheel", type=Path, help="the built seqcontrol wheel to serve with the page")
    p.add_argument(
        "--hf-card",
        action="store_true",
        help="also write the HuggingFace Space card as README.md (for a static Space)",
    )
    a = p.parse_args()

    if a.check:
        if write_data():
            print("site/data.json was out of date; it has been rewritten", file=sys.stderr)
            return 1
        print("site/data.json is current")
        return 0

    changed = write_data()
    print(f"site/data.json {'rewritten' if changed else 'already current'}")
    if a.out:
        assemble(a.out, a.wheel, a.hf_card)
        print(f"site assembled in {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
