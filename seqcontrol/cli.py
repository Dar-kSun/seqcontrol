"""Command-line entry point: seqcontrol audit / reaudit / controls / bench / card / run / smoke."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import typer

from seqcontrol import __version__, config

app = typer.Typer(help="Control experiments for genomic language models.", no_args_is_help=True)

# Each run step is a script in scripts/; GPU steps need the Evo 2 environment.
STEPS = {
    "data": ["scripts/fetch_data.py"],
    "baseline": ["scripts/01_baseline.py"],
    "swap": ["scripts/02_permutation.py", "--control", "trna-swap"],
    "rotation": ["scripts/02_permutation.py", "--control", "window-rotation"],
    "sweep": ["scripts/03_flank_sweep.py"],
}
GPU_STEPS = {"baseline", "swap", "rotation", "sweep"}
CSV_STEPS = {"swap", "rotation", "sweep"}  # can recompute summaries without a GPU
CONTROL_STEPS = ["swap", "rotation", "sweep"]


# ruff's B008 asks for one singleton per non-scalar default, so the Path and list
# options live here rather than inline in the signatures.
SCORES_ARG = typer.Argument(..., exists=True, dir_okay=False,
                            help="CSV with gene, label and score columns.")  # fmt: skip
PANEL_OPT = typer.Option([], "--panel", metavar="NAME=FILE",
                         help="Gene list to report separately; repeatable.")  # fmt: skip
CONTROLS_OPT = typer.Option(None, exists=True, file_okay=False,
                            help="Directory of control results to attach (Tier 2).")  # fmt: skip
OUT_OPT = typer.Option(Path("."), help="Where to write the card and the JSON.")
SAVE_CONFIG_OPT = typer.Option(None, help="Write a config for `seqcontrol reaudit`.")
STORED_ARG = typer.Argument(..., exists=True, dir_okay=False,
                            help="Config written by `seqcontrol audit --save-config`.")  # fmt: skip
NEW_SCORES_OPT = typer.Option(None, exists=True, dir_okay=False,
                              help="New scores; defaults to the stored path.")  # fmt: skip
GENES_OPT = typer.Option(None, exists=True, dir_okay=False,
                         help="Keep only the genes listed in this file, one per line.")  # fmt: skip
BENCH_OUT_OPT = typer.Option(None, dir_okay=False, help="Write the selected rows here as CSV.")


@app.callback()
def main() -> None:
    """Control experiments for genomic language models."""


@app.command()
def version() -> None:
    """Print the installed seqcontrol version."""
    typer.echo(__version__)


def _parse_panels(specs: list[str]) -> dict[str, list[str]]:
    from seqcontrol.audit import read_gene_list

    panels = {}
    for spec in specs:
        name, sep, path = spec.partition("=")
        if not sep:
            name, path = Path(spec).stem, spec
        if not Path(path).exists():
            raise typer.BadParameter(f"no such gene list: {path}")
        panels[name] = read_gene_list(path)
        if not panels[name]:
            raise typer.BadParameter(f"{path} lists no genes")
    return panels


@app.command()
def audit(
    scores: Path = SCORES_ARG,
    predictor: str = typer.Option("unnamed predictor", help="What produced the scores."),
    variant_set: str = typer.Option("unnamed variant set", help="Which variants these are."),
    label_source: str = typer.Option("not stated", help="Where the labels came from."),
    panel: list[str] = PANEL_OPT,
    score_column: str = typer.Option("score"),
    label_column: str = typer.Option("label"),
    gene_column: str = typer.Option("gene"),
    direction: str = typer.Option("higher-is-pathogenic", help="Which way the score runs."),
    controls: Path = CONTROLS_OPT,
    out: Path = OUT_OPT,
    n_boot: int = typer.Option(2000, help="Bootstrap resamples of whole genes."),
    seed: int = typer.Option(0),
    min_pairs: int = typer.Option(100, help="Within-gene pairs needed for an AUROC."),
    bins: int = typer.Option(10, help="Calibration bins."),
    save_config: Path = SAVE_CONFIG_OPT,
) -> None:
    """Tier 1: audit a predictor's scores. No model, no GPU, no downloads.

    Reports the predictor's AUROC, how much of it a score that sees only the gene already
    gets (gene-identity leakage), whether it discriminates within genes, and how its
    scores line up with observed rates. Writes a card and the JSON behind it.
    """
    from seqcontrol import audit as A
    from seqcontrol.card import controls_payload, render_card

    if direction not in A.DIRECTIONS:
        raise typer.BadParameter(f"direction must be one of {', '.join(A.DIRECTIONS)}")
    panels = _parse_panels(panel)
    try:
        table = A.read_scores(scores, score_column, label_column, gene_column, direction)
    except ValueError as e:
        raise typer.BadParameter(str(e)) from None

    result = A.audit(table, predictor, variant_set, label_source, panels,
                     n_boot, seed, min_pairs, bins)  # fmt: skip
    quoted = [f'--{k} "{v}"' for k, v in [("predictor", predictor), ("variant-set", variant_set),
                                          ("label-source", label_source)]]  # fmt: skip
    result["command"] = " ".join(
        ["seqcontrol audit", str(scores), *quoted]
        + [f"--panel {name}=<gene list>" for name in panels]
        + ([f"--controls {controls}"] if controls else [])
        + [f"--n-boot {n_boot}", f"--seed {seed}", f"--min-pairs {min_pairs}", f"--bins {bins}"]
    )
    payload = None
    if controls:
        try:
            payload = controls_payload(controls, predictor)
        except (FileNotFoundError, KeyError) as e:
            raise typer.BadParameter(f"cannot attach controls from {controls}: {e}") from None
        result["tier"] = 2
        result["controls"] = payload

    out.mkdir(parents=True, exist_ok=True)
    stem = scores.stem
    json_path = out / f"{stem}_audit.json"
    card_path = out / f"{stem}_card.md"
    json_path.write_text(json.dumps(result, indent=2) + "\n", newline="\n")
    card_path.write_text(render_card(result, payload), encoding="utf-8", newline="\n")

    if save_config:
        save_config.parent.mkdir(parents=True, exist_ok=True)
        save_config.write_text(
            json.dumps({
                "seqcontrol_version": __version__,
                "created": result["generated_at"],
                "scores": {"path": str(scores.resolve()), "sha256": table.sha256},
                "options": {
                    "predictor": predictor,
                    "variant_set": variant_set,
                    "label_source": label_source,
                    "score_column": score_column,
                    "label_column": label_column,
                    "gene_column": gene_column,
                    "direction": direction,
                    "n_boot": n_boot,
                    "seed": seed,
                    "min_pairs": min_pairs,
                    "bins": bins,
                },
                "panels": {name: genes for name, genes in panels.items()},
                "baseline": result,
            }, indent=2) + "\n", newline="\n",
        )  # fmt: skip

    _echo_audit(result)
    typer.echo(f"\nwrote {card_path} and {json_path}")
    if save_config:
        typer.echo(f"wrote {save_config} (re-run it later with: seqcontrol reaudit {save_config})")


def _fmt(d: dict | None, spec: str = ".3f") -> str:
    if d is None or d.get("value") is None:
        return "not reported"
    lo, hi = d["ci95"]
    if lo is None:
        return f"{d['value']:{spec}} (no interval)"
    return f"{d['value']:{spec}} [{lo:{spec}}, {hi:{spec}}]"


def _echo_audit(result: dict) -> None:
    scope = result["overall"]
    c = scope["counts"]
    typer.echo(f"{result['predictor']} on {result['variant_set']}")
    typer.echo(f"  {c['n_variants']} variants ({c['n_pathogenic']} pathogenic, "
               f"{c['n_benign']} benign) in {c['n_genes']} genes")  # fmt: skip
    disc, prior, within = (
        scope["discrimination"],
        scope["gene_identity_leakage"],
        scope["within_gene"],
    )
    if disc:
        typer.echo(f"  AUROC                            {_fmt(disc['auroc'])}")
    if prior:
        typer.echo(f"  gene prior, leave-one-out        "
                   f"{_fmt(prior['gene_prior_auroc_leave_one_variant_out'])}")  # fmt: skip
        typer.echo(f"  gene prior, in-sample            "
                   f"{_fmt(prior['gene_prior_auroc_in_sample_upper_bound'])}")  # fmt: skip
        typer.echo(f"  leakage index (loo to in-sample) "
                   f"{_fmt(prior['leakage_index_leave_one_variant_out'], '.2f')} to "
                   f"{_fmt(prior['leakage_index_in_sample_upper_bound'], '.2f')}")  # fmt: skip
    if within:
        typer.echo(f"  within-gene pairs                {within['within_gene_pairs']} "
                   f"(minimum {within['minimum_pairs_required']})")  # fmt: skip
        typer.echo(f"  within-gene AUROC                {_fmt(within['within_gene_auroc'])}")
    for name, panel in result["panels"].items():
        typer.echo(f"  panel {name}: {panel['counts']['n_variants']} variants, "
                   f"{panel['verdict']['code']}")  # fmt: skip
    typer.echo(f"  -> {scope['verdict']['code']}: {scope['verdict']['text']}")


@app.command()
def reaudit(
    stored: Path = STORED_ARG,
    scores: Path = NEW_SCORES_OPT,
    predictor: str = typer.Option(None, help="Name of the new predictor or checkpoint."),
    out: Path = OUT_OPT,
) -> None:
    """Re-run a stored audit configuration and report what moved.

    For when a vendor ships a new checkpoint. Everything but the scores is taken from the
    stored config, so the comparison is like for like. Deltas get a paired interval only
    when both runs cover exactly the same variants.
    """
    from seqcontrol import audit as A
    from seqcontrol.card import render_card

    cfg = json.loads(stored.read_text())
    opt = cfg["options"]
    old_path = Path(cfg["scores"]["path"])
    new_path = scores or old_path
    table = A.read_scores(new_path, opt["score_column"], opt["label_column"],
                          opt["gene_column"], opt["direction"])  # fmt: skip
    result = A.audit(table, predictor or opt["predictor"], opt["variant_set"],
                     opt["label_source"], cfg.get("panels"), opt["n_boot"], opt["seed"],
                     opt["min_pairs"], opt["bins"])  # fmt: skip
    result["command"] = f"seqcontrol reaudit {stored} --scores {new_path}"
    result["reaudit_of"] = {
        "config": str(stored),
        "previous_predictor": opt["predictor"],
        "previous_scores": {"file": Path(old_path).name, "sha256": cfg["scores"]["sha256"]},
        "previous_generated_at": cfg["created"],
    }

    if old_path.exists():
        before = A.read_scores(old_path, opt["score_column"], opt["label_column"],
                               opt["gene_column"], opt["direction"])  # fmt: skip
        if before.sha256 != cfg["scores"]["sha256"]:
            result["reaudit_of"]["warning"] = (
                "the stored scores file has changed since the config was written, so the "
                "comparison is against its current contents, not the audited ones"
            )
        result["delta"] = A.compare(before, table, opt["n_boot"], opt["seed"], opt["min_pairs"])
    else:
        result["delta"] = {
            "error": f"the previous scores are no longer at {old_path}, so no paired "
            "comparison is possible; the stored baseline numbers are in the config"
        }

    out.mkdir(parents=True, exist_ok=True)
    json_path = out / f"{new_path.stem}_reaudit.json"
    card_path = out / f"{new_path.stem}_reaudit_card.md"
    json_path.write_text(json.dumps(result, indent=2) + "\n", newline="\n")
    card_path.write_text(render_card(result, None), encoding="utf-8", newline="\n")

    _echo_audit(result)
    d = result["delta"]
    typer.echo(f"\nagainst {opt['predictor']} ({cfg['created'][:10]}):")
    if "error" in d:
        typer.echo(f"  {d['error']}")
    else:
        kind = "paired" if d["paired"] else "point differences, unpaired"
        typer.echo(f"  {d['n_variants_shared']} shared variants ({kind})")
        typer.echo(f"  AUROC             {_fmt(d['auroc_delta'], '+.3f')}")
        typer.echo(f"  within-gene AUROC {_fmt(d['within_gene_auroc_delta'], '+.3f')}")
        typer.echo(f"  {d['note']}")
    typer.echo(f"\nwrote {card_path} and {json_path}")


@app.command()
def controls(
    step: str = typer.Argument("all", help=f"one of: {', '.join(CONTROL_STEPS)}, all"),
    model: str = typer.Option("evo2", help="Adapter spec, e.g. evo2:evo2_1b_base:fp8-delayed."),
    from_csv: bool = typer.Option(False, help="Recompute summaries from saved CSVs (no GPU)."),
) -> None:
    """Tier 2: the perturbation controls. Needs the model, not just its scores.

    Each control re-scores the variants with the sequence around the gene changed and the
    gene's own bases untouched, so it measures how much of the score came from context.
    """
    from seqcontrol.models import available, get_adapter

    if not from_csv:
        try:
            adapter = get_adapter(model)
        except ValueError as e:
            raise typer.BadParameter(str(e)) from None
        typer.echo(f"model: {getattr(adapter, 'label', adapter.name)} "
                   f"(adapters available: {', '.join(available())})")  # fmt: skip
        if model.split(":")[0] != "evo2":
            raise typer.BadParameter(
                "the control scripts currently build the Evo 2 adapter themselves; see "
                "docs/adapters.md for what has to change to drive another model"
            )
    names = CONTROL_STEPS if step == "all" else [step]
    for name in names:
        if name not in CONTROL_STEPS:
            raise typer.BadParameter(
                f"unknown control {name!r}; choose from {', '.join(CONTROL_STEPS)}"
            )
    for name in names:
        _run_step(name, from_csv)


def _run_step(name: str, from_csv: bool) -> None:
    if from_csv and name not in CSV_STEPS:
        typer.echo(f"skip {name}: no --from-csv mode")
        return
    cmd = [sys.executable, *STEPS[name], *(["--from-csv"] if from_csv else [])]
    if name in GPU_STEPS and not from_csv:
        typer.echo(f"{name}: needs the Evo 2 GPU environment (docs/model-choice.md)")
    typer.echo("$ " + " ".join(cmd[1:]))
    code = subprocess.call(cmd, cwd=config.ROOT)
    if code != 0:
        raise typer.Exit(code)


@app.command()
def bench(
    min_per_class: int = typer.Option(
        1, help="Keep only genes with this many variants of each class (1 keeps everything)."
    ),
    genes: Path = GENES_OPT,
    out: Path = BENCH_OUT_OPT,
) -> None:
    """Describe the committed ClinVar nuclear missense bench, or write a subset of it.

    The bench is the fixed variant set several predictors can be audited on, so their
    numbers are comparable (docs/bench-clinvar-missense.md). Add a `score` column to the
    file this writes and hand it to `seqcontrol audit`.
    """
    from seqcontrol.audit import read_gene_list
    from seqcontrol.data import bench as bench_data

    path = bench_data.bench_path()
    if not path.exists():
        raise typer.BadParameter(
            f"{path.relative_to(config.ROOT).as_posix()} is missing; rebuild it with "
            "`python scripts/fetch_data.py` (needs the ClinVar VCF)"
        )
    rows = bench_data.read_bench_csv(path)
    typer.echo(f"{path.relative_to(config.ROOT).as_posix()}: {len(rows):,} variants")

    if genes is not None:
        wanted = set(read_gene_list(genes))
        rows = [b for b in rows if b.gene in wanted]
        typer.echo(f"  in the {len(wanted):,} genes of {genes.name}: {len(rows):,}")
    if min_per_class > 1:
        rows = bench_data.in_balanced_genes(rows, min_per_class)
        typer.echo(f"  in genes with >= {min_per_class} of each class: {len(rows):,}")
    if not rows:
        raise typer.BadParameter("no variants are left after those filters")

    n_path = sum(b.label for b in rows)
    typer.echo(
        f"  {n_path:,} pathogenic, {len(rows) - n_path:,} benign, "
        f"{len({b.gene for b in rows}):,} genes"
    )
    typer.echo(f"  {bench_data.within_gene_pairs(rows):,} label-discordant within-gene pairs")
    if out is not None:
        bench_data.write_csv(rows, out)
        typer.echo(f"wrote {out}")


@app.command()
def card(no_figure: bool = typer.Option(False, help="Skip the matplotlib figure.")) -> None:
    """Write the tRNA trust card to results/ from the saved results."""
    from seqcontrol.trustcard import write_card

    out = write_card(config.ROOT / "results", config.ROOT / "results", figure=not no_figure)
    typer.echo(f"wrote {out.relative_to(config.ROOT)}")


@app.command()
def run(
    step: str = typer.Argument(..., help=f"one of: {', '.join(STEPS)}, all"),
    from_csv: bool = typer.Option(False, help="Recompute summaries from saved CSVs (no GPU)."),
) -> None:
    """Run one pipeline step (or all of them) via its script in scripts/."""
    names = list(STEPS) if step == "all" else [step]
    for name in names:
        if name not in STEPS:
            raise typer.BadParameter(f"unknown step {name!r}; choose from {', '.join(STEPS)}")
    for name in names:
        _run_step(name, from_csv)


@app.command()
def smoke(model: str = "evo2_1b_base") -> None:
    """Load the model, score 1 kb of real mtDNA, report time and memory (needs a GPU)."""
    raise typer.Exit(
        subprocess.call(
            [sys.executable, "scripts/00_smoke_test.py", "--model", model], cwd=config.ROOT
        )  # fmt: skip
    )


if __name__ == "__main__":
    app()
