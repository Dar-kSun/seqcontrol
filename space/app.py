"""A Gradio front end for `seqcontrol audit`, for HuggingFace Spaces.

Upload a CSV of variants with a gene, a label and a score; get back the audit card:
the predictor's AUROC, how much of it a score that knows only the gene already reaches
(gene-identity leakage), whether it discriminates within genes, and calibration.

No model is loaded and nothing is downloaded, so this runs on a free CPU Space. The
audit itself is `seqcontrol.audit`; this file only moves data in and out of it and must
not compute or reword any number.
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path

import gradio as gr

from seqcontrol import __version__
from seqcontrol import audit as A
from seqcontrol.card import render_card

REPO = "https://github.com/Dar-kSun/seqcontrol"

# The audit reduces over gene codes in one pass, so size is no longer the problem it was:
# the whole 61,116-row ClinVar bench audits in about 50 s at 200 resamples. This cap is
# only to keep a free CPU Space from being handed something far larger than the bench.
MAX_ROWS = 100_000

EXAMPLES_DIR = Path(__file__).parent / "examples"

INTRO = f"""
# seqcontrol audit

**Does a variant-effect predictor read the variant, or recognise the gene?**

A predictor can post a strong AUROC on a labelled set while scoring mostly by *which
gene* a variant sits in, because pathogenic and benign variants are unevenly spread
across genes. This tool measures that: it reports how much of a predictor's
above-chance discrimination a score that sees **only the gene** also reaches, and
whether the predictor separates pathogenic from benign *within* the same gene.

Upload a CSV with a `gene` column, a `label` column (pathogenic/benign, 1/0) and a
`score` column. Nothing is stored; no model runs; it takes seconds. Scores are not sent
anywhere and this page keeps no copy of them.

Measuring predictors is all this does. It makes no clinical claim, and a card describes
one predictor on one dataset, never a predictor in general.

[Code and method]({REPO}) · seqcontrol {__version__} ·
[What gene-identity leakage means]({REPO}/blob/main/docs/gene-identity-leakage.md)
"""

LIMITS = f"""
### Reading the result

- **The verdict is about your set as much as your predictor.** Gene-identity leakage
  depends on how labels are spread across genes. A set with few label-discordant
  within-gene pairs cannot separate the two explanations, and the audit says
  `INSUFFICIENT_DATA` rather than guessing.
- **Intervals come from resampling whole genes**, not variants, because variants in one
  gene are not independent observations. Fewer resamples means a rougher interval, not a
  different point estimate.
- **Nothing here checks your labels or where your scores came from.** The predictor and
  variant-set names are recorded as you type them. If your predictor was trained on the
  same labels you are auditing, the AUROC is inflated and this tool cannot detect that.
- **Uploads are capped at {MAX_ROWS:,} rows** on this Space, comfortably above the
  61,116-row ClinVar bench. The cap is about this Space's resources, not the audit:
  run it locally (`pip install seqcontrol`, `seqcontrol audit`) for anything larger.

Full limitations, the formulas and the fixed ClinVar set for comparing predictors are in
the [repository]({REPO}).
"""


def _example_files() -> list[list]:
    if not EXAMPLES_DIR.is_dir():
        return []
    return [[str(p)] for p in sorted(EXAMPLES_DIR.glob("*.csv"))]


def run_audit(
    csv_file,
    predictor: str,
    variant_set: str,
    label_source: str,
    gene_column: str,
    label_column: str,
    score_column: str,
    direction: str,
    n_boot: int,
    min_pairs: int,
) -> tuple[str, str | None]:
    """Audit an uploaded CSV. Returns (markdown card, path to the JSON) for the UI."""
    if csv_file is None:
        return "Upload a CSV first, or pick one of the examples below.", None

    path = Path(csv_file if isinstance(csv_file, str) else csv_file.name)
    try:
        with open(path, encoding="utf-8-sig") as fh:
            n_lines = sum(1 for _ in fh) - 1
    except OSError as e:
        return f"Could not read that file: {e}", None
    if n_lines > MAX_ROWS:
        return (
            f"That file has about {n_lines:,} rows, and this Space is capped at "
            f"{MAX_ROWS:,} to stay within its resources. Run it locally instead: "
            f"`pip install git+{REPO}.git` then `seqcontrol audit yourfile.csv`."
        ), None

    try:
        table = A.read_scores(path, score_column, label_column, gene_column, direction)
    except (ValueError, OSError) as e:
        return f"**That file could not be read as a score table.**\n\n{e}", None

    result = A.audit(
        table,
        predictor.strip() or "unnamed predictor",
        variant_set.strip() or "unnamed variant set",
        label_source.strip() or "not stated",
        None,
        int(n_boot),
        0,
        int(min_pairs),
        10,
    )
    result["command"] = (
        f'seqcontrol audit {path.name} --predictor "{predictor}" '
        f'--variant-set "{variant_set}" --label-source "{label_source}" '
        f"--direction {direction} --n-boot {int(n_boot)} --seed 0 "
        f"--min-pairs {int(min_pairs)} --bins 10"
    )

    out = Path(tempfile.mkdtemp()) / f"{path.stem}_audit.json"
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    card = render_card(result)
    if table.skipped:
        dropped = ", ".join(f"{v} {k}" for k, v in table.skipped.items())
        card = f"> Rows left out of the audit: {dropped}.\n\n{card}"
    return card, str(out)


with gr.Blocks(title="seqcontrol audit") as demo:
    gr.Markdown(INTRO)

    with gr.Row():
        with gr.Column(scale=1):
            csv_in = gr.File(label="Score table (CSV)", file_types=[".csv"], type="filepath")
            predictor_in = gr.Textbox(
                label="Predictor",
                placeholder="name, version, and where the scores came from",
                info="Recorded on the card exactly as typed.",
            )
            variant_set_in = gr.Textbox(label="Variant set", placeholder="which variants these are")
            label_source_in = gr.Textbox(
                label="Label source", placeholder="e.g. ClinVar 20260928, 2+ review stars"
            )
            with gr.Accordion("Column names and options", open=False):
                gene_in = gr.Textbox(label="Gene column", value="gene")
                label_in = gr.Textbox(label="Label column", value="label")
                score_in = gr.Textbox(label="Score column", value="score")
                direction_in = gr.Radio(
                    label="Which way does the score run?",
                    choices=list(A.DIRECTIONS),
                    value=A.DIRECTIONS[0],
                )
                n_boot_in = gr.Slider(
                    label="Bootstrap resamples of whole genes",
                    minimum=200,
                    maximum=2000,
                    step=100,
                    value=2000,
                )
                min_pairs_in = gr.Number(
                    label="Within-gene pairs required before an AUROC is reported",
                    value=A.MIN_WITHIN_GENE_PAIRS,
                    precision=0,
                )
            go = gr.Button("Audit these scores", variant="primary")

        with gr.Column(scale=2):
            card_out = gr.Markdown(label="Audit card")
            json_out = gr.File(label="The JSON behind the card")

    examples = _example_files()
    if examples:
        gr.Examples(
            examples=examples,
            inputs=[csv_in],
            label="Example score tables from the repository (Evo 2 evo2_1b_base on mtDNA)",
        )

    gr.Markdown(LIMITS)

    go.click(
        run_audit,
        inputs=[
            csv_in,
            predictor_in,
            variant_set_in,
            label_source_in,
            gene_in,
            label_in,
            score_in,
            direction_in,
            n_boot_in,
            min_pairs_in,
        ],
        outputs=[card_out, json_out],
    )


if __name__ == "__main__":
    # Gradio 6 takes the theme at launch, not on the Blocks constructor.
    demo.launch(theme=gr.themes.Soft())
