# The model-adapter interface

Tier 2 of the acceptance test — the perturbation controls — needs the model itself, not
just its scores. This is the whole interface a model has to satisfy to be driven by it.

The repo ships **one** adapter, for Evo 2, because Evo 2 is the only model that has
actually been run here. It hosts **no weights** for any model. An adapter for a model
nobody here has run would be worse than no adapter: results would get published under a
name that was never tested.

## The interface

`seqcontrol/models/base.py`:

```python
class ModelAdapter(Protocol):
    name: str          # exact checkpoint name, e.g. "evo2_1b_base"
    max_context: int   # longest sequence (bp) the model can score

    def load(self) -> None:
        """Load weights. Called once before scoring; may be slow."""

    def score_sequences(self, seqs: Sequence[str]) -> np.ndarray:
        """Mean log-likelihood per base (natural log) for each sequence, shape (len(seqs),)."""
```

Two attributes and two methods. That is all.

### The contract, precisely

- **`name`** is the exact checkpoint identifier, not a family name. It is printed in
  every result file, plot and card, so a reader can never assume a bigger model was
  tested than was. An adapter may also expose a `label` property (Evo 2's is
  `"evo2_1b_base (fp8-delayed)"`); the CLI prefers `label` when it exists.
- **`max_context`** is in base pairs and is checked before scoring: `score_variants`
  raises rather than silently truncating a window.
- **`load()`** is called once, before any scoring. Import the model's own package
  *inside* this method, not at module top level, so `seqcontrol` stays importable
  without the model installed. Tier 1 must keep working on a machine with no GPU.
- **`score_sequences(seqs)`** returns one float per input sequence, in the same order:
  the **mean** log-likelihood **per base**, in **natural log**. Per base, so sequences
  of different lengths are comparable. Natural log, because CDI and ΔL are compared
  across runs. Sequences contain only `ACGT` (upper case); nothing in the pipeline emits
  `N`.
  - It must be **deterministic** given the same input, and **independent of batching
    and of order**. If your runtime does not guarantee that, score one sequence per
    forward pass. The Evo 2 adapter fixes batch size at 1 for exactly this reason: on
    `evo2_1b_base` with FP8, batching moved scores by up to 3.3e-3, larger than a
    typical single-variant effect (median ~9e-4). See `docs/model-choice.md` and
    `scripts/check_batch_size.py`.

### What the adapter does *not* do

Variant scoring is identical for every model, so it lives in `base.py`:

```python
def score_variants(model, ref_windows, alt_windows) -> np.ndarray:
    """mean log-likelihood(alt) - mean log-likelihood(ref), per variant."""
```

More negative means the mutation makes the sequence less probable under the model, i.e.
the model predicts a more damaging variant. The pathogenicity score used by
`seqcontrol audit` is the negation, −ΔL, so higher means more likely pathogenic.

Window construction, the controls, the gene-preservation assertion, the metrics and the
cards are all model-independent. Adapters contain no analysis code.

## A whole adapter, end to end

This is the shape of a new one — about 40 lines, which is the design target:

```python
"""Adapter for SomeDNAModel. Needs `pip install somednamodel`."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

# Only checkpoints that have actually been run on this repo's hardware belong here.
CONTEXT = {"somednamodel-base": 4_096}


class SomeDNAModelAdapter:
    def __init__(self, name: str = "somednamodel-base") -> None:
        if name not in CONTEXT:
            raise ValueError(f"unknown or untested checkpoint: {name}")
        self.name = name
        self.max_context = CONTEXT[name]
        self._model = None

    @property
    def label(self) -> str:
        return self.name

    def load(self) -> None:
        # Imported here, so `import seqcontrol` works without this package installed.
        from somednamodel import SomeDNAModel

        self._model = SomeDNAModel.from_pretrained(self.name).eval()

    def score_sequences(self, seqs: Sequence[str]) -> np.ndarray:
        if self._model is None:
            raise RuntimeError("call load() before scoring")
        out = []
        for seq in seqs:  # one at a time: batching must not move a score
            logits = self._model.log_probs(seq)        # natural log, per base
            out.append(float(np.mean(logits)))         # mean per base
        return np.asarray(out, dtype=float)
```

Then register it in `seqcontrol/models/__init__.py`:

```python
ADAPTERS = {
    "evo2": "seqcontrol.models.evo2:Evo2Adapter",
    "somednamodel": "seqcontrol.models.somednamodel:SomeDNAModelAdapter",
}
```

and add a test beside `tests/test_models.py` that checks the contract on a stub.

### Specs

`get_adapter(spec)` resolves the `--model` option. A spec is
`family`, `family:checkpoint`, or `family:checkpoint:precision`; everything after the
family is passed positionally to the adapter's constructor:

```python
>>> from seqcontrol.models import available, get_adapter
>>> available()
['evo2']
>>> get_adapter("evo2").label
'evo2_1b_base (fp8-delayed)'
>>> get_adapter("evo2:evo2_1b_base:bf16").label
'evo2_1b_base (bf16)'
>>> get_adapter("hyenadna")
ValueError: no adapter named 'hyenadna'. This repo ships: evo2. ...
```

Nothing is imported until the spec resolves, so a missing model package costs nothing
until you ask for that model.

### Scores you already have: `from_callable`

If the model lives behind an API, in another process, or in a notebook, you do not need
a class. Wrap any function that scores one sequence:

```python
from seqcontrol.models import from_callable

model = from_callable("my-api-model-v3", max_context=8192, score_one=my_score_fn)
```

`score_one` takes a DNA string and returns its mean log-likelihood per base. The result
satisfies `ModelAdapter` (`load()` is a no-op) and can be passed to `score_variants` and
to the controls. The contract is unchanged: deterministic, per base, natural log,
batch-independent.

## What the controls do with it

Each control in `seqcontrol/controls/` takes an unmutated `Region` and returns perturbed
copies, then the adapter scores ref and alt windows cut from each copy. The controls
never see the model and the model never sees the labels.

| Control | What it changes | Module |
|---|---|---|
| **tRNA swap** | on the whole chromosome, each tRNA moves into the slot of the tRNA *k* places along, carrying its own sequence; *k* is swept | `controls/permute.py` |
| **Window rotation** | the scoring window is rotated so the gene's bases and order are preserved and its flanks change; offsets that would cut the gene are skipped | `controls/permute.py` |
| **Flank shuffle** | the gene is held fixed and the flanks beyond radius *r* are dinucleotide-shuffled (Altschul–Erikson), for a sweep of *r* and ≥10 seeds | `controls/flank_shuffle.py` |

Every perturbed region passes `check_genes_preserved`, which raises unless each gene's
bases are byte-identical and contiguous afterwards. A control that corrupts the gene it
claims to hold fixed is invalid, and this assertion runs on every perturbed sequence and
is tested (`tests/test_permute.py`, `tests/test_flank_shuffle.py`).

The result is the **context-dependence index**:

```
CDI = (AUROC_native − AUROC_control) / (AUROC_native − 0.5)
```

CDI near 1 means essentially all above-chance discrimination was context. Near 0 means
the model is reading the sequence it claims to be reading. Always with a bootstrap
interval; never a bare point estimate.

## Running Tier 2

```bash
seqcontrol controls all --model evo2            # needs the GPU environment
seqcontrol controls swap --from-csv             # recompute summaries from saved scores
```

The control *scripts* (`scripts/02_permutation.py`, `scripts/03_flank_sweep.py`) still
construct `Evo2Adapter` directly, so `--model` is validated and reported but another
family is refused with a pointer to this file. Driving a second model end to end means
threading the spec through those two scripts — the library side is already
model-agnostic. That is honest about where the work stops.

The Evo 2 environment itself is not pip-installable on Windows; see
`docs/model-choice.md` and `scripts/setup_evo2_wsl.sh`.

## Tier 1 needs none of this

`seqcontrol audit` takes a CSV of scores and never loads a model. If all you have is
your predictor's output, that is the whole adoption path; see `examples/README.md`.
