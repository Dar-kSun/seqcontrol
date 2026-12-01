"""Model adapters, and the registry the CLI resolves `--model` against.

Only adapters for models that have actually been run in this repo are listed. Adding a
model means writing an adapter (about 40 lines; see docs/adapters.md) and adding it here.
This repo hosts no weights.
"""

from __future__ import annotations

from seqcontrol.models.base import ModelAdapter, from_callable, score_variants

#: spec -> factory. A spec is "name" or "name:checkpoint" or "name:checkpoint:precision".
ADAPTERS = {"evo2": "seqcontrol.models.evo2:Evo2Adapter"}

__all__ = ["ADAPTERS", "ModelAdapter", "available", "from_callable", "get_adapter",
           "score_variants"]  # fmt: skip


def available() -> list[str]:
    return sorted(ADAPTERS)


def get_adapter(spec: str) -> ModelAdapter:
    """Build an adapter from a spec like 'evo2:evo2_1b_base:fp8-delayed'.

    Raises for anything not in the registry, with the list of what is. An adapter this
    repo has never run is worse than no adapter: results would be published under a name
    nobody here has tested.
    """
    family, *rest = spec.split(":")
    if family not in ADAPTERS:
        raise ValueError(
            f"no adapter named {family!r}. This repo ships: {', '.join(available())}. "
            "Writing one is about 40 lines (docs/adapters.md); adapters for models that "
            "have not been run here are deliberately not shipped."
        )
    module, _, attr = ADAPTERS[family].partition(":")
    import importlib

    cls = getattr(importlib.import_module(module), attr)
    return cls(*rest)
