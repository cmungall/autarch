"""Focused tests for pyrophosphatase extra-phosphate contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.pyrophosphatase import Pyrophosphatase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {
                **term["reaction"],
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13073",
        "RHEA:22384",
        "RHEA:22828",
    ],
)
def test_pyrophosphatase_accepts_shrinking_anhydride_with_extra_phosphates(
    rhea_id: str,
) -> None:
    """Accept anhydride hydrolysis even when other phosphate domains remain."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Pyrophosphatase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:22452",
        "RHEA:67484",
    ],
)
def test_pyrophosphatase_accepts_generic_label_hydrolysis(rhea_id: str) -> None:
    """Accept generic pyrophosphatase rows whose cached participants lack structure."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Pyrophosphatase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:14253",
        "RHEA:15861",
        "RHEA:28050",
        "RHEA:33055",
    ],
)
def test_pyrophosphatase_rejects_extra_phosphate_neighbors(
    rhea_id: str,
) -> None:
    """Reject monoester dephosphorylation and non-shrinking alarmone neighbors."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Pyrophosphatase().check_membership(reaction).is_member is False
