"""Focused tests for proton-balanced parent isomerase reactions."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.isomerase import Isomerase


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
        "RHEA:11032",
        "RHEA:13193",
        "RHEA:17013",
        "RHEA:17437",
        "RHEA:17765",
        "RHEA:18097",
        "RHEA:22512",
        "RHEA:23656",
        "RHEA:30031",
    ],
)
def test_isomerase_accepts_proton_balanced_one_to_one_rearrangements(
    rhea_id: str,
) -> None:
    """Balancing hydrons should not make one-to-one rearrangements non-isomeric."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Isomerase().check_membership(reaction)

    assert result.is_member is True
    assert "isomerase" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:20201",
        "RHEA:27489",
        "RHEA:31035",
    ],
)
def test_isomerase_still_rejects_non_parent_contexts_with_extra_species(
    rhea_id: str,
) -> None:
    """Keep ATP/water and multi-molecule boundary rows outside the parent."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Isomerase().check_membership(reaction).is_member is False
