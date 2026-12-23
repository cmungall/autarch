"""Focused boundaries for carbohydrate racemase/epimerase chemistry."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.racemase_and_epimerase_acting_on_carbohydrates_and_derivatives import (
    RacemaseAndEpimeraseActingOnCarbohydratesAndDerivatives,
)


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
    ["RHEA:10264", "RHEA:13677", "RHEA:17213"],
)
def test_carbohydrate_epimerase_accepts_sugars_and_sugar_phosphates(
    rhea_id: str,
) -> None:
    """Accept ring sugars, sugar phosphates, and nucleotide amino sugars."""
    reaction = _load_rhea_reaction(rhea_id)

    result = RacemaseAndEpimeraseActingOnCarbohydratesAndDerivatives().check_membership(
        reaction
    )

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10820", "RHEA:12092", "RHEA:12813", "RHEA:28346", "RHEA:32215"],
)
def test_carbohydrate_epimerase_rejects_non_carbohydrate_stereoisomers(
    rhea_id: str,
) -> None:
    """Reject oxygen-rich acids, amino acids, pterins, and NAD repair cofactors."""
    reaction = _load_rhea_reaction(rhea_id)

    result = RacemaseAndEpimeraseActingOnCarbohydratesAndDerivatives().check_membership(
        reaction
    )

    assert result.is_member is False
