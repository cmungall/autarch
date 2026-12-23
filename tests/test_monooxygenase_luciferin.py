"""Regression tests for light-emitting monooxygenase reactions."""

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.monooxygenase import Monooxygenase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            return Reaction.model_validate(
                {**term["reaction"], "label": term.get("label", "")}
            )
    raise AssertionError(f"RHEA reaction not found: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10732", "RHEA:14765", "RHEA:18057", "RHEA:20417", "RHEA:22760"],
)
def test_luciferin_type_light_emitting_oxygenations_are_monooxygenases(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = Monooxygenase().check_membership(reaction)

    assert result.is_member, result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:18969", "RHEA:30247"])
def test_light_or_oxygen_on_wrong_side_is_not_luciferin_monooxygenase(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = Monooxygenase().check_membership(reaction)

    assert not result.is_member
