"""Regression tests for tetrahydrobiopterin-dependent monooxygenases."""

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.monooxygenase import (
    CHEBI_4A_HYDROXY_TETRAHYDROBIOPTERIN,
    Monooxygenase,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            return Reaction.model_validate(
                {**term["reaction"], "label": term.get("label", "")}
            )
    raise AssertionError(f"RHEA reaction not found: {rhea_id}")


@pytest.mark.parametrize("rhea_id", ["RHEA:16709", "RHEA:18201", "RHEA:20273"])
def test_tetrahydrobiopterin_aromatic_amino_acid_hydroxylases_are_monooxygenases(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = Monooxygenase().check_membership(reaction)

    assert result.is_member, result.explanation


def test_tetrahydrobiopterin_branch_requires_hydroxylated_substrate_product() -> None:
    reaction = _load_rhea_reaction("RHEA:20273")
    reaction_without_hydroxylated_amino_acid = Reaction(
        left_participants=reaction.left_participants,
        right_participants=[
            participant
            for participant in reaction.right_participants
            if participant.chebi_id == CHEBI_4A_HYDROXY_TETRAHYDROBIOPTERIN
        ],
        label=reaction.label,
    )

    result = Monooxygenase().check_membership(reaction_without_hydroxylated_amino_acid)

    assert not result.is_member
