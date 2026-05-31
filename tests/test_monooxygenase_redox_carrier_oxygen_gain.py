"""Regression tests for redox-carrier monooxygenase oxygen gain."""

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_O2
from autarch.ontology.monooxygenase import (
    CHEBI_FE2,
    CHEBI_FE3,
    CHEBI_FERREDOXIN_OX,
    CHEBI_FERREDOXIN_RED,
    Monooxygenase,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            reaction = term["reaction"]
            return Reaction(
                left_participants=[
                    _participant_with_cached_smiles(participant, chebi_to_smiles)
                    for participant in reaction["left_participants"]
                ],
                right_participants=[
                    _participant_with_cached_smiles(participant, chebi_to_smiles)
                    for participant in reaction["right_participants"]
                ],
                label=term.get("label", ""),
            )
    raise AssertionError(f"RHEA reaction not found: {rhea_id}")


def _participant_with_cached_smiles(
    participant: dict[str, object],
    chebi_to_smiles: dict[str, str],
) -> Participant:
    participant_data = dict(participant)
    chebi_id = participant_data.get("chebi_id")
    if (
        participant_data.get("smiles") is None
        and isinstance(chebi_id, str)
        and chebi_id in chebi_to_smiles
    ):
        participant_data["smiles"] = chebi_to_smiles[chebi_id]
    return Participant.model_validate(participant_data)


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11872",
        "RHEA:13525",
        "RHEA:14937",
        "RHEA:17769",
        "RHEA:20573",
        "RHEA:24964",
    ],
)
def test_ferredoxin_rows_with_organic_oxygen_gain_are_monooxygenases(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = Monooxygenase().check_membership(reaction)

    assert result.is_member, result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:16145", "RHEA:19341"])
def test_iron_redox_rows_with_organic_oxygen_gain_are_monooxygenases(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = Monooxygenase().check_membership(reaction)

    assert result.is_member, result.explanation


def test_ferredoxin_boundary_still_requires_organic_oxygen_gain() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="butane", smiles="CCCC"),
            Participant(chebi_id=CHEBI_FERREDOXIN_RED, name="reduced ferredoxin"),
            Participant(chebi_id=CHEBI_O2, name="O2", smiles="O=O"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)", smiles="[H+]"),
        ],
        right_participants=[
            Participant(name="but-1-ene", smiles="C=CCC"),
            Participant(chebi_id=CHEBI_FERREDOXIN_OX, name="oxidized ferredoxin"),
            Participant(chebi_id=CHEBI_H2O, name="H2O", smiles="[H]O[H]"),
        ],
        label="butane + reduced ferredoxin + O2 + H(+) = but-1-ene + oxidized ferredoxin + H2O",
    )

    result = Monooxygenase().check_membership(reaction)

    assert not result.is_member


def test_iron_redox_boundary_still_requires_organic_oxygen_gain() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="butane", smiles="CCCC"),
            Participant(chebi_id=CHEBI_FE2, name="Fe(II)"),
            Participant(chebi_id=CHEBI_O2, name="O2", smiles="O=O"),
        ],
        right_participants=[
            Participant(name="butane", smiles="CCCC"),
            Participant(chebi_id=CHEBI_FE3, name="Fe(III)"),
            Participant(chebi_id=CHEBI_H2O, name="H2O", smiles="[H]O[H]"),
        ],
        label="butane + Fe(II) + O2 = butane + Fe(III) + H2O",
    )

    result = Monooxygenase().check_membership(reaction)

    assert not result.is_member
