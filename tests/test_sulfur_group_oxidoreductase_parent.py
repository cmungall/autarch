import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors import (
    OxidoreductaseActingOnASulfurGroupOfDonors,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            reaction = term["reaction"]
            return Reaction(
                label=term["label"],
                left_participants=[
                    _participant(participant, chebi_to_smiles)
                    for participant in reaction["left_participants"]
                ],
                right_participants=[
                    _participant(participant, chebi_to_smiles)
                    for participant in reaction["right_participants"]
                ],
            )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def _participant(participant: dict, chebi_to_smiles: dict[str, str]) -> Participant:
    chebi_id = participant.get("chebi_id")
    smiles = participant.get("smiles") or (
        chebi_to_smiles.get(chebi_id) if chebi_id else None
    )
    return Participant(
        chebi_id=chebi_id,
        smiles=smiles,
        name=participant.get("name"),
        count=participant.get("count", 1),
        location=participant.get("location"),
        polymer_index=participant.get("polymer_index"),
        polymer_type=participant.get("polymer_type"),
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10936",
        "RHEA:14281",
        "RHEA:18085",
        "RHEA:20549",
        "RHEA:23132",
        "RHEA:30223",
        "RHEA:30239",
    ],
)
def test_sulfur_parent_accepts_inorganic_sulfur_acceptor_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnASulfurGroupOfDonors().check_membership(
        reaction,
    )

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:14505",
        "RHEA:15121",
        "RHEA:27758",
        "RHEA:27786",
        "RHEA:28042",
    ],
)
def test_sulfur_parent_rejects_thiosulfate_and_coa_boundaries(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnASulfurGroupOfDonors().check_membership(
        reaction,
    )

    assert result.is_member is False
