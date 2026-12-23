import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.oxidoreductase_acting_on_other_nitrogenous_compounds import (
    OxidoreductaseActingOnOtherNitrogenousCompounds,
)
from autarch.ontology.oxidoreductase_acting_on_other_nitrogenous_compounds_as_donors_with_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor,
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
        "RHEA:13109",
        "RHEA:13409",
        "RHEA:17185",
        "RHEA:18041",
        "RHEA:21828",
        "RHEA:22476",
        "RHEA:24236",
    ],
)
def test_other_nitrogenous_parent_accepts_supported_redox_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnOtherNitrogenousCompounds().check_membership(
        reaction,
    )

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:15645",
        "RHEA:19457",
        "RHEA:19465",
        "RHEA:19897",
        "RHEA:23892",
        "RHEA:26458",
        "RHEA:34307",
        "RHEA:34311",
        "RHEA:34327",
        "RHEA:36731",
    ],
)
def test_other_nitrogenous_parent_rejects_adjacent_redox_boundaries(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnOtherNitrogenousCompounds().check_membership(
        reaction,
    )

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:23892", "RHEA:36731"])
def test_other_nitrogenous_nad_child_rejects_unchanged_nitro_substituent(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = (
        OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor()
        .check_membership(reaction)
    )

    assert result.is_member is False


def test_other_nitrogenous_nad_child_prioritizes_nitrile_formation() -> None:
    """Nitrile formation is an EC 1.7.1 signal even if CH-NH context is visible."""
    reaction = _load_rhea_reaction("RHEA:13409")

    result = (
        OxidoreductaseActingOnOtherNitrogenousCompoundsAsDonorsWithNADOrNADPAsAcceptor()
        .check_membership(reaction)
    )

    assert result.is_member is True
    assert "nitrile" in result.explanation.lower()
