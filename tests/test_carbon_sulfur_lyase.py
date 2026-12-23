import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.carbon_sulfur_lyase import CarbonSulfurLyase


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
        location=participant.get("location"),
        polymer_index=participant.get("polymer_index"),
        polymer_type=participant.get("polymer_type"),
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:17753",
        "RHEA:19421",
        "RHEA:20904",
        "RHEA:22488",
        "RHEA:22648",
        "RHEA:24927",
        "RHEA:28278",
    ],
)
def test_carbon_sulfur_lyase_accepts_supported_c_s_cleavages(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonSulfurLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13249",
        "RHEA:16481",
        "RHEA:18773",
        "RHEA:19581",
        "RHEA:32667",
        "RHEA:36783",
    ],
)
def test_carbon_sulfur_lyase_rejects_transfer_and_redox_boundaries(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonSulfurLyase().check_membership(reaction)

    assert result.is_member is False
