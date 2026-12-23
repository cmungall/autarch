import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.oxo_acid_lyase import OxoAcidLyase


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
        "RHEA:16201",
        "RHEA:21732",
        "RHEA:22624",
        "RHEA:23296",
        "RHEA:23868",
    ],
)
def test_oxo_acid_lyase_accepts_supported_product_contexts(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxoAcidLyase().check_membership(reaction)

    assert result.is_member is True


def test_oxo_acid_lyase_accepts_succinylbenzoyl_coa_cyclodehydration() -> None:
    """Accept aromatizing CoA-thioester cyclodehydration to naphthoyl-CoA."""
    reaction = _load_rhea_reaction("RHEA:26562")

    result = OxoAcidLyase().check_membership(reaction)

    assert result.is_member is True


def test_oxo_acid_lyase_accepts_radical_sam_wyosine_pyruvate_lyase() -> None:
    """Accept radical-SAM tRNA wyosine formation from pyruvate."""
    reaction = _load_rhea_reaction("RHEA:36347")

    result = OxoAcidLyase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10196",
        "RHEA:10268",
        "RHEA:16853",
        "RHEA:17089",
        "RHEA:17617",
        "RHEA:19069",
        "RHEA:22488",
        "RHEA:23920",
    ],
)
def test_oxo_acid_lyase_rejects_c_n_and_c_s_lyase_boundaries(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxoAcidLyase().check_membership(reaction)

    assert result.is_member is False
