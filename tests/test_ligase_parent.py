"""Focused tests for the broad ligase parent boundary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.ligase import Ligase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue

        reaction = term["reaction"]
        return Reaction(
            left_participants=[
                Participant(
                    chebi_id=participant.get("chebi_id"),
                    smiles=participant.get("smiles"),
                    inchi=participant.get("inchi"),
                    count=participant.get("count", 1),
                    location=participant.get("location"),
                    name=participant.get("name"),
                    polymer_index=participant.get("polymer_index"),
                    polymer_type=participant.get("polymer_type"),
                )
                for participant in reaction["left_participants"]
            ],
            right_participants=[
                Participant(
                    chebi_id=participant.get("chebi_id"),
                    smiles=participant.get("smiles"),
                    inchi=participant.get("inchi"),
                    count=participant.get("count", 1),
                    location=participant.get("location"),
                    name=participant.get("name"),
                    polymer_index=participant.get("polymer_index"),
                    polymer_type=participant.get("polymer_type"),
                )
                for participant in reaction["right_participants"]
            ],
            label=term.get("label", ""),
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:19397",
        "RHEA:10752",
        "RHEA:21188",
        "RHEA:24384",
        "RHEA:26426",
    ],
)
def test_ligase_parent_accepts_ntp_ligase_contexts(rhea_id: str) -> None:
    cls = Ligase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10488",
        "RHEA:23032",
        "RHEA:23620",
        "RHEA:23976",
    ],
)
def test_ligase_parent_accepts_child_supported_single_substrate_ligases(
    rhea_id: str,
) -> None:
    cls = Ligase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10152",
        "RHEA:10388",
        "RHEA:10732",
        "RHEA:10756",
        "RHEA:15645",
        "RHEA:15765",
        "RHEA:17545",
        "RHEA:18353",
        "RHEA:19049",
        "RHEA:21448",
        "RHEA:22044",
        "RHEA:23332",
        "RHEA:24176",
        "RHEA:33207",
        "RHEA:54564",
    ],
)
def test_ligase_parent_rejects_transport_redox_and_kinase_neighbors(
    rhea_id: str,
) -> None:
    cls = Ligase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False
