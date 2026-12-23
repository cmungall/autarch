"""Focused tests for intramolecular oxidoreductase parent coverage."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.ontology.intramolecular_oxidoreductase import (
    IntramolecularOxidoreductase,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master ID."""
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        reaction = term["reaction"]
        left_participants = [
            _participant_from_cache(participant, chebi_to_smiles)
            for participant in reaction["left_participants"]
        ]
        right_participants = [
            _participant_from_cache(participant, chebi_to_smiles)
            for participant in reaction["right_participants"]
        ]
        return Reaction(
            left_participants=left_participants,
            right_participants=right_participants,
            label=term.get("label", ""),
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def _participant_from_cache(
    participant: dict[str, object], chebi_to_smiles: dict[str, str]
) -> Participant:
    """Build a participant while filling SMILES from the ChEBI cache."""
    chebi_id = _optional_str(participant.get("chebi_id"))
    smiles = _optional_str(participant.get("smiles"))
    if smiles is None and isinstance(chebi_id, str):
        smiles = chebi_to_smiles.get(chebi_id)
    count_value = participant.get("count", 1)
    polymer_type_value = _optional_str(participant.get("polymer_type"))
    polymer_type = (
        PolymerType(polymer_type_value)
        if polymer_type_value in PolymerType._value2member_map_
        else None
    )
    return Participant(
        chebi_id=chebi_id,
        smiles=smiles,
        inchi=_optional_str(participant.get("inchi")),
        count=count_value if isinstance(count_value, int) else 1,
        location=_optional_str(participant.get("location")),
        name=_optional_str(participant.get("name")),
        polymer_index=_optional_str(participant.get("polymer_index")),
        polymer_type=polymer_type,
    )


def _optional_str(value: object) -> str | None:
    """Return a string cache value or None."""
    return value if isinstance(value, str) else None


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:21604", "RHEA:21752", "RHEA:22592"],
)
def test_parent_accepts_epoxide_carbonyl_isomerizations(rhea_id: str) -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction(rhea_id)
    result = cls.check_membership(reaction)
    assert result.is_member is True
    assert "epoxide-carbonyl" in result.explanation


def test_parent_accepts_phosphate_keto_enol_tautomerization() -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction("RHEA:18769")
    result = cls.check_membership(reaction)
    assert result.is_member is True
    assert "keto-enol" in result.explanation


def test_parent_accepts_aromatic_cyclic_ether_oxoacid_isomerization() -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction("RHEA:27401")
    result = cls.check_membership(reaction)
    assert result.is_member is True
    assert "cyclic ether" in result.explanation


def test_parent_accepts_small_cyclic_enone_tautomerization() -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction("RHEA:22568")
    result = cls.check_membership(reaction)
    assert result.is_member is True
    assert "cyclic oxygen enone" in result.explanation


def test_parent_rejects_pure_carotenoid_cis_trans_isomerization() -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction("RHEA:34455")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:16693", "RHEA:31875"])
def test_parent_rejects_epoxide_lyase_and_cyclase_boundaries(rhea_id: str) -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False
